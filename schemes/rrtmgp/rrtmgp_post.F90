module rrtmgp_post

  implicit none
  private

  public :: rrtmgp_post_run

contains
!> \section arg_table_rrtmgp_post_run Argument Table
!! \htmlinclude rrtmgp_post_run.html
!!
subroutine rrtmgp_post_run(nlay, dolw, qrs_prime, qrl_prime, fsns, pdel,  &
                  atm_optics_lw, sources_lw, cloud_lw, aer_lw, flw, flwc, flwds, qrs, qrl, &
                  netsw, gas_concs_lw, errmsg, errflg)
   use ccpp_kinds,             only: kind_phys
   use ccpp_optical_props,     only: ty_optical_props_1scl_ccpp
   use ccpp_source_functions,  only: ty_source_func_lw_ccpp
   use ccpp_fluxes,            only: ty_fluxes_broadband_ccpp
   use ccpp_fluxes_byband,     only: ty_fluxes_byband_ccpp
   use ccpp_gas_concentrations, only: ty_gas_concs_ccpp
   use mo_rte_kind,            only: wl
   use mo_rte_config,          only: rte_config_checks
   use rrtmgp_free_objects,    only: free_optics_lw, free_sources_lw, &
                                     free_fluxes_broadband, free_fluxes_byband
   integer,                          intent(in)    :: nlay           ! Number of layers in radiation calculation
   logical,                          intent(in)    :: dolw           ! Flag for whether to perform longwave calculation
   real(kind_phys), dimension(:,:),  intent(in)    :: pdel           ! Layer thickness [Pa]
   real(kind_phys), dimension(:),    intent(in)    :: fsns           ! Surface net shortwave flux [W m-2]
   real(kind_phys), dimension(:,:),  intent(in)    :: qrs_prime      ! Shortwave heating rate [J kg-1 s-1]
   real(kind_phys), dimension(:,:),  intent(in)    :: qrl_prime      ! Longwave heating rate [J kg-1 s-1]
   type(ty_optical_props_1scl_ccpp), intent(inout) :: atm_optics_lw  ! Atmosphere optical properties object (longwave)
   type(ty_optical_props_1scl_ccpp), intent(inout) :: aer_lw         ! Aerosol optical properties object (longwave)
   type(ty_optical_props_1scl_ccpp), intent(inout) :: cloud_lw       ! Cloud optical properties object (longwave)
   type(ty_fluxes_broadband_ccpp),   intent(inout) :: flwc           ! Longwave clear-sky flux object
   type(ty_fluxes_byband_ccpp),      intent(inout) :: flw            ! Longwave all-sky flux object
   type(ty_source_func_lw_ccpp),     intent(inout) :: sources_lw     ! Longwave sources object
   real(kind_phys), dimension(:,:),  intent(out)   :: qrs            ! Shortwave heating rate adjusted by air pressure thickness [J Pa kg-1 s-1]
   real(kind_phys), dimension(:,:),  intent(out)   :: qrl            ! Longwave heating rate adjusted by air pressure thickness [J Pa kg-1 s-1]
   real(kind_phys), dimension(:),    intent(out)   :: netsw          ! Net shortwave flux to be sent to coupler [W m-2]
   real(kind_phys), dimension(:),    intent(inout) :: flwds          ! Down longwave flux at surface [W m-2]
   type(ty_gas_concs_ccpp),          intent(inout) :: gas_concs_lw   ! Gas concentrations object (longwave)
   character(len=*),                 intent(out)   :: errmsg
   integer,                          intent(out)   :: errflg

   integer :: i, k

   ! Set error varaibles
   errflg = 0
   errmsg = ''
   ! The radiative heating rates are maintained across multiple physics timesteps
   ! as Q*dp (for energy conservation).
   !$acc data copyin(qrs_prime, qrl_prime, pdel, fsns) copyout(qrs, qrl, netsw)
   !$acc parallel loop async collapse(2)
   do k = 1, size(qrs, 2)
      do i = 1, size(qrs, 1)
         qrs(i, k) = qrs_prime(i, k) * pdel(i, k)
         qrl(i, k) = qrl_prime(i, k) * pdel(i, k)
      end do
   end do

   ! Set the netsw to be sent to the coupler
   !$acc parallel loop async
   do i = 1, size(netsw)
      netsw(i) = fsns(i)
   end do
   ! OpenACC: kernels on the async queue; one wait before the data region ends
   !$acc wait
   !$acc end data

   ! Downward longwave flux at the surface, on the device: the broadband
   ! flux arrays are device data (rrtmgp_pre reset_broadband_components).
   ! The flux component goes to a plain-array routine, not indexed in a
   ! kernel as a component of an RTE type (nvfortran "partially present").
   ! The clause names flw like rrtmgp_lw_calculate_fluxes does; the
   ! component is already present, so only the object's descriptor moves.
   if (dolw) then
      !$acc data copyin(flw%fluxes, flw%fluxes%flux_dn) copy(flwds)
      call set_surface_flux(flw%fluxes%flux_dn, nlay+1, flwds)
      !$acc end data
   end if

   ! RTE-RRTMGP checks its input values (check_values: range checks of
   ! every optical property, source and boundary condition, each a
   ! reduction returned to the host) on the first radiation call only, as
   ! RTE's own all-sky example does; the array extent checks (host-only)
   ! stay on. The value checks change no answers, only report errors.
   if (dolw) then
      call rte_config_checks(logical(.true., wl), logical(.false., wl))
   end if

   ! The shortwave objects are freed by rrtmgp_sw_post, right after the
   ! shortwave subcycle, so they are not held during the longwave.
   call free_sources_lw(sources_lw)
   call free_optics_lw(atm_optics_lw, errmsg, errflg)
   if (errflg /= 0) then
      return
   end if
   call free_optics_lw(cloud_lw, errmsg, errflg)
   if (errflg /= 0) then
      return
   end if
   call free_optics_lw(aer_lw, errmsg, errflg)
   if (errflg /= 0) then
      return
   end if
   call free_fluxes_byband(flw)
   call free_fluxes_broadband(flwc)
   ! Free the gas concentrations here, like the other objects: rrtmgp_inputs
   ! takes them intent(out), and the compiler's deallocation on entry need not
   ! run RRTMGP's finalizer, leaving their OpenACC device copies behind.
   call gas_concs_lw%reset()

end subroutine rrtmgp_post_run

  !=========================================================================================

subroutine set_surface_flux(flux, ilev, sfc_flux)
   use ccpp_kinds,             only: kind_phys

   ! sfc_flux(:) = flux(:, ilev) on the device (both present).

   real(kind_phys), intent(in)    :: flux(:,:)
   integer,         intent(in)    :: ilev
   real(kind_phys), intent(inout) :: sfc_flux(:)

   integer :: i

   !$acc data present(flux, sfc_flux)
   !$acc parallel loop
   do i = 1, size(sfc_flux)
      sfc_flux(i) = flux(i, ilev)
   end do
   !$acc end data

end subroutine set_surface_flux

!=========================================================================================

end module rrtmgp_post
