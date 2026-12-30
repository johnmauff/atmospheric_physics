!> \file rrtmgp_free_objects.F90
!!

!> Free the RRTMGP objects of one radiation call: their OpenACC device
!> copies first, then the host memory. Used by rrtmgp_sw_post (shortwave
!> objects, right after the shortwave subcycle) and rrtmgp_post (flux
!> objects). Moved here from rrtmgp_post unchanged.
!>
!> The longwave optics, sources and gas concentrations are kept from one
!> radiation call to the next (column blocks of one size, then the next
!> radiation step): the schemes that set them up ask keep_or_free_* /
!> keep_or_reset_gas_concs whether the object already has the call's shape,
!> and only otherwise free it and allocate it again. This saves the per-call
!> allocation, the OpenACC device creation and deletion and their pointer
!> attach/detach. The keeper sets every value again each call (zero_array,
!> set_vmr), so answers do not depend on it.
module rrtmgp_free_objects

  implicit none
  private

  public :: free_optics_sw
  public :: free_optics_lw
  public :: free_sources_lw
  public :: free_fluxes_broadband
  public :: free_fluxes_byband
  public :: keep_or_free_optics_lw
  public :: keep_or_free_sources_lw
  public :: keep_or_reset_gas_concs

contains

subroutine free_optics_sw(optics, errmsg, errflg)
   use ccpp_optical_props,      only: ty_optical_props_2str_ccpp

   type(ty_optical_props_2str_ccpp), intent(inout) :: optics
   character(len=*),                 intent(out)   :: errmsg
   integer,                          intent(out)   :: errflg

   errmsg = ''
   errflg = 0

   ! Delete the device copies first (created where the object is allocated;
   ! rrtmgp-rte-object-residency), so no device mapping outlives the host
   ! memory deallocated below
   if (allocated(optics%optical_props%tau)) then
      !$acc exit data delete(optics%optical_props%tau, optics%optical_props%ssa, &
      !$acc                  optics%optical_props%g)
      !$acc exit data delete(optics%optical_props)
   end if

   errmsg = optics%optical_props%finalize_2str()
   if (len_trim(errmsg) /= 0) then
      errflg = 1
      return
   end if

   call optics%optical_props%finalize()

end subroutine free_optics_sw

!=========================================================================================

subroutine free_optics_lw(optics, errmsg, errflg)
   use ccpp_optical_props,      only: ty_optical_props_1scl_ccpp

   type(ty_optical_props_1scl_ccpp), intent(inout) :: optics
   character(len=*),                 intent(out)   :: errmsg
   integer,                          intent(out)   :: errflg

   ! Delete the device copies first (created where the object is allocated;
   ! rrtmgp-rte-object-residency), so no device mapping outlives the host
   ! memory deallocated below
   if (allocated(optics%optical_props%tau)) then
      !$acc exit data delete(optics%optical_props%tau)
      !$acc exit data delete(optics%optical_props)
   end if

   errmsg = optics%optical_props%finalize_1scl()
   if (len_trim(errmsg) /= 0) then
      errflg = 1
      return
   end if

   call optics%optical_props%finalize()

end subroutine free_optics_lw

!=========================================================================================

subroutine free_sources_lw(sources)
   use ccpp_source_functions,   only: ty_source_func_lw_ccpp

   type(ty_source_func_lw_ccpp), intent(inout) :: sources

   ! Delete the device copies first (created in rrtmgp_inputs;
   ! rrtmgp-rte-object-residency), so no device mapping outlives the host
   ! memory deallocated below
   if (allocated(sources%sources%lay_source)) then
      !$acc exit data delete(sources%sources%lay_source, sources%sources%lev_source, &
      !$acc                  sources%sources%sfc_source, sources%sources%sfc_source_Jac)
      !$acc exit data delete(sources%sources)
   end if

   call sources%sources%finalize()

end subroutine free_sources_lw

!=========================================================================================

subroutine free_fluxes_broadband(fluxes)
   use ccpp_fluxes,            only: ty_fluxes_broadband_ccpp

   class(ty_fluxes_broadband_ccpp), intent(inout) :: fluxes

   call free_broadband_components(fluxes%fluxes)

end subroutine free_fluxes_broadband

!=========================================================================================

subroutine free_broadband_components(fluxes)
   use mo_fluxes,              only: ty_fluxes_broadband

   ! The broadband flux arrays are device data (rrtmgp_pre
   ! reset_broadband_components, which skips zero-size arrays); also the
   ! broadband part of a by-band flux object, which extends this type.

   class(ty_fluxes_broadband), intent(inout) :: fluxes

   if (associated(fluxes%flux_up)) then
      if (size(fluxes%flux_up) > 0) then
         !$acc exit data delete(fluxes%flux_up)
      end if
      deallocate(fluxes%flux_up)
   end if
   if (associated(fluxes%flux_dn)) then
      if (size(fluxes%flux_dn) > 0) then
         !$acc exit data delete(fluxes%flux_dn)
      end if
      deallocate(fluxes%flux_dn)
   end if
   if (associated(fluxes%flux_net)) then
      if (size(fluxes%flux_net) > 0) then
         !$acc exit data delete(fluxes%flux_net)
      end if
      deallocate(fluxes%flux_net)
   end if
   if (associated(fluxes%flux_dn_dir)) then
      if (size(fluxes%flux_dn_dir) > 0) then
         !$acc exit data delete(fluxes%flux_dn_dir)
      end if
      deallocate(fluxes%flux_dn_dir)
   end if

end subroutine free_broadband_components

!=========================================================================================

subroutine free_fluxes_byband(fluxes)
   use ccpp_fluxes_byband,     only: ty_fluxes_byband_ccpp

   class(ty_fluxes_byband_ccpp), intent(inout) :: fluxes

   call free_broadband_components(fluxes%fluxes)

   ! The band-by-band fluxes are device data (rrtmgp_pre
   ! reset_fluxes_byband, which skips zero-size arrays).
   if (associated(fluxes%fluxes%bnd_flux_up)) then
      if (size(fluxes%fluxes%bnd_flux_up) > 0) then
         !$acc exit data delete(fluxes%fluxes%bnd_flux_up)
      end if
      deallocate(fluxes%fluxes%bnd_flux_up)
   end if
   if (associated(fluxes%fluxes%bnd_flux_dn)) then
      if (size(fluxes%fluxes%bnd_flux_dn) > 0) then
         !$acc exit data delete(fluxes%fluxes%bnd_flux_dn)
      end if
      deallocate(fluxes%fluxes%bnd_flux_dn)
   end if
   if (associated(fluxes%fluxes%bnd_flux_net)) then
      if (size(fluxes%fluxes%bnd_flux_net) > 0) then
         !$acc exit data delete(fluxes%fluxes%bnd_flux_net)
      end if
      deallocate(fluxes%fluxes%bnd_flux_net)
   end if
   if (associated(fluxes%fluxes%bnd_flux_dn_dir)) then
      if (size(fluxes%fluxes%bnd_flux_dn_dir) > 0) then
         !$acc exit data delete(fluxes%fluxes%bnd_flux_dn_dir)
      end if
      deallocate(fluxes%fluxes%bnd_flux_dn_dir)
   end if

end subroutine free_fluxes_byband

!=========================================================================================

subroutine keep_or_free_optics_lw(optics, ncol, nlay, keep, errmsg, errflg)
   use ccpp_optical_props,      only: ty_optical_props_1scl_ccpp

   ! keep: optics is allocated with ncol columns and nlay layers (its device
   ! copy exists), so the caller can reuse it. Otherwise it is freed (if
   ! allocated) and the caller allocates it again.

   type(ty_optical_props_1scl_ccpp), intent(inout) :: optics
   integer,                          intent(in)    :: ncol
   integer,                          intent(in)    :: nlay
   logical,                          intent(out)   :: keep
   character(len=*),                 intent(out)   :: errmsg
   integer,                          intent(out)   :: errflg

   errmsg = ''
   errflg = 0
   keep = .false.
   if (allocated(optics%optical_props%tau)) then
      keep = size(optics%optical_props%tau, 1) == ncol .and. &
             size(optics%optical_props%tau, 2) == nlay
      if (.not. keep) then
         call free_optics_lw(optics, errmsg, errflg)
      end if
   end if

end subroutine keep_or_free_optics_lw

!=========================================================================================

subroutine keep_or_free_sources_lw(sources, ncol, nlay, keep)
   use ccpp_source_functions,   only: ty_source_func_lw_ccpp

   ! As keep_or_free_optics_lw, for the longwave sources.

   type(ty_source_func_lw_ccpp), intent(inout) :: sources
   integer,                      intent(in)    :: ncol
   integer,                      intent(in)    :: nlay
   logical,                      intent(out)   :: keep

   keep = .false.
   if (allocated(sources%sources%lay_source)) then
      keep = size(sources%sources%lay_source, 1) == ncol .and. &
             size(sources%sources%lay_source, 2) == nlay
      if (.not. keep) then
         call free_sources_lw(sources)
      end if
   end if

end subroutine keep_or_free_sources_lw

!=========================================================================================

subroutine keep_or_reset_gas_concs(gas_concs, ncol, keep)
   use ccpp_gas_concentrations, only: ty_gas_concs_ccpp

   ! keep: gas_concs is initialized and its 2-D concentrations (if any were
   ! set) have ncol columns. set_vmr then overwrites each gas in place,
   ! keeping its device array. Otherwise it is reset (if initialized) and
   ! the caller initializes it again.

   type(ty_gas_concs_ccpp), intent(inout) :: gas_concs
   integer,                 intent(in)    :: ncol
   logical,                 intent(out)   :: keep

   keep = .false.
   if (allocated(gas_concs%gas_concs%gas_names)) then
      keep = gas_concs%get_ncol() == 0 .or. gas_concs%get_ncol() == ncol
      if (.not. keep) then
         call gas_concs%reset()
      end if
   end if

end subroutine keep_or_reset_gas_concs

!=========================================================================================

end module rrtmgp_free_objects
