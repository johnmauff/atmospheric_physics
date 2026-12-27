!> \file rrtmgp_sw_post.F90
!!

!> Free the shortwave RRTMGP objects right after the shortwave subcycle,
!> so they are not held while the longwave runs (lower device memory peak).
!> Their last reader is the shortwave subcycle (rrtmgp_sw_calculate_fluxes,
!> rrtmgp_sw_diagnostics); rrtmgp_post frees the longwave objects.
module rrtmgp_sw_post

  implicit none
  private

  public :: rrtmgp_sw_post_run

contains

!> \section arg_table_rrtmgp_sw_post_run Argument Table
!! \htmlinclude rrtmgp_sw_post_run.html
!!
subroutine rrtmgp_sw_post_run(atm_optics_sw, cloud_sw, aer_sw, fsw, fswc, gas_concs_sw, &
                  errmsg, errflg)
   use ccpp_optical_props,      only: ty_optical_props_2str_ccpp
   use ccpp_fluxes,             only: ty_fluxes_broadband_ccpp
   use ccpp_fluxes_byband,      only: ty_fluxes_byband_ccpp
   use ccpp_gas_concentrations, only: ty_gas_concs_ccpp
   use rrtmgp_free_objects,     only: free_optics_sw, free_fluxes_broadband, free_fluxes_byband
   type(ty_optical_props_2str_ccpp), intent(inout) :: atm_optics_sw  ! Atmosphere optical properties object (shortwave)
   type(ty_optical_props_2str_ccpp), intent(inout) :: cloud_sw       ! Cloud optical properties object (shortwave)
   type(ty_optical_props_2str_ccpp), intent(inout) :: aer_sw         ! Aerosol optical properties object (shortwave)
   type(ty_fluxes_byband_ccpp),      intent(inout) :: fsw            ! Shortwave all-sky flux object
   type(ty_fluxes_broadband_ccpp),   intent(inout) :: fswc           ! Shortwave clear-sky flux object
   type(ty_gas_concs_ccpp),          intent(inout) :: gas_concs_sw   ! Gas concentrations object (shortwave)
   character(len=*),                 intent(out)   :: errmsg
   integer,                          intent(out)   :: errflg

   ! Set error variables
   errflg = 0
   errmsg = ''

   call free_optics_sw(atm_optics_sw, errmsg, errflg)
   if (errflg /= 0) then
      return
   end if
   call free_optics_sw(cloud_sw, errmsg, errflg)
   if (errflg /= 0) then
      return
   end if
   call free_optics_sw(aer_sw, errmsg, errflg)
   if (errflg /= 0) then
      return
   end if
   call free_fluxes_byband(fsw)
   call free_fluxes_broadband(fswc)
   ! Free the gas concentrations here, like the other objects: rrtmgp_inputs
   ! takes them intent(out), and the compiler's deallocation on entry need not
   ! run RRTMGP's finalizer, leaving their OpenACC device copies behind.
   call gas_concs_sw%reset()

end subroutine rrtmgp_sw_post_run

end module rrtmgp_sw_post
