!> \file rrtmgp_free_objects.F90
!!

!> Free the RRTMGP objects of one radiation call: their OpenACC device
!> copies first, then the host memory. Used by rrtmgp_sw_post (shortwave
!> objects, right after the shortwave subcycle) and rrtmgp_post (longwave
!> objects). Moved here from rrtmgp_post unchanged.
module rrtmgp_free_objects

  implicit none
  private

  public :: free_optics_sw
  public :: free_optics_lw
  public :: free_sources_lw
  public :: free_fluxes_broadband
  public :: free_fluxes_byband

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

end module rrtmgp_free_objects
