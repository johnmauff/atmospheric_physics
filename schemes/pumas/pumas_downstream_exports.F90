! From jimmielin/atmospheric_physics hplin/cam5_mam4_full (FIX-34, 47cbfb3),
! carried locally until it is upstreamed with the PUMAS/Park PRs. .meta:
! two PUMAS number-tendency standard names renamed to the spelling of our
! micro_pumas_ccpp_dimensions_post.meta.
!-----------------------------------------------------------------------
! Persist PUMAS quantities consumed by other schemes on the next timestep:
! the CC_* microphysical feedback tendencies the Park macrophysics reads
! and the liquid sedimentation velocity (WSEDL) the Bretherton-Park PBL
! scheme reads. CAM fills these pbuf fields from the wrapper's core
! outputs (micro_pumas_cam.F90:2569-2578); the CCPP core exports the same
! quantities under pumas_* names on the microphysics window, and nothing
! copied them out, so the registry variables stayed at initial_value 0
! (macrophysics ran with zero microphysics feedback).
!
! BERGSO (bergeron cloud-water-to-snow conversion, an aero_wetdep input)
! has NO counterpart in this PUMAS version -- neither a core output nor a
! proc_rates member -- and its registry variable stays 0; flagged to the
! PUMAS team.
!-----------------------------------------------------------------------
module pumas_downstream_exports

  implicit none
  private

  ! Public interfaces
  public :: pumas_downstream_exports_run

!===============================================================================
CONTAINS
!===============================================================================

!> \section arg_table_pumas_downstream_exports_run Argument Table
!! \htmlinclude pumas_downstream_exports_run.html
!!
subroutine pumas_downstream_exports_run(ncol, micro_nlev, cpair,          &
                pumas_airT_tend, pumas_airq_tend, pumas_cldliq_tend,      &
                pumas_cldice_tend, pumas_numliq_tend, pumas_numice_tend,  &
                pumas_strat_liq_cldfrc, micro_proc_rates,                 &
                cc_t, cc_qv, cc_ql, cc_qi, cc_nl, cc_ni, cc_qlst, wsedl,  &
                errmsg, errflg)

   ! Use statements
   use ccpp_kinds,        only: kind_phys
   use pumas_kinds,       only: pumas_r8=>kind_r8
   use micro_pumas_diags, only: proc_rates_type

   ! Input arguments
   integer,               intent(in) :: ncol
   integer,               intent(in) :: micro_nlev              ! Microphysics vertical layers
   real(kind_phys),       intent(in) :: cpair                   ! Specific heat of dry air [J kg-1 K-1]
   real(pumas_r8),        intent(in) :: pumas_airT_tend(:,:)    ! tlat: enthalpy tendency [J kg-1 s-1]
   real(pumas_r8),        intent(in) :: pumas_airq_tend(:,:)    ! qvlat [kg kg-1 s-1]
   real(pumas_r8),        intent(in) :: pumas_cldliq_tend(:,:)  ! qcten [kg kg-1 s-1]
   real(pumas_r8),        intent(in) :: pumas_cldice_tend(:,:)  ! qiten [kg kg-1 s-1]
   real(pumas_r8),        intent(in) :: pumas_numliq_tend(:,:)  ! ncten [kg-1 s-1]
   real(pumas_r8),        intent(in) :: pumas_numice_tend(:,:)  ! niten [kg-1 s-1]
   real(pumas_r8),        intent(in) :: pumas_strat_liq_cldfrc(:,:) ! alst [fraction]
   type(proc_rates_type), intent(in) :: micro_proc_rates

   ! Output arguments
   real(kind_phys),  intent(out) :: cc_t(:,:)    ! CC_T    = tlat/cpair [K s-1]
   real(kind_phys),  intent(out) :: cc_qv(:,:)   ! CC_qv [kg kg-1 s-1]
   real(kind_phys),  intent(out) :: cc_ql(:,:)   ! CC_ql [kg kg-1 s-1]
   real(kind_phys),  intent(out) :: cc_qi(:,:)   ! CC_qi [kg kg-1 s-1]
   real(kind_phys),  intent(out) :: cc_nl(:,:)   ! CC_nl [kg-1 s-1]
   real(kind_phys),  intent(out) :: cc_ni(:,:)   ! CC_ni [kg-1 s-1]
   real(kind_phys),  intent(out) :: cc_qlst(:,:) ! CC_qlst = qcten/max(0.01,alst) [kg kg-1 s-1]
   real(kind_phys),  intent(out) :: wsedl(:,:)   ! WSEDL = vtrmc [m s-1]
   character(len=*), intent(out) :: errmsg
   integer,          intent(out) :: errflg

   integer :: i, k

   errmsg = ''
   errflg = 0

   ! present-or-copy clauses: no transfer when the cap keeps the arrays on the device
   !$acc data copyin(pumas_airT_tend, pumas_airq_tend, pumas_cldliq_tend,         &
   !$acc             pumas_cldice_tend, pumas_numliq_tend, pumas_numice_tend,     &
   !$acc             pumas_strat_liq_cldfrc)                                      &
   !$acc      copyout(cc_t, cc_qv, cc_ql, cc_qi, cc_nl, cc_ni, cc_qlst, wsedl)

   ! Levels outside the microphysics window keep 0 (matches CAM's
   ! zero-initialized pbuf above top_lev).
   ! Window copy convention as in micro_pumas_ccpp_dimensions_post.
   ! Recipes verbatim from CAM micro_pumas_cam.F90:2569-2578.
   !$acc parallel loop gang vector collapse(2)
   do k = 1, size(cc_t, 2)
      do i = 1, size(cc_t, 1)
         if (i <= ncol .and. k <= micro_nlev) then
            cc_t(i,k)    = pumas_airT_tend(i,k)/cpair
            cc_qv(i,k)   = pumas_airq_tend(i,k)
            cc_ql(i,k)   = pumas_cldliq_tend(i,k)
            cc_qi(i,k)   = pumas_cldice_tend(i,k)
            cc_nl(i,k)   = pumas_numliq_tend(i,k)
            cc_ni(i,k)   = pumas_numice_tend(i,k)
            cc_qlst(i,k) = pumas_cldliq_tend(i,k) /                         &
                 max(0.01_kind_phys, pumas_strat_liq_cldfrc(i,k))
         else
            cc_t(i,k)    = 0._kind_phys
            cc_qv(i,k)   = 0._kind_phys
            cc_ql(i,k)   = 0._kind_phys
            cc_qi(i,k)   = 0._kind_phys
            cc_nl(i,k)   = 0._kind_phys
            cc_ni(i,k)   = 0._kind_phys
            cc_qlst(i,k) = 0._kind_phys
         end if
      end do
   end do

   ! vtrmc is on the device (micro_pumas_ccpp keeps it there until its
   ! timestep_final): pass the component as a plain array.
   call copy_sedimentation_velocity(ncol, micro_nlev, micro_proc_rates%vtrmc, wsedl)

   !$acc end data

end subroutine pumas_downstream_exports_run

!> WSEDL = vtrmc on the microphysics window, 0 elsewhere. wsedl is present
!! (the caller's data region); so is vtrmc (micro_pumas_ccpp keeps its
!! device copy until timestep_final).
subroutine copy_sedimentation_velocity(ncol, micro_nlev, vtrmc, wsedl)

   use ccpp_kinds,  only: kind_phys
   use pumas_kinds, only: pumas_r8=>kind_r8

   integer,         intent(in)  :: ncol
   integer,         intent(in)  :: micro_nlev
   real(pumas_r8),  intent(in)  :: vtrmc(:,:)
   real(kind_phys), intent(out) :: wsedl(:,:)

   integer :: i, k

   !$acc parallel loop gang vector collapse(2) present(vtrmc, wsedl)
   do k = 1, size(wsedl, 2)
      do i = 1, size(wsedl, 1)
         if (i <= ncol .and. k <= micro_nlev) then
            wsedl(i,k) = vtrmc(i,k)
         else
            wsedl(i,k) = 0._kind_phys
         end if
      end do
   end do

end subroutine copy_sedimentation_velocity

end module pumas_downstream_exports
