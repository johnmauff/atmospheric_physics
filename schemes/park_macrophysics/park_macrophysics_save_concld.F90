! Previous-timestep convective cloud fraction for park_macrophysics. In CAM, macrop_driver copies CONCLD (pbuf, last
! step's value) into concld_old before cldfrc recomputes CONCLD; CAM-SIMA's
! registry variable concld_old (convective_cloud_area_fraction_on_previous_timestep)
! has no producer in suite_cam5, so it stays at its initial value 0.
! Call this immediately before convective_cloud_cover.
module park_macrophysics_save_concld

  implicit none
  private

  public :: park_macrophysics_save_concld_run

contains

!> \section arg_table_park_macrophysics_save_concld_run Argument Table
!! \htmlinclude park_macrophysics_save_concld_run.html
  subroutine park_macrophysics_save_concld_run(ncol, pver, concld, concld_old, errmsg, errflg)

    use ccpp_kinds, only: kind_phys

    integer,            intent(in)    :: ncol
    integer,            intent(in)    :: pver
    real(kind_phys),    intent(in)    :: concld(:, :)      ! Convective cloud fraction, last computed value [fraction]
    real(kind_phys),    intent(inout) :: concld_old(:, :)  ! Convective cloud fraction on previous timestep [fraction]
    character(len=*),   intent(out)   :: errmsg
    integer,            intent(out)   :: errflg

    integer :: i, k

    errmsg = ''
    errflg = 0

    ! present-or-copy clauses: no transfer when the cap keeps the arrays on the device
    !$acc parallel loop gang vector collapse(2) copyin(concld) copy(concld_old)
    do k = 1, pver
      do i = 1, ncol
        concld_old(i, k) = concld(i, k)
      end do
    end do

  end subroutine park_macrophysics_save_concld_run

end module park_macrophysics_save_concld
