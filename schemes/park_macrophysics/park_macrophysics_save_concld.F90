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

    errmsg = ''
    errflg = 0

    concld_old(:ncol, :pver) = concld(:ncol, :pver)

  end subroutine park_macrophysics_save_concld_run

end module park_macrophysics_save_concld
