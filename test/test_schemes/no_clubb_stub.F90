module no_clubb_stub
! For suites without CLUBB (cam5): provides do_clubb = .false. for
! pumas_pre_main (which then removes supersaturation, as CAM's MG/PUMAS
! does without CLUBB). Counterpart of clubb_stub (.true.) in suite_cam7.

implicit none
private

public :: no_clubb_stub_register

contains

!> \section arg_table_no_clubb_stub_register  Argument Table
!! \htmlinclude no_clubb_stub_register.html
subroutine no_clubb_stub_register(do_clubb_sgs, errmsg, errcode)

    ! Dummy variables
    logical, intent(out)            :: do_clubb_sgs
    character(len=*),   intent(out) :: errmsg
    integer, intent(out)            :: errcode

    do_clubb_sgs = .false.
    errcode = 0
    errmsg = ''

  end subroutine no_clubb_stub_register

end module no_clubb_stub
