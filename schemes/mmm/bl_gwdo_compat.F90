!> This module contains interstitial schemes that are specific to the YSU orographic gravity wave drag scheme,
!> which is part of the MMM physics.
module bl_gwdo_compat
    implicit none

    private
    public :: bl_gwdo_compat_pre_run
    public :: bl_gwdo_compat_init
    public :: bl_gwdo_compat_run
contains
    !> \section arg_table_bl_gwdo_compat_pre_run Argument Table
    !! \htmlinclude bl_gwdo_compat_pre_run.html
    subroutine bl_gwdo_compat_pre_run( &
            u, v, &
            uproj, vproj, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys

        real(kind_phys), intent(in) :: u(:, :), v(:, :)
        real(kind_phys), intent(out) :: uproj(:, :), vproj(:, :)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        integer :: i, k

        errmsg = ''
        errflg = 0

        ! The "bl_gwdo" physics scheme was originally designed to be used with regional models like WRF, where the positive X and
        ! Y directions may not always point to the east and north, respectively. This is no longer the case for global models like
        ! CAM-SIMA.

        ! X and Y winds are just eastward and northward winds, respectively.
        !$acc parallel loop gang vector collapse(2) copyin(u, v) copyout(uproj, vproj)
        do k = 1, size(u, 2)
            do i = 1, size(u, 1)
                uproj(i, k) = u(i, k)
                vproj(i, k) = v(i, k)
            end do
        end do
    end subroutine bl_gwdo_compat_pre_run

    !> \section arg_table_bl_gwdo_compat_init Argument Table
    !! \htmlinclude bl_gwdo_compat_init.html
    pure subroutine bl_gwdo_compat_init( &
            sina, cosa, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys

        real(kind_phys), intent(out) :: sina(:), cosa(:)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        ! These variables do not change with time. Set them just once at model initialization for better performance.

        ! The "bl_gwdo" physics scheme was originally designed to be used with regional models like WRF, where the positive X and
        ! Y directions may not always point to the east and north, respectively. This is no longer the case for global models like
        ! CAM-SIMA.

        ! The angle of rotation from east to X is zero.
        sina(:) = 0.0_kind_phys
        cosa(:) = 1.0_kind_phys

        errmsg = ''
        errflg = 0
    end subroutine bl_gwdo_compat_init

    !> \section arg_table_bl_gwdo_compat_run Argument Table
    !! \htmlinclude bl_gwdo_compat_run.html
    subroutine bl_gwdo_compat_run( &
            sina, cosa, &
            rublten, rvblten, &
            dtaux3d, dtauy3d, &
            dusfcg, dvsfcg, &
            uproj, vproj, &
            t1, q1, &
            prsi, prsl, prslk, zl, &
            var, oc1, &
            oa2d1, oa2d2, &
            oa2d3, oa2d4, &
            ol2d1, ol2d2, &
            ol2d3, ol2d4, &
            g_, cp_, rd_, rv_, fv_, pi_, &
            dxmeter, deltim, &
            its, ite, kte, kme, &
            errmsg, errflg)
        use bl_gwdo, only: bl_gwdo_run
        use ccpp_kinds, only: kind_phys

        integer, intent(in) :: its, ite, kte, kme
        real(kind_phys), intent(in) :: sina(:), cosa(:), &
                                       uproj(:, :), vproj(:, :), &
                                       t1(:, :), q1(:, :), &
                                       prsi(:, :), prsl(:, :), prslk(:, :), zl(:, :), &
                                       var(:), oc1(:), &
                                       oa2d1(:), oa2d2(:), &
                                       oa2d3(:), oa2d4(:), &
                                       ol2d1(:), ol2d2(:), &
                                       ol2d3(:), ol2d4(:), &
                                       g_, cp_, rd_, rv_, fv_, pi_, &
                                       dxmeter(:), deltim
        real(kind_phys), intent(inout) :: rublten(:, :), rvblten(:, :)
        real(kind_phys), intent(out) :: dtaux3d(:, :), dtauy3d(:, :), &
                                        dusfcg(:), dvsfcg(:)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        ! MMM physics counts levels from the bottom: the level-dependent arrays are passed as
        ! flipped copies (*_f), not as reversed sections, so that bl_gwdo_run gets contiguous
        ! device arrays. Same values as the former reversed sections; only copies differ.
        real(kind_phys) :: rublten_f(size(rublten, 1), size(rublten, 2)), &
                           rvblten_f(size(rvblten, 1), size(rvblten, 2)), &
                           dtaux3d_f(size(dtaux3d, 1), size(dtaux3d, 2)), &
                           dtauy3d_f(size(dtauy3d, 1), size(dtauy3d, 2)), &
                           uproj_f(size(uproj, 1), size(uproj, 2)), &
                           vproj_f(size(vproj, 1), size(vproj, 2)), &
                           t1_f(size(t1, 1), size(t1, 2)), &
                           q1_f(size(q1, 1), size(q1, 2)), &
                           prsi_f(size(prsi, 1), size(prsi, 2)), &
                           prsl_f(size(prsl, 1), size(prsl, 2)), &
                           prslk_f(size(prslk, 1), size(prslk, 2)), &
                           zl_f(size(zl, 1), size(zl, 2))
        integer :: i, k, nz, nzi

        nz = size(t1, 2)
        nzi = size(prsi, 2)

        !$acc data copyin(sina, cosa, uproj, vproj, t1, q1, prsi, prsl, prslk, zl, var, oc1, &
        !$acc             oa2d1, oa2d2, oa2d3, oa2d4, ol2d1, ol2d2, ol2d3, ol2d4, dxmeter) &
        !$acc      copy(rublten, rvblten) copyout(dtaux3d, dtauy3d, dusfcg, dvsfcg) &
        !$acc      create(rublten_f, rvblten_f, dtaux3d_f, dtauy3d_f, uproj_f, vproj_f, t1_f, q1_f, &
        !$acc             prsi_f, prsl_f, prslk_f, zl_f)

        !$acc parallel loop gang vector collapse(2) default(present)
        do k = 1, nz
            do i = 1, size(t1, 1)
                rublten_f(i, k) = 0.0_kind_phys
                rvblten_f(i, k) = 0.0_kind_phys
                uproj_f(i, k) = uproj(i, nz + 1 - k)
                vproj_f(i, k) = vproj(i, nz + 1 - k)
                t1_f(i, k) = t1(i, nz + 1 - k)
                q1_f(i, k) = q1(i, nz + 1 - k)
                prsl_f(i, k) = prsl(i, nz + 1 - k)
                prslk_f(i, k) = prslk(i, nz + 1 - k)
                zl_f(i, k) = zl(i, nz + 1 - k)
            end do
        end do
        !$acc parallel loop gang vector collapse(2) default(present)
        do k = 1, nzi
            do i = 1, size(prsi, 1)
                prsi_f(i, k) = prsi(i, nzi + 1 - k)
            end do
        end do

        call bl_gwdo_run( &
            sina, cosa, &
            rublten_f, rvblten_f, &
            dtaux3d_f, dtauy3d_f, &
            dusfcg, dvsfcg, &
            uproj_f, vproj_f, &
            t1_f, q1_f, &
            prsi_f, prsl_f, prslk_f, zl_f, &
            var, oc1, &
            oa2d1, oa2d2, &
            oa2d3, oa2d4, &
            ol2d1, ol2d2, &
            ol2d3, ol2d4, &
            g_, cp_, rd_, rv_, fv_, pi_, &
            dxmeter, deltim, &
            its, ite, kte, kme, &
            errmsg, errflg)

        !$acc parallel loop gang vector collapse(2) default(present)
        do k = 1, nz
            do i = 1, size(t1, 1)
                rublten(i, k) = rublten(i, k) + rublten_f(i, nz + 1 - k)
                rvblten(i, k) = rvblten(i, k) + rvblten_f(i, nz + 1 - k)
                dtaux3d(i, k) = dtaux3d_f(i, nz + 1 - k)
                dtauy3d(i, k) = dtauy3d_f(i, nz + 1 - k)
            end do
        end do
        !$acc end data

        errmsg = ''
        errflg = 0
    end subroutine bl_gwdo_compat_run
end module bl_gwdo_compat
