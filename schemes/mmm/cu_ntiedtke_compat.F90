!> This module contains interstitial schemes that are specific to the new Tiedtke cumulus scheme,
!> which is part of the MMM physics.
module cu_ntiedtke_compat
    implicit none

    private
    public :: cu_ntiedtke_compat_pre_run
    public :: cu_ntiedtke_compat_init
    public :: cu_ntiedtke_compat_run
contains
    !> \section arg_table_cu_ntiedtke_compat_pre_run Argument Table
    !! \htmlinclude cu_ntiedtke_compat_pre_run.html
    subroutine cu_ntiedtke_compat_pre_run( &
            exner, landfrac, &
            rthdynten, rthblten, rthratenlw, rthratensw, &
            rqvdynten, rqvblten, &
            lndj, &
            ptf, pqvf, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys

        real(kind_phys), intent(in) :: exner(:, :), landfrac(:), &
                                       rthdynten(:, :), rthblten(:, :), rthratenlw(:, :), rthratensw(:, :), &
                                       rqvdynten(:, :), rqvblten(:, :)
        integer, intent(out) :: lndj(:)
        real(kind_phys), intent(out) :: ptf(:, :), pqvf(:, :)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        integer :: i, k

        !$acc data copyin(exner, landfrac, rthdynten, rthblten, rthratenlw, rthratensw, &
        !$acc             rqvdynten, rqvblten) &
        !$acc      copyout(lndj, ptf, pqvf)
        !$acc parallel loop gang vector default(present)
        do i = 1, size(landfrac)
            if (landfrac(i) >= 0.5_kind_phys) then
                lndj(i) = 1
            else
                lndj(i) = 0
            end if
        end do

        !$acc parallel loop gang vector collapse(2) default(present)
        do k = 1, size(ptf, 2)
            do i = 1, size(ptf, 1)
                ptf(i, k) = (rthdynten(i, k) + rthblten(i, k) + rthratenlw(i, k) + rthratensw(i, k)) * exner(i, k)
                pqvf(i, k) = rqvdynten(i, k) + rqvblten(i, k)
            end do
        end do
        !$acc end data

        errmsg = ''
        errflg = 0
    end subroutine cu_ntiedtke_compat_pre_run

    !> \section arg_table_cu_ntiedtke_compat_init Argument Table
    !! \htmlinclude cu_ntiedtke_compat_init.html
    subroutine cu_ntiedtke_compat_init( &
            con_cp, con_rd, con_rv, con_xlv, con_xls, con_xlf, con_grav, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys
        use cu_ntiedtke, only: cu_ntiedtke_init

        real(kind_phys), intent(in) :: con_cp, con_rd, con_rv, con_xlv, con_xls, con_xlf, con_grav
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        call cu_ntiedtke_init( &
            con_cp, con_rd, con_rv, con_xlv, con_xls, con_xlf, con_grav, &
            errmsg, errflg)

        errmsg = ''
        errflg = 0
    end subroutine cu_ntiedtke_compat_init

    !> \section arg_table_cu_ntiedtke_compat_run Argument Table
    !! \htmlinclude cu_ntiedtke_compat_run.html
    subroutine cu_ntiedtke_compat_run( &
            pu, pv, pt, pqv, pqc, pqi, &
            pqvf, ptf, poz, pzz, pomg, &
            pap, paph, evap, hfx, zprecc, lndj, lq, km, km1, dt, dx, &
            exner, &
            rucuten, rvcuten, rthcuten, rqvcuten, rqccuten, rqicuten, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys
        use cu_ntiedtke, only: cu_ntiedtke_run

        integer, intent(in) :: lndj(:), lq, km, km1
        real(kind_phys), intent(in) :: pu(:, :), pv(:, :), pt(:, :), pqv(:, :), pqc(:, :), pqi(:, :), &
                                       pqvf(:, :), ptf(:, :), poz(:, :), pzz(:, :), pomg(:, :), &
                                       pap(:, :), paph(:, :), evap(:), hfx(:), &
                                       dt, dx(:), &
                                       exner(:, :)
        real(kind_phys), intent(inout) :: rucuten(:, :), rvcuten(:, :), &
                                          rthcuten(:, :), &
                                          rqvcuten(:, :), rqccuten(:, :), rqicuten(:, :)
        real(kind_phys), intent(out) :: zprecc(:)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        real(kind_phys), allocatable :: pu_local(:, :), pv_local(:, :), &
                                        pt_local(:, :), &
                                        pqv_local(:, :), pqc_local(:, :), pqi_local(:, :)
        integer :: i, k, ncol, nlev

        ncol = size(pu, 1)
        nlev = size(pu, 2)

        ! The "cu_ntiedtke" physics scheme modifies model states directly, which is not ideal.
        ! Make local copies of the model states, pass them to the physics scheme, and compute the tendencies instead.
        ! All local arrays are allocated before the data region, so an allocation error returns
        ! without leaving a region open.

        allocate(pu_local(ncol, nlev), pv_local(ncol, nlev), pt_local(ncol, nlev), &
                 pqv_local(ncol, nlev), pqc_local(ncol, nlev), pqi_local(ncol, nlev), &
                 errmsg=errmsg, stat=errflg)

        if (errflg /= 0) then
            errmsg = 'cu_ntiedtke_compat_run: Failed to allocate the local model states' // new_line('') // &
                'Allocation returned with error: ' // trim(adjustl(errmsg))

            return
        end if

        !$acc enter data create(pu_local, pv_local, pt_local, pqv_local, pqc_local, pqi_local)

        !$acc data copyin(pu, pv, pt, pqv, pqc, pqi, pqvf, ptf, poz, pzz, pomg, &
        !$acc             pap, paph, evap, hfx, lndj, dx, exner) &
        !$acc      copy(rucuten, rvcuten, rthcuten, rqvcuten, rqccuten, rqicuten) &
        !$acc      copyout(zprecc)

        !$acc parallel loop gang vector default(present)
        do i = 1, ncol
            zprecc(i) = 0.0_kind_phys
        end do

        !$acc parallel loop gang vector collapse(2) default(present)
        do k = 1, nlev
            do i = 1, ncol
                pu_local(i, k) = pu(i, k)
                pv_local(i, k) = pv(i, k)
                pt_local(i, k) = pt(i, k)
                pqv_local(i, k) = pqv(i, k)
                pqc_local(i, k) = pqc(i, k)
                pqi_local(i, k) = pqi(i, k)
            end do
        end do

        call cu_ntiedtke_run( &
            pu_local, pv_local, pt_local, pqv_local, pqc_local, pqi_local, &
            pqvf, ptf, poz, pzz, pomg, &
            pap, paph, evap, hfx, zprecc, lndj, lq, km, km1, dt, dx, &
            errmsg, errflg)

        if (errflg == 0) then
            !$acc parallel loop gang vector default(present)
            do i = 1, ncol
                zprecc(i) = zprecc(i) * 0.001_kind_phys ! Convert from mm to m.
            end do

            !$acc parallel loop gang vector collapse(2) default(present)
            do k = 1, nlev
                do i = 1, ncol
                    rucuten(i, k) = rucuten(i, k) + (pu_local(i, k) - pu(i, k)) / dt
                    rvcuten(i, k) = rvcuten(i, k) + (pv_local(i, k) - pv(i, k)) / dt
                    rthcuten(i, k) = rthcuten(i, k) + (pt_local(i, k) - pt(i, k)) / exner(i, k) / dt
                    rqvcuten(i, k) = rqvcuten(i, k) + (pqv_local(i, k) - pqv(i, k)) / dt
                    rqccuten(i, k) = rqccuten(i, k) + (pqc_local(i, k) - pqc(i, k)) / dt
                    rqicuten(i, k) = rqicuten(i, k) + (pqi_local(i, k) - pqi(i, k)) / dt
                end do
            end do
        end if

        !$acc end data
        !$acc exit data delete(pu_local, pv_local, pt_local, pqv_local, pqc_local, pqi_local)

        if (errflg /= 0) then
            return
        end if

        errmsg = ''
        errflg = 0
    end subroutine cu_ntiedtke_compat_run
end module cu_ntiedtke_compat
