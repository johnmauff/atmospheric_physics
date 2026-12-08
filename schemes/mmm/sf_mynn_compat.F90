!> This module contains interstitial schemes that are specific to the MYNN surface layer scheme,
!> which is part of the MMM physics.
module sf_mynn_compat
    implicit none

    private
    public :: sf_mynn_compat_pre_run
    public :: sf_mynn_compat_init
    public :: sf_mynn_compat_run
contains
    !> \section arg_table_sf_mynn_compat_pre_run Argument Table
    !! \htmlinclude sf_mynn_compat_pre_run.html
    subroutine sf_mynn_compat_pre_run( &
            itimestep, spp_pbl, &
            u, v, t, qv, p, dz, rho, &
            icefrac, xice_threshold, landfrac, snowhice, snowhland, &
            u1d, v1d, t1d, qv1d, p1d, dz8w1d, rho1d, &
            u1d2, v1d2, dz2w1d, &
            chs, chs2, cqs2, cpm, rmol, &
            znt, ust, zol, mol, regime, psim, &
            psih, qfx, &
            flhc, flqc, snowh, qgh, qsfc, &
            gz1oz0, wspd, br, &
            qcg, &
            rstoch1d, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys

        integer, intent(in) :: itimestep, spp_pbl
        real(kind_phys), intent(in) :: u(:, :), v(:, :), t(:, :), qv(:, :), p(:, :), dz(:, :), rho(:, :), &
                                       icefrac(:), xice_threshold, landfrac(:), snowhice(:), snowhland(:)
        real(kind_phys), intent(out) :: u1d(:), v1d(:), t1d(:), qv1d(:), p1d(:), dz8w1d(:), rho1d(:), &
                                        u1d2(:), v1d2(:), dz2w1d(:), &
                                        chs(:), chs2(:), cqs2(:), cpm(:), rmol(:), &
                                        znt(:), zol(:), regime(:), psim(:), &
                                        psih(:), qfx(:), &
                                        flhc(:), flqc(:), snowh(:), qgh(:), &
                                        gz1oz0(:), wspd(:), br(:), &
                                        qcg(:), &
                                        rstoch1d(:)
        ! Surface-layer state carried from the previous step's sf_mynn_compat_run; only the
        ! first step sets a first guess here, so they are inout, not out.
        real(kind_phys), intent(inout) :: ust(:), mol(:), qsfc(:)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        integer :: i, nz

        nz = size(u, 2)

        ! One column per iteration; the statements and their order per column are those of the
        ! former whole-array form. In CAM-SIMA, the first vertical index is at top of atmosphere.
        ! The last one is at bottom of atmosphere, which is what we want here.
        !$acc data copyin(u, v, t, qv, p, dz, rho, icefrac, landfrac, snowhice, snowhland) &
        !$acc      copyout(u1d, v1d, t1d, qv1d, p1d, dz8w1d, rho1d, u1d2, v1d2, dz2w1d, &
        !$acc              chs, chs2, cqs2, cpm, rmol, znt, zol, regime, psim, psih, qfx, &
        !$acc              flhc, flqc, snowh, qgh, gz1oz0, wspd, br, qcg, rstoch1d) &
        !$acc      copy(ust, mol, qsfc)
        !$acc parallel loop gang vector default(present)
        do i = 1, size(u, 1)
            ! Provide first guess at the first time step.
            if (itimestep == 0) then
                ust(i) = max(0.04_kind_phys * sqrt(u(i, nz) ** 2 + v(i, nz) ** 2), 0.001_kind_phys)
                mol(i) = 0.0_kind_phys
                qsfc(i) = qv(i, nz) ! Note that this `qv` is wet.
            end if

            u1d(i) = u(i, nz)
            v1d(i) = v(i, nz)
            t1d(i) = t(i, nz)
            qv1d(i) = qv(i, nz)
            p1d(i) = p(i, nz)
            dz8w1d(i) = dz(i, nz)
            rho1d(i) = rho(i, nz)

            u1d2(i) = u(i, nz - 1)
            v1d2(i) = v(i, nz - 1)
            dz2w1d(i) = dz(i, nz - 1)

            chs(i) = 0.0_kind_phys
            chs2(i) = 0.0_kind_phys
            cqs2(i) = 0.0_kind_phys
            cpm(i) = 0.0_kind_phys
            rmol(i) = 0.0_kind_phys

            znt(i) = 0.0_kind_phys
            zol(i) = 0.0_kind_phys
            regime(i) = 0.0_kind_phys
            psim(i) = 0.0_kind_phys

            psih(i) = 0.0_kind_phys
            qfx(i) = 0.0_kind_phys

            flhc(i) = 0.0_kind_phys
            flqc(i) = 0.0_kind_phys
            snowh(i) = 0.0_kind_phys

            if (landfrac(i) >= 0.5_kind_phys) then
                snowh(i) = snowhland(i)
            end if

            if (icefrac(i) >= xice_threshold) then
                snowh(i) = snowhice(i)
            end if

            qgh(i) = 0.0_kind_phys

            gz1oz0(i) = 0.0_kind_phys
            wspd(i) = 0.0_kind_phys
            br(i) = 0.0_kind_phys

            qcg(i) = 0.0_kind_phys ! Not used but still appear in the argument list...

            if (spp_pbl == 0) then
                rstoch1d(i) = 0.0_kind_phys
            end if
        end do
        !$acc end data

        if (spp_pbl /= 0) then
            errmsg = 'sf_mynn_compat_pre_run: Stochastically perturbed parameterization is not supported'
            errflg = 1

            return
        end if

        errmsg = ''
        errflg = 0
    end subroutine sf_mynn_compat_pre_run

    !> \section arg_table_sf_mynn_compat_init Argument Table
    !! \htmlinclude sf_mynn_compat_init.html
    subroutine sf_mynn_compat_init( &
            svp1, svp2, svp3, svpt0, &
            ust, mol, qsfc, ustm, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys
        use sf_mynn, only: sf_mynn_init

        real(kind_phys), intent(out) :: svp1, svp2, svp3, svpt0, &
                                        ust(:), mol(:), qsfc(:), ustm(:)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        ! Precompute lookup tables in MYNN surface layer scheme.
        call sf_mynn_init(errmsg, errflg)

        if (errflg /= 0) then
            return
        end if

        ! Constants in equation 10 from Bolton (1980). Set them just once at model initialization for better performance.
        ! See doi:10.1175/1520-0493(1980)108<1046:TCOEPT>2.0.CO;2.
        svp1 = 0.6112_kind_phys ! The unit is hPa in Bolton (1980), but here it is kPa!
        svp2 = 17.67_kind_phys
        svp3 = 29.65_kind_phys
        svpt0 = 273.15_kind_phys

        ! MYNN surface layer scheme takes time averages of these variables internally.
        ! As a result, they must be able to persist across time steps.
        ust(:) = 0.0_kind_phys
        mol(:) = 0.0_kind_phys
        qsfc(:) = 0.0_kind_phys
        ! ustm too: sf_mynn_run updates it over water from its previous value (ustm = 0.5*ustm + ...).
        ustm(:) = 0.0_kind_phys

        errmsg = ''
        errflg = 0
    end subroutine sf_mynn_compat_init

    !> \section arg_table_sf_mynn_compat_run Argument Table
    !! \htmlinclude sf_mynn_compat_run.html
    subroutine sf_mynn_compat_run( &
            ncol, cflx, icefrac, xice_threshold, sst, &
            u1d, v1d, t1d, qv1d, p1d, dz8w1d, rho1d, &
            u1d2, v1d2, dz2w1d, cp, g, rovcp, r, xlv, &
            psfcpa, chs, chs2, cqs2, cpm, pblh, rmol, &
            znt, ust, mavail, zol, mol, regime, psim, &
            psih, xland, hfx, qfx, tsk, u10, v10, th2, &
            t2, q2, flhc, flqc, snowh, qgh, qsfc, lh, &
            gz1oz0, wspd, br, isfflx, dx, svp1, svp2, &
            svp3, svpt0, ep1, ep2, karman, qcg, &
            itimestep, wstar, qstar, ustm, ck, cka, &
            cd, cda, spp_pbl, rstoch1d, isftcflx, &
            iz0tlnd, its, ite, &
            errmsg, errflg)
        use ccpp_constituent_prop_mod, only: int_unassigned
        use ccpp_kinds, only: kind_phys
        use ccpp_scheme_utils, only: ccpp_constituent_index
        use sf_mynn, only: sf_mynn_run

        ! Typical threshold between sea surface temperature and ice surface temperature. See
        ! Algorithm Theoretical Basis Document (ATBD) for the MODIS Snow and Sea Ice-Mapping Algorithms,
        ! Section 4.4.3 Ice Surface Temperature (IST) Algorithm.
        real(kind_phys), parameter :: sea_ice_temperature_threshold = 271.4_kind_phys

        integer, intent(in) :: ncol, &
                               isfflx, &
                               itimestep, &
                               spp_pbl, isftcflx, &
                               iz0tlnd, its, ite
        real(kind_phys), intent(in) :: icefrac(:), xice_threshold, sst(:), &
                                       u1d(:), v1d(:), t1d(:), qv1d(:), p1d(:), dz8w1d(:), rho1d(:), &
                                       u1d2(:), v1d2(:), dz2w1d(:), cp, g, rovcp, r, xlv, &
                                       psfcpa(:), pblh(:), &
                                       mavail(:), &
                                       xland(:), tsk(:), &
                                       snowh(:), &
                                       dx(:), svp1, svp2, &
                                       svp3, svpt0, ep1, ep2, karman, qcg(:), &
                                       rstoch1d(:)
        real(kind_phys), intent(inout) :: cflx(:, :), &
                                          chs(:), chs2(:), cqs2(:), cpm(:), rmol(:), &
                                          znt(:), ust(:), zol(:), mol(:), regime(:), psim(:), &
                                          psih(:), hfx(:), qfx(:), &
                                          flhc(:), flqc(:), qgh(:), qsfc(:), lh(:), &
                                          gz1oz0(:), wspd(:), br(:), ustm(:)
        real(kind_phys), intent(out) :: u10(:), v10(:), th2(:), &
                                        t2(:), q2(:), &
                                        wstar(:), qstar(:), ck(:), cka(:), &
                                        cd(:), cda(:)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        integer :: water_vapor_mixing_ratio_index
        logical :: spp_pbl_l
        real(kind_phys), allocatable :: ch(:)

        ! Special handling for sea ice cells like in MMM physics.
        logical, allocatable :: mask_sea_ice_cell(:)
        real(kind_phys), allocatable :: mavail_sea(:), &
                                        xland_sea(:), tsk_sea(:)
        real(kind_phys), allocatable :: chs_sea(:), chs2_sea(:), cqs2_sea(:), cpm_sea(:), rmol_sea(:), &
                                        znt_sea(:), ust_sea(:), zol_sea(:), mol_sea(:), regime_sea(:), psim_sea(:), &
                                        psih_sea(:), hfx_sea(:), qfx_sea(:), &
                                        flhc_sea(:), flqc_sea(:), qgh_sea(:), qsfc_sea(:), lh_sea(:), &
                                        gz1oz0_sea(:), wspd_sea(:), br_sea(:), &
                                        ch_sea(:)
        real(kind_phys), allocatable :: u10_sea(:), v10_sea(:), th2_sea(:), &
                                        t2_sea(:), q2_sea(:), &
                                        wstar_sea(:), qstar_sea(:), ustm_sea(:), ck_sea(:), cka_sea(:), &
                                        cd_sea(:), cda_sea(:)
        integer :: i
        logical :: any_sea_ice

        spp_pbl_l = (spp_pbl /= 0)

        call ccpp_constituent_index( &
            'water_vapor_mixing_ratio_wrt_moist_air_and_condensed_water', water_vapor_mixing_ratio_index, errflg, errmsg)

        if (errflg /= 0) then
            return
        end if

        if (water_vapor_mixing_ratio_index == int_unassigned) then
            errmsg = 'sf_mynn_compat_run: Failed to find required constituent flux from "cflx"'
            errflg = 1

            return
        end if

        ! All work arrays are allocated (and created on the device) before the data region, so
        ! that no error return leaves the region; the sea ice arrays are used only if there are
        ! sea ice cells.
        ! `ch` is duplicate of `chs`, but for unknown reasons it is passed separately in the argument list
        ! to MYNN surface layer scheme.
        allocate(ch(ncol), errmsg=errmsg, stat=errflg)

        if (errflg /= 0) then
            errmsg = 'sf_mynn_compat_run: Failed to allocate "ch"' // new_line('') // &
                'Allocation returned with error: ' // trim(adjustl(errmsg))

            return
        end if

        allocate(mask_sea_ice_cell(ncol), errmsg=errmsg, stat=errflg)

        if (errflg /= 0) then
            errmsg = 'sf_mynn_compat_run: Failed to allocate "mask_sea_ice_cell"' // new_line('') // &
                'Allocation returned with error: ' // trim(adjustl(errmsg))

            return
        end if

        allocate(mavail_sea(ncol), xland_sea(ncol), tsk_sea(ncol), &
            errmsg=errmsg, stat=errflg)

        if (errflg /= 0) then
            errmsg = 'sf_mynn_compat_run: Failed to allocate "mavail_sea", "xland_sea", "tsk_sea"' // new_line('') // &
                'Allocation returned with error: ' // trim(adjustl(errmsg))

            return
        end if

        allocate(chs_sea(ncol), chs2_sea(ncol), cqs2_sea(ncol), cpm_sea(ncol), rmol_sea(ncol), &
            znt_sea(ncol), ust_sea(ncol), zol_sea(ncol), mol_sea(ncol), regime_sea(ncol), psim_sea(ncol), &
            psih_sea(ncol), hfx_sea(ncol), qfx_sea(ncol), &
            flhc_sea(ncol), flqc_sea(ncol), qgh_sea(ncol), qsfc_sea(ncol), lh_sea(ncol), &
            gz1oz0_sea(ncol), wspd_sea(ncol), br_sea(ncol), &
            ch_sea(ncol), &
            errmsg=errmsg, stat=errflg)

        if (errflg /= 0) then
            errmsg = 'sf_mynn_compat_run: Failed to allocate "chs_sea", "chs2_sea", "cqs2_sea", ...' // new_line('') // &
                'Allocation returned with error: ' // trim(adjustl(errmsg))

            return
        end if

        allocate(u10_sea(ncol), v10_sea(ncol), th2_sea(ncol), &
            t2_sea(ncol), q2_sea(ncol), &
            wstar_sea(ncol), qstar_sea(ncol), ustm_sea(ncol), ck_sea(ncol), cka_sea(ncol), &
            cd_sea(ncol), cda_sea(ncol), &
            errmsg=errmsg, stat=errflg)

        if (errflg /= 0) then
            errmsg = 'sf_mynn_compat_run: Failed to allocate "u10_sea", "v10_sea", "th2_sea", ...' // new_line('') // &
                'Allocation returned with error: ' // trim(adjustl(errmsg))

            return
        end if

        !$acc enter data create(ch, mask_sea_ice_cell, mavail_sea, xland_sea, tsk_sea, &
        !$acc   chs_sea, chs2_sea, cqs2_sea, cpm_sea, rmol_sea, znt_sea, ust_sea, zol_sea, mol_sea, &
        !$acc   regime_sea, psim_sea, psih_sea, hfx_sea, qfx_sea, flhc_sea, flqc_sea, qgh_sea, &
        !$acc   qsfc_sea, lh_sea, gz1oz0_sea, wspd_sea, br_sea, ch_sea, u10_sea, v10_sea, th2_sea, &
        !$acc   t2_sea, q2_sea, wstar_sea, qstar_sea, ustm_sea, ck_sea, cka_sea, cd_sea, cda_sea)

        !$acc data copyin(icefrac, sst, u1d, v1d, t1d, qv1d, p1d, dz8w1d, rho1d, u1d2, v1d2, dz2w1d, &
        !$acc             psfcpa, pblh, mavail, xland, tsk, snowh, dx, qcg, rstoch1d) &
        !$acc      copy(cflx, chs, chs2, cqs2, cpm, rmol, znt, ust, zol, mol, regime, psim, psih, &
        !$acc           hfx, qfx, flhc, flqc, qgh, qsfc, lh, gz1oz0, wspd, br, ustm) &
        !$acc      copyout(u10, v10, th2, t2, q2, wstar, qstar, ck, cka, cd, cda)

        any_sea_ice = .false.
        !$acc parallel loop gang vector default(present) reduction(.or.:any_sea_ice)
        do i = 1, ncol
            ch(i) = chs(i)

            qfx(i) = 0.0_kind_phys
            qfx(i) = cflx(i, water_vapor_mixing_ratio_index)

            mask_sea_ice_cell(i) = (icefrac(i) >= xice_threshold)
            any_sea_ice = any_sea_ice .or. mask_sea_ice_cell(i)
        end do

        ! If there are sea ice cells, make local copies of the variables in preparation for the second pass.
        if (any_sea_ice) then
            !$acc parallel loop gang vector default(present)
            do i = 1, ncol
                mavail_sea(i) = mavail(i)
                xland_sea(i) = xland(i)
                tsk_sea(i) = tsk(i)

                chs_sea(i) = chs(i)
                chs2_sea(i) = chs2(i)
                cqs2_sea(i) = cqs2(i)
                cpm_sea(i) = cpm(i)
                rmol_sea(i) = rmol(i)
                znt_sea(i) = znt(i)
                ust_sea(i) = ust(i)
                ustm_sea(i) = ustm(i)
                zol_sea(i) = zol(i)
                mol_sea(i) = mol(i)
                regime_sea(i) = regime(i)
                psim_sea(i) = psim(i)
                psih_sea(i) = psih(i)
                hfx_sea(i) = hfx(i)
                qfx_sea(i) = qfx(i)
                flhc_sea(i) = flhc(i)
                flqc_sea(i) = flqc(i)
                qgh_sea(i) = qgh(i)
                qsfc_sea(i) = qsfc(i)
                lh_sea(i) = lh(i)
                gz1oz0_sea(i) = gz1oz0(i)
                wspd_sea(i) = wspd(i)
                br_sea(i) = br(i)
                ch_sea(i) = ch(i)

                if (mask_sea_ice_cell(i)) then
                    ! Set surface moisture availability to maximum.
                    mavail_sea(i) = 1.0_kind_phys

                    ! Impose minimum skin temperature.
                    tsk_sea(i) = max(sea_ice_temperature_threshold, sst(i))

                    ! Treat as water cells.
                    xland_sea(i) = 2.0_kind_phys

                    ! Set surface roughness length to calm water.
                    znt_sea(i) = 0.0001_kind_phys
                end if
            end do
        end if

        ! First pass for all cells.
        call sf_mynn_run( &
            u1d, v1d, t1d, qv1d, p1d, dz8w1d, rho1d, &
            u1d2, v1d2, dz2w1d, cp, g, rovcp, r, xlv, &
            psfcpa, chs, chs2, cqs2, cpm, pblh, rmol, &
            znt, ust, mavail, zol, mol, regime, psim, &
            psih, xland, hfx, qfx, tsk, u10, v10, th2, &
            t2, q2, flhc, flqc, snowh, qgh, qsfc, lh, &
            gz1oz0, wspd, br, isfflx, dx, svp1, svp2, &
            svp3, svpt0, ep1, ep2, karman, ch, qcg, &
            itimestep + 1, wstar, qstar, ustm, ck, cka, &
            cd, cda, spp_pbl_l, rstoch1d, isftcflx, &
            iz0tlnd, its, ite, &
            errmsg, errflg)

        ! The first pass treated sea ice cells as land cells due to how `xland` is defined.
        ! The second pass treats sea ice cells as water cells instead.
        ! Then, for sea ice cells only, the final results are weighted averages according to their area fractions.
        if (errflg == 0 .and. any_sea_ice) then
            call sf_mynn_run( &
                u1d, v1d, t1d, qv1d, p1d, dz8w1d, rho1d, &
                u1d2, v1d2, dz2w1d, cp, g, rovcp, r, xlv, &
                psfcpa, chs_sea, chs2_sea, cqs2_sea, cpm_sea, pblh, rmol_sea, &
                znt_sea, ust_sea, mavail_sea, zol_sea, mol_sea, regime_sea, psim_sea, &
                psih_sea, xland_sea, hfx_sea, qfx_sea, tsk_sea, u10_sea, v10_sea, th2_sea, &
                t2_sea, q2_sea, flhc_sea, flqc_sea, snowh, qgh_sea, qsfc_sea, lh_sea, &
                gz1oz0_sea, wspd_sea, br_sea, isfflx, dx, svp1, svp2, &
                svp3, svpt0, ep1, ep2, karman, ch_sea, qcg, &
                itimestep + 1, wstar_sea, qstar_sea, ustm_sea, ck_sea, cka_sea, &
                cd_sea, cda_sea, spp_pbl_l, rstoch1d, isftcflx, &
                iz0tlnd, its, ite, &
                errmsg, errflg)

            if (errflg == 0) then
                ! Blend the final results between sea ice and sea water.
                !$acc parallel loop gang vector default(present)
                do i = 1, ncol
                    if (mask_sea_ice_cell(i)) then
                        chs(i) = chs(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * chs_sea(i)
                        chs2(i) = chs2(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * chs2_sea(i)
                        cqs2(i) = cqs2(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * cqs2_sea(i)
                        cpm(i) = cpm(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * cpm_sea(i)
                        rmol(i) = rmol(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * rmol_sea(i)
                        znt(i) = znt(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * znt_sea(i)
                        ust(i) = ust(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * ust_sea(i)
                        zol(i) = zol(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * zol_sea(i)
                        mol(i) = mol(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * mol_sea(i)
                        psim(i) = psim(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * psim_sea(i)
                        psih(i) = psih(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * psih_sea(i)
                        hfx(i) = hfx(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * hfx_sea(i)
                        qfx(i) = qfx(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * qfx_sea(i)
                        flhc(i) = flhc(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * flhc_sea(i)
                        flqc(i) = flqc(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * flqc_sea(i)
                        qgh(i) = qgh(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * qgh_sea(i)
                        qsfc(i) = qsfc(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * qsfc_sea(i)
                        lh(i) = lh(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * lh_sea(i)
                        gz1oz0(i) = gz1oz0(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * gz1oz0_sea(i)
                        wspd(i) = wspd(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * wspd_sea(i)
                        br(i) = br(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * br_sea(i)

                        u10(i) = u10(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * u10_sea(i)
                        v10(i) = v10(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * v10_sea(i)
                        th2(i) = th2(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * th2_sea(i)
                        t2(i) = t2(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * t2_sea(i)
                        q2(i) = q2(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * q2_sea(i)
                        wstar(i) = wstar(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * wstar_sea(i)
                        qstar(i) = qstar(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * qstar_sea(i)
                        ustm(i) = ustm(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * ustm_sea(i)
                        ck(i) = ck(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * ck_sea(i)
                        cka(i) = cka(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * cka_sea(i)
                        cd(i) = cd(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * cd_sea(i)
                        cda(i) = cda(i) * icefrac(i) + (1.0_kind_phys - icefrac(i)) * cda_sea(i)
                    end if

                    ! `regime` is a categorical variable. Assign according to whether sea ice or sea water is dominant.
                    if (mask_sea_ice_cell(i) .and. icefrac(i) < 0.5_kind_phys) then
                        regime(i) = regime_sea(i)
                    end if
                end do
            end if
        end if

        if (errflg == 0) then
            !$acc parallel loop gang vector default(present)
            do i = 1, ncol
                cflx(i, water_vapor_mixing_ratio_index) = qfx(i)
            end do
        end if

        !$acc end data

        !$acc exit data delete(ch, mask_sea_ice_cell, mavail_sea, xland_sea, tsk_sea, &
        !$acc   chs_sea, chs2_sea, cqs2_sea, cpm_sea, rmol_sea, znt_sea, ust_sea, zol_sea, mol_sea, &
        !$acc   regime_sea, psim_sea, psih_sea, hfx_sea, qfx_sea, flhc_sea, flqc_sea, qgh_sea, &
        !$acc   qsfc_sea, lh_sea, gz1oz0_sea, wspd_sea, br_sea, ch_sea, u10_sea, v10_sea, th2_sea, &
        !$acc   t2_sea, q2_sea, wstar_sea, qstar_sea, ustm_sea, ck_sea, cka_sea, cd_sea, cda_sea)

        if (errflg /= 0) then
            return
        end if

        errmsg = ''
        errflg = 0
    end subroutine sf_mynn_compat_run
end module sf_mynn_compat
