!> This module contains interstitial schemes that are specific to the MYNN PBL scheme,
!> which is part of the MMM physics.
module bl_mynn_compat
    implicit none

    private
    public :: bl_mynn_compat_pre_run
    public :: bl_mynn_compat_init
    public :: bl_mynn_compat_run
contains
    !> \section arg_table_bl_mynn_compat_pre_run Argument Table
    !! \htmlinclude bl_mynn_compat_pre_run.html
    subroutine bl_mynn_compat_pre_run( &
            itimestep, spp_pbl, &
            restart, &
            rthratenlw, rthratensw, &
            initflag, &
            kpbl, ktop_plume, &
            edmf_a, edmf_w, &
            edmf_qt, edmf_thl, edmf_ent, edmf_qc, &
            sub_thl, sub_sqv, &
            det_thl, det_sqv, &
            edmf_a_dd, edmf_w_dd, &
            edmf_qt_dd, edmf_thl_dd, edmf_ent_dd, edmf_qc_dd, &
            pattern_spp_pbl, rthraten, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys

        integer, intent(in) :: itimestep, spp_pbl
        logical, intent(in) :: restart
        real(kind_phys), intent(in) :: rthratenlw(:, :), rthratensw(:, :)
        integer, intent(out) :: initflag, &
                                kpbl(:), ktop_plume(:)
        real(kind_phys), intent(out) :: edmf_a(:, :), edmf_w(:, :), &
                                        edmf_qt(:, :), edmf_thl(:, :), edmf_ent(:, :), edmf_qc(:, :), &
                                        sub_thl(:, :), sub_sqv(:, :), &
                                        det_thl(:, :), det_sqv(:, :), &
                                        edmf_a_dd(:, :), edmf_w_dd(:, :), &
                                        edmf_qt_dd(:, :), edmf_thl_dd(:, :), edmf_ent_dd(:, :), edmf_qc_dd(:, :), &
                                        pattern_spp_pbl(:, :), rthraten(:, :)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        integer :: i, k

        if (itimestep > 0 .or. restart) then
            initflag = 0
        else
            initflag = 1
        end if

        !$acc data copyin(rthratenlw, rthratensw) &
        !$acc      copyout(kpbl, ktop_plume, edmf_a, edmf_w, edmf_qt, edmf_thl, edmf_ent, edmf_qc, &
        !$acc              sub_thl, sub_sqv, det_thl, det_sqv, edmf_a_dd, edmf_w_dd, edmf_qt_dd, &
        !$acc              edmf_thl_dd, edmf_ent_dd, edmf_qc_dd, pattern_spp_pbl, rthraten)
        !$acc parallel loop gang vector default(present)
        do i = 1, size(kpbl)
            kpbl(i) = 0
            ktop_plume(i) = 0
        end do

        !$acc parallel loop gang vector collapse(2) default(present)
        do k = 1, size(edmf_a, 2)
            do i = 1, size(edmf_a, 1)
                edmf_a(i, k) = 0.0_kind_phys
                edmf_w(i, k) = 0.0_kind_phys
                edmf_qt(i, k) = 0.0_kind_phys
                edmf_thl(i, k) = 0.0_kind_phys
                edmf_ent(i, k) = 0.0_kind_phys
                edmf_qc(i, k) = 0.0_kind_phys
                sub_thl(i, k) = 0.0_kind_phys
                sub_sqv(i, k) = 0.0_kind_phys
                det_thl(i, k) = 0.0_kind_phys
                det_sqv(i, k) = 0.0_kind_phys
                edmf_a_dd(i, k) = 0.0_kind_phys
                edmf_w_dd(i, k) = 0.0_kind_phys
                edmf_qt_dd(i, k) = 0.0_kind_phys
                edmf_thl_dd(i, k) = 0.0_kind_phys
                edmf_ent_dd(i, k) = 0.0_kind_phys
                edmf_qc_dd(i, k) = 0.0_kind_phys
                if (spp_pbl == 0) then
                    pattern_spp_pbl(i, k) = 0.0_kind_phys
                    rthraten(i, k) = rthratenlw(i, k) + rthratensw(i, k)
                end if
            end do
        end do
        !$acc end data

        if (spp_pbl /= 0) then
            errmsg = 'bl_mynn_compat_pre_run: Stochastically perturbed parameterization is not supported'
            errflg = 1

            return
        end if

        errmsg = ''
        errflg = 0
    end subroutine bl_mynn_compat_pre_run

    !> \section arg_table_bl_mynn_compat_init Argument Table
    !! \htmlinclude bl_mynn_compat_init.html
    subroutine bl_mynn_compat_init( &
            con_cp, con_cpv, con_cice, con_cliq, con_ep1, con_ep2, con_grav, con_karman, con_p0, &
            con_rd, con_rv, con_svp1, con_svp2, con_svp3, con_svpt0, con_xlf, con_xls, con_xlv, &
            bl_mynn_cloudpdf, bl_mynn_mixlength, bl_mynn_stfunc, &
            bl_mynn_tkeadvect, &
            bl_mynn_tkebudget, &
            bl_mynn_topdown, &
            bl_mynn_edmf, bl_mynn_edmf_dd, bl_mynn_edmf_mom, &
            bl_mynn_edmf_tke, bl_mynn_mixscalars, bl_mynn_output, &
            bl_mynn_cloudmix, bl_mynn_mixqt, bl_mynn_scaleaware, &
            bl_mynn_dheatopt, &
            bl_mynn_closure, &
            flag_qoz, &
            qke, qke_adv, &
            tsq, qsq, cov, &
            el_pbl, &
            sh, sm, &
            qc_bl, qi_bl, cldfra_bl, &
            errmsg, errflg)
        use bl_mynn, only: bl_mynn_init
        use ccpp_constituent_prop_mod, only: int_unassigned
        use ccpp_kinds, only: kind_phys
        use ccpp_scheme_utils, only: ccpp_constituent_index

        real(kind_phys), intent(in) :: con_cp, con_cpv, con_cice, con_cliq, con_ep1, con_ep2, con_grav, con_karman, con_p0, &
                                       con_rd, con_rv, con_svp1, con_svp2, con_svp3, con_svpt0, con_xlf, con_xls, con_xlv
        integer, intent(out) :: bl_mynn_cloudpdf, bl_mynn_mixlength, bl_mynn_stfunc
        logical, intent(out) :: bl_mynn_tkeadvect, &
                                bl_mynn_tkebudget, &
                                bl_mynn_topdown, &
                                bl_mynn_edmf, bl_mynn_edmf_dd, bl_mynn_edmf_mom, &
                                bl_mynn_edmf_tke, bl_mynn_mixscalars, bl_mynn_output, &
                                bl_mynn_cloudmix, bl_mynn_mixqt, bl_mynn_scaleaware, &
                                bl_mynn_dheatopt, &
                                flag_qoz
        real(kind_phys), intent(out) :: bl_mynn_closure, &
                                        qke(:, :), qke_adv(:, :), &
                                        tsq(:, :), qsq(:, :), cov(:, :), &
                                        el_pbl(:, :), &
                                        sh(:, :), sm(:, :), &
                                        qc_bl(:, :), qi_bl(:, :), cldfra_bl(:, :)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        integer :: i

        ! Initialize constants in the MYNN PBL scheme.
        call bl_mynn_init( &
            con_cp, con_cpv, con_cice, con_cliq, con_ep1, con_ep2, con_grav, con_karman, con_p0, &
            con_rd, con_rv, con_svp1, con_svp2, con_svp3, con_svpt0, con_xlf, con_xls, con_xlv, &
            errmsg, errflg)

        if (errflg /= 0) then
            errflg = 1
            errmsg = 'bl_mynn_compat_init: Failed to call "bl_mynn_init"' // new_line('') // &
                'External procedure returned with error: ' // trim(adjustl(errmsg))

            return
        end if

        bl_mynn_cloudpdf = 2
        bl_mynn_mixlength = 2
        bl_mynn_stfunc = 1
        bl_mynn_tkeadvect = .false.
        bl_mynn_tkebudget = .false.
        bl_mynn_topdown = .false.
        bl_mynn_edmf = .true.
        bl_mynn_edmf_dd = .false.
        bl_mynn_edmf_mom = .false.
        bl_mynn_edmf_tke = .false.
        bl_mynn_mixscalars = .true.
        bl_mynn_output = .false.
        bl_mynn_cloudmix = .true.
        bl_mynn_mixqt = .false.
        bl_mynn_scaleaware = .true.
        bl_mynn_dheatopt = .true.
        bl_mynn_closure = 2.5_kind_phys

        flag_qoz = .false.

        call ccpp_constituent_index( &
            'O3', i, errflg, errmsg)

        if (errflg /= 0) then
            return
        end if

        if (i == int_unassigned) then
            errmsg = 'bl_mynn_compat_init: Failed to find required constituent "O3"'
            errflg = 1

            return
        end if

        flag_qoz = .true.

        ! The MYNN PBL scheme reuses these variables internally.
        ! As a result, they must be able to persist across time steps.
        qke(:, :) = 0.0_kind_phys
        qke_adv(:, :) = 0.0_kind_phys
        tsq(:, :) = 0.0_kind_phys
        qsq(:, :) = 0.0_kind_phys
        cov(:, :) = 0.0_kind_phys
        el_pbl(:, :) = 0.0_kind_phys
        sh(:, :) = 0.0_kind_phys
        sm(:, :) = 0.0_kind_phys
        qc_bl(:, :) = 0.0_kind_phys
        qi_bl(:, :) = 0.0_kind_phys
        cldfra_bl(:, :) = 0.0_kind_phys

        errmsg = ''
        errflg = 0
    end subroutine bl_mynn_compat_init

    !> \section arg_table_bl_mynn_compat_run Argument Table
    !! \htmlinclude bl_mynn_compat_run.html
    subroutine bl_mynn_compat_run( &
            initflag, restart, cycling, &
            delt, dz, dx, &
            znt, u, v, &
            w, th, sqv_dry, &
            sqc_dry, sqi_dry, sqs_dry, &
            qnc, qni, qnwfa, &
            qnifa, qnbca, constituents, &
            p, exner, rho, &
            tt, xland, ts, &
            qsfc, ps, ust, &
            ch, hfx, qfx, &
            rmol, wspd, uoce, &
            voce, qke, qke_adv, &
            tsq, qsq, cov, &
            rublten, rvblten, rthblten, &
            rqvblten, rqcblten, rqiblten, &
            rqsblten, rqncblten, rqniblten, &
            rqnwfablten, rqnifablten, rqnbcablten, &
            rqozblten, exch_h, exch_m, &
            pblh, kpbl, el_pbl, &
            dqke, qwt, qshear, &
            qbuoy, qdiss, sh, &
            sm, qc_bl, qi_bl, &
            cldfra_bl, icloud_bl, bl_mynn_tkeadvect, &
            bl_mynn_tkebudget, bl_mynn_cloudpdf, bl_mynn_mixlength, &
            bl_mynn_closure, bl_mynn_stfunc, bl_mynn_topdown, &
            bl_mynn_edmf, bl_mynn_edmf_dd, bl_mynn_edmf_mom, &
            bl_mynn_edmf_tke, bl_mynn_mixscalars, bl_mynn_output, &
            bl_mynn_cloudmix, bl_mynn_mixqt, bl_mynn_scaleaware, &
            bl_mynn_dheatopt, edmf_a, edmf_w, &
            edmf_qt, edmf_thl, edmf_ent, &
            edmf_qc, sub_thl, sub_sqv, &
            det_thl, det_sqv, edmf_a_dd, &
            edmf_w_dd, edmf_qt_dd, edmf_thl_dd, &
            edmf_ent_dd, edmf_qc_dd, maxwidth, &
            maxmf, ztop_plume, ktop_plume, &
            spp_pbl, pattern_spp_pbl, rthraten, &
            flag_qoz, index_qoz, &
            its, ite, kte, kme, &
            errmsg, errflg)
        use bl_mynn, only: bl_mynn_run
        use ccpp_kinds, only: kind_phys

        integer, intent(in) :: initflag, &
                               icloud_bl, &
                               bl_mynn_cloudpdf, bl_mynn_mixlength, &
                               bl_mynn_stfunc, &
                               spp_pbl, &
                               index_qoz, &
                               its, ite, kte, kme
        logical, intent(in) :: restart, cycling, &
                               bl_mynn_tkeadvect, &
                               bl_mynn_tkebudget, &
                               bl_mynn_topdown, &
                               bl_mynn_edmf, bl_mynn_edmf_dd, bl_mynn_edmf_mom, &
                               bl_mynn_edmf_tke, bl_mynn_mixscalars, bl_mynn_output, &
                               bl_mynn_cloudmix, bl_mynn_mixqt, bl_mynn_scaleaware, &
                               bl_mynn_dheatopt, &
                               flag_qoz
        real(kind_phys), intent(in) :: delt, dz(:, :), dx(:), &
                                       znt(:), u(:, :), v(:, :), &
                                       w(:, :), th(:, :), sqv_dry(:, :), &
                                       sqc_dry(:, :), sqi_dry(:, :), sqs_dry(:, :), &
                                       qnc(:, :), qni(:, :), qnwfa(:, :), &
                                       qnifa(:, :), qnbca(:, :), constituents(:, :, :), &
                                       p(:, :), exner(:, :), rho(:, :), &
                                       tt(:, :), xland(:), ts(:), &
                                       qsfc(:), ps(:), ust(:), &
                                       ch(:), hfx(:), qfx(:), &
                                       rmol(:), wspd(:), uoce(:), &
                                       voce(:), &
                                       bl_mynn_closure, &
                                       pattern_spp_pbl(:, :), &
                                       rthraten(:, :)
        integer, intent(inout) :: kpbl(:), &
                                  ktop_plume(:)
        real(kind_phys), intent(inout) :: qke(:, :), qke_adv(:, :), &
                                          tsq(:, :), qsq(:, :), cov(:, :), &
                                          rublten(:, :), rvblten(:, :), rthblten(:, :), &
                                          rqvblten(:, :), rqcblten(:, :), rqiblten(:, :), &
                                          rqsblten(:, :), rqncblten(:, :), rqniblten(:, :), &
                                          rqnwfablten(:, :), rqnifablten(:, :), rqnbcablten(:, :), &
                                          rqozblten(:, :), &
                                          pblh(:), el_pbl(:, :), &
                                          sh(:, :), &
                                          sm(:, :), qc_bl(:, :), qi_bl(:, :), &
                                          cldfra_bl(:, :), &
                                          edmf_a(:, :), edmf_w(:, :), &
                                          edmf_qt(:, :), edmf_thl(:, :), edmf_ent(:, :), &
                                          edmf_qc(:, :), sub_thl(:, :), sub_sqv(:, :), &
                                          det_thl(:, :), det_sqv(:, :), edmf_a_dd(:, :), &
                                          edmf_w_dd(:, :), edmf_qt_dd(:, :), edmf_thl_dd(:, :), &
                                          edmf_ent_dd(:, :), edmf_qc_dd(:, :)
        real(kind_phys), intent(out) :: exch_h(:, :), exch_m(:, :), &
                                        dqke(:, :), qwt(:, :), qshear(:, :), &
                                        qbuoy(:, :), qdiss(:, :), &
                                        maxwidth(:), &
                                        maxmf(:), ztop_plume(:)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        integer, parameter :: kts = 1
        logical, parameter :: flag_qc = .true., &
                              flag_qi = .true., &
                              flag_qs = .true., &
                              flag_qnc = .true., &
                              flag_qni = .true., &
                              flag_qnwfa = .true., &
                              flag_qnifa = .true., &
                              flag_qnbca = .true.
        real(kind_phys) :: sqv(size(sqv_dry, 1), size(sqv_dry, 2)), &
                           sqc(size(sqc_dry, 1), size(sqc_dry, 2)), &
                           sqi(size(sqi_dry, 1), size(sqi_dry, 2)), &
                           sqs(size(sqs_dry, 1), size(sqs_dry, 2))
        real(kind_phys) :: qozone(size(constituents, 1), size(constituents, 2))
        ! MMM physics counts levels from the bottom: every level-dependent array goes to
        ! bl_mynn_run as a flipped copy (*_f, column-major like the original), filled before and
        ! copied back after the call -- the same values, element by element, as the former
        ! reversed-section views, but contiguous arrays the device code can use.
        real(kind_phys), allocatable, dimension(:, :) :: &
            dz_f, u_f, v_f, th_f, sqv_f, sqc_f, &
            sqi_f, sqs_f, qnc_f, qni_f, qnwfa_f, qnifa_f, &
            qnbca_f, qozone_f, p_f, exner_f, rho_f, tt_f, &
            pattern_spp_pbl_f, rthraten_f, qke_f, qke_adv_f, tsq_f, qsq_f, &
            cov_f, exch_h_f, exch_m_f, el_pbl_f, dqke_f, qwt_f, &
            qshear_f, qbuoy_f, qdiss_f, sh_f, sm_f, qc_bl_f, &
            qi_bl_f, cldfra_bl_f, edmf_a_f, edmf_w_f, edmf_qt_f, edmf_thl_f, &
            edmf_ent_f, edmf_qc_f, sub_thl_f, sub_sqv_f, det_thl_f, det_sqv_f, &
            edmf_a_dd_f, edmf_w_dd_f, edmf_qt_dd_f, edmf_thl_dd_f, edmf_ent_dd_f, edmf_qc_dd_f, &
            rublten_f, rvblten_f, rthblten_f, rqvblten_f, rqcblten_f, rqiblten_f, &
            rqsblten_f, rqncblten_f, rqniblten_f, rqnwfablten_f, rqnifablten_f, rqnbcablten_f, &
            rqozblten_f, &
            w_f
        integer :: i, k, nz, nzw

        nz = size(u, 2)
        nzw = size(w, 2)

        allocate(dz_f(size(u, 1), nz), &
                 u_f(size(u, 1), nz), &
                 v_f(size(u, 1), nz), &
                 th_f(size(u, 1), nz), &
                 sqv_f(size(u, 1), nz), &
                 sqc_f(size(u, 1), nz), &
                 sqi_f(size(u, 1), nz), &
                 sqs_f(size(u, 1), nz), &
                 qnc_f(size(u, 1), nz), &
                 qni_f(size(u, 1), nz), &
                 qnwfa_f(size(u, 1), nz), &
                 qnifa_f(size(u, 1), nz), &
                 qnbca_f(size(u, 1), nz), &
                 qozone_f(size(u, 1), nz), &
                 p_f(size(u, 1), nz), &
                 exner_f(size(u, 1), nz), &
                 rho_f(size(u, 1), nz), &
                 tt_f(size(u, 1), nz), &
                 pattern_spp_pbl_f(size(u, 1), nz), &
                 rthraten_f(size(u, 1), nz), &
                 qke_f(size(u, 1), nz), &
                 qke_adv_f(size(u, 1), nz), &
                 tsq_f(size(u, 1), nz), &
                 qsq_f(size(u, 1), nz), &
                 cov_f(size(u, 1), nz), &
                 exch_h_f(size(u, 1), nz), &
                 exch_m_f(size(u, 1), nz), &
                 el_pbl_f(size(u, 1), nz), &
                 dqke_f(size(u, 1), nz), &
                 qwt_f(size(u, 1), nz), &
                 qshear_f(size(u, 1), nz), &
                 qbuoy_f(size(u, 1), nz), &
                 qdiss_f(size(u, 1), nz), &
                 sh_f(size(u, 1), nz), &
                 sm_f(size(u, 1), nz), &
                 qc_bl_f(size(u, 1), nz), &
                 qi_bl_f(size(u, 1), nz), &
                 cldfra_bl_f(size(u, 1), nz), &
                 edmf_a_f(size(u, 1), nz), &
                 edmf_w_f(size(u, 1), nz), &
                 edmf_qt_f(size(u, 1), nz), &
                 edmf_thl_f(size(u, 1), nz), &
                 edmf_ent_f(size(u, 1), nz), &
                 edmf_qc_f(size(u, 1), nz), &
                 sub_thl_f(size(u, 1), nz), &
                 sub_sqv_f(size(u, 1), nz), &
                 det_thl_f(size(u, 1), nz), &
                 det_sqv_f(size(u, 1), nz), &
                 edmf_a_dd_f(size(u, 1), nz), &
                 edmf_w_dd_f(size(u, 1), nz), &
                 edmf_qt_dd_f(size(u, 1), nz), &
                 edmf_thl_dd_f(size(u, 1), nz), &
                 edmf_ent_dd_f(size(u, 1), nz), &
                 edmf_qc_dd_f(size(u, 1), nz), &
                 rublten_f(size(u, 1), nz), &
                 rvblten_f(size(u, 1), nz), &
                 rthblten_f(size(u, 1), nz), &
                 rqvblten_f(size(u, 1), nz), &
                 rqcblten_f(size(u, 1), nz), &
                 rqiblten_f(size(u, 1), nz), &
                 rqsblten_f(size(u, 1), nz), &
                 rqncblten_f(size(u, 1), nz), &
                 rqniblten_f(size(u, 1), nz), &
                 rqnwfablten_f(size(u, 1), nz), &
                 rqnifablten_f(size(u, 1), nz), &
                 rqnbcablten_f(size(u, 1), nz), &
                 rqozblten_f(size(u, 1), nz))
        allocate(w_f(size(w, 1), nzw))
        !$acc enter data create(dz_f, u_f, v_f, th_f, sqv_f, sqc_f, sqi_f, sqs_f, qnc_f, qni_f, &
        !$acc   qnwfa_f, qnifa_f, qnbca_f, qozone_f, p_f, exner_f, rho_f, tt_f, pattern_spp_pbl_f, &
        !$acc   rthraten_f, qke_f, qke_adv_f, tsq_f, qsq_f, cov_f, exch_h_f, exch_m_f, el_pbl_f, &
        !$acc   dqke_f, qwt_f, qshear_f, qbuoy_f, qdiss_f, sh_f, sm_f, qc_bl_f, qi_bl_f, cldfra_bl_f, &
        !$acc   edmf_a_f, edmf_w_f, edmf_qt_f, edmf_thl_f, edmf_ent_f, edmf_qc_f, sub_thl_f, sub_sqv_f, &
        !$acc   det_thl_f, det_sqv_f, edmf_a_dd_f, edmf_w_dd_f, edmf_qt_dd_f, edmf_thl_dd_f, &
        !$acc   edmf_ent_dd_f, edmf_qc_dd_f, rublten_f, rvblten_f, rthblten_f, rqvblten_f, rqcblten_f, &
        !$acc   rqiblten_f, rqsblten_f, rqncblten_f, rqniblten_f, rqnwfablten_f, rqnifablten_f, &
        !$acc   rqnbcablten_f, rqozblten_f, w_f)

        ! qnwfa, qnifa and qnbca can be sections of the constituent array (they are in
        ! CAM-SIMA). Map the whole array first, so that with a cap that keeps nothing on the
        ! device the sections are found present rather than mapped on their own (which makes
        ! constituents "partially present"). With a resident constituent array this moves nothing.
        !$acc data copyin(constituents)
        ! intent(out) arrays the flip reads (qke, ..., qdiss: bl_mynn_run leaves some of them
        ! unwritten) start from the host values: copy, not copyout. exch_h and exch_m are
        ! written in full by bl_mynn_run, so the flip does not read them: copyout
        !$acc data copyin(dz, dx, znt, u, v, w, th, sqv_dry, sqc_dry, sqi_dry, sqs_dry, qnc, qni, &
        !$acc        qnwfa, qnifa, qnbca, constituents, p, exner, rho, tt, xland, ts, qsfc, ps, ust, &
        !$acc        ch, hfx, qfx, rmol, wspd, uoce, voce, pattern_spp_pbl, rthraten) &
        !$acc      copy(kpbl, ktop_plume, qke, qke_adv, tsq, qsq, cov, rublten, rvblten, rthblten, &
        !$acc           rqvblten, rqcblten, rqiblten, rqsblten, rqncblten, rqniblten, rqnwfablten, &
        !$acc           rqnifablten, rqnbcablten, rqozblten, pblh, el_pbl, sh, sm, qc_bl, qi_bl, &
        !$acc           cldfra_bl, edmf_a, edmf_w, edmf_qt, edmf_thl, edmf_ent, edmf_qc, sub_thl, &
        !$acc           sub_sqv, det_thl, det_sqv, edmf_a_dd, edmf_w_dd, edmf_qt_dd, edmf_thl_dd, &
        !$acc           edmf_ent_dd, edmf_qc_dd, dqke, qwt, qshear, qbuoy, qdiss) &
        !$acc      copyout(maxwidth, maxmf, ztop_plume, exch_h, exch_m) &
        !$acc      create(sqv, sqc, sqi, sqs, qozone)

        !$acc parallel loop gang vector collapse(2) default(present)
        do k = 1, nz
            do i = 1, size(u, 1)
                ! Convert constituents from dry to moist basis. These are what MYNN PBL scheme wants.
                sqv(i, k) = sqv_dry(i, k) / (1.0_kind_phys + sqv_dry(i, k))
                sqc(i, k) = sqc_dry(i, k) / (1.0_kind_phys + sqv_dry(i, k))
                sqi(i, k) = sqi_dry(i, k) / (1.0_kind_phys + sqv_dry(i, k))
                sqs(i, k) = sqs_dry(i, k) / (1.0_kind_phys + sqv_dry(i, k))

                qozone(i, k) = constituents(i, k, index_qoz)
            end do
        end do

        !$acc parallel loop gang vector collapse(2) default(present)
        do k = 1, nz
            do i = 1, size(u, 1)
                dz_f(i, k) = dz(i, nz + 1 - k)
                u_f(i, k) = u(i, nz + 1 - k)
                v_f(i, k) = v(i, nz + 1 - k)
                th_f(i, k) = th(i, nz + 1 - k)
                sqv_f(i, k) = sqv(i, nz + 1 - k)
                sqc_f(i, k) = sqc(i, nz + 1 - k)
                sqi_f(i, k) = sqi(i, nz + 1 - k)
                sqs_f(i, k) = sqs(i, nz + 1 - k)
                qnc_f(i, k) = qnc(i, nz + 1 - k)
                qni_f(i, k) = qni(i, nz + 1 - k)
                qnwfa_f(i, k) = qnwfa(i, nz + 1 - k)
                qnifa_f(i, k) = qnifa(i, nz + 1 - k)
                qnbca_f(i, k) = qnbca(i, nz + 1 - k)
                qozone_f(i, k) = qozone(i, nz + 1 - k)
                p_f(i, k) = p(i, nz + 1 - k)
                exner_f(i, k) = exner(i, nz + 1 - k)
                rho_f(i, k) = rho(i, nz + 1 - k)
                tt_f(i, k) = tt(i, nz + 1 - k)
                pattern_spp_pbl_f(i, k) = pattern_spp_pbl(i, nz + 1 - k)
                rthraten_f(i, k) = rthraten(i, nz + 1 - k)
                qke_f(i, k) = qke(i, nz + 1 - k)
                qke_adv_f(i, k) = qke_adv(i, nz + 1 - k)
                tsq_f(i, k) = tsq(i, nz + 1 - k)
                qsq_f(i, k) = qsq(i, nz + 1 - k)
                cov_f(i, k) = cov(i, nz + 1 - k)
                el_pbl_f(i, k) = el_pbl(i, nz + 1 - k)
                dqke_f(i, k) = dqke(i, nz + 1 - k)
                qwt_f(i, k) = qwt(i, nz + 1 - k)
                qshear_f(i, k) = qshear(i, nz + 1 - k)
                qbuoy_f(i, k) = qbuoy(i, nz + 1 - k)
                qdiss_f(i, k) = qdiss(i, nz + 1 - k)
                sh_f(i, k) = sh(i, nz + 1 - k)
                sm_f(i, k) = sm(i, nz + 1 - k)
                qc_bl_f(i, k) = qc_bl(i, nz + 1 - k)
                qi_bl_f(i, k) = qi_bl(i, nz + 1 - k)
                cldfra_bl_f(i, k) = cldfra_bl(i, nz + 1 - k)
                edmf_a_f(i, k) = edmf_a(i, nz + 1 - k)
                edmf_w_f(i, k) = edmf_w(i, nz + 1 - k)
                edmf_qt_f(i, k) = edmf_qt(i, nz + 1 - k)
                edmf_thl_f(i, k) = edmf_thl(i, nz + 1 - k)
                edmf_ent_f(i, k) = edmf_ent(i, nz + 1 - k)
                edmf_qc_f(i, k) = edmf_qc(i, nz + 1 - k)
                sub_thl_f(i, k) = sub_thl(i, nz + 1 - k)
                sub_sqv_f(i, k) = sub_sqv(i, nz + 1 - k)
                det_thl_f(i, k) = det_thl(i, nz + 1 - k)
                det_sqv_f(i, k) = det_sqv(i, nz + 1 - k)
                edmf_a_dd_f(i, k) = edmf_a_dd(i, nz + 1 - k)
                edmf_w_dd_f(i, k) = edmf_w_dd(i, nz + 1 - k)
                edmf_qt_dd_f(i, k) = edmf_qt_dd(i, nz + 1 - k)
                edmf_thl_dd_f(i, k) = edmf_thl_dd(i, nz + 1 - k)
                edmf_ent_dd_f(i, k) = edmf_ent_dd(i, nz + 1 - k)
                edmf_qc_dd_f(i, k) = edmf_qc_dd(i, nz + 1 - k)
                rublten_f(i, k) = 0.0_kind_phys
                rvblten_f(i, k) = 0.0_kind_phys
                rthblten_f(i, k) = 0.0_kind_phys
                rqvblten_f(i, k) = 0.0_kind_phys
                rqcblten_f(i, k) = 0.0_kind_phys
                rqiblten_f(i, k) = 0.0_kind_phys
                rqsblten_f(i, k) = 0.0_kind_phys
                rqncblten_f(i, k) = 0.0_kind_phys
                rqniblten_f(i, k) = 0.0_kind_phys
                rqnwfablten_f(i, k) = 0.0_kind_phys
                rqnifablten_f(i, k) = 0.0_kind_phys
                rqnbcablten_f(i, k) = 0.0_kind_phys
                rqozblten_f(i, k) = 0.0_kind_phys
            end do
        end do
        !$acc parallel loop gang vector collapse(2) default(present)
        do k = 1, nzw
            do i = 1, size(w, 1)
                w_f(i, k) = w(i, nzw + 1 - k)
            end do
        end do

        call bl_mynn_run( &
            initflag, restart, cycling, &
            delt, dz_f, dx, &
            znt, u_f, v_f, &
            w_f, th_f, sqv_f, &
            sqc_f, sqi_f, sqs_f, &
            qnc_f, qni_f, qnwfa_f, &
            qnifa_f, qnbca_f, qozone_f, &
            p_f, exner_f, rho_f, &
            tt_f, xland, ts, &
            qsfc, ps, ust, &
            ch, hfx, qfx, &
            rmol, wspd, uoce, &
            voce, qke_f, qke_adv_f, &
            tsq_f, qsq_f, cov_f, &
            rublten_f, rvblten_f, rthblten_f, &
            rqvblten_f, rqcblten_f, rqiblten_f, &
            rqsblten_f, rqncblten_f, rqniblten_f, &
            rqnwfablten_f, rqnifablten_f, rqnbcablten_f, &
            rqozblten_f, exch_h_f, exch_m_f, &
            pblh, kpbl, el_pbl_f, &
            dqke_f, qwt_f, qshear_f, &
            qbuoy_f, qdiss_f, sh_f, &
            sm_f, qc_bl_f, qi_bl_f, &
            cldfra_bl_f, icloud_bl, bl_mynn_tkeadvect, &
            bl_mynn_tkebudget, bl_mynn_cloudpdf, bl_mynn_mixlength, &
            bl_mynn_closure, bl_mynn_stfunc, bl_mynn_topdown, &
            bl_mynn_edmf, bl_mynn_edmf_dd, bl_mynn_edmf_mom, &
            bl_mynn_edmf_tke, bl_mynn_mixscalars, bl_mynn_output, &
            bl_mynn_cloudmix, bl_mynn_mixqt, bl_mynn_scaleaware, &
            bl_mynn_dheatopt, edmf_a_f, edmf_w_f, &
            edmf_qt_f, edmf_thl_f, edmf_ent_f, &
            edmf_qc_f, sub_thl_f, sub_sqv_f, &
            det_thl_f, det_sqv_f, edmf_a_dd_f, &
            edmf_w_dd_f, edmf_qt_dd_f, edmf_thl_dd_f, &
            edmf_ent_dd_f, edmf_qc_dd_f, maxwidth, &
            maxmf, ztop_plume, ktop_plume, &
            spp_pbl, pattern_spp_pbl_f, rthraten_f, &
            flag_qc, flag_qi, flag_qs, &
            flag_qnc, flag_qni, flag_qnwfa, &
            flag_qnifa, flag_qnbca, flag_qoz, &
            its, ite, kts, kte, kme, errmsg, errflg)

        if (errflg == 0) then
            !$acc parallel loop gang vector collapse(2) default(present)
            do k = 1, nz
                do i = 1, size(u, 1)
                    qke(i, k) = qke_f(i, nz + 1 - k)
                    qke_adv(i, k) = qke_adv_f(i, nz + 1 - k)
                    tsq(i, k) = tsq_f(i, nz + 1 - k)
                    qsq(i, k) = qsq_f(i, nz + 1 - k)
                    cov(i, k) = cov_f(i, nz + 1 - k)
                    exch_h(i, k) = exch_h_f(i, nz + 1 - k)
                    exch_m(i, k) = exch_m_f(i, nz + 1 - k)
                    el_pbl(i, k) = el_pbl_f(i, nz + 1 - k)
                    dqke(i, k) = dqke_f(i, nz + 1 - k)
                    qwt(i, k) = qwt_f(i, nz + 1 - k)
                    qshear(i, k) = qshear_f(i, nz + 1 - k)
                    qbuoy(i, k) = qbuoy_f(i, nz + 1 - k)
                    qdiss(i, k) = qdiss_f(i, nz + 1 - k)
                    sh(i, k) = sh_f(i, nz + 1 - k)
                    sm(i, k) = sm_f(i, nz + 1 - k)
                    qc_bl(i, k) = qc_bl_f(i, nz + 1 - k)
                    qi_bl(i, k) = qi_bl_f(i, nz + 1 - k)
                    cldfra_bl(i, k) = cldfra_bl_f(i, nz + 1 - k)
                    edmf_a(i, k) = edmf_a_f(i, nz + 1 - k)
                    edmf_w(i, k) = edmf_w_f(i, nz + 1 - k)
                    edmf_qt(i, k) = edmf_qt_f(i, nz + 1 - k)
                    edmf_thl(i, k) = edmf_thl_f(i, nz + 1 - k)
                    edmf_ent(i, k) = edmf_ent_f(i, nz + 1 - k)
                    edmf_qc(i, k) = edmf_qc_f(i, nz + 1 - k)
                    sub_thl(i, k) = sub_thl_f(i, nz + 1 - k)
                    sub_sqv(i, k) = sub_sqv_f(i, nz + 1 - k)
                    det_thl(i, k) = det_thl_f(i, nz + 1 - k)
                    det_sqv(i, k) = det_sqv_f(i, nz + 1 - k)
                    edmf_a_dd(i, k) = edmf_a_dd_f(i, nz + 1 - k)
                    edmf_w_dd(i, k) = edmf_w_dd_f(i, nz + 1 - k)
                    edmf_qt_dd(i, k) = edmf_qt_dd_f(i, nz + 1 - k)
                    edmf_thl_dd(i, k) = edmf_thl_dd_f(i, nz + 1 - k)
                    edmf_ent_dd(i, k) = edmf_ent_dd_f(i, nz + 1 - k)
                    edmf_qc_dd(i, k) = edmf_qc_dd_f(i, nz + 1 - k)

                    sqv(i, k) = sqv(i, k) + rqvblten_f(i, nz + 1 - k) * delt
                    sqc(i, k) = sqc(i, k) + rqcblten_f(i, nz + 1 - k) * delt
                    sqi(i, k) = sqi(i, k) + rqiblten_f(i, nz + 1 - k) * delt
                    sqs(i, k) = sqs(i, k) + rqsblten_f(i, nz + 1 - k) * delt

                    ! Convert tendencies from moist to dry basis.
                    rqvblten(i, k) = rqvblten(i, k) + (sqv(i, k) / (1.0_kind_phys - sqv(i, k)) - sqv_dry(i, k)) / delt
                    rqcblten(i, k) = rqcblten(i, k) + (sqc(i, k) / (1.0_kind_phys - sqv(i, k)) - sqc_dry(i, k)) / delt
                    rqiblten(i, k) = rqiblten(i, k) + (sqi(i, k) / (1.0_kind_phys - sqv(i, k)) - sqi_dry(i, k)) / delt
                    rqsblten(i, k) = rqsblten(i, k) + (sqs(i, k) / (1.0_kind_phys - sqv(i, k)) - sqs_dry(i, k)) / delt

                    rublten(i, k) = rublten(i, k) + rublten_f(i, nz + 1 - k)
                    rvblten(i, k) = rvblten(i, k) + rvblten_f(i, nz + 1 - k)
                    rthblten(i, k) = rthblten(i, k) + rthblten_f(i, nz + 1 - k)
                    rqncblten(i, k) = rqncblten(i, k) + rqncblten_f(i, nz + 1 - k)
                    rqniblten(i, k) = rqniblten(i, k) + rqniblten_f(i, nz + 1 - k)
                    rqnwfablten(i, k) = rqnwfablten(i, k) + rqnwfablten_f(i, nz + 1 - k)
                    rqnifablten(i, k) = rqnifablten(i, k) + rqnifablten_f(i, nz + 1 - k)
                    rqnbcablten(i, k) = rqnbcablten(i, k) + rqnbcablten_f(i, nz + 1 - k)
                    rqozblten(i, k) = rqozblten(i, k) + rqozblten_f(i, nz + 1 - k)
                end do
            end do

            ! Vertical indexes output by `bl_mynn_run` are also vertically inverted. Flip them back.
            !$acc parallel loop gang vector default(present)
            do i = 1, size(kpbl)
                if (kpbl(i) > 0) kpbl(i) = kte - kpbl(i) + 1
                if (ktop_plume(i) > 0) ktop_plume(i) = kte - ktop_plume(i) + 1
            end do
        end if
        !$acc end data
        !$acc end data
        !$acc exit data delete(dz_f, u_f, v_f, th_f, sqv_f, sqc_f, sqi_f, sqs_f, qnc_f, qni_f, qnwfa_f, &
        !$acc   qnifa_f, qnbca_f, qozone_f, p_f, exner_f, rho_f, tt_f, pattern_spp_pbl_f, rthraten_f, &
        !$acc   qke_f, qke_adv_f, tsq_f, qsq_f, cov_f, exch_h_f, exch_m_f, el_pbl_f, dqke_f, qwt_f, &
        !$acc   qshear_f, qbuoy_f, qdiss_f, sh_f, sm_f, qc_bl_f, qi_bl_f, cldfra_bl_f, edmf_a_f, &
        !$acc   edmf_w_f, edmf_qt_f, edmf_thl_f, edmf_ent_f, edmf_qc_f, sub_thl_f, sub_sqv_f, &
        !$acc   det_thl_f, det_sqv_f, edmf_a_dd_f, edmf_w_dd_f, edmf_qt_dd_f, edmf_thl_dd_f, &
        !$acc   edmf_ent_dd_f, edmf_qc_dd_f, rublten_f, rvblten_f, rthblten_f, rqvblten_f, rqcblten_f, &
        !$acc   rqiblten_f, rqsblten_f, rqncblten_f, rqniblten_f, rqnwfablten_f, rqnifablten_f, &
        !$acc   rqnbcablten_f, rqozblten_f, w_f)

        if (errflg /= 0) then
            errflg = 1
            errmsg = 'bl_mynn_compat_run: Failed to call "bl_mynn_run"' // new_line('') // &
                'External procedure returned with error: ' // trim(adjustl(errmsg))

            return
        end if

        errmsg = ''
        errflg = 0
    end subroutine bl_mynn_compat_run
end module bl_mynn_compat
