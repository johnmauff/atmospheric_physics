!> This module contains the interstitial schemes for the TEMPO microphysics scheme.
module mp_tempo
    use module_mp_tempo_driver, only: ty_tempo_driver_diags
    implicit none

    private

    ! TEMPO's diagnostics (precipitation, reflectivity, effective radii, ...): kept from step to
    ! step (with their device copies in OpenACC builds) instead of being allocated, created on
    ! the device, deleted and deallocated in every mp_tempo_run call; reallocated only if the
    ! column or level count changes
    type(ty_tempo_driver_diags), save :: tempo_driver_diags
    integer, save :: diags_ncol = -1, diags_pver = -1
    public :: mp_tempo_init
    public :: mp_tempo_run
contains
    !> \section arg_table_mp_tempo_init Argument Table
    !! \htmlinclude mp_tempo_init.html
    subroutine mp_tempo_init( &
            ccn_table_name, qrqg_table_name, qrqs_table_name, freezewater_table_name, &
            num_subcyc, &
            aerosol_aware, hail_aware, refl_incl_melt, sat_adj, semi_lagr_sedi, &
            con_pi, con_hvap, con_hfus, con_rv, con_rd, con_cp, con_t0c, con_rgas, con_rhow, &
            tempo_cfgs, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys
        use module_mp_tempo_cfgs, only: ty_tempo_cfgs, ty_tempo_table_cfgs, set_tempo_table_names
        use module_mp_tempo_driver, only: tempo_init, tempo_set_table_cfgs
        use module_mp_tempo_params, only: pi, lvap0, lfus, lsub, rv, rdry, cp, t0, r_uni, rho_w, &
                                          initialize_parameters

        character(*), intent(in) :: ccn_table_name, qrqg_table_name, qrqs_table_name, freezewater_table_name
        integer, intent(in) :: num_subcyc
        logical, intent(in) :: aerosol_aware, hail_aware, refl_incl_melt, sat_adj, semi_lagr_sedi
        real(kind_phys), intent(in) :: con_pi, con_hvap, con_hfus, con_rv, con_rd, con_cp, con_t0c, con_rgas, con_rhow
        type(ty_tempo_cfgs), intent(out) :: tempo_cfgs
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        type(ty_tempo_table_cfgs) :: table_cfgs

        errmsg = ''
        errflg = 0

        ! Check for logic errors in namelist options.

        if (num_subcyc < 1) then
            errmsg = '"num_subcyc" must be positive for TEMPO microphysics.'
            errflg = 1

            return
        end if

        if (sat_adj) then
            if (aerosol_aware .or. hail_aware) then
                errmsg = '"sat_adj=.true." should only be run with "aerosol_aware=.false." and "hail_aware=.false."' // &
                    ' for TEMPO microphysics.'
                errflg = 1

                return
            end if
        end if

        ! Custom TEMPO table names need to be set before calling `tempo_init`.
        call set_tempo_table_names( &
            ccn_table_name, qrqg_table_name, qrqs_table_name, freezewater_table_name, &
            table_cfgs, errmsg, errflg)

        if (errflg /= 0) then
            return
        end if

        call tempo_set_table_cfgs(table_cfgs)

        call tempo_init( &
            aerosolaware_flag=aerosol_aware, &
            hailaware_flag=hail_aware, &
            refl10cm_from_melting_flag=refl_incl_melt, &
            cloud_condensation_flag=(.not. sat_adj), &
            semi_sedi_flag=semi_lagr_sedi, &
            tempo_cfgs=tempo_cfgs)

        pi = con_pi
        lvap0 = con_hvap
        lfus = con_hfus
        lsub = lvap0 + lfus
        rv = con_rv
        rdry = con_rd
        cp = con_cp
        t0 = con_t0c
        ! Convert from J "kmol-1" K-1 to J "mol-1" K-1.
        r_uni = con_rgas / 1000.0_kind_phys
        rho_w = con_rhow

        call initialize_parameters()
    end subroutine mp_tempo_init

    !> \section arg_table_mp_tempo_run Argument Table
    !! \htmlinclude mp_tempo_run.html
    subroutine mp_tempo_run( &
            ncol, pver, curr_step, num_subcyc, &
            initial_run, &
            dtime_phys, &
            dz, w, p, exner, th, &
            qv, qc, qr, qi, qs, qg, nr, ni, &
            nc, nwfa, nifa, nwfa2d, nifa2d, &
            ng, volg, &
            tempo_cfgs, &
            rain, ice, snow, graupel, prcp, &
            tend_th, tend_qv, tend_qc, tend_qr, tend_qi, tend_qs, tend_qg, tend_nr, tend_ni, &
            frozen_fraction, refl10cm, re_cloud, re_ice, re_snow, &
            tend_nc, tend_nwfa, tend_nifa, &
            tend_ng, tend_volg, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys
        use module_mp_tempo_aerosols, only: init_water_friendly_aerosols, init_ice_friendly_aerosols
        use module_mp_tempo_cfgs, only: ty_tempo_cfgs
        use module_mp_tempo_driver, only: ty_tempo_driver_diags, &
                                          tempo_aerosol_surface_emissions, tempo_run, &
                                          tempo_diags_device_exit
#ifdef _OPENACC
        use module_mp_tempo_driver, only: tempo_run_subcycled
#endif
        use module_mp_tempo_params, only: eps, nain1

        integer, intent(in) :: ncol, pver, curr_step, num_subcyc
        logical, intent(in) :: initial_run
        real(kind_phys), intent(in) :: dtime_phys
        real(kind_phys), intent(in) :: dz(:, :), w(:, :), p(:, :), exner(:, :), th(:, :)
        real(kind_phys), intent(in) :: qv(:, :), qc(:, :), qr(:, :), qi(:, :), qs(:, :), qg(:, :), nr(:, :), ni(:, :)
        ! Only used when aerosol-aware.
        real(kind_phys), intent(in) :: nc(:, :)
        real(kind_phys), intent(inout) :: nwfa(:, :), nifa(:, :), nwfa2d(:), nifa2d(:)
        ! Only used when hail-aware.
        real(kind_phys), intent(in) :: ng(:, :), volg(:, :)
        type(ty_tempo_cfgs), intent(in) :: tempo_cfgs

        real(kind_phys), intent(out) :: rain(:), ice(:), snow(:), graupel(:), prcp(:)
        real(kind_phys), intent(inout) :: tend_th(:, :)
        real(kind_phys), intent(inout) :: tend_qv(:, :), tend_qc(:, :), tend_qr(:, :)
        real(kind_phys), intent(inout) :: tend_qi(:, :), tend_qs(:, :), tend_qg(:, :)
        real(kind_phys), intent(inout) :: tend_nr(:, :), tend_ni(:, :)
        real(kind_phys), intent(out) :: frozen_fraction(:), refl10cm(:, :), re_cloud(:, :), re_ice(:, :), re_snow(:, :)
        ! Only used when aerosol-aware.
        real(kind_phys), intent(inout) :: tend_nc(:, :), tend_nwfa(:, :), tend_nifa(:, :)
        ! Only used when hail-aware.
        real(kind_phys), intent(inout) :: tend_ng(:, :), tend_volg(:, :)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        integer :: i, k, n
        integer :: ids, ide, jds, jde, kds, kde, &
                   ims, ime, jms, jme, kms, kme, &
                   its, ite, jts, jte, kts, kte
        real(kind_phys) :: dtime_subcyc
        ! TEMPO expects vertical indexes to be in ascending order from bottom to top of atmosphere,
        ! which is the exact opposite to CAM-SIMA. Variables with the "_r" suffix have a reversed vertical dimension.
        ! Variables with the "_1" suffix have an extra dimension of size 1. In TEMPO, 2d arrays are dimensioned (i, j) while
        ! 3d arrays are dimensioned (i, k, j). Even if the j dimension is not used, it still needs to be 1.
        real(kind_phys) :: dz_r1(ncol, pver, 1), w_r1(ncol, pver, 1), p_r1(ncol, pver, 1), exner_r1(ncol, pver, 1)
        real(kind_phys) :: new_th_r1(ncol, pver, 1)
        real(kind_phys) :: new_qv_r1(ncol, pver, 1), new_qc_r1(ncol, pver, 1), new_qr_r1(ncol, pver, 1)
        real(kind_phys) :: new_qi_r1(ncol, pver, 1), new_qs_r1(ncol, pver, 1), new_qg_r1(ncol, pver, 1)
        real(kind_phys) :: new_nr_r1(ncol, pver, 1), new_ni_r1(ncol, pver, 1)
        ! Only used when aerosol-aware.
        real(kind_phys), allocatable :: nwfa_r1(:, :, :)
        real(kind_phys), allocatable :: nwfa2d_1(:, :)
        real(kind_phys), allocatable :: new_nc_r1(:, :, :)
        real(kind_phys), allocatable :: new_nwfa_r1(:, :, :)
        real(kind_phys), allocatable :: new_nifa_r1(:, :, :)
        ! Only used when hail-aware.
        real(kind_phys), allocatable :: new_ng_r1(:, :, :)
        real(kind_phys), allocatable :: new_volg_r1(:, :, :)
        type(ty_tempo_driver_diags) :: no_diags  ! unallocated: assigning it frees tempo_driver_diags
        ! OpenACC: each sub-step's precipitation (mm) from the fused sub-step kernel,
        ! (ncol, num_subcyc): passed to tempo_run_subcycled's (ncol, 1, num_subcyc) dummies
        real(kind_phys), allocatable :: rain_sub(:, :), ice_sub(:, :), snow_sub(:, :), &
            graupel_sub(:, :)

        errmsg = ''
        errflg = 0

        ! Diagnostics of another column or level count: remove the device copies and free them
        ! (tempo_run / tempo_run_subcycled allocate them again)
        if (allocated(tempo_driver_diags % rain_precip) .and. &
            (diags_ncol /= ncol .or. diags_pver /= pver)) then
            call tempo_diags_device_exit(tempo_driver_diags)
            tempo_driver_diags = no_diags
        end if
        diags_ncol = ncol
        diags_pver = pver

        ! Work arrays for the optional TEMPO fields (allocated before the device data region, so
        ! that the error returns below leave no region open).
        if (tempo_cfgs % aerosolaware_flag) then
            allocate(nwfa_r1(ncol, pver, 1), nwfa2d_1(ncol, 1), &
                errmsg=errmsg, stat=errflg)

            if (errflg /= 0) then
                errmsg = 'mp_tempo_run: Failed to allocate "nwfa_r1", "nwfa2d_1"' // new_line('') // &
                    trim(adjustl(errmsg))

                return
            end if

            allocate(new_nc_r1(ncol, pver, 1), new_nwfa_r1(ncol, pver, 1), new_nifa_r1(ncol, pver, 1), &
                errmsg=errmsg, stat=errflg)

            if (errflg /= 0) then
                errmsg = 'mp_tempo_run: Failed to allocate "new_nc_r1", "new_nwfa_r1", "new_nifa_r1"' // new_line('') // &
                    trim(adjustl(errmsg))

                return
            end if
        end if

        if (tempo_cfgs % hailaware_flag) then
            allocate(new_ng_r1(ncol, pver, 1), new_volg_r1(ncol, pver, 1), &
                errmsg=errmsg, stat=errflg)

            if (errflg /= 0) then
                errmsg = 'mp_tempo_run: Failed to allocate "new_ng_r1", "new_volg_r1"' // new_line('') // &
                    trim(adjustl(errmsg))

                return
            end if
        end if

#ifdef _OPENACC
        allocate(rain_sub(ncol, num_subcyc), ice_sub(ncol, num_subcyc), &
            snow_sub(ncol, num_subcyc), graupel_sub(ncol, num_subcyc), &
            errmsg=errmsg, stat=errflg)

        if (errflg /= 0) then
            errmsg = 'mp_tempo_run: Failed to allocate the sub-step precipitation arrays' // &
                new_line('') // trim(adjustl(errmsg))

            return
        end if
        !$acc enter data create(rain_sub, ice_sub, snow_sub, graupel_sub)
#endif

        !$acc data copyin(dz, w, p, exner, th, qv, qc, qr, qi, qs, qg, nr, ni, nc, ng, volg) &
        !$acc      copy(nwfa, nifa, nwfa2d, nifa2d, tend_th, tend_qv, tend_qc, tend_qr, tend_qi, tend_qs, &
        !$acc           tend_qg, tend_nr, tend_ni, tend_nc, tend_nwfa, tend_nifa, tend_ng, tend_volg) &
        !$acc      copyout(rain, ice, snow, graupel, prcp, frozen_fraction, refl10cm, re_cloud, re_ice, re_snow) &
        !$acc      create(dz_r1, w_r1, p_r1, exner_r1, new_th_r1, new_qv_r1, new_qc_r1, new_qr_r1, &
        !$acc             new_qi_r1, new_qs_r1, new_qg_r1, new_nr_r1, new_ni_r1)
        if (tempo_cfgs % aerosolaware_flag) then
            !$acc enter data create(nwfa_r1, nwfa2d_1, new_nc_r1, new_nwfa_r1, new_nifa_r1)
        end if
        if (tempo_cfgs % hailaware_flag) then
            !$acc enter data create(new_ng_r1, new_volg_r1)
        end if

        !$acc parallel loop
        do i = 1, ncol
            rain(i) = 0.0_kind_phys
            ice(i) = 0.0_kind_phys
            snow(i) = 0.0_kind_phys
            graupel(i) = 0.0_kind_phys
            prcp(i) = 0.0_kind_phys
        end do

        !$acc parallel loop collapse(2)
        do k = 1, pver
            do i = 1, ncol
                dz_r1(i, k, 1) = dz(i, pver + 1 - k)
                w_r1(i, k, 1) = w(i, pver + 1 - k)
                p_r1(i, k, 1) = p(i, pver + 1 - k)
                exner_r1(i, k, 1) = exner(i, pver + 1 - k)
            end do
        end do

        ! Check for existing CCN and IN aerosol data. If missing,
        ! fill in just a basic vertical profile that is somewhat boundary layer following.
        ! Runs once per run, on the host.
        if (curr_step == 0 .and. initial_run .and. tempo_cfgs % aerosolaware_flag) then
            !$acc update self(dz_r1, nwfa, nifa, nwfa2d, nifa2d)
            ! Potential cloud condensation nuclei (CCN).
            if (maxval(nwfa) < eps) then
                do i = 1, ncol
                    call init_water_friendly_aerosols(dz_r1(i, :, 1), nwfa(i, :))

                    nwfa2d(i) = nwfa(i, 1) * 0.000196_kind_phys * (50.0_kind_phys / dz_r1(i, 1, 1))
                end do

                ! Flip upside down to be consistent with CAM-SIMA. Index 1 is at the top of atmosphere.
                nwfa(:, :) = nwfa(:, pver:1:-1)
            else
                if (maxval(nwfa2d) < eps) then
                    do i = 1, ncol
                        nwfa2d(i) = nwfa(i, pver) * 0.000196_kind_phys * (5.0_kind_phys / dz_r1(i, 1, 1))
                    end do
                end if
            end if

            ! Potential ice nuclei (IN).
            if (maxval(nifa) < eps) then
                do i = 1, ncol
                    call init_ice_friendly_aerosols(dz_r1(i, :, 1), nifa(i, :))

                    nifa2d(i) = 0.0_kind_phys
                end do

                ! Flip upside down to be consistent with CAM-SIMA. Index 1 is at the top of atmosphere.
                nifa(:, :) = nifa(:, pver:1:-1)
            else
                if (maxval(nifa2d) < eps) then
                    nifa2d(:) = 0.0_kind_phys
                end if
            end if

            ! Ensure non-negative aerosol number concentrations.
            where (nwfa <= 0.0_kind_phys)
                nwfa = 1.1E6_kind_phys
            end where

            where (nifa <= 0.0_kind_phys)
                nifa = nain1 * 0.01_kind_phys
            end where
            !$acc update device(nwfa, nifa, nwfa2d, nifa2d)
        end if

        !$acc parallel loop collapse(2)
        do k = 1, pver
            do i = 1, ncol
                new_th_r1(i, k, 1) = th(i, pver + 1 - k)
                new_qv_r1(i, k, 1) = qv(i, pver + 1 - k)
                new_qc_r1(i, k, 1) = qc(i, pver + 1 - k)
                new_qr_r1(i, k, 1) = qr(i, pver + 1 - k)
                new_qi_r1(i, k, 1) = qi(i, pver + 1 - k)
                new_qs_r1(i, k, 1) = qs(i, pver + 1 - k)
                new_qg_r1(i, k, 1) = qg(i, pver + 1 - k)
                new_nr_r1(i, k, 1) = nr(i, pver + 1 - k)
                new_ni_r1(i, k, 1) = ni(i, pver + 1 - k)
            end do
        end do

        if (tempo_cfgs % aerosolaware_flag) then
            !$acc parallel loop collapse(2)
            do k = 1, pver
                do i = 1, ncol
                    new_nc_r1(i, k, 1) = nc(i, pver + 1 - k)
                    new_nwfa_r1(i, k, 1) = nwfa(i, pver + 1 - k)
                    new_nifa_r1(i, k, 1) = nifa(i, pver + 1 - k)
                end do
            end do
        end if

        if (tempo_cfgs % hailaware_flag) then
            !$acc parallel loop collapse(2)
            do k = 1, pver
                do i = 1, ncol
                    new_ng_r1(i, k, 1) = ng(i, pver + 1 - k)
                    new_volg_r1(i, k, 1) = volg(i, pver + 1 - k)
                end do
            end do
        end if

        ! Set subcycle timestep.
        dtime_subcyc = dtime_phys / real(num_subcyc, kind_phys)

        ! Set internal dimensions.
        ids = 1
        ims = 1
        its = 1
        ide = ncol
        ime = ncol
        ite = ncol
        jds = 1
        jms = 1
        jts = 1
        jde = 1
        jme = 1
        jte = 1
        kds = 1
        kms = 1
        kts = 1
        kde = pver
        kme = pver
        kte = pver

#ifdef _OPENACC
        ! All sub-steps in one kernel launch per column (tempo_run_subcycled): the same results as
        ! the loop below, which restarts nwfa from its input value and adds the surface emission
        ! in every sub-step (new_nwfa_r1 holds the input value here).
        if (tempo_cfgs % aerosolaware_flag) then
            !$acc parallel loop
            do i = 1, ncol
                nwfa2d_1(i, 1) = nwfa2d(i)
            end do
        end if

        call tempo_run_subcycled( &
            itimestep=curr_step + 1, dt=dtime_subcyc, num_subcycles=num_subcyc, &
            dz=dz_r1, w=w_r1, p=p_r1, pii=exner_r1, th=new_th_r1, &
            qv=new_qv_r1, qc=new_qc_r1, qr=new_qr_r1, qi=new_qi_r1, qs=new_qs_r1, qg=new_qg_r1, nr=new_nr_r1, ni=new_ni_r1, &
            nc=new_nc_r1, nwfa=new_nwfa_r1, nifa=new_nifa_r1, &
            ng=new_ng_r1, qb=new_volg_r1, nwfa2d=nwfa2d_1, &
            ims=ims, ime=ime, jms=jms, jme=jme, kms=kms, kme=kme, &
            its=its, ite=ite, jts=jts, jte=jte, kts=kts, kte=kte, &
            tempo_cfgs=tempo_cfgs, tempo_diags=tempo_driver_diags, &
            rain_precip_sub=rain_sub, ice_liquid_equiv_precip_sub=ice_sub, &
            snow_liquid_equiv_precip_sub=snow_sub, graupel_liquid_equiv_precip_sub=graupel_sub)

        ! TEMPO precipitation output is in mm. Convert to m and accumulate, sub-step by sub-step.
        call mp_tempo_accumulate_precip(ncol, rain_sub, ice_sub, snow_sub, graupel_sub, &
            rain, ice, snow, graupel, prcp)
#else
        do n = 1, num_subcyc
            if (tempo_cfgs % aerosolaware_flag) then
                !$acc parallel loop collapse(2)
                do k = 1, pver
                    do i = 1, ncol
                        nwfa_r1(i, k, 1) = nwfa(i, pver + 1 - k)
                    end do
                end do
                !$acc parallel loop
                do i = 1, ncol
                    nwfa2d_1(i, 1) = nwfa2d(i)
                end do

                call tempo_aerosol_surface_emissions( &
                    dt=dtime_subcyc, nwfa=nwfa_r1, nwfa2d=nwfa2d_1, &
                    ims=ims, ime=ime, jms=jms, jme=jme, kms=kms, kme=kme, kts=kts)

                !$acc parallel loop collapse(2)
                do k = 1, pver
                    do i = 1, ncol
                        new_nwfa_r1(i, k, 1) = nwfa_r1(i, k, 1)
                    end do
                end do
            end if

            call tempo_run( &
                itimestep=curr_step + 1, dt=dtime_subcyc, &
                dz=dz_r1, w=w_r1, p=p_r1, pii=exner_r1, th=new_th_r1, &
                qv=new_qv_r1, qc=new_qc_r1, qr=new_qr_r1, qi=new_qi_r1, qs=new_qs_r1, qg=new_qg_r1, nr=new_nr_r1, ni=new_ni_r1, &
                nc=new_nc_r1, nwfa=new_nwfa_r1, nifa=new_nifa_r1, &
                ng=new_ng_r1, qb=new_volg_r1, &
                ids=ids, ide=ide, jds=jds, jde=jde, kds=kds, kde=kde, &
                ims=ims, ime=ime, jms=jms, jme=jme, kms=kms, kme=kme, &
                its=its, ite=ite, jts=jts, jte=jte, kts=kts, kte=kte, &
                tempo_cfgs=tempo_cfgs, &
                tempo_diags=tempo_driver_diags)

            ! TEMPO precipitation output is in mm. Convert to m and accumulate.
            call mp_tempo_accumulate_precip(ncol, &
                tempo_driver_diags % rain_precip, tempo_driver_diags % ice_liquid_equiv_precip, &
                tempo_driver_diags % snow_liquid_equiv_precip, &
                tempo_driver_diags % graupel_liquid_equiv_precip, &
                rain, ice, snow, graupel, prcp)
        end do
#endif

        !$acc parallel loop collapse(2)
        do k = 1, pver
            do i = 1, ncol
                tend_th(i, k) = tend_th(i, k) + (new_th_r1(i, pver + 1 - k, 1) - th(i, k)) / dtime_phys
                tend_qv(i, k) = tend_qv(i, k) + (new_qv_r1(i, pver + 1 - k, 1) - qv(i, k)) / dtime_phys
                tend_qc(i, k) = tend_qc(i, k) + (new_qc_r1(i, pver + 1 - k, 1) - qc(i, k)) / dtime_phys
                tend_qr(i, k) = tend_qr(i, k) + (new_qr_r1(i, pver + 1 - k, 1) - qr(i, k)) / dtime_phys
                tend_qi(i, k) = tend_qi(i, k) + (new_qi_r1(i, pver + 1 - k, 1) - qi(i, k)) / dtime_phys
                tend_qs(i, k) = tend_qs(i, k) + (new_qs_r1(i, pver + 1 - k, 1) - qs(i, k)) / dtime_phys
                tend_qg(i, k) = tend_qg(i, k) + (new_qg_r1(i, pver + 1 - k, 1) - qg(i, k)) / dtime_phys
                tend_nr(i, k) = tend_nr(i, k) + (new_nr_r1(i, pver + 1 - k, 1) - nr(i, k)) / dtime_phys
                tend_ni(i, k) = tend_ni(i, k) + (new_ni_r1(i, pver + 1 - k, 1) - ni(i, k)) / dtime_phys
            end do
        end do

        if (tempo_cfgs % aerosolaware_flag) then
            !$acc parallel loop collapse(2)
            do k = 1, pver
                do i = 1, ncol
                    tend_nc(i, k) = tend_nc(i, k) + (new_nc_r1(i, pver + 1 - k, 1) - nc(i, k)) / dtime_phys
                    tend_nwfa(i, k) = tend_nwfa(i, k) + (new_nwfa_r1(i, pver + 1 - k, 1) - nwfa(i, k)) / dtime_phys
                    tend_nifa(i, k) = tend_nifa(i, k) + (new_nifa_r1(i, pver + 1 - k, 1) - nifa(i, k)) / dtime_phys
                end do
            end do

            !$acc exit data delete(nwfa_r1, nwfa2d_1, new_nc_r1, new_nwfa_r1, new_nifa_r1)
            deallocate(nwfa_r1)
            deallocate(nwfa2d_1)
            deallocate(new_nc_r1)
            deallocate(new_nwfa_r1)
            deallocate(new_nifa_r1)
        end if

        if (tempo_cfgs % hailaware_flag) then
            !$acc parallel loop collapse(2)
            do k = 1, pver
                do i = 1, ncol
                    tend_ng(i, k) = tend_ng(i, k) + (new_ng_r1(i, pver + 1 - k, 1) - ng(i, k)) / dtime_phys
                    tend_volg(i, k) = tend_volg(i, k) + (new_volg_r1(i, pver + 1 - k, 1) - volg(i, k)) / dtime_phys
                end do
            end do

            !$acc exit data delete(new_ng_r1, new_volg_r1)
            deallocate(new_ng_r1)
            deallocate(new_volg_r1)
        end if

        call mp_tempo_copy_diagnostics(ncol, pver, tempo_driver_diags % frozen_fraction(:, 1), &
            tempo_driver_diags % refl10cm(:, :, 1), tempo_driver_diags % re_cloud(:, :, 1), &
            tempo_driver_diags % re_ice(:, :, 1), tempo_driver_diags % re_snow(:, :, 1), &
            frozen_fraction, refl10cm, re_cloud, re_ice, re_snow)
        !$acc end data
#ifdef _OPENACC
        !$acc exit data delete(rain_sub, ice_sub, snow_sub, graupel_sub)
        deallocate(rain_sub, ice_sub, snow_sub, graupel_sub)
#endif
    end subroutine mp_tempo_run
    ! Adds TEMPO precipitation (mm) to the totals (m), one sub-step (second index) after the other:
    ! one sub-step per call on the host, all of them at once after the fused OpenACC kernel. The
    ! TEMPO precipitation arrays are device-resident in OpenACC builds, passed here as plain arrays.
    subroutine mp_tempo_accumulate_precip(ncol, rain_precip, ice_precip, snow_precip, graupel_precip, &
            rain, ice, snow, graupel, prcp)
        use ccpp_kinds, only: kind_phys

        integer, intent(in) :: ncol
        real(kind_phys), intent(in) :: rain_precip(:, :), ice_precip(:, :), snow_precip(:, :), &
            graupel_precip(:, :)
        real(kind_phys), intent(inout) :: rain(:), ice(:), snow(:), graupel(:), prcp(:)

        integer :: i, n

        !$acc parallel loop present(rain_precip, ice_precip, snow_precip, graupel_precip) &
        !$acc   copy(rain, ice, snow, graupel, prcp)
        do i = 1, ncol
            !$acc loop seq
            do n = 1, size(rain_precip, 2)
                rain(i) = rain(i) + &
                    max(0.0_kind_phys, rain_precip(i, n)) / 1000.0_kind_phys
                ice(i) = ice(i) + &
                    max(0.0_kind_phys, ice_precip(i, n)) / 1000.0_kind_phys
                snow(i) = snow(i) + ( &
                    max(0.0_kind_phys, ice_precip(i, n)) + &
                    max(0.0_kind_phys, snow_precip(i, n)) &
                    ) / 1000.0_kind_phys
                graupel(i) = graupel(i) + &
                    max(0.0_kind_phys, graupel_precip(i, n)) / 1000.0_kind_phys
                prcp(i) = prcp(i) + ( &
                    max(0.0_kind_phys, rain_precip(i, n)) + &
                    max(0.0_kind_phys, ice_precip(i, n)) + &
                    max(0.0_kind_phys, snow_precip(i, n)) + &
                    max(0.0_kind_phys, graupel_precip(i, n)) &
                    ) / 1000.0_kind_phys
            end do
        end do
    end subroutine mp_tempo_accumulate_precip

    ! Copies the last subcycle's TEMPO diagnostics into the scheme outputs, reversing the
    ! vertical index. The effective radii stay in um.
    subroutine mp_tempo_copy_diagnostics(ncol, pver, frozen_fraction_t, refl10cm_t, re_cloud_t, &
            re_ice_t, re_snow_t, frozen_fraction, refl10cm, re_cloud, re_ice, re_snow)
        use ccpp_kinds, only: kind_phys

        integer, intent(in) :: ncol, pver
        real(kind_phys), intent(in) :: frozen_fraction_t(:), refl10cm_t(:, :), re_cloud_t(:, :), &
            re_ice_t(:, :), re_snow_t(:, :)
        real(kind_phys), intent(inout) :: frozen_fraction(:), refl10cm(:, :), re_cloud(:, :), &
            re_ice(:, :), re_snow(:, :)

        integer :: i, k

        ! the TEMPO diagnostics (*_t) are device-resident (see mp_tempo_accumulate_precip)
        !$acc data present(frozen_fraction_t, refl10cm_t, re_cloud_t, re_ice_t, re_snow_t) &
        !$acc      copy(frozen_fraction, refl10cm, re_cloud, re_ice, re_snow)
        !$acc parallel loop
        do i = 1, ncol
            frozen_fraction(i) = frozen_fraction_t(i)
        end do
        !$acc parallel loop collapse(2)
        do k = 1, pver
            do i = 1, ncol
                refl10cm(i, k) = refl10cm_t(i, pver + 1 - k)
                re_cloud(i, k) = re_cloud_t(i, pver + 1 - k)
                re_ice(i, k) = re_ice_t(i, pver + 1 - k)
                re_snow(i, k) = re_snow_t(i, pver + 1 - k)
            end do
        end do
        !$acc end data
    end subroutine mp_tempo_copy_diagnostics
end module mp_tempo
