!> This module contains interstitial schemes that are specific to the MMM physics.
module mmm_physics_compat
    implicit none

    private
    public :: mmm_physics_compat_init
    public :: mmm_physics_compat_run
    public :: mmm_physics_accumulate_tendencies_init
    public :: mmm_physics_accumulate_tendencies_timestep_init
    public :: mmm_physics_accumulate_tendencies_run
    public :: mmm_physics_persist_states_init
    public :: mmm_physics_persist_states_timestep_final
    public :: mmm_physics_to_coupler_run
    public :: compute_characteristic_grid_length_scale_init
    public :: compute_hydrostatic_upward_air_velocity_at_interface_run
    public :: compute_hydrostatic_upward_air_velocity_run
    public :: geopotential_height_wrt_sfc_at_interface_to_msl_run
    public :: geopotential_height_wrt_sfc_to_msl_run
    public :: lw_heating_rate_to_air_potential_temperature_tendency_run
    public :: sw_heating_rate_to_air_potential_temperature_tendency_run
contains
    !> \section arg_table_mmm_physics_compat_init Argument Table
    !! \htmlinclude mmm_physics_compat_init.html
    pure subroutine mmm_physics_compat_init( &
            initial_run, &
            icloud_bl, isfflx, isftcflx, iz0tlnd, spp_pbl, &
            cycling, restart, &
            xice_threshold, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys

        logical, intent(in) :: initial_run
        integer, intent(out) :: icloud_bl, isfflx, isftcflx, iz0tlnd, spp_pbl
        logical, intent(out) :: cycling, restart
        real(kind_phys), intent(out) :: xice_threshold
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        ! TODO:
        ! Should convert some of the following to namelist options after the convection-permitting
        ! physics suite is completed.

        icloud_bl = 0
        isfflx = 1
        isftcflx = 0
        iz0tlnd = 0
        spp_pbl = 0
        cycling = .false. ! There is no such thing as DA cycling in CAM-SIMA. Always false.
        restart = (.not. initial_run) ! Branch and restart runs are translated to restart runs for MMM physics.
        xice_threshold = 0.02_kind_phys

        errmsg = ''
        errflg = 0
    end subroutine mmm_physics_compat_init

    !> \section arg_table_mmm_physics_compat_run Argument Table
    !! \htmlinclude mmm_physics_compat_run.html
    subroutine mmm_physics_compat_run( &
            nstep, &
            dt, &
            theta_curr, theta_prev, qv_curr, qv_prev, &
            icefrac, xice_threshold, landfrac, &
            scheme_name, &
            rthdynten, rqvdynten, &
            xland, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys

        integer, intent(in) :: nstep
        real(kind_phys), intent(in) :: dt, &
                                       theta_curr(:, :), theta_prev(:, :), qv_curr(:, :), qv_prev(:, :), &
                                       icefrac(:), xice_threshold, landfrac(:)
        character(*), intent(out) :: scheme_name
        real(kind_phys), intent(out) :: rthdynten(:, :), rqvdynten(:, :), &
                                        xland(:)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        integer :: i, k

        scheme_name = 'mmm_physics_compat'

        !$acc data copyin(theta_curr, theta_prev, qv_curr, qv_prev, icefrac, landfrac) &
        !$acc      copy(rthdynten, rqvdynten, xland)
        if (nstep == 0) then
            !$acc parallel loop collapse(2) default(present)
            do k = 1, size(rthdynten, 2)
                do i = 1, size(rthdynten, 1)
                    rthdynten(i, k) = 0.0_kind_phys
                    rqvdynten(i, k) = 0.0_kind_phys
                end do
            end do
        else
            !$acc parallel loop collapse(2) default(present)
            do k = 1, size(rthdynten, 2)
                do i = 1, size(rthdynten, 1)
                    rthdynten(i, k) = (theta_curr(i, k) - theta_prev(i, k)) / dt
                    rqvdynten(i, k) = (qv_curr(i, k) - qv_prev(i, k)) / dt
                end do
            end do
        end if

        ! For MMM physics, land mask (`xland`) is defined as
        ! * xland = 1.0 for land cells, including sea ice cells.
        ! * xland = 2.0 for water cells.
        !$acc parallel loop default(present)
        do i = 1, size(xland)
            if (landfrac(i) >= 0.5_kind_phys .or. &
                icefrac(i) >= xice_threshold) then
                xland(i) = 1.0_kind_phys
            else
                xland(i) = 2.0_kind_phys
            end if
        end do
        !$acc end data

        errmsg = ''
        errflg = 0
    end subroutine mmm_physics_compat_run

    !> \section arg_table_mmm_physics_accumulate_tendencies_init Argument Table
    !! \htmlinclude mmm_physics_accumulate_tendencies_init.html
    subroutine mmm_physics_accumulate_tendencies_init( &
            index_o3, index_nwfa, index_nifa, index_nbca, index_volg, &
            errmsg, errflg)
        use ccpp_constituent_prop_mod, only: int_unassigned
        use ccpp_scheme_utils, only: ccpp_constituent_index

        integer, intent(out) :: index_o3
        integer, intent(out) :: index_nwfa, index_nifa, index_nbca, index_volg
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        ! The aerosol number concentrations and the graupel volume are constituents. They are updated through
        ! `constituents` by index, like O3, not as separate arguments: the host passes those as slices of
        ! `constituents`, so separate arguments would alias the `constituents` argument while both are updated.
        call ccpp_constituent_index('mass_number_concentration_of_hygroscopic_aerosols_in_dry_air', index_nwfa, errflg, errmsg)
        if (errflg /= 0) return
        if (index_nwfa == int_unassigned) then
            errmsg = 'mmm_physics_accumulate_tendencies_init: Failed to find required constituent "mass_number_concentration_of_hygroscopic_aerosols_in_dry_air"'
            errflg = 1
            return
        end if
        call ccpp_constituent_index('mass_number_concentration_of_nonhygroscopic_ice_nucleating_aerosols_in_dry_air', index_nifa, errflg, errmsg)
        if (errflg /= 0) return
        if (index_nifa == int_unassigned) then
            errmsg = 'mmm_physics_accumulate_tendencies_init: Failed to find required constituent "mass_number_concentration_of_nonhygroscopic_ice_nucleating_aerosols_in_dry_air"'
            errflg = 1
            return
        end if
        call ccpp_constituent_index('mass_number_concentration_of_hydrophobic_black_carbon_in_dry_air', index_nbca, errflg, errmsg)
        if (errflg /= 0) return
        if (index_nbca == int_unassigned) then
            errmsg = 'mmm_physics_accumulate_tendencies_init: Failed to find required constituent "mass_number_concentration_of_hydrophobic_black_carbon_in_dry_air"'
            errflg = 1
            return
        end if
        call ccpp_constituent_index('graupel_volume_in_dry_air', index_volg, errflg, errmsg)
        if (errflg /= 0) return
        if (index_volg == int_unassigned) then
            errmsg = 'mmm_physics_accumulate_tendencies_init: Failed to find required constituent "graupel_volume_in_dry_air"'
            errflg = 1
            return
        end if

        ! O3 is a run-time constituent registered by a chemistry scheme. Whether it is advected or not is also determined at
        ! run-time. Therefore, it cannot be requested as a procedure argument because the CCPP framework does not know about
        ! it at build-time.
        call ccpp_constituent_index( &
            'O3', index_o3, errflg, errmsg)

        if (errflg /= 0) then
            return
        end if

        if (index_o3 == int_unassigned) then
            errmsg = 'mmm_physics_accumulate_tendencies_init: Failed to find required constituent "O3"'
            errflg = 1

            return
        end if

        errmsg = ''
        errflg = 0
    end subroutine mmm_physics_accumulate_tendencies_init

    !> \section arg_table_mmm_physics_accumulate_tendencies_timestep_init Argument Table
    !! \htmlinclude mmm_physics_accumulate_tendencies_timestep_init.html
    subroutine mmm_physics_accumulate_tendencies_timestep_init( &
            dudt, dvdt, dtdt, &
            rublten, rucuten, rvblten, rvcuten, &
            rthblten, rthcuten, rthmpten, rthratenlw, rthratensw, &
            rqvblten, rqvcuten, rqvmpten, &
            rqcblten, rncblten, rqccuten, rqcmpten, rncmpten, &
            rqrmpten, rnrmpten, &
            rqiblten, rniblten, rqicuten, rqimpten, rnimpten, &
            rqsblten, rqsmpten, &
            rqgmpten, rngmpten, rvolgmpten, &
            rozblten, &
            rnwfablten, rnwfampten, rnifablten, rnifampten, rnbcablten, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys

        real(kind_phys), intent(out) :: dudt(:, :), dvdt(:, :), dtdt(:, :), &
                                        rublten(:, :), rucuten(:, :), rvblten(:, :), rvcuten(:, :), &
                                        rthblten(:, :), rthcuten(:, :), rthmpten(:, :), rthratenlw(:, :), rthratensw(:, :), &
                                        rqvblten(:, :), rqvcuten(:, :), rqvmpten(:, :), &
                                        rqcblten(:, :), rncblten(:, :), rqccuten(:, :), rqcmpten(:, :), rncmpten(:, :), &
                                        rqrmpten(:, :), rnrmpten(:, :), &
                                        rqiblten(:, :), rniblten(:, :), rqicuten(:, :), rqimpten(:, :), rnimpten(:, :), &
                                        rqsblten(:, :), rqsmpten(:, :), &
                                        rqgmpten(:, :), rngmpten(:, :), rvolgmpten(:, :), &
                                        rozblten(:, :), &
                                        rnwfablten(:, :), rnwfampten(:, :), rnifablten(:, :), rnifampten(:, :), rnbcablten(:, :)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        integer :: i, k

        ! Zero out tendencies at the beginning of each timestep.

        !$acc data copy(dudt, dvdt, dtdt, rublten, rucuten, rvblten, rvcuten, &
        !$acc           rthblten, rthcuten, rthmpten, rthratenlw, rthratensw, rqvblten, rqvcuten, &
        !$acc           rqvmpten, rqcblten, rncblten, rqccuten, rqcmpten, rncmpten, rqrmpten, &
        !$acc           rnrmpten, rqiblten, rniblten, rqicuten, rqimpten, rnimpten, rqsblten, &
        !$acc           rqsmpten, rqgmpten, rngmpten, rvolgmpten, rozblten, rnwfablten, rnwfampten, &
        !$acc           rnifablten, rnifampten, rnbcablten)
        !$acc parallel loop collapse(2) default(present)
        do k = 1, size(dudt, 2)
            do i = 1, size(dudt, 1)
                ! Tendencies for feeding back to CAM-SIMA.
                dudt(i, k) = 0.0_kind_phys
                dvdt(i, k) = 0.0_kind_phys
                dtdt(i, k) = 0.0_kind_phys

                ! Tendencies collected from MMM physics schemes.
                rublten(i, k) = 0.0_kind_phys
                rucuten(i, k) = 0.0_kind_phys
                rvblten(i, k) = 0.0_kind_phys
                rvcuten(i, k) = 0.0_kind_phys

                rthblten(i, k) = 0.0_kind_phys
                rthcuten(i, k) = 0.0_kind_phys
                rthmpten(i, k) = 0.0_kind_phys
                rthratenlw(i, k) = 0.0_kind_phys
                rthratensw(i, k) = 0.0_kind_phys

                rqvblten(i, k) = 0.0_kind_phys
                rqvcuten(i, k) = 0.0_kind_phys
                rqvmpten(i, k) = 0.0_kind_phys

                rqcblten(i, k) = 0.0_kind_phys
                rncblten(i, k) = 0.0_kind_phys
                rqccuten(i, k) = 0.0_kind_phys
                rqcmpten(i, k) = 0.0_kind_phys
                rncmpten(i, k) = 0.0_kind_phys

                rqrmpten(i, k) = 0.0_kind_phys
                rnrmpten(i, k) = 0.0_kind_phys

                rqiblten(i, k) = 0.0_kind_phys
                rniblten(i, k) = 0.0_kind_phys
                rqicuten(i, k) = 0.0_kind_phys
                rqimpten(i, k) = 0.0_kind_phys
                rnimpten(i, k) = 0.0_kind_phys

                rqsblten(i, k) = 0.0_kind_phys
                rqsmpten(i, k) = 0.0_kind_phys

                rqgmpten(i, k) = 0.0_kind_phys
                rngmpten(i, k) = 0.0_kind_phys
                rvolgmpten(i, k) = 0.0_kind_phys

                rozblten(i, k) = 0.0_kind_phys

                rnwfablten(i, k) = 0.0_kind_phys
                rnwfampten(i, k) = 0.0_kind_phys
                rnifablten(i, k) = 0.0_kind_phys
                rnifampten(i, k) = 0.0_kind_phys
                rnbcablten(i, k) = 0.0_kind_phys
            end do
        end do
        !$acc end data

        errmsg = ''
        errflg = 0
    end subroutine mmm_physics_accumulate_tendencies_timestep_init

    !> \section arg_table_mmm_physics_accumulate_tendencies_run Argument Table
    !! \htmlinclude mmm_physics_accumulate_tendencies_run.html
    subroutine mmm_physics_accumulate_tendencies_run( &
            index_o3, index_nwfa, index_nifa, index_nbca, index_volg, &
            dt, exner, &
            dudt, dvdt, dtdt, &
            theta, qv, qc, qr, qi, qs, qg, &
            constituents, &
            nc, nr, ni, ng, &
            rublten, rucuten, rvblten, rvcuten, &
            rthblten, rthcuten, rthmpten, rthratenlw, rthratensw, &
            rqvblten, rqvcuten, rqvmpten, &
            rqcblten, rncblten, rqccuten, rqcmpten, rncmpten, &
            rqrmpten, rnrmpten, &
            rqiblten, rniblten, rqicuten, rqimpten, rnimpten, &
            rqsblten, rqsmpten, &
            rqgmpten, rngmpten, rvolgmpten, &
            rozblten, &
            rnwfablten, rnwfampten, rnifablten, rnifampten, rnbcablten, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys

        integer, intent(in) :: index_o3
        integer, intent(in) :: index_nwfa, index_nifa, index_nbca, index_volg
        real(kind_phys), intent(in) :: dt, exner(:, :)
        real(kind_phys), intent(inout) :: dudt(:, :), dvdt(:, :), dtdt(:, :), &
                                          theta(:, :), qv(:, :), qc(:, :), qr(:, :), qi(:, :), qs(:, :), qg(:, :), &
                                          constituents(:, :, :), &
                                          nc(:, :), nr(:, :), ni(:, :), ng(:, :), &
                                          rublten(:, :), rucuten(:, :), rvblten(:, :), rvcuten(:, :), &
                                          rthblten(:, :), rthcuten(:, :), rthmpten(:, :), rthratenlw(:, :), rthratensw(:, :), &
                                          rqvblten(:, :), rqvcuten(:, :), rqvmpten(:, :), &
                                          rqcblten(:, :), rncblten(:, :), rqccuten(:, :), rqcmpten(:, :), rncmpten(:, :), &
                                          rqrmpten(:, :), rnrmpten(:, :), &
                                          rqiblten(:, :), rniblten(:, :), rqicuten(:, :), rqimpten(:, :), rnimpten(:, :), &
                                          rqsblten(:, :), rqsmpten(:, :), &
                                          rqgmpten(:, :), rngmpten(:, :), rvolgmpten(:, :), &
                                          rozblten(:, :), &
                                          rnwfablten(:, :), rnwfampten(:, :), rnifablten(:, :), rnifampten(:, :), rnbcablten(:, :)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        integer :: i, k

        !$acc data copyin(exner) &
        !$acc      copy(dudt, dvdt, dtdt, theta, qv, qc, qr, &
        !$acc           qi, qs, qg, constituents, nc, nr, ni, &
        !$acc           ng, rublten, rucuten, rvblten, rvcuten, rthblten, rthcuten, &
        !$acc           rthmpten, rthratenlw, rthratensw, rqvblten, rqvcuten, rqvmpten, rqcblten, &
        !$acc           rncblten, rqccuten, rqcmpten, rncmpten, rqrmpten, rnrmpten, rqiblten, &
        !$acc           rniblten, rqicuten, rqimpten, rnimpten, rqsblten, rqsmpten, rqgmpten, &
        !$acc           rngmpten, rvolgmpten, rozblten, rnwfablten, rnwfampten, rnifablten, rnifampten, &
        !$acc           rnbcablten)
        !$acc parallel loop collapse(2) default(present)
        do k = 1, size(dudt, 2)
            do i = 1, size(dudt, 1)
                ! Accumulate the states and tendencies for feeding back to CAM-SIMA.
                dudt(i, k) = dudt(i, k) + (rublten(i, k) + rucuten(i, k))
                dvdt(i, k) = dvdt(i, k) + (rvblten(i, k) + rvcuten(i, k))
                dtdt(i, k) = dtdt(i, k) + (rthblten(i, k) + rthcuten(i, k) + rthmpten(i, k) + &
                                           rthratenlw(i, k) + rthratensw(i, k)) * exner(i, k)

                theta(i, k) = theta(i, k) + (rthblten(i, k) + rthcuten(i, k) + rthmpten(i, k) + &
                                             rthratenlw(i, k) + rthratensw(i, k)) * dt
                qv(i, k) = qv(i, k) + (rqvblten(i, k) + rqvcuten(i, k) + rqvmpten(i, k)) * dt
                qc(i, k) = qc(i, k) + (rqcblten(i, k) + rqccuten(i, k) + rqcmpten(i, k)) * dt
                qr(i, k) = qr(i, k) + rqrmpten(i, k) * dt
                qi(i, k) = qi(i, k) + (rqiblten(i, k) + rqicuten(i, k) + rqimpten(i, k)) * dt
                qs(i, k) = qs(i, k) + (rqsblten(i, k) + rqsmpten(i, k)) * dt
                qg(i, k) = qg(i, k) + rqgmpten(i, k) * dt

                ! When using prescribed ozone, the ozone state will be overwritten on every timestep,
                ! so the values will only apply to the schemes after this one in the suite.
                constituents(i, k, index_o3) = constituents(i, k, index_o3) + rozblten(i, k) * dt

                nc(i, k) = nc(i, k) + (rncblten(i, k) + rncmpten(i, k)) * dt
                nr(i, k) = nr(i, k) + rnrmpten(i, k) * dt
                ni(i, k) = ni(i, k) + (rniblten(i, k) + rnimpten(i, k)) * dt
                ng(i, k) = ng(i, k) + rngmpten(i, k) * dt
                constituents(i, k, index_nwfa) = constituents(i, k, index_nwfa) + (rnwfablten(i, k) + rnwfampten(i, k)) * dt
                constituents(i, k, index_nifa) = constituents(i, k, index_nifa) + (rnifablten(i, k) + rnifampten(i, k)) * dt
                constituents(i, k, index_nbca) = constituents(i, k, index_nbca) + rnbcablten(i, k) * dt

                constituents(i, k, index_volg) = constituents(i, k, index_volg) + rvolgmpten(i, k) * dt

                ! After accumulating, zero out the tendencies collected from MMM physics schemes to make
                ! this subroutine idempotent, preventing repeated application of the same tendencies.
                rublten(i, k) = 0.0_kind_phys
                rucuten(i, k) = 0.0_kind_phys
                rvblten(i, k) = 0.0_kind_phys
                rvcuten(i, k) = 0.0_kind_phys

                rthblten(i, k) = 0.0_kind_phys
                rthcuten(i, k) = 0.0_kind_phys
                rthmpten(i, k) = 0.0_kind_phys
                rthratenlw(i, k) = 0.0_kind_phys
                rthratensw(i, k) = 0.0_kind_phys

                rqvblten(i, k) = 0.0_kind_phys
                rqvcuten(i, k) = 0.0_kind_phys
                rqvmpten(i, k) = 0.0_kind_phys

                rqcblten(i, k) = 0.0_kind_phys
                rncblten(i, k) = 0.0_kind_phys
                rqccuten(i, k) = 0.0_kind_phys
                rqcmpten(i, k) = 0.0_kind_phys
                rncmpten(i, k) = 0.0_kind_phys

                rqrmpten(i, k) = 0.0_kind_phys
                rnrmpten(i, k) = 0.0_kind_phys

                rqiblten(i, k) = 0.0_kind_phys
                rniblten(i, k) = 0.0_kind_phys
                rqicuten(i, k) = 0.0_kind_phys
                rqimpten(i, k) = 0.0_kind_phys
                rnimpten(i, k) = 0.0_kind_phys

                rqsblten(i, k) = 0.0_kind_phys
                rqsmpten(i, k) = 0.0_kind_phys

                rqgmpten(i, k) = 0.0_kind_phys
                rngmpten(i, k) = 0.0_kind_phys
                rvolgmpten(i, k) = 0.0_kind_phys

                rozblten(i, k) = 0.0_kind_phys

                rnwfablten(i, k) = 0.0_kind_phys
                rnwfampten(i, k) = 0.0_kind_phys
                rnifablten(i, k) = 0.0_kind_phys
                rnifampten(i, k) = 0.0_kind_phys
                rnbcablten(i, k) = 0.0_kind_phys
            end do
        end do
        !$acc end data

        errmsg = ''
        errflg = 0
    end subroutine mmm_physics_accumulate_tendencies_run

    !> \section arg_table_mmm_physics_persist_states_init Argument Table
    !! \htmlinclude mmm_physics_persist_states_init.html
    pure subroutine mmm_physics_persist_states_init( &
            theta_prev, qv_prev, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys

        real(kind_phys), intent(out) :: theta_prev(:, :), qv_prev(:, :)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        ! For remembering the model states from the previous timestep. They must be allocated at model initialization
        ! because they need to persist across timesteps.
        theta_prev(:, :) = 0.0_kind_phys
        qv_prev(:, :) = 0.0_kind_phys

        errmsg = ''
        errflg = 0
    end subroutine mmm_physics_persist_states_init

    !> \section arg_table_mmm_physics_persist_states_timestep_final Argument Table
    !! \htmlinclude mmm_physics_persist_states_timestep_final.html
    subroutine mmm_physics_persist_states_timestep_final( &
            theta_curr, theta_prev, qv_curr, qv_prev, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys

        real(kind_phys), intent(in) :: theta_curr(:, :), qv_curr(:, :)
        real(kind_phys), intent(out) :: theta_prev(:, :), qv_prev(:, :)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        integer :: i, k

        ! Remember the model states at this timestep. When the next timestep comes, they will become
        ! the model states from the previous one.
        !$acc parallel loop collapse(2) copyin(theta_curr, qv_curr) copy(theta_prev, qv_prev)
        do k = 1, size(theta_prev, 2)
            do i = 1, size(theta_prev, 1)
                theta_prev(i, k) = theta_curr(i, k)
                qv_prev(i, k) = qv_curr(i, k)
            end do
        end do

        errmsg = ''
        errflg = 0
    end subroutine mmm_physics_persist_states_timestep_final

    !> \section arg_table_mmm_physics_to_coupler_run Argument Table
    !! \htmlinclude mmm_physics_to_coupler_run.html
    subroutine mmm_physics_to_coupler_run( &
            dt, &
            re_ice, re_snow, &
            zprecc, prcp, snow, graupel, &
            dei, des, &
            prec_dp, snow_dp, prec_sh, snow_sh, prec_str, snow_str, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys

        real(kind_phys), intent(in) :: dt, &
                                       re_ice(:, :), re_snow(:, :), &
                                       zprecc(:), prcp(:), snow(:), graupel(:)
        real(kind_phys), intent(out) :: dei(:, :), des(:, :), &
                                        prec_dp(:), snow_dp(:), prec_sh(:), snow_sh(:), prec_str(:), snow_str(:)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        integer :: i, k

        !$acc data copyin(re_ice, re_snow, zprecc, prcp, snow, graupel) &
        !$acc      copy(dei, des, prec_dp, snow_dp, prec_sh, snow_sh, prec_str, snow_str)
        !$acc parallel loop collapse(2) default(present)
        do k = 1, size(dei, 2)
            do i = 1, size(dei, 1)
                dei(i, k) = re_ice(i, k) * 2.0_kind_phys
                des(i, k) = re_snow(i, k) * 2.0_kind_phys
            end do
        end do

        !$acc parallel loop default(present)
        do i = 1, size(prec_dp)
            prec_dp(i) = zprecc(i) / dt
            snow_dp(i) = 0.0_kind_phys
            prec_sh(i) = 0.0_kind_phys
            snow_sh(i) = 0.0_kind_phys
            prec_str(i) = prcp(i) / dt ! `prcp` is equivalent to the `rainncv` variable in MPAS and WRF.
            snow_str(i) = (snow(i) + graupel(i)) / dt ! `snow` is equivalent to the `snowncv` variable in MPAS and WRF,
                                                      ! and it already includes cloud ice.
        end do
        !$acc end data

        errmsg = ''
        errflg = 0
    end subroutine mmm_physics_to_coupler_run

    !> \section arg_table_compute_characteristic_grid_length_scale_init Argument Table
    !! \htmlinclude compute_characteristic_grid_length_scale_init.html
    pure subroutine compute_characteristic_grid_length_scale_init( &
            omega, rearth, &
            dx, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys

        real(kind_phys), intent(in) :: omega(:), rearth
        real(kind_phys), intent(out) :: dx(:)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        ! Grid sizes do not change with time. Set them just once at model initialization for better performance.

        ! Compute grid sizes in meters. This is trivial for models with regular grids like WRF,
        ! but not so straightforward for models with unstructured grids like CAM-SIMA. Here, the square root of cell area is used.
        dx(:) = sqrt(omega(:) * (rearth ** 2))

        errmsg = ''
        errflg = 0
    end subroutine compute_characteristic_grid_length_scale_init

    !> \section arg_table_compute_hydrostatic_upward_air_velocity_at_interface_run Argument Table
    !! \htmlinclude compute_hydrostatic_upward_air_velocity_at_interface_run.html
    subroutine compute_hydrostatic_upward_air_velocity_at_interface_run( &
            gravit, omega, rho, &
            wint, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys

        real(kind_phys), intent(in) :: gravit, omega(:, :), rho(:, :)
        real(kind_phys), intent(out) :: wint(:, :)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        integer :: i, k, nlay

        nlay = size(omega, 2)

        ! Upward air velocity at interface: the mean of the hydrostatic upward air velocity
        ! (-omega / (rho * gravit)) of the layers above and below. Values at upper and lower
        ! boundaries are assumed to be zero.
        !$acc parallel loop collapse(2) copyin(omega, rho) copy(wint)
        do k = 1, size(wint, 2)
            do i = 1, size(wint, 1)
                if (k == 1 .or. k > nlay) then
                    wint(i, k) = 0.0_kind_phys
                else
                    wint(i, k) = 0.5_kind_phys * ((-omega(i, k - 1) / (rho(i, k - 1) * gravit)) + &
                                                  (-omega(i, k) / (rho(i, k) * gravit)))
                end if
            end do
        end do

        errmsg = ''
        errflg = 0
    end subroutine compute_hydrostatic_upward_air_velocity_at_interface_run

    !> \section arg_table_compute_hydrostatic_upward_air_velocity_run Argument Table
    !! \htmlinclude compute_hydrostatic_upward_air_velocity_run.html
    subroutine compute_hydrostatic_upward_air_velocity_run( &
            gravit, omega, rho, &
            wmid, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys

        real(kind_phys), intent(in) :: gravit, omega(:, :), rho(:, :)
        real(kind_phys), intent(out) :: wmid(:, :)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        integer :: i, k

        ! Compute upward air velocity by hydrostatic equation.
        !$acc parallel loop collapse(2) copyin(omega, rho) copy(wmid)
        do k = 1, size(wmid, 2)
            do i = 1, size(wmid, 1)
                wmid(i, k) = -omega(i, k) / (rho(i, k) * gravit)
            end do
        end do

        errmsg = ''
        errflg = 0
    end subroutine compute_hydrostatic_upward_air_velocity_run

    !> \section arg_table_geopotential_height_wrt_sfc_at_interface_to_msl_run Argument Table
    !! \htmlinclude geopotential_height_wrt_sfc_at_interface_to_msl_run.html
    subroutine geopotential_height_wrt_sfc_at_interface_to_msl_run( &
            ncol, &
            gravit, phis, zisfc, &
            zimsl, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys

        integer, intent(in) :: ncol
        real(kind_phys), intent(in) :: gravit, phis(:), zisfc(:, :)
        real(kind_phys), intent(out) :: zimsl(:, :)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        integer :: i, k

        ! Convert geopotential height wrt surface at interface to geopotential height wrt mean sea level at interface,
        ! in accordance with its normal definition.
        !$acc parallel loop collapse(2) copyin(phis, zisfc) copy(zimsl)
        do k = 1, size(zimsl, 2)
            do i = 1, ncol
                zimsl(i, k) = phis(i) / gravit + zisfc(i, k)
            end do
        end do

        errmsg = ''
        errflg = 0
    end subroutine geopotential_height_wrt_sfc_at_interface_to_msl_run

    !> \section arg_table_geopotential_height_wrt_sfc_to_msl_run Argument Table
    !! \htmlinclude geopotential_height_wrt_sfc_to_msl_run.html
    subroutine geopotential_height_wrt_sfc_to_msl_run( &
            ncol, &
            gravit, phis, zmsfc, &
            zmmsl, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys

        integer, intent(in) :: ncol
        real(kind_phys), intent(in) :: gravit, phis(:), zmsfc(:, :)
        real(kind_phys), intent(out) :: zmmsl(:, :)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        integer :: i, k

        ! Convert geopotential height wrt surface to geopotential height wrt mean sea level, in accordance with
        ! its normal definition.
        !$acc parallel loop collapse(2) copyin(phis, zmsfc) copy(zmmsl)
        do k = 1, size(zmmsl, 2)
            do i = 1, ncol
                zmmsl(i, k) = phis(i) / gravit + zmsfc(i, k)
            end do
        end do

        errmsg = ''
        errflg = 0
    end subroutine geopotential_height_wrt_sfc_to_msl_run

    !> \section arg_table_lw_heating_rate_to_air_potential_temperature_tendency_run Argument Table
    !! \htmlinclude lw_heating_rate_to_air_potential_temperature_tendency_run.html
    subroutine lw_heating_rate_to_air_potential_temperature_tendency_run( &
            cpairv, exner, lw_heating_rate, &
            rthratenlw, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys

        real(kind_phys), intent(in) :: cpairv(:, :), exner(:, :), lw_heating_rate(:, :)
        real(kind_phys), intent(inout) :: rthratenlw(:, :)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        integer :: i, k

        !$acc parallel loop collapse(2) copyin(cpairv, exner, lw_heating_rate) copy(rthratenlw)
        do k = 1, size(rthratenlw, 2)
            do i = 1, size(rthratenlw, 1)
                rthratenlw(i, k) = rthratenlw(i, k) + lw_heating_rate(i, k) / cpairv(i, k) / exner(i, k)
            end do
        end do

        errmsg = ''
        errflg = 0
    end subroutine lw_heating_rate_to_air_potential_temperature_tendency_run

    !> \section arg_table_sw_heating_rate_to_air_potential_temperature_tendency_run Argument Table
    !! \htmlinclude sw_heating_rate_to_air_potential_temperature_tendency_run.html
    subroutine sw_heating_rate_to_air_potential_temperature_tendency_run( &
            cpairv, exner, sw_heating_rate, &
            rthratensw, &
            errmsg, errflg)
        use ccpp_kinds, only: kind_phys

        real(kind_phys), intent(in) :: cpairv(:, :), exner(:, :), sw_heating_rate(:, :)
        real(kind_phys), intent(inout) :: rthratensw(:, :)
        character(*), intent(out) :: errmsg
        integer, intent(out) :: errflg

        integer :: i, k

        !$acc parallel loop collapse(2) copyin(cpairv, exner, sw_heating_rate) copy(rthratensw)
        do k = 1, size(rthratensw, 2)
            do i = 1, size(rthratensw, 1)
                rthratensw(i, k) = rthratensw(i, k) + sw_heating_rate(i, k) / cpairv(i, k) / exner(i, k)
            end do
        end do

        errmsg = ''
        errflg = 0
    end subroutine sw_heating_rate_to_air_potential_temperature_tendency_run
end module mmm_physics_compat
