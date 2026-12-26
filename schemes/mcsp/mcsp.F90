! Mesoscale coherent structure parameterization (MCSP)
!
! MCSP redistributes the deep convective heating and moistening vertically with
! a prescribed vertical structure to represent the effect of mesoscale organization
! (top-heavy stratiform heating), and can also add momentum tendencies, although
! that capability has not been extensively tested.
! Only the column mean deep convective tendencies are used, and any kinetic energy
! source from the momentum tendencies is compensated in dry static energy,
! so the scheme conserves column total energy and water by construction.
!
! References:
!   Moncrieff, M. W., & Liu, C. (2006). Representing convective organization in
!     prediction models by a hybrid strategy. J. Atmos. Sci., 63, 3404-3420.
!     https://doi.org/10.1175/JAS3812.1
!   Moncrieff, M. W., C. Liu, and P. Bogenschutz (2017). Simulation, Modeling,
!     and Dynamically Based Parameterization of Organized Tropical Convection
!     for Global Climate Models. J. Atmos. Sci., 74, 1363-1380.
!     https://doi.org/10.1175/JAS-D-16-0166.1
!   Moncrieff, M. W. (2019). Toward a Dynamical Foundation for Organized Convection
!     Parameterization in GCMs. Geophys. Res. Lett., 46, 14103-14108.
!     https://doi.org/10.1029/2019GL085316
!   Chen, C.-C., Richter, J. H., Liu, C., Moncrieff, M. W., Tang, Q., Lin, W.,
!     et al. (2021). Effects of organized convection parameterization on the MJO
!     and precipitation in E3SMv1. Part I: Mesoscale heating. J. Adv.
!     Model. Earth Syst., 13, e2020MS002401. https://doi.org/10.1029/2020MS002401
!
! Original CAM implementation by Jack Chen (NCAR), ported from E3SM.
module mcsp

  use ccpp_kinds, only: kind_phys
  use atmos_phys_interp_utils, only: vertinterp_column

  implicit none
  private

  public :: mcsp_init
  public :: mcsp_run

  ! Namelist parameters, set in mcsp_init
  real(kind_phys) :: heat_coeff        ! heating coefficient [1]
  real(kind_phys) :: moisture_coeff    ! moistening coefficient [1]
  real(kind_phys) :: uwind_coeff       ! zonal wind coefficient [m s-2]
  real(kind_phys) :: vwind_coeff       ! meridional wind coefficient [m s-2]
  real(kind_phys) :: storm_speed_pref  ! reference pressure of the storm-level zonal wind [Pa]
  real(kind_phys) :: conv_depth_min    ! minimum pressure depth of deep convection for activation [Pa]
  real(kind_phys) :: shear_min         ! minimum low-level zonal wind shear magnitude for activation [m s-1]
  !$acc declare create(heat_coeff, moisture_coeff, uwind_coeff, vwind_coeff, storm_speed_pref, &
  !$acc                conv_depth_min, shear_min)

  ! Shear diagnostic value where the reference pressure level is below the surface
  real(kind_phys), parameter :: shear_undefined = -999._kind_phys

  ! Upper bound on the shear magnitude for activation:
  real(kind_phys), parameter :: shear_max = 500._kind_phys

contains

!> \section arg_table_mcsp_init Argument Table
!! \htmlinclude mcsp_init.html
  subroutine mcsp_init(amIRoot, iulog, &
                       mcsp_heat_coeff, mcsp_moisture_coeff, mcsp_uwind_coeff, mcsp_vwind_coeff, &
                       mcsp_storm_speed_pref, mcsp_conv_depth_min, mcsp_shear_min, &
                       errmsg, errflg)

    logical,            intent(in)  :: amIRoot
    integer,            intent(in)  :: iulog
    real(kind_phys),    intent(in)  :: mcsp_heat_coeff        ! heating coefficient [1]
    real(kind_phys),    intent(in)  :: mcsp_moisture_coeff    ! moistening coefficient [1]
    real(kind_phys),    intent(in)  :: mcsp_uwind_coeff       ! zonal wind coefficient [m s-2]
    real(kind_phys),    intent(in)  :: mcsp_vwind_coeff       ! meridional wind coefficient [m s-2]
    real(kind_phys),    intent(in)  :: mcsp_storm_speed_pref  ! reference pressure of the storm-level zonal wind [Pa]
    real(kind_phys),    intent(in)  :: mcsp_conv_depth_min    ! minimum pressure depth of deep convection [Pa]
    real(kind_phys),    intent(in)  :: mcsp_shear_min         ! minimum low-level zonal wind shear magnitude [m s-1]
    character(len=*),   intent(out) :: errmsg
    integer,            intent(out) :: errflg

    errmsg = ''
    errflg = 0

    heat_coeff       = mcsp_heat_coeff
    moisture_coeff   = mcsp_moisture_coeff
    uwind_coeff      = mcsp_uwind_coeff
    vwind_coeff      = mcsp_vwind_coeff
    storm_speed_pref = mcsp_storm_speed_pref
    conv_depth_min   = mcsp_conv_depth_min
    shear_min        = mcsp_shear_min

    !$acc update device(heat_coeff, moisture_coeff, uwind_coeff, vwind_coeff, storm_speed_pref, &
    !$acc               conv_depth_min, shear_min)

    if (amIRoot) then
       write(iulog,*) 'mcsp_init: mcsp_heat_coeff       = ', heat_coeff
       write(iulog,*) 'mcsp_init: mcsp_moisture_coeff   = ', moisture_coeff
       write(iulog,*) 'mcsp_init: mcsp_uwind_coeff      = ', uwind_coeff
       write(iulog,*) 'mcsp_init: mcsp_vwind_coeff      = ', vwind_coeff
       write(iulog,*) 'mcsp_init: mcsp_storm_speed_pref = ', storm_speed_pref
       write(iulog,*) 'mcsp_init: mcsp_conv_depth_min   = ', conv_depth_min
       write(iulog,*) 'mcsp_init: mcsp_shear_min        = ', shear_min

       ! a negative coefficient deactivates the corresponding tendency, like zero
       if (heat_coeff < 0._kind_phys) then
          write(iulog,*) 'mcsp_init: WARNING: mcsp_heat_coeff is negative; the MCSP temperature tendency is turned off'
       end if
       if (moisture_coeff < 0._kind_phys) then
          write(iulog,*) 'mcsp_init: WARNING: mcsp_moisture_coeff is negative; the MCSP water vapor tendency is turned off'
       end if
       if (uwind_coeff < 0._kind_phys) then
          write(iulog,*) 'mcsp_init: WARNING: mcsp_uwind_coeff is negative; the MCSP eastward wind tendency is turned off'
       end if
       if (vwind_coeff < 0._kind_phys) then
          write(iulog,*) 'mcsp_init: WARNING: mcsp_vwind_coeff is negative; the MCSP northward wind tendency is turned off'
       end if
    end if

  end subroutine mcsp_init

!> \section arg_table_mcsp_run Argument Table
!! \htmlinclude mcsp_run.html
  subroutine mcsp_run(ncol, pver, cpair, pi, dt, jctop, &
                      pmid, ps, pdel, u, v, &
                      ttend_dp, qtend_dp, &
                      ptend_s, ptend_q, ptend_u, ptend_v, &
                      mcsp_dt_out, mcsp_dq_out, mcsp_du_out, mcsp_dv_out, &
                      mcsp_freq, mcsp_shear, conv_depth, mcsp_dt_max, &
                      scheme_name, errmsg, errflg)

    ! Arguments
    integer,            intent(in)  :: ncol              ! number of atmospheric columns
    integer,            intent(in)  :: pver              ! number of vertical layers
    real(kind_phys),    intent(in)  :: cpair             ! specific heat of dry air at constant pressure [J kg-1 K-1]
    real(kind_phys),    intent(in)  :: pi                ! pi [1]
    real(kind_phys),    intent(in)  :: dt                ! physics time step [s]
    integer,            intent(in)  :: jctop(:)          ! vertical index at top of deep convection, pver where none [index]
    real(kind_phys),    intent(in)  :: pmid(:,:)         ! mid-point pressure [Pa]
    real(kind_phys),    intent(in)  :: ps(:)             ! surface pressure [Pa]
    real(kind_phys),    intent(in)  :: pdel(:,:)         ! pressure thickness [Pa]
    real(kind_phys),    intent(in)  :: u(:,:)            ! zonal wind [m s-1]
    real(kind_phys),    intent(in)  :: v(:,:)            ! meridional wind [m s-1]
    real(kind_phys),    intent(in)  :: ttend_dp(:,:)     ! core deep convective temperature tendency [K s-1]
    real(kind_phys),    intent(in)  :: qtend_dp(:,:)     ! core deep convective water vapor tendency [kg kg-1 s-1]
    real(kind_phys),    intent(out) :: ptend_s(:,:)      ! dry static energy tendency [J kg-1 s-1]
    real(kind_phys),    intent(out) :: ptend_q(:,:)      ! water vapor tendency [kg kg-1 s-1]
    real(kind_phys),    intent(out) :: ptend_u(:,:)      ! zonal wind tendency [m s-2]
    real(kind_phys),    intent(out) :: ptend_v(:,:)      ! meridional wind tendency [m s-2]
    real(kind_phys),    intent(out) :: mcsp_dt_out(:,:)  ! diagnostic temperature tendency [K s-1]
    real(kind_phys),    intent(out) :: mcsp_dq_out(:,:)  ! diagnostic water vapor tendency [kg kg-1 s-1]
    real(kind_phys),    intent(out) :: mcsp_du_out(:,:)  ! diagnostic zonal wind tendency [m s-2]
    real(kind_phys),    intent(out) :: mcsp_dv_out(:,:)  ! diagnostic meridional wind tendency [m s-2]
    real(kind_phys),    intent(out) :: mcsp_freq(:)      ! 1 where MCSP contributed a tendency, else 0 [1]
    real(kind_phys),    intent(out) :: mcsp_shear(:)     ! low-level zonal wind shear [m s-1]
    real(kind_phys),    intent(out) :: conv_depth(:)     ! pressure depth of deep convection [Pa]
    real(kind_phys),    intent(out) :: mcsp_dt_max(:)    ! heating amplitude, column mean deep heating times coefficient [K s-1]
    character(len=40),  intent(out) :: scheme_name       ! scheme name for the energy check
    character(len=*),   intent(out) :: errmsg
    integer,            intent(out) :: errflg

    ! Local variables
    integer  :: i, k
    integer  :: badcol         ! first column with jctop out of range, ncol+1 if none
    integer  :: not_bracketed  ! 1 if the storm level is not bracketed in some column

    real(kind_phys) :: tend_k        ! kinetic energy tendency [J kg-1 s-1]
    real(kind_phys) :: pdepth_mid_k  ! pressure depth from the surface to layer k [Pa]
    real(kind_phys) :: sin_struct    ! vertical structure of the heating/moistening tendencies [1]
    real(kind_phys) :: cos_struct    ! vertical structure of the momentum tendencies [1]

    real(kind_phys) :: avg_tend_s    ! mass weighted column average deep convective DSE tendency
    real(kind_phys) :: avg_tend_q    ! mass weighted column average deep convective qv tendency
    real(kind_phys) :: pdel_sum      ! pressure thickness of the convective column
    real(kind_phys) :: shear         ! low-level zonal wind shear of the column [m s-1]
    real(kind_phys) :: cdepth        ! pressure depth of deep convection of the column [Pa]

    real(kind_phys) :: tend_s        ! MCSP DSE tendency at (i,k) before the energy fixer
    real(kind_phys) :: tend_q        ! MCSP qv tendency at (i,k) before the mass fixer
    real(kind_phys) :: tend_u        ! MCSP zonal wind tendency at (i,k)
    real(kind_phys) :: tend_v        ! MCSP meridional wind tendency at (i,k)
    real(kind_phys) :: dt_out        ! DSE tendency after the energy fixer at (i,k)
    real(kind_phys) :: dq_out        ! qv tendency after the mass fixer at (i,k)

    ! mass weighted column average MCSP DSE plus kinetic energy tendency,
    ! subtracted uniformly from the DSE tendency for total energy conservation
    real(kind_phys) :: mcsp_avg_tend_s
    real(kind_phys) :: mcsp_avg_tend_q    ! mass weighted column average MCSP qv tendency

    real(kind_phys) :: mcsp_tend_s(ncol,pver)  ! MCSP DSE tendency before the energy fixer
    real(kind_phys) :: mcsp_tend_q(ncol,pver)  ! MCSP qv tendency before the mass fixer
    real(kind_phys) :: avg_s(ncol)             ! mcsp_avg_tend_s per column
    real(kind_phys) :: avg_q(ncol)             ! mcsp_avg_tend_q per column
    real(kind_phys) :: storm_u(ncol)           ! zonal wind at the storm reference pressure level [m s-1]

    logical :: bracketed   ! storm level bracketed by the column's levels
    logical :: do_mcsp_t   ! compute the temperature tendency
    logical :: do_mcsp_q   ! compute the water vapor tendency
    logical :: do_mcsp_u   ! compute the zonal wind tendency
    logical :: do_mcsp_v   ! compute the meridional wind tendency

    errmsg = ''
    errflg = 0
    scheme_name = 'mcsp'

    !----------------------------------------------------------------------------
    ! initialize variables

    do_mcsp_t = heat_coeff > 0._kind_phys
    do_mcsp_q = moisture_coeff > 0._kind_phys
    do_mcsp_u = uwind_coeff > 0._kind_phys
    do_mcsp_v = vwind_coeff > 0._kind_phys

    ! GPU: column kernels, levels in the former order in each column; the
    ! per-column sums and tendencies are scalars (each array element is
    ! stored once). The MCSP u/v tendencies go straight to mcsp_du_out and
    ! mcsp_dv_out (the former mcsp_tend_u/v). Errors are found on the device
    ! (reductions) and reported on the host. The data clauses copy only what
    ! is not already on the device.
    !$acc data copyin(jctop, pmid, ps, pdel, u, v, ttend_dp, qtend_dp) &
    !$acc      copyout(ptend_s, ptend_q, ptend_u, ptend_v, mcsp_dt_out, mcsp_dq_out, &
    !$acc              mcsp_du_out, mcsp_dv_out, mcsp_freq, mcsp_shear, conv_depth, mcsp_dt_max) &
    !$acc      create(mcsp_tend_s, mcsp_tend_q, avg_s, avg_q, storm_u)

    !$acc parallel loop gang vector collapse(2) default(present)
    do k = 1, pver
       do i = 1, ncol
          ptend_s(i,k) = 0._kind_phys
          ptend_q(i,k) = 0._kind_phys
          ptend_u(i,k) = 0._kind_phys
          ptend_v(i,k) = 0._kind_phys
          mcsp_tend_s(i,k) = 0._kind_phys
          mcsp_tend_q(i,k) = 0._kind_phys
          mcsp_dt_out(i,k) = 0._kind_phys
          mcsp_dq_out(i,k) = 0._kind_phys
          mcsp_du_out(i,k) = 0._kind_phys
          mcsp_dv_out(i,k) = 0._kind_phys
       end do
    end do

    badcol = ncol + 1
    !$acc parallel loop gang vector default(present) reduction(min:badcol)
    do i = 1, ncol
       avg_s(i) = 0._kind_phys
       avg_q(i) = 0._kind_phys
       mcsp_shear(i)  = 0._kind_phys
       conv_depth(i)  = 0._kind_phys
       mcsp_dt_max(i) = 0._kind_phys
       mcsp_freq(i)   = 0._kind_phys
       if (jctop(i) < 1 .or. jctop(i) > pver) badcol = min(badcol, i)
    end do

    if (badcol <= ncol) then
       !$acc update self(jctop)
       errflg = 1
       write(errmsg, '(a,i0,a,i0)') 'mcsp_run: deep convective top index out of range in column ', &
            badcol, ': ', jctop(badcol)
    end if

    if (errflg == 0 .and. (do_mcsp_t .or. do_mcsp_q .or. do_mcsp_u .or. do_mcsp_v)) then

       !----------------------------------------------------------------------------
       ! calculate shear: interpolate wind to pressure level specified by storm_speed_pref

       not_bracketed = 0
       !$acc parallel loop gang vector default(present) private(bracketed) &
       !$acc   reduction(max:not_bracketed)
       do i = 1, ncol
          call vertinterp_column(i, pver, pmid, storm_speed_pref, u, storm_u(i), bracketed)
          if (.not. bracketed) not_bracketed = 1
       end do

       if (not_bracketed /= 0) then
          errflg = 1
          errmsg = 'mcsp_calculate_shear: VERTINTERP: output pressure not bracketed by the input levels'
       end if

    end if

    if (errflg == 0 .and. (do_mcsp_t .or. do_mcsp_q .or. do_mcsp_u .or. do_mcsp_v)) then

       !$acc parallel loop gang vector default(present) &
       !$acc   private(k, tend_k, pdepth_mid_k, sin_struct, cos_struct, avg_tend_s, avg_tend_q, &
       !$acc           pdel_sum, shear, cdepth, tend_s, tend_q, tend_u, tend_v, mcsp_avg_tend_s, &
       !$acc           mcsp_avg_tend_q)
       do i = 1, ncol

          ! calculate low-level shear
          if (pmid(i,pver) > storm_speed_pref) then
             shear = storm_u(i) - u(i,pver)
          else
             shear = shear_undefined
          end if
          mcsp_shear(i) = shear

          !----------------------------------------------------------------------------
          ! calculate mass weighted column average tendencies from deep convection

          avg_tend_s = 0._kind_phys
          avg_tend_q = 0._kind_phys
          pdel_sum   = 0._kind_phys
          if (jctop(i) /= pver) then
             ! integrate pressure and deep convective tendencies over column
             !$acc loop seq
             do k = jctop(i), pver
                avg_tend_s = avg_tend_s + ttend_dp(i,k) * pdel(i,k) * cpair
                avg_tend_q = avg_tend_q + qtend_dp(i,k) * pdel(i,k)
                pdel_sum = pdel_sum + pdel(i,k)
             end do
             ! normalize integrated deep convective tendencies by total mass
             avg_tend_s = avg_tend_s / pdel_sum
             avg_tend_q = avg_tend_q / pdel_sum
             ! calculate diagnostic deep convective depth
             cdepth = ps(i) - pmid(i,jctop(i))
          else
             avg_tend_s = 0._kind_phys
             avg_tend_q = 0._kind_phys
             cdepth = 0._kind_phys
          end if
          conv_depth(i) = cdepth

          !----------------------------------------------------------------------------
          ! Note: To conserve total energy we need to account for the kinetic energy tendency
          ! which we can obtain from the velocity tendencies based on the following:
          !   KE_new = (u_new^2 + v_new^2)/2
          !          = [ (u_old+du)^2 + (v_old+dv)^2 ]/2
          !          = [ ( u_old^2 + 2*u_old*du + du^2 ) + ( v_old^2 + 2*v_old*dv + dv^2 ) ]/2
          !          = ( u_old^2 + v_old^2 )/2 + ( 2*u_old*du + du^2 + 2*v_old*dv + dv^2 )/2
          !          = KE_old + [ 2*u_old*du + du^2 + 2*v_old*dv + dv^2 ] /2

          !----------------------------------------------------------------------------
          ! calculate MCSP tendencies

          mcsp_avg_tend_s = 0._kind_phys
          mcsp_avg_tend_q = 0._kind_phys

          ! check that deep convection produced tendencies over a depth that exceeds the threshold
          if ( cdepth >= conv_depth_min ) then
             ! check that deep convection provided a non-zero column total heating
             if ( avg_tend_s > 0._kind_phys ) then
                ! check that there is sufficient wind shear to justify coherent organization;
                ! the shear_max bound also excludes columns where the shear is undefined
                if ( abs(shear) >= shear_min .and. abs(shear) < shear_max ) then

                   if (do_mcsp_t) mcsp_dt_max(i) = avg_tend_s * heat_coeff / cpair

                   !$acc loop seq
                   do k = jctop(i), pver

                      ! See eq 7-8 of Moncrieff et al. (2017) - also eq (5) of Moncrieff & Liu (2006)
                      pdepth_mid_k = ps(i) - pmid(i,k)

                      ! specify the assumed vertical structure over the convective depth
                      sin_struct = sin(2.0_kind_phys*pi*(pdepth_mid_k/cdepth))
                      cos_struct = cos(pi*(pdepth_mid_k/cdepth))
                      tend_s = 0._kind_phys
                      tend_q = 0._kind_phys
                      tend_u = 0._kind_phys
                      tend_v = 0._kind_phys
                      if (do_mcsp_t) tend_s = -1._kind_phys*heat_coeff * sin_struct
                      if (do_mcsp_q) tend_q = -1._kind_phys*moisture_coeff * sin_struct
                      if (do_mcsp_u) tend_u = uwind_coeff * cos_struct
                      if (do_mcsp_v) tend_v = vwind_coeff * cos_struct

                      ! scale the vertical structure by the deep convective heating/drying tendencies
                      if (do_mcsp_t) tend_s = avg_tend_s * tend_s
                      if (do_mcsp_q) tend_q = avg_tend_q * tend_q

                      mcsp_tend_s(i,k) = tend_s
                      mcsp_tend_q(i,k) = tend_q
                      mcsp_du_out(i,k) = tend_u
                      mcsp_dv_out(i,k) = tend_v

                      ! integrate the DSE/qv tendencies for energy/mass fixer
                      if (do_mcsp_t) mcsp_avg_tend_s = mcsp_avg_tend_s + tend_s * pdel(i,k) / pdel_sum
                      if (do_mcsp_q) mcsp_avg_tend_q = mcsp_avg_tend_q + tend_q * pdel(i,k) / pdel_sum

                      ! integrate the change in kinetic energy (KE) for energy fixer
                      if (do_mcsp_u .or. do_mcsp_v) then
                         tend_k = ( 2.0_kind_phys*tend_u*dt*u(i,k) + tend_u*tend_u*dt*dt &
                                   +2.0_kind_phys*tend_v*dt*v(i,k) + tend_v*tend_v*dt*dt &
                                  )/2.0_kind_phys/dt
                         mcsp_avg_tend_s = mcsp_avg_tend_s + tend_k*pdel(i,k) / pdel_sum
                      end if

                   end do ! k = jctop(i), pver
                end if ! shear threshold
             end if ! avg_tend_s > 0
          end if ! cdepth >= conv_depth_min

          avg_s(i) = mcsp_avg_tend_s
          avg_q(i) = mcsp_avg_tend_q
       end do

    end if

    !----------------------------------------------------------------------------
    ! calculate final output tendencies

    if (errflg == 0) then
       !$acc parallel loop gang vector default(present) private(k, tend_s, tend_q, tend_u, tend_v, &
       !$acc   dt_out, dq_out)
       do i = 1, ncol
          !$acc loop seq
          do k = jctop(i), pver

             tend_s = mcsp_tend_s(i,k)
             tend_q = mcsp_tend_q(i,k)
             tend_u = mcsp_du_out(i,k)
             tend_v = mcsp_dv_out(i,k)

             ! update frequency if MCSP contributes any tendency in the column
             if ( abs(tend_s) > 0._kind_phys .or. abs(tend_q) > 0._kind_phys .or. &
                  abs(tend_u) > 0._kind_phys .or. abs(tend_v) > 0._kind_phys ) then
                mcsp_freq(i) = 1._kind_phys
             end if

             ! subtract mass weighted average tendencies for energy/mass conservation;
             ! mcsp_avg_tend_s includes the kinetic energy source of the momentum tendencies
             dt_out = tend_s - avg_s(i)
             dq_out = tend_q - avg_q(i)
             mcsp_dq_out(i,k) = dq_out

             ! update output tendencies. ptend_s is set unconditionally so the kinetic
             ! energy correction still compensates the momentum tendencies when the
             ! heating part is disabled; it is zero wherever MCSP did not contribute.
             ptend_s(i,k) = dt_out
             if (do_mcsp_q) ptend_q(i,k) = dq_out
             if (do_mcsp_u) ptend_u(i,k) = tend_u
             if (do_mcsp_v) ptend_v(i,k) = tend_v

             ! convert the DSE tendency diagnostic to a temperature tendency
             mcsp_dt_out(i,k) = dt_out/cpair

          end do
       end do
    end if

    !$acc end data

  end subroutine mcsp_run

end module mcsp
