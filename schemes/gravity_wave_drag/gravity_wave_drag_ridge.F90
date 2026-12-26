! This module handles non-stationary gravity waves from orographic sources, and was
! extracted from gw_drag in May 2013,
! and subsequently CCPPized in August 2025.
module gravity_wave_drag_ridge
  use ccpp_kinds,    only: kind_phys
  use gw_common,     only: gwband

  implicit none
  private

  ! Public CCPP-compliant interfaces.
  public :: gravity_wave_drag_ridge_init        ! Initialize common namelist params.

  public :: gravity_wave_drag_ridge_beta_init   ! Meso-Beta.
  public :: gravity_wave_drag_ridge_beta_run
  public :: gravity_wave_drag_ridge_gamma_init  ! Meso-Gamma.
  public :: gravity_wave_drag_ridge_gamma_run

  ! use separate dividing streamlines for downslope wind and flow splitting regimes ("DS" configuration)?
  ! or use single dividing streamline as in Scinocca and McFarlane 2000 ("SM" configuration).
  logical         :: do_divstream

  !===========================================
  ! Parameters for DS2017 (do_divstream=.T.)
  !===========================================
  ! Amplification factor - 1.0 for
  ! high-drag/windstorm regime
  real(kind_phys) :: C_BetaMax_DS

  ! Max Ratio Fr2:Fr1 - 1.0
  real(kind_phys) :: C_GammaMax

  ! Normalized limits for Fr2(Frx) function
  real(kind_phys) :: Frx0
  real(kind_phys) :: Frx1

  !===========================================
  ! Parameters for SM2000
  ! Scinocca, J.F. and McFarlane, N.A. (2000),
  ! The parametrization of drag induced by stratified flow over anisotropic orography.
  ! Q.J.R. Meteorol. Soc., 126: 2353-2393. https://doi.org/10.1002/qj.49712656802
  !===========================================
  ! Amplification factor - 1.0 for
  ! high-drag/windstorm regime
  real(kind_phys) :: C_BetaMax_SM

  ! NOTE: Critical inverse Froude number Fr_c is
  ! 1./(SQRT(2.)~0.707 in SM2000 (should be <= 1), pp. 2388.
  real(kind_phys) :: Fr_c

  logical :: gw_rdg_do_vdiff = .true.

  ! Limiters (min/max values)
  ! min surface displacement height for orographic waves (m)
  real(kind_phys) :: orohmin
  ! min wind speed for orographic waves
  real(kind_phys) :: orovmin
  ! min stratification allowing wave behavior
  real(kind_phys) :: orostratmin
  ! min stratification allowing wave behavior
  real(kind_phys) :: orom2min

  logical            :: do_smooth_regimes
  logical            :: do_adjust_tauoro
  logical            :: do_backward_compat

  ! GWBand for orographic wave drag.
  type(GWBand)       :: band_oro

  ! anisotropic ridge fields
  integer, parameter :: prdg = 16

  ! Module settings used in device code (set in gravity_wave_drag_ridge_init,
  ! update device at its end).
  !$acc declare create(do_divstream, C_BetaMax_DS, C_GammaMax, Frx0, Frx1, C_BetaMax_SM, Fr_c)
  !$acc declare create(gw_rdg_do_vdiff, orohmin, orovmin, orostratmin, orom2min)
  !$acc declare create(do_smooth_regimes, do_adjust_tauoro, do_backward_compat)

contains

!> \section arg_table_gravity_wave_drag_ridge_init Argument Table
!! \htmlinclude gravity_wave_drag_ridge_init.html
  subroutine gravity_wave_drag_ridge_init( &
    gw_delta_c, &
    gw_rdg_do_divstream_nl, gw_rdg_C_BetaMax_DS_nl, gw_rdg_C_GammaMax_nl, &
    gw_rdg_Frx0_nl, gw_rdg_Frx1_nl, gw_rdg_C_BetaMax_SM_nl, gw_rdg_Fr_c_nl, &
    gw_rdg_do_smooth_regimes_nl, gw_rdg_do_adjust_tauoro_nl, &
    gw_rdg_do_backward_compat_nl, gw_rdg_orohmin_nl, gw_rdg_orovmin_nl, &
    gw_rdg_orostratmin_nl, gw_rdg_orom2min_nl, gw_rdg_do_vdiff_nl, &
    errmsg, errflg)

    use gw_common, only: wavelength_mid

    ! Input arguments
    ! Gravity wave band parameters
    real(kind_phys), intent(in)      :: gw_delta_c                    ! Width of speed bins (delta c) for gravity wave spectrum [m s-1]

    ! Dividing streamline (DS2017) parameters
    logical, intent(in)              :: gw_rdg_do_divstream_nl        ! Enable dividing streamline parameterization [flag]
    real(kind_phys), intent(in)      :: gw_rdg_C_BetaMax_DS_nl        ! Enhancement factor for downslope wind stress in DS [1]
    real(kind_phys), intent(in)      :: gw_rdg_C_GammaMax_nl          ! Enhancement factor for depth of downslope wind regime in DS configuration [1]
    real(kind_phys), intent(in)      :: gw_rdg_Frx0_nl                ! Lower inverse Froude number limits on linear ramp terminating downslope wind regime for high mountains in DS configuration [1]
    real(kind_phys), intent(in)      :: gw_rdg_Frx1_nl                ! Upper inverse Froude number limits on linear ramp terminating downslope wind regime for high mountains in DS configuration [1]

    ! Scinocca & McFarlane (SM2000) parameters
    real(kind_phys), intent(in)      :: gw_rdg_C_BetaMax_SM_nl        ! Enhancement factor for downslope wind stress in SM configuration. [1]
    real(kind_phys), intent(in)      :: gw_rdg_Fr_c_nl                ! Critical inverse Froude number [1]

    ! Ridge scheme behavior flags
    logical, intent(in)              :: gw_rdg_do_smooth_regimes_nl   ! Enable smooth regime transitions [flag]
    logical, intent(in)              :: gw_rdg_do_adjust_tauoro_nl    ! Enable orographic stress adjustment [flag]
    logical, intent(in)              :: gw_rdg_do_backward_compat_nl  ! Adjust for bit-for-bit answers with the ("N5") configuration [flag]

    ! Ridge scheme physical limits
    real(kind_phys), intent(in)      :: gw_rdg_orohmin_nl             ! Minimum surface displacement height for orographic waves [m]
    real(kind_phys), intent(in)      :: gw_rdg_orovmin_nl             ! Minimum wind speed for orographic waves [m s-1]
    real(kind_phys), intent(in)      :: gw_rdg_orostratmin_nl         ! Minimum stratification allowing wave behavior [s-1]
    real(kind_phys), intent(in)      :: gw_rdg_orom2min_nl            ! Minimum stratification allowing wave behavior [1]
    logical, intent(in)              :: gw_rdg_do_vdiff_nl            ! Ridge scheme contribute to vdiff tendencies? [flag]

    ! Output arguments
    character(len=512), intent(out)  :: errmsg
    integer, intent(out)             :: errflg

    errmsg = ''
    errflg = 0

    ! Initialize gravity wave band based on wavelength
    band_oro = GWBand(0, gw_delta_c, 1.0_kind_phys, wavelength_mid)

    ! Set the local variables from namelist read
    do_divstream = gw_rdg_do_divstream_nl
    C_BetaMax_DS = gw_rdg_C_BetaMax_DS_nl
    C_GammaMax = gw_rdg_C_GammaMax_nl
    Frx0 = gw_rdg_Frx0_nl
    Frx1 = gw_rdg_Frx1_nl
    C_BetaMax_SM = gw_rdg_C_BetaMax_SM_nl
    Fr_c = gw_rdg_Fr_c_nl
    do_smooth_regimes = gw_rdg_do_smooth_regimes_nl
    do_adjust_tauoro = gw_rdg_do_adjust_tauoro_nl
    do_backward_compat = gw_rdg_do_backward_compat_nl
    orohmin = gw_rdg_orohmin_nl
    orovmin = gw_rdg_orovmin_nl
    orostratmin = gw_rdg_orostratmin_nl
    orom2min = gw_rdg_orom2min_nl
    gw_rdg_do_vdiff = gw_rdg_do_vdiff_nl

    !$acc update device(do_divstream, C_BetaMax_DS, C_GammaMax, Frx0, Frx1, C_BetaMax_SM, Fr_c)
    !$acc update device(gw_rdg_do_vdiff, orohmin, orovmin, orostratmin, orom2min)
    !$acc update device(do_smooth_regimes, do_adjust_tauoro, do_backward_compat)

  end subroutine gravity_wave_drag_ridge_init

!> \section arg_table_gravity_wave_drag_ridge_beta_init Argument Table
!! \htmlinclude gravity_wave_drag_ridge_beta_init.html
  subroutine gravity_wave_drag_ridge_beta_init( &
    gwcli_rdg_beta, &
    errmsg, errflg)

    use gw_common, only: unset_kind_phys

    ! Input arguments
    real(kind_phys),    intent(in)   :: gwcli_rdg_beta                ! Beta ridge efficiency factor [1]

    ! Output arguments
    character(len=512), intent(out)  :: errmsg
    integer, intent(out)             :: errflg

    errmsg = ''
    errflg = 0

    if (gwcli_rdg_beta == unset_kind_phys) then
      errmsg = "gravity_wave_drag_ridge_beta_init: Anisotropic OGW (Beta) enabled, but gwcli_rdg_beta was not set."
      errflg = 1
      return
    end if

  end subroutine gravity_wave_drag_ridge_beta_init

!> \section arg_table_gravity_wave_drag_ridge_beta_run Argument Table
!! \htmlinclude gravity_wave_drag_ridge_beta_run.html
  subroutine gravity_wave_drag_ridge_beta_run( &
    ncol, pver, pcnst, &
    nrdg, &
    dt, pi, cpair, rair, &
    vramp, pint, &
    n_rdg_beta, &
    u, v, t, q, dse, &
    piln, zm, zi, &
    nm, ni, rhoi, kvt_gw, &
    use_gw_rdg_resid, effgw_rdg_resid, &
    gwcli_rdg_beta, gwcli_rdg_beta_max, &
    rdg_beta_cd_llb, trpd_leewv_rdg_beta, &
    gbxar, isovar, isowgt, &
    hwdth, clngt, mxdis, anixy, angll, &
    taurx, taury, &
    tauardgx, tauardgy, &
    utgw, vtgw, ttgw, &
    q_tend, s_tend, u_tend, v_tend, flx_heat, errmsg, errflg)

    ! Input arguments
    integer,             intent(in)    :: pver
    integer,             intent(in)    :: ncol
    integer,             intent(in)    :: pcnst
    integer,             intent(in)    :: nrdg                ! # of ridges. Dummy for dimension of input params. [count]
    real(kind_phys),     intent(in)    :: dt                  ! Physics timestep [s]
    real(kind_phys),     intent(in)    :: pi                  ! pi_constant [1]
    real(kind_phys),     intent(in)    :: cpair               ! specific_heat_of_dry_air_at_constant_pressure [J kg-1 K-1]
    real(kind_phys),     intent(in)    :: rair                ! gas_constant_of_dry_air [J kg-1 K-1]

    real(kind_phys),     intent(in)    :: vramp(:)            ! Vertical tapering function [1]
    real(kind_phys),     intent(in)    :: pint(:, :)          ! Air pressure at interfaces [Pa]

    integer,             intent(in)    :: n_rdg_beta          ! Number of meso-Beta ridges (per gridbox) to invoke [count]

    real(kind_phys),     intent(in)    :: u(:, :)             ! Midpoint zonal winds [m s-1]
    real(kind_phys),     intent(in)    :: v(:, :)             ! Midpoint meridional winds [m s-1]
    real(kind_phys),     intent(in)    :: t(:, :)             ! Midpoint temperatures [K]
    real(kind_phys),     intent(in)    :: q(:, :, :)          ! Constituent array [kg kg-1]
    real(kind_phys),     intent(in)    :: dse(:, :)           ! Dry static energy [J kg-1]

    real(kind_phys),     intent(in)    :: piln(:, :)          ! Log of interface pressures [ln(Pa)]
    real(kind_phys),     intent(in)    :: zm(:, :)            ! Midpoint altitudes above ground [m]
    real(kind_phys),     intent(in)    :: zi(:, :)            ! Interface altitudes above ground [m]

    real(kind_phys),     intent(in)    :: nm(:, :)            ! Midpoint Brunt-Vaisalla frequencies [s-1]
    real(kind_phys),     intent(in)    :: ni(:, :)            ! Interface Brunt-Vaisalla frequencies [s-1]
    real(kind_phys),     intent(in)    :: rhoi(:, :)          ! Interface density [kg m-3]
    real(kind_phys),     intent(in)    :: kvt_gw(:, :)        ! Molecular thermal diffusivity [m2 s-1]

    ! Ridge scheme parameters
    logical,             intent(in)    :: use_gw_rdg_resid    ! Enable residual (non-ridge) orography GW. [flag]
    real(kind_phys),     intent(in)    :: effgw_rdg_resid     ! Efficiency scaling factor associated with residual non-ridge topo. [1]
    real(kind_phys),     intent(in)    :: gwcli_rdg_beta      ! Efficiency scaling factor associated with anisotropic OGW. [1]
    real(kind_phys),     intent(in)    :: gwcli_rdg_beta_max  ! Max efficiency associated with anisotropic OGW. [1]
    real(kind_phys),     intent(in)    :: rdg_beta_cd_llb     ! Drag coefficient for obstacles in low-level flow. [1]
    logical,             intent(in)    :: trpd_leewv_rdg_beta ! Allow trapping for meso-Beta Ridges? [flag]

    ! Beta ridge input data
    real(kind_phys),     intent(in)    :: gbxar (:)           ! Grid box area [km2]
    real(kind_phys),     intent(in)    :: isovar(:)           ! Isotropic variance [m]
    real(kind_phys),     intent(in)    :: isowgt(:)           ! Isotropic weight [1]
    real(kind_phys),     intent(in)    :: hwdth (:,:)         ! Ridge half-width [km]
    real(kind_phys),     intent(in)    :: clngt (:,:)         ! Ridge length [km]
    real(kind_phys),     intent(in)    :: mxdis (:,:)         ! Ridge/obstacle height [m]
    real(kind_phys),     intent(in)    :: anixy (:,:)         ! Ridge anisotropy [1]
    real(kind_phys),     intent(in)    :: angll (:,:)         ! Ridge clockwise angle wrt north-south [degrees]

    ! Output tendencies
    real(kind_phys),     intent(inout) :: q_tend(:, :, :)     ! Constituent tendencies [kg kg-1 s-1]
    real(kind_phys),     intent(inout) :: s_tend(:, :)        ! Dry static energy tendency [J kg-1 s-1]
    real(kind_phys),     intent(inout) :: u_tend(:, :)        ! Zonal wind tendency [m s-2]
    real(kind_phys),     intent(inout) :: v_tend(:, :)        ! Meridional wind tendency [m s-2]
    real(kind_phys),     intent(out)   :: flx_heat(:)         ! Surface heat flux for check energy [W m-2]

    ! Diagnostic outputs
    real(kind_phys),     intent(out)   :: taurx(:,:)          ! wave stress in zonal direction, interfaces [N m-2]
    real(kind_phys),     intent(out)   :: taury(:,:)          ! wave stress in meridional direction, interfaces [N m-2]
    real(kind_phys),     intent(out)   :: tauardgx(:,:)       ! ridge based momentum flux profile, zonal, interfaces [N m-2]
    real(kind_phys),     intent(out)   :: tauardgy(:,:)       ! ridge based momentum flux profile, meridional, interfaces [N m-2]
    real(kind_phys),     intent(out)   :: utgw(:,:)           ! U tendency from orographic gravity wave drag [m s-1]
    real(kind_phys),     intent(out)   :: vtgw(:,:)           ! V tendency from orographic gravity wave drag [m s-1]
    real(kind_phys),     intent(out)   :: ttgw(:,:)           ! T tendency from orographic gravity wave drag [K s-1]

    ! Error handling
    character(len=512),  intent(out)   :: errmsg
    integer,             intent(out)   :: errflg

    errmsg = ''
    errflg = 0

    ! present-or-copy clauses: no transfer when the cap keeps the arrays on the device
    !$acc data copyin(pint, vramp, u, v, t, q, dse, piln, zi, nm, ni, rhoi, kvt_gw, &
    !$acc             gbxar, isovar, isowgt, hwdth, clngt, mxdis, anixy, angll) &
    !$acc      copy(q_tend, s_tend, u_tend, v_tend) &
    !$acc      copyout(flx_heat, taurx, taury, tauardgx, tauardgy, utgw, vtgw, ttgw)

    call gw_rdg_calc(band_oro          = band_oro, &
                     vramp             = vramp, &
                     pver              = pver, &
                     ncol              = ncol, &
                     pcnst             = pcnst, &
                     n_rdg             = n_rdg_beta, &
                     dt                = dt, &
                     pi                = pi, &
                     cpair             = cpair, &
                     rair              = rair, &
                     u                 = u, &
                     v                 = v, &
                     t                 = t, &
                     pint              = pint, &
                     piln              = piln, &
                     zi                = zi, &
                     nm                = nm, &
                     ni                = ni, &
                     rhoi              = rhoi, &
                     kvtt              = kvt_gw, &
                     q                 = q, &
                     dse               = dse, &
                     effgw_rdg         = gwcli_rdg_beta, &
                     effgw_rdg_max     = gwcli_rdg_beta_max, &
                     effgw_rdg_resid   = effgw_rdg_resid, &
                     luse_gw_rdg_resid = use_gw_rdg_resid, &
                     hwdth             = hwdth, &
                     clngt             = clngt, &
                     gbxar             = gbxar, &
                     mxdis             = mxdis, &
                     angll             = angll, &
                     anixy             = anixy, &
                     isovar            = isovar, &
                     isowgt            = isowgt, &
                     rdg_cd_llb        = rdg_beta_cd_llb, &
                     trpd_leewv        = trpd_leewv_rdg_beta, &
                     u_tend            = u_tend, &
                     v_tend            = v_tend, &
                     s_tend            = s_tend, &
                     q_tend            = q_tend, &
                     flx_heat          = flx_heat, &
                     taurx             = taurx, &
                     taury             = taury, &
                     tauardgx          = tauardgx, &
                     tauardgy          = tauardgy, &
                     utrdg             = utgw, &
                     vtrdg             = vtgw, &
                     ttrdg             = ttgw, &
                     errmsg            = errmsg, &
                     errflg            = errflg)

    !$acc end data

  end subroutine gravity_wave_drag_ridge_beta_run

!> \section arg_table_gravity_wave_drag_ridge_gamma_init Argument Table
!! \htmlinclude gravity_wave_drag_ridge_gamma_init.html
  subroutine gravity_wave_drag_ridge_gamma_init( &
    gwcli_rdg_gamma, &
    errmsg, errflg)

    use gw_common, only: unset_kind_phys

    ! Input arguments
    real(kind_phys),    intent(in)   :: gwcli_rdg_gamma               ! Gamma ridge efficiency factor [1]

    ! Output arguments
    character(len=512), intent(out)  :: errmsg
    integer, intent(out)             :: errflg

    errmsg = ''
    errflg = 0

    if (gwcli_rdg_gamma == unset_kind_phys) then
      errmsg = "gravity_wave_drag_ridge_gamma_init: Anisotropic OGW (Gamma) enabled, but gwcli_rdg_gamma was not set."
      errflg = 1
      return
    end if

  end subroutine gravity_wave_drag_ridge_gamma_init

!> \section arg_table_gravity_wave_drag_ridge_gamma_run Argument Table
!! \htmlinclude gravity_wave_drag_ridge_gamma_run.html
  subroutine gravity_wave_drag_ridge_gamma_run( &
    ncol, pver, pcnst, &
    nrdg, &
    dt, pi, cpair, rair, &
    vramp, pint, &
    n_rdg_gamma, &
    u, v, t, q, dse, &
    piln, zm, zi, &
    nm, ni, rhoi, kvt_gw, &
    use_gw_rdg_resid, effgw_rdg_resid, &
    gwcli_rdg_gamma, gwcli_rdg_gamma_max, &
    rdg_gamma_cd_llb, trpd_leewv_rdg_gamma, &
    gbxarg, &
    hwdthg, clngtg, mxdisg, anixyg, angllg, &
    taurx, taury, &
    tauardgx, tauardgy, &
    utgw, vtgw, ttgw, &
    q_tend, s_tend, u_tend, v_tend, flx_heat, errmsg, errflg)

    ! Input arguments
    integer,             intent(in)    :: pver
    integer,             intent(in)    :: ncol
    integer,             intent(in)    :: pcnst
    integer,             intent(in)    :: nrdg                ! # of ridges. Dummy for dimension of input params. [count]
    real(kind_phys),     intent(in)    :: dt                   ! Physics timestep [s]
    real(kind_phys),     intent(in)    :: pi                   ! pi_constant [1]
    real(kind_phys),     intent(in)    :: cpair                ! specific_heat_of_dry_air_at_constant_pressure [J kg-1 K-1]
    real(kind_phys),     intent(in)    :: rair                 ! gas_constant_of_dry_air [J kg-1 K-1]

    real(kind_phys),     intent(in)    :: vramp(:)             ! Vertical tapering function [1]
    real(kind_phys),     intent(in)    :: pint(:, :)           ! Air pressure at interfaces [Pa]

    integer,             intent(in)    :: n_rdg_gamma          ! Number of meso-gamma ridges (per gridbox) to invoke.

    real(kind_phys),     intent(in)    :: u(:, :)              ! Midpoint zonal winds [m s-1]
    real(kind_phys),     intent(in)    :: v(:, :)              ! Midpoint meridional winds [m s-1]
    real(kind_phys),     intent(in)    :: t(:, :)              ! Midpoint temperatures [K]
    real(kind_phys),     intent(in)    :: q(:, :, :)           ! Constituent array [kg kg-1]
    real(kind_phys),     intent(in)    :: dse(:, :)            ! Dry static energy [J kg-1]

    real(kind_phys),     intent(in)    :: piln(:, :)           ! Log of interface pressures [ln(Pa)]
    real(kind_phys),     intent(in)    :: zm(:, :)             ! Midpoint altitudes above ground [m]
    real(kind_phys),     intent(in)    :: zi(:, :)             ! Interface altitudes above ground [m]

    real(kind_phys),     intent(in)    :: nm(:, :)             ! Midpoint Brunt-Vaisalla frequencies [s-1]
    real(kind_phys),     intent(in)    :: ni(:, :)             ! Interface Brunt-Vaisalla frequencies [s-1]
    real(kind_phys),     intent(in)    :: rhoi(:, :)           ! Density at interfaces [kg m-3]
    real(kind_phys),     intent(in)    :: kvt_gw(:, :)         ! Molecular thermal diffusivity [m2 s-1]

    ! Ridge scheme parameters
    logical,             intent(in)    :: use_gw_rdg_resid     ! Enable residual (non-ridge) orography GW. [flag]
    real(kind_phys),     intent(in)    :: effgw_rdg_resid      ! Efficiency scaling factor associated with residual non-ridge topo. [1]
    real(kind_phys),     intent(in)    :: gwcli_rdg_gamma      ! Efficiency scaling factor associated iwth anisotropic OGW [1]
    real(kind_phys),     intent(in)    :: gwcli_rdg_gamma_max  ! Max efficiency associated with anisotropic OGW [1]
    real(kind_phys),     intent(in)    :: rdg_gamma_cd_llb     ! Drag coefficient for obstacles in low-level flow [1]
    logical,             intent(in)    :: trpd_leewv_rdg_gamma ! Allow trapping for meso-gamma Ridges? [flag]

    ! Gamma ridge input data
    real(kind_phys),     intent(in)    :: gbxarg (:)           ! Grid box area for gamma ridges [km2]
    real(kind_phys),     intent(in)    :: hwdthg (:,:)         ! Gamma ridge half-width [km]
    real(kind_phys),     intent(in)    :: clngtg (:,:)         ! Gamma ridge length [km]
    real(kind_phys),     intent(in)    :: mxdisg (:,:)         ! Gamma ridge/obstacle height [m]
    real(kind_phys),     intent(in)    :: anixyg (:,:)         ! Gamma ridge anisotropy [1]
    real(kind_phys),     intent(in)    :: angllg (:,:)         ! Gamma ridge clockwise angle wrt north-south [degrees]

    ! Diagnostic outputs
    real(kind_phys),     intent(out)   :: taurx(:,:)           ! wave stress in zonal direction, interfaces [N m-2]
    real(kind_phys),     intent(out)   :: taury(:,:)           ! wave stress in meridional direction, interfaces [N m-2]
    real(kind_phys),     intent(out)   :: tauardgx(:,:)        ! ridge based momentum flux profile, zonal, interfaces [N m-2]
    real(kind_phys),     intent(out)   :: tauardgy(:,:)        ! ridge based momentum flux profile, meridional, interfaces [N m-2]
    real(kind_phys),     intent(out)   :: utgw(:,:)            ! U tendency from orographic gravity wave drag [m s-1]
    real(kind_phys),     intent(out)   :: vtgw(:,:)            ! V tendency from orographic gravity wave drag [m s-1]
    real(kind_phys),     intent(out)   :: ttgw(:,:)            ! T tendency from orographic gravity wave drag [K s-1]

    ! Output tendencies
    real(kind_phys),     intent(inout) :: q_tend(:, :, :)      ! Constituent tendencies [kg kg-1 s-1]
    real(kind_phys),     intent(inout) :: s_tend(:, :)         ! Dry static energy tendency [J kg-1 s-1]
    real(kind_phys),     intent(inout) :: u_tend(:, :)         ! Zonal wind tendency [m s-2]
    real(kind_phys),     intent(inout) :: v_tend(:, :)         ! Meridional wind tendency [m s-2]
    real(kind_phys),     intent(out)   :: flx_heat(:)          ! Surface heat flux for check energy [W m-2]

    ! Error handling
    character(len=512),  intent(out)   :: errmsg
    integer,             intent(out)   :: errflg

    ! Local variables
    real(kind_phys) :: isovar_zero(ncol)                               ! Zero (dummy) isotropic variance for gamma [m]
    real(kind_phys) :: isowgt_zero(ncol)                               ! Zero (dummy) isotropic weight for gamma [1]

    errmsg = ''
    errflg = 0

    ! Allocate and initialize zero arrays for gamma ridge scheme
    ! FIXME: only beta has isovar/isowgt support; in gamma this was omitted in the
    ! original code.
    isovar_zero(:) = 0._kind_phys
    isowgt_zero(:) = 0._kind_phys

    ! present-or-copy clauses: no transfer when the cap keeps the arrays on the device
    !$acc data copyin(pint, vramp, u, v, t, q, dse, piln, zi, nm, ni, rhoi, kvt_gw, &
    !$acc             gbxarg, isovar_zero, isowgt_zero, hwdthg, clngtg, mxdisg, anixyg, angllg) &
    !$acc      copy(q_tend, s_tend, u_tend, v_tend) &
    !$acc      copyout(flx_heat, taurx, taury, tauardgx, tauardgy, utgw, vtgw, ttgw)

    call gw_rdg_calc(band_oro          = band_oro, &
                     vramp             = vramp, &
                     pver              = pver, &
                     ncol              = ncol, &
                     pcnst             = pcnst, &
                     n_rdg             = n_rdg_gamma, &
                     dt                = dt, &
                     pi                = pi, &
                     cpair             = cpair, &
                     rair              = rair, &
                     u                 = u, &
                     v                 = v, &
                     t                 = t, &
                     pint              = pint, &
                     piln              = piln, &
                     zi                = zi, &
                     nm                = nm, &
                     ni                = ni, &
                     rhoi              = rhoi, &
                     kvtt              = kvt_gw, &
                     q                 = q, &
                     dse               = dse, &
                     effgw_rdg         = gwcli_rdg_gamma, &
                     effgw_rdg_max     = gwcli_rdg_gamma_max, &
                     effgw_rdg_resid   = effgw_rdg_resid, &
                     luse_gw_rdg_resid = use_gw_rdg_resid, &
                     hwdth             = hwdthg, &
                     clngt             = clngtg, &
                     gbxar             = gbxarg, &
                     mxdis             = mxdisg, &
                     angll             = angllg, &
                     anixy             = anixyg, &
                     isovar            = isovar_zero, &    ! FIXME: check inconsistency in gw. hplin 8/7/25
                     isowgt            = isowgt_zero, &    ! FIXME: check inconsistency in gw. hplin 8/7/25
                     rdg_cd_llb        = rdg_gamma_cd_llb, &
                     trpd_leewv        = trpd_leewv_rdg_gamma, &
                     u_tend            = u_tend, &
                     v_tend            = v_tend, &
                     s_tend            = s_tend, &
                     q_tend            = q_tend, &
                     flx_heat          = flx_heat, &
                     taurx             = taurx, &
                     taury             = taury, &
                     tauardgx          = tauardgx, &
                     tauardgy          = tauardgy, &
                     utrdg             = utgw, &
                     vtrdg             = vtgw, &
                     ttrdg             = ttgw, &
                     errmsg            = errmsg, &
                     errflg            = errflg)

    !$acc end data

  end subroutine gravity_wave_drag_ridge_gamma_run

  ! Residual (isotropic) orographic source for column icol: gw_rdg_resid_src
  ! per column (the former all-column code, same arithmetic). The stress is
  ! returned for a single wave with c=0 (band ngwv = 0). Arrays are passed
  ! whole, (ncol, ...); only column icol is read or written. Pressure
  ! coordinates are Coords1D's mid, del and ifc (pint).
  subroutine gw_rdg_resid_src_column(icol, pver, rair, mid, del, pint, &
                                     u, v, t, mxdis, kwvrdg, zi, nm, &
                                     src_level, tend_level, tau, ubm, ubi, xv, yv, &
                                     ubmsrc, usrc, vsrc, nsrc, rsrc, m2src, c, tauoro)
    !$acc routine seq
    integer, intent(in) :: icol, pver
    real(kind_phys), intent(in) :: rair
    real(kind_phys), intent(in) :: mid(:, :), del(:, :), pint(:, :)
    ! Midpoint zonal/meridional winds. (m s-1), temperatures (K)
    real(kind_phys), intent(in) :: u(:, :), v(:, :), t(:, :)
    ! Height estimate for the residual obstacle (isovar) (m), horiz wavenumber
    real(kind_phys), intent(in) :: mxdis
    real(kind_phys), intent(in) :: kwvrdg(:)
    real(kind_phys), intent(in) :: zi(:, :), nm(:, :)
    integer, intent(inout) :: src_level(:), tend_level(:)
    real(kind_phys), intent(inout) :: tau(:, 0:, :)
    real(kind_phys), intent(inout) :: ubm(:, :), ubi(:, :), xv(:), yv(:)
    real(kind_phys), intent(inout) :: ubmsrc(:), usrc(:), vsrc(:), nsrc(:), rsrc(:), m2src(:)
    real(kind_phys), intent(inout) :: c(:, 0:)
    real(kind_phys), intent(inout) :: tauoro(:)

    integer :: k
    real(kind_phys) :: hdsp, dpsrc, wmsrc, Fcrit_res, sghmax

    Fcrit_res = 1.0_kind_phys
    hdsp = mxdis ! no longer multipied by 2
    if (hdsp < 10._kind_phys) hdsp = 0._kind_phys

    src_level(icol) = pver + 1

    do k = 1, pver + 1
      tau(icol, 0, k) = 0.0_kind_phys
    end do

    ! Find depth of "source layer" for mountain waves
    ! i.e., between ground and mountain top
    do k = pver, 1, -1
      ! Need to have h >= z(k+1) here or code will bomb when h=0.
      if ((hdsp >= zi(icol, k + 1)) .and. (hdsp < zi(icol, k))) then
        src_level(icol) = k
      end if
    end do

    rsrc(icol) = 0._kind_phys
    usrc(icol) = 0._kind_phys
    vsrc(icol) = 0._kind_phys
    nsrc(icol) = 0._kind_phys
    do k = pver, src_level(icol), -1
      rsrc(icol) = rsrc(icol) + mid(icol, k)/(rair*t(icol, k))*del(icol, k)
      usrc(icol) = usrc(icol) + u(icol, k)*del(icol, k)
      vsrc(icol) = vsrc(icol) + v(icol, k)*del(icol, k)
      nsrc(icol) = nsrc(icol) + nm(icol, k)*del(icol, k)
    end do

    dpsrc = pint(icol, pver + 1) - pint(icol, src_level(icol))

    rsrc(icol) = rsrc(icol)/dpsrc
    usrc(icol) = usrc(icol)/dpsrc
    vsrc(icol) = vsrc(icol)/dpsrc
    nsrc(icol) = nsrc(icol)/dpsrc

    ! Get the unit vector components and magnitude at the surface
    ! (gw_utils' get_unit_vector).
    wmsrc = sqrt(usrc(icol)*usrc(icol) + vsrc(icol)*vsrc(icol))
    if (wmsrc > 0._kind_phys) then
      xv(icol) = usrc(icol)/wmsrc
      yv(icol) = vsrc(icol)/wmsrc
    else
      xv(icol) = 0._kind_phys
      yv(icol) = 0._kind_phys
    end if

    ubmsrc(icol) = wmsrc

    ! Project the local wind at midpoints onto the source wind.
    do k = 1, pver
      ubm(icol, k) = u(icol, k)*xv(icol) + v(icol, k)*yv(icol)
    end do

    ! The minimum stratification allowing GW behavior
    ! should really depend on horizontal scale since
    !
    !      m^2 ~ (N/U)^2 - k^2
    !
    m2src(icol) = ((nsrc(icol)/(ubmsrc(icol) + 0.01_kind_phys))**2 - kwvrdg(icol)**2)/ &
                  ((nsrc(icol)/(ubmsrc(icol) + 0.01_kind_phys))**2)

    ! Compute the interface wind projection by averaging the midpoint winds.
    ! Use the top level wind at the top interface.
    ubi(icol, 1) = ubm(icol, 1)
    do k = 1, pver - 1
      ubi(icol, k + 1) = 0.5_kind_phys*(ubm(icol, k) + ubm(icol, k + 1))
    end do
    ubi(icol, pver + 1) = ubm(icol, pver)

    ! Determine the orographic c=0 source term following McFarlane (1987).
    ! (DOI: https://doi.org/10.1175/1520-0469(1987)044<1775:TEOOEG>2.0.CO;2)
    ! Set the source top interface index to pver, if the orographic term is
    ! zero.
    if ((src_level(icol) > 0) .and. (m2src(icol) > orom2min)) then
      sghmax = Fcrit_res*(ubmsrc(icol)/nsrc(icol))**2
      tauoro(icol) = 0.5_kind_phys*kwvrdg(icol)*min(hdsp**2, sghmax)* &
                     rsrc(icol)*nsrc(icol)*ubmsrc(icol)
    else
      tauoro(icol) = 0._kind_phys
    end if

    do k = src_level(icol), pver + 1
      tau(icol, 0, k) = tauoro(icol)
    end do

    ! Allow wind tendencies all the way to the model bottom.
    tend_level(icol) = pver

    ! No spectrum; phase speed is just 0.
    c(icol, 0) = 0._kind_phys

  end subroutine gw_rdg_resid_src_column

  ! Anisotropic ridge source for column icol and one ridge: gw_rdg_src per
  ! column (the former all-column code, same arithmetic; its where blocks
  ! per column). The stress is returned for a single wave with c=0 (band
  ! ngwv = 0). Arrays are passed whole, (ncol, ...); only column icol is
  ! read or written. Pressure coordinates are Coords1D's mid, del and ifc.
  subroutine gw_rdg_src_column(icol, pver, pi, rair, mid, del, pint, &
                               u, v, t, mxdis, angxy, anixy, kwvrdg, iso, zi, nm, &
                               src_level, tend_level, bwv_level, tlb_level, tau, ubm, ubi, xv, yv, &
                               ubmsrc, usrc, vsrc, nsrc, rsrc, m2src, tlb, bwv, Fr1, Fr2, Frx, c)
    !$acc routine seq
    integer, intent(in) :: icol, pver
    real(kind_phys), intent(in) :: pi, rair
    real(kind_phys), intent(in) :: mid(:, :), del(:, :), pint(:, :)
    ! Midpoint zonal/meridional winds. ( m s-1), temperatures (K)
    real(kind_phys), intent(in) :: u(:, :), v(:, :), t(:, :)
    ! Height estimate (m), angle of ridge axis w/resp to north (degrees),
    ! anisotropy parameter [anisotropic orography], for this ridge.
    real(kind_phys), intent(in) :: mxdis, angxy, anixy
    ! horiz wavenumber, isotropic source flag [anisotropic orography].
    real(kind_phys), intent(in) :: kwvrdg(:)
    integer, intent(in) :: iso(:)
    real(kind_phys), intent(in) :: zi(:, :), nm(:, :)
    integer, intent(inout) :: src_level(:), tend_level(:), bwv_level(:), tlb_level(:)
    real(kind_phys), intent(inout) :: tau(:, 0:, :)
    real(kind_phys), intent(inout) :: ubm(:, :), ubi(:, :), xv(:), yv(:)
    real(kind_phys), intent(inout) :: ubmsrc(:), usrc(:), vsrc(:), nsrc(:), rsrc(:), m2src(:)
    real(kind_phys), intent(inout) :: tlb(:), bwv(:), Fr1(:), Fr2(:), Frx(:)
    real(kind_phys), intent(inout) :: c(:, 0:)

    integer :: k
    real(kind_phys) :: hdsp, dpsrc, ddw, dwv, wmsrc, ragl, sgn

    hdsp = mxdis ! no longer multipied by 2
    src_level(icol) = pver + 1
    bwv_level(icol) = -1
    tlb_level(icol) = -1

    do k = 1, pver + 1
      tau(icol, 0, k) = 0.0_kind_phys
    end do

    ! Find depth of "source layer" for mountain waves
    ! i.e., between ground and mountain top
    do k = pver, 1, -1
      ! Need to have h >= z(k+1) here or code will bomb when h=0.
      if ((hdsp >= zi(icol, k + 1)) .and. (hdsp < zi(icol, k))) then
        src_level(icol) = k
      end if
    end do

    rsrc(icol) = 0._kind_phys
    usrc(icol) = 0._kind_phys
    vsrc(icol) = 0._kind_phys
    nsrc(icol) = 0._kind_phys
    do k = pver, src_level(icol), -1
      rsrc(icol) = rsrc(icol) + mid(icol, k)/(rair*t(icol, k))*del(icol, k)
      usrc(icol) = usrc(icol) + u(icol, k)*del(icol, k)
      vsrc(icol) = vsrc(icol) + v(icol, k)*del(icol, k)
      nsrc(icol) = nsrc(icol) + nm(icol, k)*del(icol, k)
    end do

    dpsrc = pint(icol, pver + 1) - pint(icol, src_level(icol))

    rsrc(icol) = rsrc(icol)/dpsrc
    usrc(icol) = usrc(icol)/dpsrc
    vsrc(icol) = vsrc(icol)/dpsrc
    nsrc(icol) = nsrc(icol)/dpsrc

    wmsrc = sqrt(usrc(icol)**2 + vsrc(icol)**2)

    ! Get the unit vector components
    ! Want agl=0 with U>0 to give xv=1

    ragl = angxy*pi/180._kind_phys

    ! protect from wierd "bad" angles
    ! that may occur if hdsp is zero
    if (hdsp <= orohmin) ragl = 0._kind_phys

    yv(icol) = -sin(ragl)
    xv(icol) = cos(ragl)

    ! Kluge in possible "isotropic" obstacle.
    if ((iso(icol) == 1) .and. (wmsrc > orovmin)) then
      xv(icol) = usrc(icol)/wmsrc
      yv(icol) = vsrc(icol)/wmsrc
    end if

    ! Project the local wind at midpoints into the on-ridge direction
    do k = 1, pver
      ubm(icol, k) = u(icol, k)*xv(icol) + v(icol, k)*yv(icol)
    end do
    ubmsrc(icol) = usrc(icol)*xv(icol) + vsrc(icol)*yv(icol)

    ! Ensure on-ridge wind is positive at source level
    sgn = sign(1._kind_phys, ubmsrc(icol))
    do k = 1, pver
      ubm(icol, k) = sgn*ubm(icol, k)
    end do

    xv(icol) = sgn*xv(icol)
    yv(icol) = sgn*yv(icol)

    ! Now make ubmsrc positive and protect
    ! against zero
    ubmsrc(icol) = abs(ubmsrc(icol))
    ubmsrc(icol) = max(0.01_kind_phys, ubmsrc(icol))

    ! The minimum stratification allowing GW behavior
    ! should really depend on horizontal scale since
    !
    !      m^2 ~ (N/U)^2 - k^2
    !
    ! Should also think about parameterizing
    ! trapped lee-waves.

    ! This needs to be made constistent with later
    ! treatment of nonhydrostatic effects.
    m2src(icol) = ((nsrc(icol)/(ubmsrc(icol) + 0.01_kind_phys))**2 - kwvrdg(icol)**2)/ &
                  ((nsrc(icol)/(ubmsrc(icol) + 0.01_kind_phys))**2)

    ! Provisional limits (in Z [m]) for the 3 regimes (see gw_rdg_src
    ! history: linear propagation or breaking above BWV, downslope wind
    ! between BWV and TLB, flow diversion below TLB).

    ! Critical inverse Froude number
    !-----------------------------------------------
    Fr1(icol) = Fr_c*1.00_kind_phys
    Frx(icol) = hdsp*nsrc(icol)/abs(ubmsrc(icol))/Fr_c

    if (do_divstream) then
      !------------------------------------------------
      ! Calculate Fr2(Frx) for DS2017
      !------------------------------------------------
      if (Frx(icol) <= Frx0) then
        Fr2(icol) = Fr1(icol) + Fr1(icol)*C_GammaMax*anixy
      else if ((Frx(icol) > Frx0) .and. (Frx(icol) <= Frx1)) then
        Fr2(icol) = Fr1(icol) + Fr1(icol)*C_GammaMax*anixy &
                    *(Frx1 - Frx(icol))/(Frx1 - Frx0)
      else if (Frx(icol) > Frx1) then
        Fr2(icol) = Fr1(icol)
      end if
    else
      !------------------------------------------
      ! Regime distinctions entirely carried by
      ! amplification of taudsw (next subr)
      !------------------------------------------
      Fr2(icol) = Fr1(icol)
    end if

    if (m2src(icol) > orom2min) then
      ddw = Fr2(icol)*(abs(ubmsrc(icol)))/nsrc(icol)
    else
      ddw = 0._kind_phys
    end if

    ! If TLB is less than zero then obstacle is not
    ! high enough to produce an low-level diversion layer
    tlb(icol) = mxdis - ddw
    if (tlb(icol) < 0._kind_phys) tlb(icol) = 0._kind_phys
    do k = pver, pver/2, -1
      if ((tlb(icol) > zi(icol, k + 1)) .and. (tlb(icol) <= zi(icol, k))) then
        tlb_level(icol) = k
      end if
    end do

    ! Find *BOTTOM* of linear wave layer (BWV)
    if (m2src(icol) > orom2min) then
      dwv = Fr1(icol)*(abs(ubmsrc(icol)))/nsrc(icol)
    else
      dwv = -9.999e9_kind_phys ! if weak strat - no waves
    end if

    bwv(icol) = mxdis - dwv
    if ((bwv(icol) < 0._kind_phys) .or. (dwv < 0._kind_phys)) bwv(icol) = 0._kind_phys
    do k = pver, 1, -1
      if ((bwv(icol) > zi(icol, k + 1)) .and. (bwv(icol) <= zi(icol, k))) then
        bwv_level(icol) = k + 1
      end if
    end do

    ! Compute the interface wind projection by averaging the midpoint winds.
    ! Use the top level wind at the top interface.
    ubi(icol, 1) = ubm(icol, 1)
    do k = 1, pver - 1
      ubi(icol, k + 1) = 0.5_kind_phys*(ubm(icol, k) + ubm(icol, k + 1))
    end do
    ubi(icol, pver + 1) = ubm(icol, pver)

    ! Allow wind tendencies all the way to the model bottom.
    tend_level(icol) = pver

    ! No spectrum; phase speed is just 0.
    c(icol, 0) = 0._kind_phys

    if (m2src(icol) < orom2min) then
      tlb(icol) = mxdis
      tlb_level(icol) = src_level(icol)
    end if

  end subroutine gw_rdg_src_column

  ! Below-peak regimes for column icol and one ridge: gw_rdg_belowpeak per
  ! column (same arithmetic; its where blocks per level).
  subroutine gw_rdg_belowpeak_column(icol, pver, rdg_cd_llb, &
                                     mxdis, anixy, kwvrdg, zi, ni, rhoi, &
                                     src_level, tau, &
                                     ubmsrc, nsrc, rsrc, m2src, tlb, bwv, Fr1, Fr2, Frx, &
                                     tauoro, taudsw, hdspwv, hdspdw)
    !$acc routine seq
    integer, intent(in) :: icol, pver
    ! Drag coefficient for low-level flow
    real(kind_phys), intent(in) :: rdg_cd_llb
    ! Height estimate (m), anisotropy parameter [0-1], for this ridge.
    real(kind_phys), intent(in) :: mxdis, anixy
    ! Inverse cross-ridge lengthscale (m-1) [anisotropic orography].
    real(kind_phys), intent(in) :: kwvrdg(:)
    real(kind_phys), intent(in) :: zi(:, :), ni(:, :), rhoi(:, :)
    integer, intent(inout) :: src_level(:)
    real(kind_phys), intent(inout) :: tau(:, 0:, :)
    real(kind_phys), intent(in) :: ubmsrc(:), nsrc(:), rsrc(:), m2src(:)
    real(kind_phys), intent(in) :: tlb(:), bwv(:), Fr1(:), Fr2(:), Frx(:)
    real(kind_phys), intent(inout) :: tauoro(:), taudsw(:), hdspwv(:), hdspdw(:)

    integer :: k
    real(kind_phys) :: Coeff_LB, tausat, ubsrcx, dswamp, taulin, BetaMax

    ! ubsrcx introduced to account for situations with high shear, strong strat.
    ubsrcx = max(ubmsrc(icol), 0._kind_phys)

    if (m2src(icol) > orom2min) then
      hdspwv(icol) = min(mxdis, Fr1(icol)*ubsrcx/nsrc(icol))
    else
      hdspwv(icol) = 0._kind_phys
    end if

    if (do_divstream) then
      if (m2src(icol) > orom2min) then
        hdspdw(icol) = min(mxdis, Fr2(icol)*ubsrcx/nsrc(icol))
      else
        hdspdw(icol) = 0._kind_phys
      end if
    else
      ! Needed only to mark where a DSW occurs
      if (m2src(icol) > orom2min) then
        hdspdw(icol) = mxdis
      else
        hdspdw(icol) = 0._kind_phys
      end if
    end if

    ! Calculate form drag coefficient ("CD")
    !--------------------------------------
    Coeff_LB = rdg_cd_llb*anixy

    ! Determine the orographic c=0 source term following McFarlane (1987).
    ! Set the source top interface index to pver, if the orographic term is
    ! zero.
    !
    ! This formula is basically from
    !
    !      tau(src) = rho * u' * w'
    ! where
    !      u' ~ N*h'  and w' ~ U*h'/b  (b="breite")
    !
    ! and 1/b has been replaced with k (kwvrdg)
    !
    if ((src_level(icol) > 0) .and. (m2src(icol) > orom2min)) then
      tauoro(icol) = kwvrdg(icol)*(hdspwv(icol)**2)*rsrc(icol)*nsrc(icol) &
                     *ubsrcx
      taudsw(icol) = kwvrdg(icol)*(hdspdw(icol)**2)*rsrc(icol)*nsrc(icol) &
                     *ubsrcx
    else
      tauoro(icol) = 0._kind_phys
      taudsw(icol) = 0._kind_phys
    end if

    if (do_divstream) then
      taulin = 0._kind_phys
      !---------------------------------------
      ! Need linear drag when divstream is not used is used
      !---------------------------------------
    else
      if ((src_level(icol) > 0) .and. (m2src(icol) > orom2min)) then
        taulin = kwvrdg(icol)*(mxdis**2)*rsrc(icol)*nsrc(icol) &
                 *ubsrcx
      else
        taulin = 0._kind_phys
      end if
    end if

    if (do_divstream) then
      ! Amplify DSW between Frx=1. and Frx=Frx1
      dswamp = 0._kind_phys
      BetaMax = C_BetaMax_DS*anixy
      if ((Frx(icol) > 1._kind_phys) .and. (Frx(icol) <= Frx1)) then
        dswamp = (Frx(icol) - 1._kind_phys)*(Frx1 - Frx(icol))/(0.25_kind_phys*(Frx1 - 1._kind_phys)**2)
      end if
      taudsw(icol) = (1._kind_phys + BetaMax*dswamp)*taudsw(icol)
    else
      !-------------------
      ! Scinocca&McFarlane
      !--------------------
      BetaMax = C_BetaMax_SM*anixy
      if ((Frx(icol) >= 1._kind_phys) .and. (Frx(icol) < 1.5_kind_phys)) then
        dswamp = 2._kind_phys*BetaMax*(Frx(icol) - 1._kind_phys)
      else if ((Frx(icol) >= 1.5_kind_phys) .and. (Frx(icol) < 3._kind_phys)) then
        dswamp = (1._kind_phys + BetaMax - (0.666_kind_phys**2))*(0.666_kind_phys*(3._kind_phys - Frx(icol)))**2 &
                 + (1._kind_phys/Frx(icol))**2 - 1._kind_phys
      else
        dswamp = 0._kind_phys
      end if
      if ((Frx(icol) >= 1._kind_phys) .and. (Frx(icol) < 3._kind_phys)) then
        taudsw(icol) = (1._kind_phys + dswamp)*taulin - tauoro(icol)
      else
        taudsw(icol) = 0._kind_phys
      end if
      ! This code defines "taudsw" as SUM of freely-propagating
      ! DSW enhancement. Different than in SM2000
      taudsw(icol) = taudsw(icol) + tauoro(icol)
      !----------------------------------------------------
    end if

    if (m2src(icol) > orom2min) then
      do k = 1, pver + 1
        if ((zi(icol, k) < mxdis) .and. (zi(icol, k) >= bwv(icol))) then
          tau(icol, 0, k) = tauoro(icol)
        else if ((zi(icol, k) < bwv(icol)) .and. (zi(icol, k) >= tlb(icol))) then
          tau(icol, 0, k) = tauoro(icol) + (taudsw(icol) - tauoro(icol))* &
                            (bwv(icol) - zi(icol, k))/ &
                            (bwv(icol) - tlb(icol))
        end if
      end do

      ! low-level form drag on obstacle. Quantity kwvrdg (~1/b) appears for consistency
      ! with tauoro and taudsw forms. Should be weighted by L*b/A_g before applied to flow.
      do k = 1, pver + 1
        if ((zi(icol, k) < tlb(icol)) .and. (zi(icol, k) >= 0._kind_phys)) then
          tau(icol, 0, k) = taudsw(icol) + &
                            Coeff_LB*kwvrdg(icol)*rsrc(icol)*0.5_kind_phys*(ubsrcx**2)*(tlb(icol) - zi(icol, k))
        end if
      end do

      if (do_smooth_regimes) then
        ! This block accounts for case where both mxdis and tlb fall
        ! between adjacent edges
        do k = 1, pver
          if ((zi(icol, k) >= tlb(icol)) .and. (zi(icol, k + 1) < tlb(icol)) .and. &
              (zi(icol, k) >= mxdis) .and. (zi(icol, k + 1) < mxdis)) then
            src_level(icol) = src_level(icol) - 1
            tau(icol, 0, k) = tauoro(icol)
          end if
        end do
      end if

    else
      ! This block allows low-level dynamics to occur
      ! even if m2 is less than orom2min
      do k = 1, pver + 1
        if ((zi(icol, k) < tlb(icol)) .and. (zi(icol, k) >= 0._kind_phys)) then
          tau(icol, 0, k) = taudsw(icol) + &
                            Coeff_LB*kwvrdg(icol)*rsrc(icol)*0.5_kind_phys* &
                            (ubsrcx**2)*(tlb(icol) - zi(icol, k))
        end if
      end do
    end if

    ! This may be redundant with newest version of gw_drag_prof.
    ! That code reaches down to level k=src_level+1. (jtb 1/5/16)
    k = src_level(icol)
    if (ni(icol, k) > orostratmin) then
      tausat = (Fr_c**2)*kwvrdg(icol)*rhoi(icol, k)*ubsrcx**3/ &
               (1._kind_phys*ni(icol, k))
    else
      tausat = 0._kind_phys
    end if
    tau(icol, 0, src_level(icol)) = min(tauoro(icol), tausat)

    ! Final clean-up. Do nothing if obstacle less than orohmin
    if (mxdis < orohmin) then
      do k = 1, pver + 1
        tau(icol, 0, k) = 0._kind_phys
      end do
      tauoro(icol) = 0._kind_phys
      taudsw(icol) = 0._kind_phys
    end if

    ! Disable vertical propagation if Scorer param is
    ! too small.
    if (m2src(icol) <= orom2min) then
      src_level(icol) = 1
    end if

  end subroutine gw_rdg_belowpeak_column

  ! Parameterization of high-drag regimes and trapped lee-waves for CAM, for
  ! column icol and one ridge: gw_rdg_break_trap per column (same
  ! arithmetic; its where blocks per level). m2 and phswkb are work arrays
  ! (ncol, pver) and (ncol, pver+1); only column icol is used.
  subroutine gw_rdg_break_trap_column(icol, pver, pi, &
                                      zi, nm, ni, ubm, ubi, rhoi, kwvrdg, bwv, tlb, wbr, &
                                      src_level, tlb_level, &
                                      hdspwv, hdspdw, mxdis, &
                                      tauoro, taudsw, tau, m2, phswkb, &
                                      ldo_trapped_waves)
    !$acc routine seq
    integer, intent(in) :: icol, pver
    real(kind_phys), intent(in) :: pi
    real(kind_phys), intent(in) :: zi(:, :), nm(:, :), ni(:, :)
    real(kind_phys), intent(in) :: ubm(:, :), ubi(:, :), rhoi(:, :)
    real(kind_phys), intent(in) :: kwvrdg(:), bwv(:), tlb(:)
    real(kind_phys), intent(inout) :: wbr(:)
    integer, intent(inout) :: src_level(:), tlb_level(:)
    real(kind_phys), intent(in) :: hdspwv(:), hdspdw(:)
    ! Ridge height (m), for this ridge.
    real(kind_phys), intent(in) :: mxdis
    real(kind_phys), intent(inout) :: tauoro(:)
    real(kind_phys), intent(in) :: taudsw(:)
    real(kind_phys), intent(inout) :: tau(:, 0:, :)
    real(kind_phys), intent(inout) :: m2(:, :), phswkb(:, :)
    logical, intent(in) :: ldo_trapped_waves

    integer :: k, kp1, non_hydro
    real(kind_phys) :: delz, tausat, trn, wbrx, mxtau
    real(kind_phys) :: wdth_kwv_scale
    integer :: trn_level

    if (ldo_trapped_waves) then
      non_hydro = 1
    else
      non_hydro = 0
    end if

    wdth_kwv_scale = 1._kind_phys

    ! Calculate vertical wavenumber**2
    !---------------------------------
    do k = 1, pver
      m2(icol, k) = (nm(icol, k)/(abs(ubm(icol, k)) + .01_kind_phys))**2
    end do
    do k = pver, 1, -1
      m2(icol, k) = m2(icol, k) - non_hydro*(wdth_kwv_scale*kwvrdg(icol))**2
      ! sweeping up, zero out m2 above first occurence
      ! of m2(:,k)<=0
      kp1 = min(k + 1, pver)
      if ((m2(icol, k) <= 0.0_kind_phys) .or. (m2(icol, kp1) <= 0.0_kind_phys)) then
        m2(icol, k) = 0._kind_phys
      end if
    end do

    ! Take square root of m**2 and
    ! do vertical integral to find
    ! WKB phase.
    !-----------------------------
    do k = 1, pver
      m2(icol, k) = SQRT(m2(icol, k))
    end do
    do k = 1, pver + 1
      phswkb(icol, k) = 0
    end do
    do k = pver, 1, -1
      if (zi(icol, k) > tlb(icol)) then
        delz = min(zi(icol, k) - zi(icol, k + 1), zi(icol, k) - tlb(icol))
        phswkb(icol, k) = phswkb(icol, k + 1) + m2(icol, k)*delz
      end if
    end do

    ! Identify top edge of layer in which phswkb reaches 3*pi/2
    ! - approximately the "breaking level"
    !----------------------------------------------------------
    wbr(icol) = 0._kind_phys
    wbrx = 0._kind_phys
    if (do_smooth_regimes) then
      do k = pver, 1, -1
        if ((phswkb(icol, k + 1) < 1.5_kind_phys*pi) .and. (phswkb(icol, k) >= 1.5_kind_phys*pi) &
            .and. (hdspdw(icol) > hdspwv(icol))) then
          wbr(icol) = zi(icol, k)
          ! Extrapolation to make regime
          ! transitions smoother
          wbrx = zi(icol, k) - (phswkb(icol, k) - 1.5_kind_phys*pi) &
                 /(m2(icol, k) + 1.e-6_kind_phys)
          src_level(icol) = k - 1
        end if
      end do
    else
      do k = pver, 1, -1
        if ((phswkb(icol, k + 1) < 1.5_kind_phys*pi) .and. (phswkb(icol, k) >= 1.5_kind_phys*pi) &
            .and. (hdspdw(icol) > hdspwv(icol))) then
          wbr(icol) = zi(icol, k)
          src_level(icol) = k
        end if
      end do
    end if

    ! Adjust tauoro at new source levels if needed.
    ! This is problematic if Fr_c<1.0. Not sure why.
    !----------------------------------------------------------
    if (do_adjust_tauoro) then
      if (wbr(icol) > 0._kind_phys) then
        tausat = (Fr_c**2)*kwvrdg(icol)*rhoi(icol, src_level(icol)) &
                 *abs(ubi(icol, src_level(icol)))**3 &
                 /ni(icol, src_level(icol))
        tauoro(icol) = min(tauoro(icol), tausat)
      end if
    end if

    if (do_smooth_regimes) then
      do k = 1, pver + 1
        if ((zi(icol, k) <= wbr(icol)) .and. (zi(icol, k) > tlb(icol))) then
          tau(icol, 0, k) = tauoro(icol) + (taudsw(icol) - tauoro(icol))* &
                            (wbrx - zi(icol, k))/ &
                            (wbrx - tlb(icol))
          tau(icol, 0, k) = max(tau(icol, 0, k), tauoro(icol))
        end if
      end do
    else
      ! Following is for backwards B4B compatibility with earlier versions
      ! ("N1" and "N5" -- Note: "N5" used do_backward_compat=.true.)
      if (.not. do_backward_compat) then
        do k = 1, pver + 1
          if ((zi(icol, k) < wbr(icol)) .and. (zi(icol, k) >= tlb(icol))) then
            tau(icol, 0, k) = tauoro(icol) + (taudsw(icol) - tauoro(icol))* &
                              (wbr(icol) - zi(icol, k))/ &
                              (wbr(icol) - tlb(icol))
          end if
        end do
      else
        do k = 1, pver + 1
          if ((zi(icol, k) <= wbr(icol)) .and. (zi(icol, k) > tlb(icol))) then
            tau(icol, 0, k) = tauoro(icol) + (taudsw(icol) - tauoro(icol))* &
                              (wbr(icol) - zi(icol, k))/ &
                              (wbr(icol) - tlb(icol))
          end if
        end do
      end if
    end if

    if (ldo_trapped_waves) then

      ! Identify top edge of layer in which Scorer param drops below 0
      ! - approximately the "turning level"
      !----------------------------------------------------------
      trn = 1.e8_kind_phys
      trn_level = 0 ! pver+1
      if (m2(icol, pver) <= 0._kind_phys) then
        trn = zi(icol, pver)
        trn_level = pver
      end if
      do k = pver - 1, 1, -1
        if ((m2(icol, k + 1) > 0._kind_phys) .and. (m2(icol, k) <= 0._kind_phys)) then
          trn = zi(icol, k)
          trn_level = k
        end if
      end do

      ! Case: Turning below mountain top
      if ((trn < mxdis) .and. (trn_level >= 1)) then
        mxtau = max(tauoro(icol), taudsw(icol))
        do k = 1, pver + 1
          tau(icol, 0, k) = tau(icol, 0, k) - mxtau
          tau(icol, 0, k) = max(tau(icol, 0, k), 0._kind_phys)
        end do
        do k = 1, tlb_level(icol)
          tau(icol, 0, k) = 0._kind_phys
        end do
        src_level(icol) = 1 ! disable any more tau calculation
      end if
      ! Case: Turning but no breaking
      if ((wbr(icol) == 0._kind_phys) .and. (trn > mxdis) .and. (trn_level >= 1)) then
        do k = 1, pver + 1
          if ((zi(icol, k) <= trn) .and. (zi(icol, k) >= bwv(icol))) then
            tau(icol, 0, k) = tauoro(icol)* &
                              (trn - zi(icol, k))/ &
                              (trn - bwv(icol))
          end if
        end do
        src_level(icol) = 1 ! disable any more tau calculation
      end if
      ! Case: Turning AND breaking. Turning ABOVE breaking
      if ((wbr(icol) > 0._kind_phys) .and. (trn >= wbr(icol)) .and. (trn_level >= 1)) then
        do k = 1, pver + 1
          if ((zi(icol, k) <= trn) .and. (zi(icol, k) >= wbr(icol))) then
            tau(icol, 0, k) = tauoro(icol)* &
                              (trn - zi(icol, k))/ &
                              (trn - wbr(icol))
          end if
        end do
        src_level(icol) = 1 ! disable any more tau calculation
      end if
      ! Case: Turning AND breaking. Turning BELOW breaking
      if ((wbr(icol) > 0._kind_phys) .and. (trn < wbr(icol)) .and. (trn_level >= 1)) then
        tauoro(icol) = 0._kind_phys
        do k = 1, pver + 1
          if ((zi(icol, k) < wbr(icol)) .and. (zi(icol, k) >= tlb(icol))) then
            tau(icol, 0, k) = tauoro(icol) + (taudsw(icol) - tauoro(icol))* &
                              (wbr(icol) - zi(icol, k))/ &
                              (wbr(icol) - tlb(icol))
          end if
        end do
        src_level(icol) = 1 ! disable any more tau calculation
      end if
    end if

  end subroutine gw_rdg_break_trap_column

  ! Add one source's tendencies and stress to the totals, for column icol
  ! (the former all-column accumulation of gw_rdg_calc, same order).
  subroutine gw_rdg_accumulate_column(icol, pver, pcnst, utgw, vtgw, ttgw, qtgw, tau, xv, yv, &
                                      utrdg, vtrdg, ttrdg, u_tend, v_tend, s_tend, q_tend, &
                                      taurx, taury)
    !$acc routine seq
    integer, intent(in) :: icol, pver, pcnst
    real(kind_phys), intent(in) :: utgw(:, :), vtgw(:, :), ttgw(:, :), qtgw(:, :, :)
    real(kind_phys), intent(in) :: tau(:, 0:, :)
    real(kind_phys), intent(in) :: xv(:), yv(:)
    real(kind_phys), intent(inout) :: utrdg(:, :), vtrdg(:, :), ttrdg(:, :)
    real(kind_phys), intent(inout) :: u_tend(:, :), v_tend(:, :), s_tend(:, :), q_tend(:, :, :)
    real(kind_phys), intent(inout) :: taurx(:, :), taury(:, :)

    integer :: k, m
    ! Wave stress of this source in zonal/meridional direction
    real(kind_phys) :: taurx0, taury0

    do k = 1, pver
      ! diagnostics
      utrdg(icol, k) = utrdg(icol, k) + utgw(icol, k)
      vtrdg(icol, k) = vtrdg(icol, k) + vtgw(icol, k)
      ttrdg(icol, k) = ttrdg(icol, k) + ttgw(icol, k)
      ! physics tendencies
      u_tend(icol, k) = u_tend(icol, k) + utgw(icol, k)
      v_tend(icol, k) = v_tend(icol, k) + vtgw(icol, k)
      s_tend(icol, k) = s_tend(icol, k) + ttgw(icol, k)
    end do

    do m = 1, pcnst
      do k = 1, pver
        q_tend(icol, k, m) = q_tend(icol, k, m) + qtgw(icol, k, m)
      end do
    end do

    do k = 1, pver + 1
      taurx0 = tau(icol, 0, k)*xv(icol)
      taury0 = tau(icol, 0, k)*yv(icol)
      taurx(icol, k) = taurx(icol, k) + taurx0
      taury(icol, k) = taury(icol, k) + taury0
    end do

  end subroutine gw_rdg_accumulate_column

  ! Ridge orographic gravity wave drag, all ridges and the residual source.
  ! Device code: per ridge, one column kernel for the source (gw_rdg_src,
  ! gw_rdg_belowpeak, gw_rdg_break_trap per column) with the lowest source
  ! and tendency levels over all columns (gw_drag_prof's maxval), then one
  ! for the drag profile and the totals. The arrays are on the device (the
  ! run routines' data regions); the work arrays are created here.
  subroutine gw_rdg_calc(band_oro, &
                         vramp, &
                         pver, ncol, pcnst, n_rdg, dt, pi, cpair, rair, &
                         u, v, t, pint, piln, zi, &
                         nm, ni, rhoi, kvtt, q, dse, &
                         effgw_rdg, effgw_rdg_max, &
                         effgw_rdg_resid, luse_gw_rdg_resid, &
                         hwdth, clngt, gbxar, &
                         mxdis, angll, anixy, &
                         isovar, isowgt, &
                         rdg_cd_llb, trpd_leewv, &
                         u_tend, v_tend, s_tend, q_tend, flx_heat, &
                         taurx, taury, &
                         tauardgx, tauardgy, &
                         utrdg, vtrdg, ttrdg, &
                         errmsg, errflg)

    use gw_common, only: GWBand, gw_drag_prof_column, energy_change_column
    use atmos_phys_fin_vol_solver, only: fin_vol_coords_column

    type(GWBand), intent(in) :: band_oro
    real(kind_phys), intent(in) :: vramp(:)
    integer, intent(in) :: pver
    integer, intent(in) :: ncol         ! number of atmospheric columns
    integer, intent(in) :: pcnst        ! number of atmospheric constituents
    integer, intent(in) :: n_rdg
    real(kind_phys), intent(in) :: dt           ! Time step.
    real(kind_phys), intent(in) :: pi
    real(kind_phys), intent(in) :: cpair
    real(kind_phys), intent(in) :: rair

    real(kind_phys), intent(in) :: u(:, :)    ! Midpoint zonal winds. ( m s-1)
    real(kind_phys), intent(in) :: v(:, :)    ! Midpoint meridional winds. ( m s-1)
    real(kind_phys), intent(in) :: t(:, :)    ! Midpoint temperatures. (K)
    real(kind_phys), intent(in) :: pint(:, :) ! Air pressure at interfaces (Pa)
    real(kind_phys), intent(in) :: piln(:, :)  ! Log of interface pressures.
    real(kind_phys), intent(in) :: zi(:, :) ! Interface altitudes above ground (m).
    real(kind_phys), intent(in) :: nm(:, :)   ! Midpoint Brunt-Vaisalla frequencies (s-1).
    real(kind_phys), intent(in) :: ni(:, :) ! Interface Brunt-Vaisalla frequencies (s-1).
    real(kind_phys), intent(in) :: rhoi(:, :) ! Interface density (kg m-3).
    real(kind_phys), intent(in) :: kvtt(:, :) ! Molecular thermal diffusivity.
    real(kind_phys), intent(in) :: q(:, :, :)        ! Constituent array.
    real(kind_phys), intent(in) :: dse(:, :)  ! Dry static energy.

    real(kind_phys), intent(in) :: effgw_rdg       ! Tendency efficiency.
    real(kind_phys), intent(in) :: effgw_rdg_max
    real(kind_phys), intent(in) :: effgw_rdg_resid  ! Tendency efficiency.
    logical, intent(in) :: luse_gw_rdg_resid ! On-Off switch
    real(kind_phys), intent(in) :: hwdth(:, :) ! width of ridges.
    real(kind_phys), intent(in) :: clngt(:, :) ! length of ridges.
    real(kind_phys), intent(in) :: gbxar(:)      ! gridbox area

    real(kind_phys), intent(in) :: mxdis(:, :) ! Height estimate for ridge (m).
    real(kind_phys), intent(in) :: angll(:, :) ! orientation of ridges.
    real(kind_phys), intent(in) :: anixy(:, :) ! Anisotropy parameter.

    real(kind_phys), intent(in) :: isovar(:)     ! sqrt of residual variance
    real(kind_phys), intent(in) :: isowgt(:)     ! area frac of residual variance

    real(kind_phys), intent(in) :: rdg_cd_llb      ! Drag coefficient for low-level flow
    logical, intent(in) :: trpd_leewv

    real(kind_phys), intent(inout) :: s_tend(:, :)   ! temperature (K)
    real(kind_phys), intent(inout) :: u_tend(:, :)   ! meridional wind
    real(kind_phys), intent(inout) :: v_tend(:, :)   ! zonal wind
    real(kind_phys), intent(inout) :: q_tend(:, :, :) ! constituent array

    real(kind_phys), intent(inout) :: flx_heat(:)

    ! for diagnostic output
    real(kind_phys), intent(inout) :: taurx(:, :) ! wave stress in zonal direction [N m-2]
    real(kind_phys), intent(inout) :: taury(:, :) ! wave stress in meridional direction [N m-2]
    real(kind_phys), intent(inout) :: tauardgx(:, :) ! ridge based momentum flux profile, zonal, interfaces [N m-2]
    real(kind_phys), intent(inout) :: tauardgy(:, :) ! ridge based momentum flux profile, meridional, interfaces [N m-2]
    real(kind_phys), intent(inout) :: utrdg(:, :) ! tendency accummulators
    real(kind_phys), intent(inout) :: vtrdg(:, :)
    real(kind_phys), intent(inout) :: ttrdg(:, :)

    character(len=512), intent(out)               :: errmsg
    integer, intent(out)                          :: errflg

    !---------------------------Local storage-------------------------------

    integer :: i, k, m, nn

    ! Isotropic source flag [anisotropic orography].
    integer  :: isoflag(ncol)

    ! horiz wavenumber [anisotropic orography].
    real(kind_phys) :: kwvrdg(ncol)

    ! Efficiency for a gravity wave source.
    real(kind_phys) :: effgw(ncol)

    ! Indices of top gravity wave source level and lowest level where wind
    ! tendencies are allowed.
    integer :: src_level(ncol)
    integer :: tend_level(ncol)
    integer :: bwv_level(ncol)
    integer :: tlb_level(ncol)

    ! Projection of wind at midpoints and interfaces.
    real(kind_phys) :: ubm(ncol, pver)
    real(kind_phys) :: ubi(ncol, pver + 1)

    ! Unit vectors of source wind (zonal and meridional components).
    real(kind_phys) :: xv(ncol)
    real(kind_phys) :: yv(ncol)

    ! Averages over source region.
    real(kind_phys) :: ubmsrc(ncol) ! On-ridge wind.
    real(kind_phys) :: usrc(ncol)   ! Zonal wind.
    real(kind_phys) :: vsrc(ncol)   ! Meridional wind.
    real(kind_phys) :: nsrc(ncol)   ! B-V frequency.
    real(kind_phys) :: rsrc(ncol)   ! Density.

    ! normalized wavenumber
    real(kind_phys) :: m2src(ncol)

    ! Top of low-level flow layer.
    real(kind_phys) :: tlb(ncol)

    ! Bottom of linear wave region.
    real(kind_phys) :: bwv(ncol)

    ! Froude numbers for flow/drag regimes
    real(kind_phys) :: Fr1(ncol)
    real(kind_phys) :: Fr2(ncol)
    real(kind_phys) :: Frx(ncol)

    ! Wave Reynolds stresses at source level
    real(kind_phys) :: tauoro(ncol)
    real(kind_phys) :: taudsw(ncol)

    ! Surface streamline displacement height for linear waves.
    real(kind_phys) :: hdspwv(ncol)

    ! Surface streamline displacement height for downslope wind regime.
    real(kind_phys) :: hdspdw(ncol)

    ! Wave breaking level
    real(kind_phys) :: wbr(ncol)

    ! Work arrays of gw_rdg_break_trap_column: vertical wavenumber, WKB phase.
    real(kind_phys) :: m2(ncol, pver)
    real(kind_phys) :: phswkb(ncol, pver + 1)

    real(kind_phys) :: utgw(ncol, pver)       ! zonal wind tendency
    real(kind_phys) :: vtgw(ncol, pver)       ! meridional wind tendency
    real(kind_phys) :: ttgw(ncol, pver)       ! temperature tendency
    real(kind_phys) :: qtgw(ncol, pver, pcnst) ! constituents tendencies

    ! Effective gravity wave diffusivity at interfaces.
    real(kind_phys) :: egwdffi(ncol, pver + 1)

    ! Temperature tendencies from diffusion and kinetic energy.
    real(kind_phys) :: dttdf(ncol, pver)
    real(kind_phys) :: dttke(ncol, pver)

    ! Energy change used by fixer.
    real(kind_phys) :: de(ncol)

    ! Wavenumber fields
    real(kind_phys) :: tau(ncol, -band_oro%ngwv:band_oro%ngwv, pver+1) ! wave Reynolds stress
    real(kind_phys) :: gwut(ncol, pver, -band_oro%ngwv:band_oro%ngwv)  ! gravity wave wind tendency for each wave
    real(kind_phys) :: phase_speeds(ncol, -band_oro%ngwv:band_oro%ngwv)! Wave phase speeds for each column

    ! Pressure coordinates from pint (Coords1D's mid, del, rdel, rdst).
    real(kind_phys) :: mid(ncol, pver), del(ncol, pver), rdel(ncol, pver)
    real(kind_phys) :: rdst(ncol, pver-1)

    ! Work arrays of gw_drag_prof_column.
    real(kind_phys) :: egwdffm(ncol, pver), dpidz_sq(ncol, pver+1)
    real(kind_phys) :: ca(ncol, pver), ze(ncol, pver), dnom(ncol, pver)
    real(kind_phys) :: qwork(ncol, pver)

    ! Band and settings as kernel scalars.
    integer         :: ngwv
    real(kind_phys) :: kwv, effkwv, satfac
    logical         :: do_vdiff

    ! Lowest source and tendency levels over all columns.
    integer :: kbot_src, kbot_tend

    errmsg = ''
    errflg = 0

    !--------------------------------------------------------------------------
    ! Check that ngwv is equal to zero, otherwise end the job
    !--------------------------------------------------------------------------
    if (band_oro%ngwv /= 0) then
      errmsg = 'gw_rdg_src: band%ngwv must be zero but it is not'
      errflg = 1
      return
    end if

    ngwv     = band_oro%ngwv
    kwv      = band_oro%kwv
    effkwv   = band_oro%effkwv
    satfac   = 1._kind_phys
    do_vdiff = gw_rdg_do_vdiff

    !$acc data create(isoflag, kwvrdg, effgw, src_level, tend_level, bwv_level, tlb_level, &
    !$acc             ubm, ubi, xv, yv, ubmsrc, usrc, vsrc, nsrc, rsrc, m2src, tlb, bwv, &
    !$acc             Fr1, Fr2, Frx, tauoro, taudsw, hdspwv, hdspdw, wbr, m2, phswkb, &
    !$acc             utgw, vtgw, ttgw, qtgw, egwdffi, dttdf, dttke, de, tau, gwut, &
    !$acc             phase_speeds, mid, del, rdel, rdst, egwdffm, dpidz_sq, ca, ze, dnom, qwork)

    ! Pressure coordinates; initialize accumulated momentum fluxes and
    ! tendencies.
    !$acc parallel loop gang vector default(present) private(k)
    do i = 1, ncol
      call fin_vol_coords_column(i, pver, pint, mid, del, rdel, rdst)
      !$acc loop seq
      do k = 1, pver + 1
        taurx(i, k) = 0._kind_phys
        taury(i, k) = 0._kind_phys
      end do
      !$acc loop seq
      do k = 1, pver
        ttrdg(i, k) = 0._kind_phys
        utrdg(i, k) = 0._kind_phys
        vtrdg(i, k) = 0._kind_phys
      end do
    end do

    do nn = 1, n_rdg
      ! Ridge source, below-peak regimes, breaking and trapping.
      kbot_src = -huge(1)
      kbot_tend = -huge(1)
      !$acc parallel loop gang vector default(present) reduction(max:kbot_src, kbot_tend)
      do i = 1, ncol
        kwvrdg(i) = 0.001_kind_phys/(hwdth(i, nn) + 0.001_kind_phys)
        isoflag(i) = 0
        effgw(i) = effgw_rdg*(hwdth(i, nn)*clngt(i, nn))/gbxar(i)
        effgw(i) = min(effgw_rdg_max, effgw(i))

        call gw_rdg_src_column(i, pver, pi, rair, mid, del, pint, &
                               u, v, t, mxdis(i, nn), angll(i, nn), anixy(i, nn), kwvrdg, isoflag, &
                               zi, nm, src_level, tend_level, bwv_level, tlb_level, tau, &
                               ubm, ubi, xv, yv, ubmsrc, usrc, vsrc, nsrc, rsrc, m2src, &
                               tlb, bwv, Fr1, Fr2, Frx, phase_speeds)

        call gw_rdg_belowpeak_column(i, pver, rdg_cd_llb, &
                                     mxdis(i, nn), anixy(i, nn), kwvrdg, zi, ni, rhoi, &
                                     src_level, tau, &
                                     ubmsrc, nsrc, rsrc, m2src, tlb, bwv, Fr1, Fr2, Frx, &
                                     tauoro, taudsw, hdspwv, hdspdw)

        call gw_rdg_break_trap_column(i, pver, pi, &
                                      zi, nm, ni, ubm, ubi, rhoi, kwvrdg, bwv, tlb, wbr, &
                                      src_level, tlb_level, hdspwv, hdspdw, mxdis(i, nn), &
                                      tauoro, taudsw, tau, m2, phswkb, trpd_leewv)

        kbot_src = max(kbot_src, src_level(i))
        kbot_tend = max(kbot_tend, tend_level(i))
      end do

      ! Drag profile, and the ridge's tendencies and stress added to the
      ! totals.
      !$acc parallel loop gang vector default(present)
      do i = 1, ncol
        call gw_drag_prof_column(i, ngwv, kwv, effkwv, kbot_src, kbot_tend, &
                                 src_level, tend_level, dt, &
                                 t, vramp, piln, rhoi, nm, ni, ubm, ubi, xv, yv, &
                                 effgw, phase_speeds, kvtt, q, dse, del, rdel, rdst, &
                                 tau, utgw, vtgw, ttgw, qtgw, egwdffi, gwut, dttdf, dttke, &
                                 egwdffm, dpidz_sq, ca, ze, dnom, qwork, &
                                 kwvrdg=kwvrdg, satfac_in=satfac, lapply_vdiff=do_vdiff)

        call gw_rdg_accumulate_column(i, pver, pcnst, utgw, vtgw, ttgw, qtgw, tau, xv, yv, &
                                      utrdg, vtrdg, ttrdg, u_tend, v_tend, s_tend, q_tend, &
                                      taurx, taury)
      end do

    end do ! end of loop over multiple ridges

    ! Save ridge-based momentum profile before residual is applied, for diagnostics.
    !$acc parallel loop gang vector collapse(2) default(present)
    do k = 1, pver + 1
      do i = 1, ncol
        tauardgx(i, k) = taurx(i, k)
        tauardgy(i, k) = taury(i, k)
      end do
    end do

    if (luse_gw_rdg_resid) then
      ! Add additional GW from residual variance. Assumed isotropic
      kbot_src = -huge(1)
      kbot_tend = -huge(1)
      !$acc parallel loop gang vector default(present) reduction(max:kbot_src, kbot_tend)
      do i = 1, ncol
        kwvrdg(i) = 1e-5_kind_phys
        effgw(i) = effgw_rdg_resid*isowgt(i)
        tauoro(i) = 0._kind_phys

        call gw_rdg_resid_src_column(i, pver, rair, mid, del, pint, &
                                     u, v, t, isovar(i), kwvrdg, zi, nm, &
                                     src_level, tend_level, tau, ubm, ubi, xv, yv, &
                                     ubmsrc, usrc, vsrc, nsrc, rsrc, m2src, phase_speeds, tauoro)

        kbot_src = max(kbot_src, src_level(i))
        kbot_tend = max(kbot_tend, tend_level(i))
      end do

      !$acc parallel loop gang vector default(present)
      do i = 1, ncol
        call gw_drag_prof_column(i, ngwv, kwv, effkwv, kbot_src, kbot_tend, &
                                 src_level, tend_level, dt, &
                                 t, vramp, piln, rhoi, nm, ni, ubm, ubi, xv, yv, &
                                 effgw, phase_speeds, kvtt, q, dse, del, rdel, rdst, &
                                 tau, utgw, vtgw, ttgw, qtgw, egwdffi, gwut, dttdf, dttke, &
                                 egwdffm, dpidz_sq, ca, ze, dnom, qwork, &
                                 kwvrdg=kwvrdg, satfac_in=satfac, lapply_vdiff=do_vdiff)

        call gw_rdg_accumulate_column(i, pver, pcnst, utgw, vtgw, ttgw, qtgw, tau, xv, yv, &
                                      utrdg, vtrdg, ttrdg, u_tend, v_tend, s_tend, q_tend, &
                                      taurx, taury)
      end do
    end if ! end of residual variance calc

    ! Calculate energy change for output to CAM's energy checker; convert T
    ! tendency to K s-1.
    ! FIXME: some places use cpairv (e.g., orographic) but cpair is used here. hplin 8/14/25
    !$acc parallel loop gang vector default(present) private(k)
    do i = 1, ncol
      call energy_change_column(i, pver, dt, del, u, v, u_tend, v_tend, s_tend, de)
      flx_heat(i) = de(i)
      !$acc loop seq
      do k = 1, pver
        ttrdg(i, k) = ttrdg(i, k) / cpair
      end do
    end do

    !$acc end data

  end subroutine gw_rdg_calc

end module gravity_wave_drag_ridge
