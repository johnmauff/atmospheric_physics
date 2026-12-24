! Park cloud macrophysics
! Extracted from cldwat2m_macro.F90 and macrop_driver.F90.
! Park, S., Bretherton, C. S., and Rasch, P. J.: Integrating Cloud Processes
! in the Commmunity Atmosphere Model, Version 5
! https://doi.org/10.1175/JCLI-D-14-00087.1
! Original author: Sungsu Park
module park_macrophysics
  use ccpp_kinds, only: kind_phys
  use wv_saturation, only: qsat_water, findsp
  use compute_cloud_fraction_two_moment, only: astG_PDF_single, astG_RHU_single, &
                                               aist_single, aist_point
  use ccpp_scheme_utils, only: ccpp_constituent_index

  implicit none
  private

  public :: park_macrophysics_init
  public :: park_macrophysics_run

  ! ------------------------------------------------------------------------------- !
  ! Parameter used for selecting generalized critical RH for liquid and ice stratus !
  ! ------------------------------------------------------------------------------- !

  integer         :: i_rhminl    ! This is for liquid stratus fraction.
  ! If 0 : Original fixed critical RH from the namelist.
  ! If 1 : Add convective detrainment effect on the above '0' option.
  !        In this case, 'tau_detw' [s] should be specified below.
  ! If 2 : Use fully scale-adaptive method.
  !        In this case, 'tau_detw' [s] and 'c_aniso' [no unit] should
  !        be specified below.

  integer         :: i_rhmini    ! This is for ice stratus fraction.
  ! If 0 : Original fixed critical RH from the namelist.
  ! If 1 : Add convective detrainment effect on the above '0' option.
  !        In this case, 'tau_deti' [s] should be specified below.
  ! If 2 : Use fully scale-adaptive method.
  !        In this case, 'tau_deti' [s] and 'c_aniso' [no unit] should
  !        be specified below.
  ! Note that 'micro_mg_cam' is using below 'rhmini_const', regardless
  ! of 'i_rhmini'.  This connection should be built in future.

  ! Dissipation time scale of convective liquid condensate detrained into the clear portion. [hr]. 0.5-3 hr is possible.
  real(kind_phys), parameter :: tau_detw = 100._kind_phys
  ! Dissipation time scale of convective ice condensate detrained into the clear portion. [hr]. 0.5-3 hr is possible.
  real(kind_phys), parameter :: tau_deti = 1._kind_phys
  ! Inverse of anisotropic factor of PBL turbulence
  real(kind_phys), parameter :: c_aniso = 1._kind_phys

  ! ----------------------------- !
  ! Parameters for Liquid Stratus !
  ! ----------------------------- !

  logical,         parameter :: CAMstfrac = .false.        ! If .true. (.false.),
  ! use Slingo (triangular PDF-based) liquid stratus fraction
  real(kind_phys), parameter :: qlst_min = 2.e-5_kind_phys ! Minimum in-stratus LWC constraint [ kg kg-1 ]
  real(kind_phys), parameter :: qlst_max = 3.e-3_kind_phys ! Maximum in-stratus LWC constraint [ kg kg-1 ]
  real(kind_phys), parameter :: cc = 0.1_kind_phys         ! For newly formed/dissipated in-stratus CWC ( 0 <= cc <= 1 )
  integer,         parameter :: niter = 2                  ! For iterative computation of QQ with 'ramda' below.
  real(kind_phys), parameter :: ramda = 0.5_kind_phys      ! Explicit : ramda = 0, Implicit : ramda = 1 ( 0<= ramda <= 1 )
  real(kind_phys), private   :: rhminl_const               ! Critical RH for low-level  liquid stratus clouds
  real(kind_phys), private   :: rhminl_adj_land_const      ! rhminl adjustment for snowfree land
  real(kind_phys), private   :: rhminh_const               ! Critical RH for high-level liquid stratus clouds
  real(kind_phys), private   :: rhmini_const               ! Minimum RH for ice cloud fraction > 0
  real(kind_phys), private   :: rhmaxi_const               ! Maximum RH for ice cloud fraction
  real(kind_phys), private   :: premit                     ! Top    height for mid-level liquid stratus fraction
  real(kind_phys), private   :: premib                     ! Bottom height for mid-level liquid stratus fraction

  real(kind_phys), parameter :: qsmall = 1.e-18_kind_phys  ! Smallest mixing ratio considered in the macrophysics

  ! Module-level iulog for logging
  integer         :: iulog

  ! Module-level physical constants (set at the start of park_macrophysics_run;
  ! device copies for the routines the GPU kernels call)
  real(kind_phys) :: latvap = -1._kind_phys
  real(kind_phys) :: cpair = -1._kind_phys
  real(kind_phys) :: latice = -1._kind_phys
  !$acc declare create(latvap, cpair, latice)

  ! Conditions found on the device, reported by park_macrophysics_run after its
  ! kernels (indices of its diag array)
  integer, parameter :: diag_findsp = 1            ! findsp failed (fatal, as findsp_vc)
  integer, parameter :: diag_instratus_case1 = 2   ! 'Impossible case1 in instratus_condensate'
  integer, parameter :: diag_instratus_case2 = 3   ! 'Impossible case2 in instratus_condensate'
  integer, parameter :: diag_gaussj_singular = 4   ! 'singular matrix in gaussj'
  integer, parameter :: diag_positive_moisture = 5 ! 'Full positive_moisture is impossible in Park Macro'
  integer, parameter :: n_diag = 5

contains

  ! Initialize constants for the liquid stratiform macrophysics
!> \section arg_table_park_macrophysics_init Argument Table
!! \htmlinclude park_macrophysics_init.html
  subroutine park_macrophysics_init(rhminl_opt_in, rhmini_opt_in, &
                                    rhminl_in, rhminl_adj_land_in, rhminh_in, rhmini_in, rhmaxi_in, &
                                    premit_in, premib_in, &
                                    iulog_in, masterproc_in, errmsg, errflg)

    integer,         intent(in) :: rhminl_opt_in          ! Method for liquid stratus critical RH (see i_rhminl) [flag]
    integer,         intent(in) :: rhmini_opt_in          ! Method for ice stratus critical RH (see i_rhmini) [flag]
    real(kind_phys), intent(in) :: rhminl_in              ! Critical RH for low-level liquid stratus [1]
    real(kind_phys), intent(in) :: rhminl_adj_land_in     ! Reduction of rhminl over snowfree land [1]
    real(kind_phys), intent(in) :: rhminh_in              ! Critical RH for high-level liquid stratus [1]
    real(kind_phys), intent(in) :: rhmini_in              ! Minimum RH for ice cloud fraction > 0 [1]
    real(kind_phys), intent(in) :: rhmaxi_in              ! RH at which ice cloud fraction reaches 1 [1]
    real(kind_phys), intent(in) :: premit_in              ! Top pressure for mid-level liquid stratus region [Pa]
    real(kind_phys), intent(in) :: premib_in              ! Bottom pressure for mid-level liquid stratus region [Pa]
    integer,         intent(in) :: iulog_in
    logical,         intent(in) :: masterproc_in
    character(len=512), intent(out) :: errmsg
    integer,            intent(out) :: errflg

    errmsg = ''
    errflg = 0

    i_rhminl = rhminl_opt_in
    i_rhmini = rhmini_opt_in

    rhminl_const = rhminl_in
    rhminl_adj_land_const = rhminl_adj_land_in
    rhminh_const = rhminh_in
    rhmini_const = rhmini_in
    rhmaxi_const = rhmaxi_in
    premit = premit_in
    premib = premib_in

    iulog = iulog_in

    if (masterproc_in) then
      write (iulog, *) 'Park Macrophysics Parameters'
      write (iulog, *) '  rhminl          = ', rhminl_const
      write (iulog, *) '  rhminl_adj_land = ', rhminl_adj_land_const
      write (iulog, *) '  rhminh          = ', rhminh_const
      write (iulog, *) '  rhmini          = ', rhmini_const
      write (iulog, *) '  rhmaxi          = ', rhmaxi_const
      write (iulog, *) '  premit          = ', premit
      write (iulog, *) '  premib          = ', premib
      write (iulog, *) '  i_rhminl        = ', i_rhminl
      write (iulog, *) '  i_rhmini        = ', i_rhmini
    end if

  end subroutine park_macrophysics_init

  ! Stratiform Liquid Macrophysics
  !
  ! In the CAM5 physics loop (macro -> micro -> advection -> macro...),
  ! external forcings applied between consecutive macrophysics calls are
  ! separated into three non-overlapping categories:
  !   A_*: Advective forcing (dynamics, radiation, other physics -- everything
  !        except microphysics and detrainment). Computed internally as
  !        (current_state - equilibrium_state)/dt - C_*.
  !   C_*: Microphysical forcing (tendencies from cloud microphysics).
  !        Input as CC_T, CC_qv, CC_ql, CC_qi, CC_nl, CC_ni, CC_qlst.
  !   D_*: Detrainment forcing (convective condensate detrained into the
  !        environment). Input as dlf_T, dlf_qv, dlf_ql, dlf_qi, dlf_nl, dlf_ni.
!> \section arg_table_park_macrophysics_run Argument Table
!! \htmlinclude park_macrophysics_run.html
  subroutine park_macrophysics_run( &
    ncol, pver, top_lev, nstep, &
    dtime, &
    cpair_in, latvap_in, latice_in, &
    qmin, &
    t, q_wv, cldliq, cldice, numliq, numice, &
    pmid, pdel, &
    tcwat, qcwat, lcwat, iccwat, nlwat, niwat, &
    CC_T, CC_qv, CC_ql, CC_qi, CC_nl, CC_ni, CC_qlst, &
    dlf_T, dlf_qv, dlf_ql, dlf_qi, dlf_nl, dlf_ni, &
    numliq_tend_detrain, &
    concld_old, concld, &
    landfrac, snowh, &
    do_cldice, &
    tlat, qvlat, qcten, qiten, ncten, niten, nlwat_bfb, &
    cmeliq, qvadj, qladj, qiadj, qllim, qilim, &
    cld, alst, aist, qlst, qist, ast, &
    rhmin_liq, rhmin_ice, &
    scheme_name, errmsg, errflg)

    ! Input arguments
    integer,                           intent(in)    :: ncol
    integer,                           intent(in)    :: pver
    integer,                           intent(in)    :: top_lev
    integer,                           intent(in)    :: nstep
    real(kind_phys),                   intent(in)    :: dtime              ! Physics timestep [s]
    real(kind_phys),                   intent(in)    :: cpair_in           ! Specific heat of dry air at constant pressure [J kg-1 K-1]
    real(kind_phys),                   intent(in)    :: latvap_in          ! Latent heat of vaporization [J kg-1]
    real(kind_phys),                   intent(in)    :: latice_in          ! Latent heat of fusion [J kg-1]

    real(kind_phys),                   intent(in)    :: qmin(:)            ! Minimum constituent mixing ratios [kg kg-1]

    real(kind_phys),                   intent(in)    :: t(:, :)            ! Temperature [K]
    real(kind_phys),                   intent(in)    :: q_wv(:, :)         ! Water vapor mixing ratio [kg kg-1]
    real(kind_phys),                   intent(in)    :: cldliq(:, :)       ! Cloud liquid water mixing ratio [kg kg-1]
    real(kind_phys),                   intent(in)    :: cldice(:, :)       ! Cloud ice water mixing ratio [kg kg-1]
    real(kind_phys),                   intent(in)    :: numliq(:, :)       ! Cloud liquid droplet number concentration [# kg-1]
    real(kind_phys),                   intent(in)    :: numice(:, :)       ! Cloud ice crystal number concentration [# kg-1]
    real(kind_phys),                   intent(in)    :: pmid(:, :)         ! Layer midpoint pressure [Pa]
    real(kind_phys),                   intent(in)    :: pdel(:, :)         ! Layer pressure thickness [Pa]

    ! Input-output variables (equilibrium state storage)
    real(kind_phys),                   intent(inout) :: tcwat(:, :)        ! Equilibrium reference temperature [K]
    real(kind_phys),                   intent(inout) :: qcwat(:, :)        ! Equilibrium reference water vapor [kg kg-1]
    real(kind_phys),                   intent(inout) :: lcwat(:, :)        ! Equilibrium reference total cloud water (liquid + ice) [kg kg-1]
    real(kind_phys),                   intent(inout) :: iccwat(:, :)       ! Equilibrium reference cloud ice [kg kg-1]
    real(kind_phys),                   intent(inout) :: nlwat(:, :)        ! Equilibrium reference liquid droplet number [# kg-1]
    real(kind_phys),                   intent(inout) :: niwat(:, :)        ! Equilibrium reference ice crystal number [# kg-1]

    real(kind_phys),                   intent(in)    :: CC_T(:, :)         ! Microphysical forcing of temperature [K s-1]
    real(kind_phys),                   intent(in)    :: CC_qv(:, :)        ! Microphysical forcing of water vapor [kg kg-1 s-1]
    real(kind_phys),                   intent(in)    :: CC_ql(:, :)        ! Microphysical forcing of cloud liquid [kg kg-1 s-1]
    real(kind_phys),                   intent(in)    :: CC_qi(:, :)        ! Microphysical forcing of cloud ice [kg kg-1 s-1]
    real(kind_phys),                   intent(in)    :: CC_nl(:, :)        ! Microphysical forcing of liquid droplet number [# kg-1 s-1]
    real(kind_phys),                   intent(in)    :: CC_ni(:, :)        ! Microphysical forcing of ice crystal number [# kg-1 s-1]
    real(kind_phys),                   intent(in)    :: CC_qlst(:, :)      ! Microphysical forcing of in-stratus liquid water content [kg kg-1 s-1]

    real(kind_phys),                   intent(in)    :: dlf_T(:, :)        ! Detrainment forcing of temperature [K s-1]
    real(kind_phys),                   intent(in)    :: dlf_qv(:, :)       ! Detrainment forcing of water vapor [kg kg-1 s-1]
    real(kind_phys),                   intent(in)    :: dlf_ql(:, :)       ! Detrainment forcing of cloud liquid [kg kg-1 s-1]
    real(kind_phys),                   intent(in)    :: dlf_qi(:, :)       ! Detrainment forcing of cloud ice [kg kg-1 s-1]
    real(kind_phys),                   intent(in)    :: dlf_nl(:, :)       ! Detrainment forcing of liquid droplet number [# kg-1 s-1]
    real(kind_phys),                   intent(in)    :: dlf_ni(:, :)       ! Detrainment forcing of ice crystal number [# kg-1 s-1]
    real(kind_phys),                   intent(in)    :: numliq_tend_detrain(:, :)  ! Detrainment tendency of cloud liquid droplet number [# kg-1 s-1]

    real(kind_phys),                   intent(in)    :: concld_old(:, :)   ! Convective cloud fraction from previous timestep [fraction]
    real(kind_phys),                   intent(in)    :: concld(:, :)       ! Convective cloud fraction [fraction]

    real(kind_phys),                   intent(in)    :: landfrac(:)        ! Land area fraction [fraction]
    real(kind_phys),                   intent(in)    :: snowh(:)           ! Snow depth over land [m]
    logical,                           intent(in)    :: do_cldice          ! If .true., compute prognostic cloud ice tendencies [flag]

    ! Output variables
    real(kind_phys),                   intent(out)   :: tlat(:, :)         ! Macrophysical energy (latent heating) tendency [J kg-1 s-1]
    real(kind_phys),                   intent(out)   :: qvlat(:, :)        ! Macrophysical water vapor tendency [kg kg-1 s-1]
    real(kind_phys),                   intent(out)   :: qcten(:, :)        ! Macrophysical cloud liquid tendency [kg kg-1 s-1]
    real(kind_phys),                   intent(out)   :: qiten(:, :)        ! Macrophysical cloud ice tendency [kg kg-1 s-1]
    real(kind_phys),                   intent(out)   :: ncten(:, :)        ! Macrophysical liquid droplet number tendency [# kg-1 s-1]
    real(kind_phys),                   intent(out)   :: niten(:, :)        ! Macrophysical ice crystal number tendency [# kg-1 s-1]
    real(kind_phys),                   intent(out)   :: nlwat_bfb(:, :)    ! Sequential post-macrophysics liquid droplet number for reproducible nlwat save [# kg-1]
    real(kind_phys),                   intent(out)   :: cmeliq(:, :)       ! Net condensation rate (liquid + ice) [kg kg-1 s-1]
    real(kind_phys),                   intent(out)   :: qvadj(:, :)        ! Water vapor tendency from positive moisture adjustment [kg kg-1 s-1]
    real(kind_phys),                   intent(out)   :: qladj(:, :)        ! Cloud liquid tendency from positive moisture adjustment [kg kg-1 s-1]
    real(kind_phys),                   intent(out)   :: qiadj(:, :)        ! Cloud ice tendency from positive moisture adjustment [kg kg-1 s-1]
    real(kind_phys),                   intent(out)   :: qllim(:, :)        ! Cloud liquid tendency from in-stratus condensate limiter [kg kg-1 s-1]
    real(kind_phys),                   intent(out)   :: qilim(:, :)        ! Cloud ice tendency from in-stratus condensate limiter [kg kg-1 s-1]
    real(kind_phys),                   intent(out)   :: cld(:, :)          ! Total cloud fraction (stratus + convective) [fraction]
    real(kind_phys),                   intent(out)   :: alst(:, :)         ! Liquid stratus cloud fraction [fraction]
    real(kind_phys),                   intent(out)   :: aist(:, :)         ! Ice stratus cloud fraction [fraction]
    real(kind_phys),                   intent(out)   :: qlst(:, :)         ! In-stratus liquid water content [kg kg-1]
    real(kind_phys),                   intent(out)   :: qist(:, :)         ! In-stratus ice water content [kg kg-1]
    real(kind_phys),                   intent(out)   :: ast(:, :)          ! Stratus cloud fraction, max overlap of liquid and ice [fraction]
    real(kind_phys),                   intent(out)   :: rhmin_liq(:, :)    ! Pressure-dependent critical RH for liquid stratus [fraction]
    real(kind_phys),                   intent(out)   :: rhmin_ice(:, :)    ! Critical RH for ice stratus [fraction]
    character(len=64),  intent(out) :: scheme_name
    character(len=512), intent(out) :: errmsg
    integer,            intent(out) :: errflg

    ! Local variables for advective tendency computation (from macrop_driver)
    real(kind_phys) :: rdtime
    real(kind_phys) :: qc(ncol, pver)
    real(kind_phys) :: qi_loc(ncol, pver)
    real(kind_phys) :: nc(ncol, pver)
    real(kind_phys) :: ni_loc(ncol, pver)
    real(kind_phys) :: ttend(ncol, pver)
    real(kind_phys) :: qtend(ncol, pver)
    real(kind_phys) :: ltend(ncol, pver)
    real(kind_phys) :: itend(ncol, pver)
    real(kind_phys) :: lmitend(ncol, pver)
    real(kind_phys) :: nltend(ncol, pver)
    real(kind_phys) :: nitend(ncol, pver)
    real(kind_phys) :: t_inout(ncol, pver)
    real(kind_phys) :: qv_inout(ncol, pver)
    real(kind_phys) :: ql_inout(ncol, pver)
    real(kind_phys) :: qi_inout(ncol, pver)
    real(kind_phys) :: nl_inout(ncol, pver)
    real(kind_phys) :: ni_inout(ncol, pver)
    real(kind_phys) :: CC_T_loc(ncol, pver)
    real(kind_phys) :: CC_qv_loc(ncol, pver)
    real(kind_phys) :: CC_ql_loc(ncol, pver)
    real(kind_phys) :: CC_qi_loc(ncol, pver)
    real(kind_phys) :: CC_nl_loc(ncol, pver)
    real(kind_phys) :: CC_ni_loc(ncol, pver)
    real(kind_phys) :: CC_qlst_loc(ncol, pver)

    ! Local variables from mmacro_pcond
    integer         :: ixcldliq, ixcldice, ixq
    integer         :: i, k, iter   ! Loop indexes

    ! Thermodynamic state variables

    real(kind_phys) :: T_loc(ncol, pver)        ! Temperature of equilibrium reference state from which 'Micro & Macro' are computed [K]
    real(kind_phys) :: T1(ncol, pver)           ! Temperature after 'fice_force' on T01
    real(kind_phys) :: T_0(ncol, pver)          ! Temperature after 'instratus_condensate' on T1
    real(kind_phys) :: T_05(ncol, pver)         ! Temperature after 'advection' on T_0
    real(kind_phys) :: T_prime0(ncol, pver)     ! Temperature after 'Macrophysics (QQ)' on T_05star
    real(kind_phys) :: T_dprime(ncol, pver)     ! Temperature after 'fice_force' on T_prime
    real(kind_phys) :: T_star(ncol, pver)       ! Temperature after 'instratus_condensate' on T_dprime

    real(kind_phys) :: qv(ncol, pver)           ! Grid-mean qv of equilibrium reference state from which 'Micro & Macro' are computed [kg kg-1]
    real(kind_phys) :: qv1(ncol, pver)          ! Grid-mean qv after 'fice_force' on qv01
    real(kind_phys) :: qv_0(ncol, pver)         ! Grid-mean qv after 'instratus_condensate' on qv1
    real(kind_phys) :: qv_05(ncol, pver)        ! Grid-mean qv after 'advection' on qv_0
    real(kind_phys) :: qv_prime0(ncol, pver)    ! Grid-mean qv after 'Macrophysics (QQ)' on qv_05star
    real(kind_phys) :: qv_dprime(ncol, pver)    ! Grid-mean qv after 'fice_force' on qv_prime
    real(kind_phys) :: qv_star(ncol, pver)      ! Grid-mean qv after 'instratus_condensate' on qv_dprime

    real(kind_phys) :: ql(ncol, pver)           ! Grid-mean ql of equilibrium reference state from which 'Micro & Macro' are computed [kg kg-1]
    real(kind_phys) :: ql1(ncol, pver)          ! Grid-mean ql after 'fice_force' on ql01
    real(kind_phys) :: ql_0(ncol, pver)         ! Grid-mean ql after 'instratus_condensate' on ql1
    real(kind_phys) :: ql_05(ncol, pver)        ! Grid-mean ql after 'advection' on ql_0
    real(kind_phys) :: ql_prime0(ncol, pver)    ! Grid-mean ql after 'Macrophysics (QQ)' on ql_05star
    real(kind_phys) :: ql_dprime(ncol, pver)    ! Grid-mean ql after 'fice_force' on ql_prime
    real(kind_phys) :: ql_star(ncol, pver)      ! Grid-mean ql after 'instratus_condensate' on ql_dprime

    real(kind_phys) :: qi_mm(ncol, pver)        ! Grid-mean qi of equilibrium reference state from which 'Micro & Macro' are computed [kg kg-1]
    real(kind_phys) :: qi1(ncol, pver)          ! Grid-mean qi after 'fice_force' on qi01
    real(kind_phys) :: qi_0(ncol, pver)         ! Grid-mean qi after 'instratus_condensate' on qi1
    real(kind_phys) :: qi_05(ncol, pver)        ! Grid-mean qi after 'advection' on qi_0
    real(kind_phys) :: qi_prime0(ncol, pver)    ! Grid-mean qi after 'Macrophysics (QQ)' on qi_05star
    real(kind_phys) :: qi_dprime(ncol, pver)    ! Grid-mean qi after 'fice_force' on qi_prime
    real(kind_phys) :: qi_star(ncol, pver)      ! Grid-mean qi after 'instratus_condensate' on qi_dprime

    real(kind_phys) :: nl(ncol, pver)           ! Grid-mean nl of equilibrium reference state from which 'Micro & Macro' are computed [kg kg-1]
    real(kind_phys) :: nl1(ncol, pver)          ! Grid-mean nl after 'fice_force' on nl01
    real(kind_phys) :: nl_0(ncol, pver)         ! Grid-mean nl after 'instratus_condensate' on nl1
    real(kind_phys) :: nl_05(ncol, pver)        ! Grid-mean nl after 'advection' on nl_0
    real(kind_phys) :: nl_prime0(ncol, pver)    ! Grid-mean nl after 'Macrophysics (QQ)' on nl_05star
    real(kind_phys) :: nl_dprime(ncol, pver)    ! Grid-mean nl after 'fice_force' on nl_prime
    real(kind_phys) :: nl_star(ncol, pver)      ! Grid-mean nl after 'instratus_condensate' on nl_dprime

    real(kind_phys) :: ni(ncol, pver)           ! Grid-mean ni of equilibrium reference state from which 'Micro & Macro' are computed [kg kg-1]
    real(kind_phys) :: ni1(ncol, pver)          ! Grid-mean ni after 'fice_force' on ni01
    real(kind_phys) :: ni_0(ncol, pver)         ! Grid-mean ni after 'instratus_condensate' on ni1
    real(kind_phys) :: ni_05(ncol, pver)        ! Grid-mean ni after 'advection' on ni_0
    real(kind_phys) :: ni_prime0(ncol, pver)    ! Grid-mean ni after 'Macrophysics (QQ)' on ni_05star
    real(kind_phys) :: ni_dprime(ncol, pver)    ! Grid-mean ni after 'fice_force' on ni_prime
    real(kind_phys) :: ni_star(ncol, pver)      ! Grid-mean ni after 'instratus_condensate' on ni_dprime

    real(kind_phys) :: a_st_0(ncol, pver)       ! Stratus fraction at '_0' state
    real(kind_phys) :: a_st_star(ncol, pver)    ! Stratus fraction at '_star' state

    real(kind_phys) :: al_st(ncol, pver)        ! Liquid stratus fraction of equilibrium reference state
    real(kind_phys) :: al_st_0(ncol, pver)      ! Liquid stratus fraction at '_0' state
    real(kind_phys) :: al_st_nc(ncol, pver)     ! Non-physical liquid stratus fraction in the non-cumulus pixels

    real(kind_phys) :: ai_st(ncol, pver)        ! Ice stratus fraction of equilibrium reference state
    real(kind_phys) :: ai_st_0(ncol, pver)      ! Ice stratus fraction at '_0' state
    real(kind_phys) :: ai_st_nc(ncol, pver)     ! Non-physical ice stratus fraction in the non-cumulus pixels

    real(kind_phys) :: ql_st(ncol, pver)        ! In-stratus LWC of equilibrium reference state [kg kg-1]
    real(kind_phys) :: ql_st_0(ncol, pver)      ! In-stratus LWC at '_0' state

    real(kind_phys) :: qi_st(ncol, pver)        ! In-stratus IWC of equilibrium reference state [kg kg-1]
    real(kind_phys) :: qi_st_0(ncol, pver)      ! In-stratus IWC at '_0' state

    ! Cumulus properties
    real(kind_phys) :: dacudt(ncol, pver)
    real(kind_phys) :: a_cu(ncol, pver)

    ! Adjustment tendency in association with 'positive_moisture'
    real(kind_phys) :: Tten_pwi1(ncol, pver)    ! Pre-process T  tendency of input equilibrium state [K/s]
    real(kind_phys) :: qvten_pwi1(ncol, pver)   ! Pre-process qv tendency of input equilibrium state [kg kg-1 s-1]
    real(kind_phys) :: qlten_pwi1(ncol, pver)   ! Pre-process ql tendency of input equilibrium state [kg kg-1 s-1]
    real(kind_phys) :: qiten_pwi1(ncol, pver)   ! Pre-process qi tendency of input equilibrium state [kg kg-1 s-1]
    real(kind_phys) :: nlten_pwi1(ncol, pver)   ! Pre-process nl tendency of input equilibrium state [#/kg/s]
    real(kind_phys) :: niten_pwi1(ncol, pver)   ! Pre-process ni tendency of input equilibrium state [#/kg/s]

    real(kind_phys) :: Tten_pwi2(ncol, pver)    ! Post-process T  tendency of provisional equilibrium state [K/s]
    real(kind_phys) :: qvten_pwi2(ncol, pver)   ! Post-process qv tendency of provisional equilibrium state [kg kg-1 s-1]
    real(kind_phys) :: qlten_pwi2(ncol, pver)   ! Post-process ql tendency of provisional equilibrium state [kg kg-1 s-1]
    real(kind_phys) :: qiten_pwi2(ncol, pver)   ! Post-process qi tendency of provisional equilibrium state [kg kg-1 s-1]
    real(kind_phys) :: nlten_pwi2(ncol, pver)   ! Post-process nl tendency of provisoonal equilibrium state [#/kg/s]
    real(kind_phys) :: niten_pwi2(ncol, pver)   ! Post-process ni tendency of provisional equilibrium state [#/kg/s]

    real(kind_phys) :: A_T_adj(ncol, pver)      ! After applying external advective forcing [K s-1]
    real(kind_phys) :: A_qv_adj(ncol, pver)     ! After applying external advective forcing [kg kg-1 s-1]
    real(kind_phys) :: A_ql_adj(ncol, pver)     ! After applying external advective forcing [kg kg-1 s-1]
    real(kind_phys) :: A_qi_adj(ncol, pver)     ! After applying external advective forcing [kg kg-1 s-1]
    real(kind_phys) :: A_nl_adj(ncol, pver)     ! After applying external advective forcing [# kg-1 s-1]
    real(kind_phys) :: A_ni_adj(ncol, pver)     ! After applying external advective forcing [# kg-1 s-1]

    ! Adjustment tendency in association with 'instratus_condensate'
    real(kind_phys) :: QQw1(ncol, pver)   ! Effective adjustive condensation into water due to 'instratus_condensate' [kg kg-1 s-1]
    real(kind_phys) :: QQi1(ncol, pver)   ! Effective adjustive condensation into ice   due to 'instratus_condensate' [kg kg-1 s-1]
    real(kind_phys) :: QQw2(ncol, pver)   ! Effective adjustive condensation into water due to 'instratus_condensate' [kg kg-1 s-1]
    real(kind_phys) :: QQi2(ncol, pver)   ! Effective adjustive condensation into ice   due to 'instratus_condensate' [kg kg-1 s-1]

    real(kind_phys) :: QQnl1(ncol, pver)  ! Tendency of nl associated with QQw1 only when QQw1<0 (net evaporation) [# kg-1 s-1]
    real(kind_phys) :: QQni1(ncol, pver)  ! Tendency of ni associated with QQi1 only when QQw1<0 (net evaporation) [# kg-1 s-1]
    real(kind_phys) :: QQnl2(ncol, pver)  ! Tendency of nl associated with QQw2 only when QQw2<0 (net evaporation) [# kg-1 s-1]
    real(kind_phys) :: QQni2(ncol, pver)  ! Tendency of ni associated with QQi2 only when QQw2<0 (net evaporation) [# kg-1 s-1]

    ! Macrophysical process tendency variables

    real(kind_phys) :: QQ(ncol, pver)     ! Net condensation rate into water+ice           [kg kg-1 s-1]
    real(kind_phys) :: QQw(ncol, pver)    ! Net condensation rate into water               [kg kg-1 s-1]
    real(kind_phys) :: QQi(ncol, pver)    ! Net condensation rate into ice                 [kg kg-1 s-1]
    real(kind_phys) :: QQnl(ncol, pver)   ! Tendency of nl associated with QQw both for condensation and evaporation [#/kg/s]
    real(kind_phys) :: QQni(ncol, pver)   ! Tendency of ni associated with QQi both for condensation and evaporation [#/kg/s]
    real(kind_phys) :: ACnl(ncol, pver)   ! Cloud liquid droplet (nl) activation tendency [#/kg/s]
    real(kind_phys) :: ACni(ncol, pver)   ! Cloud ice    droplet (ni) activation tendency [#/kg/s]

    real(kind_phys) :: QQw_prev(ncol, pver)
    real(kind_phys) :: QQi_prev(ncol, pver)
    real(kind_phys) :: QQnl_prev(ncol, pver)
    real(kind_phys) :: QQni_prev(ncol, pver)

    real(kind_phys) :: QQw_prog(ncol, pver)
    real(kind_phys) :: QQi_prog(ncol, pver)
    real(kind_phys) :: QQnl_prog(ncol, pver)
    real(kind_phys) :: QQni_prog(ncol, pver)

    real(kind_phys) :: QQ_final(ncol, pver)
    real(kind_phys) :: QQw_final(ncol, pver)
    real(kind_phys) :: QQi_final(ncol, pver)
    real(kind_phys) :: QQnl_final(ncol, pver)
    real(kind_phys) :: QQni_final(ncol, pver)

    real(kind_phys) :: QQw_all(ncol, pver)   ! QQw_final  + QQw1  + QQw2  + qlten_pwi1 + qlten_pwi2 + A_ql_adj [kg kg-1/s]
    real(kind_phys) :: QQi_all(ncol, pver)   ! QQi_final  + QQi1  + QQi2  + qiten_pwi1 + qiten_pwi2 + A_qi_adj [kg kg-1/s]
    real(kind_phys) :: QQnl_all(ncol, pver)  ! QQnl_final + QQnl1 + QQnl2 + nlten_pwi1 + nlten_pwi2 + ACnl [#/kg/s]
    real(kind_phys) :: QQni_all(ncol, pver)  ! QQni_final + QQni1 + QQni2 + niten_pwi1 + niten_pwi2 + ACni [#/kg/s]

    ! Coefficient for computing QQ and related processes
    real(kind_phys) :: U(ncol, pver)         ! Grid-mean RH
    real(kind_phys) :: U_nc(ncol, pver)      ! Mean RH of non-cumulus pixels
    real(kind_phys) :: G_nc(ncol, pver)      ! d(U_nc)/d(a_st_nc)
    real(kind_phys) :: F_nc(ncol, pver)      ! A function of second parameter for a_st_nc
    real(kind_phys) :: alpha                 ! = 1/qs
    real(kind_phys) :: beta                  ! = (qv/qs**2)*dqsdT
    real(kind_phys) :: betast                ! = alpha*dqsdT
    real(kind_phys) :: gammal                ! = alpha + (latvap/cpair)*beta
    real(kind_phys) :: gammai                ! = alpha + ((latvap+latice)/cpair)*beta
    real(kind_phys) :: A_Tc                  ! Advective external forcing of Tc [K/s]
    real(kind_phys) :: A_qt                  ! Advective external forcing of qt [kg kg-1/s]
    real(kind_phys) :: C_Tc                  ! Microphysical forcing of Tc [K/s]
    real(kind_phys) :: C_qt                  ! Microphysical forcing of qt [kg kg-1/s]
    real(kind_phys) :: dTcdt                 ! d(Tc)/dt      [K/s]
    real(kind_phys) :: dqtdt                 ! d(qt)/dt      [kg kg-1/s]
    real(kind_phys) :: dqtstldt              ! d(qt_alst)/dt [kg kg-1/s]
    real(kind_phys) :: dqidt                 ! d(qi)/dt      [kg kg-1/s]

    real(kind_phys) :: dqlstdt               ! d(ql_st)/dt [kg kg-1/s]
    real(kind_phys) :: dalstdt               ! d(al_st)/dt  [1/s]

    real(kind_phys) :: anic                  ! Fractional area of non-cumulus and non-ice stratus fraction
    real(kind_phys) :: GG                    ! G_nc(i,k)/anic

    real(kind_phys) :: aa(2, 2)
    real(kind_phys) :: bb(2, 1)

    ! Minimum constituent mixing ratios (qmin of vapor, cloud liquid, cloud ice)
    real(kind_phys) :: qmin_q, qmin_l, qmin_i

    real(kind_phys) :: qsat_a(ncol, pver)    ! Saturation water vapor specific humidity [kg kg-1]
    real(kind_phys) :: qvwb_aw(ncol, pver)   ! Wet-bulb water vapor specific humidity [kg kg-1]
    real(kind_phys) :: esat_s                ! Saturation water vapor pressure [Pa]
    real(kind_phys) :: Twb_s                 ! Wet-bulb temperature [K]
    real(kind_phys) :: qsat_s
    real(kind_phys) :: dqsdT_s

    logical :: land
    real(kind_phys) :: tmp

    ! Critical RH parameters (module values, as kernel scalars)
    real(kind_phys) :: rhmaxi_c, rhmini_c, rhminl_c, rhminl_adj_land_c, rhminh_c
    real(kind_phys) :: premit_c, premib_c

    real(kind_phys) :: QQmax, QQmin, QQwmin, QQimin                ! For limiting QQ
    real(kind_phys), parameter :: cone = 0.999_kind_phys           ! Number close to but smaller than 1

    ! Status from the device: findsp status per point, and flags for the
    ! messages the host writes after the kernels (see the diag_* indices)
    integer :: fstat(ncol, pver)
    integer :: diag(n_diag)
    integer :: ierr
    logical :: singular
    integer :: ie, ke
    real(kind_phys) :: perr

    ! Renamed output variables (al_st_star -> alst, ai_st_star -> aist, etc.)
    ! These are used directly from the output arguments

    ! Renamed input variables for mmacro_pcond interface
    ! A_T -> ttend, A_qv -> qtend, A_ql -> lmitend, A_qi -> itend, etc.
    ! The renaming is handled by using the computed tendencies directly
    errmsg = ''
    errflg = 0
    scheme_name = 'park_macrophysics'

    ! Set module-level physical constants from arguments (device copies for
    ! the routines the kernels call, updated only when they change)
    if (cpair /= cpair_in .or. latvap /= latvap_in .or. latice /= latice_in) then
      cpair = cpair_in
      latvap = latvap_in
      latice = latice_in
      !$acc update device(cpair, latvap, latice)
    end if

    ! --------------------------------------------------------
    ! Get constituent indices via CCPP constituent properties
    ! --------------------------------------------------------

    call ccpp_constituent_index('cloud_liquid_water_mixing_ratio_wrt_moist_air_and_condensed_water', ixcldliq, errflg, errmsg)
    if (errflg /= 0) return
    call ccpp_constituent_index('cloud_ice_mixing_ratio_wrt_moist_air_and_condensed_water', ixcldice, errflg, errmsg)
    if (errflg /= 0) return
    call ccpp_constituent_index('water_vapor_mixing_ratio_wrt_moist_air_and_condensed_water', ixq, errflg, errmsg)
    if (errflg /= 0) return

    if(ixcldliq < 0 .or. ixcldice < 0 .or. ixq < 0) then
      errflg = 1
      errmsg = 'Park macrophysics requires cloud liquid, cloud ice, and water vapor.'
    end if

    qmin_q = qmin(ixq)
    qmin_l = qmin(ixcldliq)
    qmin_i = qmin(ixcldice)

    rhmaxi_c = rhmaxi_const
    rhmini_c = rhmini_const
    rhminl_c = rhminl_const
    rhminl_adj_land_c = rhminl_adj_land_const
    rhminh_c = rhminh_const
    premit_c = premit
    premib_c = premib

    ! present-or-copy clauses: no transfer when the cap keeps the arrays on the device
    !$acc data copyin(t, q_wv, cldliq, cldice, numliq, numice, pmid, pdel, &
    !$acc             CC_T, CC_qv, CC_ql, CC_qi, CC_nl, CC_ni, CC_qlst, &
    !$acc             dlf_T, dlf_qv, dlf_ql, dlf_qi, dlf_nl, dlf_ni, numliq_tend_detrain, &
    !$acc             concld_old, concld, landfrac, snowh) &
    !$acc      copy(tcwat, qcwat, lcwat, iccwat, nlwat, niwat) &
    !$acc      copyout(tlat, qvlat, qcten, qiten, ncten, niten, nlwat_bfb, cmeliq, &
    !$acc              qvadj, qladj, qiadj, qllim, qilim, cld, alst, aist, qlst, qist, ast, &
    !$acc              rhmin_liq, rhmin_ice)
    !$acc data create(qc, qi_loc, nc, ni_loc, ttend, qtend, ltend, itend, lmitend, nltend, nitend, &
    !$acc             t_inout, qv_inout, ql_inout, qi_inout, nl_inout, ni_inout, &
    !$acc             CC_T_loc, CC_qv_loc, CC_ql_loc, CC_qi_loc, CC_nl_loc, CC_ni_loc, CC_qlst_loc, &
    !$acc             T_loc, T1, T_0, T_05, T_prime0, T_dprime, T_star, &
    !$acc             qv, qv1, qv_0, qv_05, qv_prime0, qv_dprime, qv_star, &
    !$acc             ql, ql1, ql_0, ql_05, ql_prime0, ql_dprime, ql_star, &
    !$acc             qi_mm, qi1, qi_0, qi_05, qi_prime0, qi_dprime, qi_star, &
    !$acc             nl, nl1, nl_0, nl_05, nl_prime0, nl_dprime, nl_star, &
    !$acc             ni, ni1, ni_0, ni_05, ni_prime0, ni_dprime, ni_star, &
    !$acc             a_st_0, a_st_star, al_st, al_st_0, al_st_nc, ai_st, ai_st_0, ai_st_nc, &
    !$acc             ql_st, ql_st_0, qi_st, qi_st_0, dacudt, a_cu, &
    !$acc             Tten_pwi1, qvten_pwi1, qlten_pwi1, qiten_pwi1, nlten_pwi1, niten_pwi1, &
    !$acc             Tten_pwi2, qvten_pwi2, qlten_pwi2, qiten_pwi2, nlten_pwi2, niten_pwi2, &
    !$acc             A_T_adj, A_qv_adj, A_ql_adj, A_qi_adj, A_nl_adj, A_ni_adj, &
    !$acc             QQw1, QQi1, QQw2, QQi2, QQnl1, QQni1, QQnl2, QQni2, &
    !$acc             QQ, QQw, QQi, QQnl, QQni, ACnl, ACni, &
    !$acc             QQw_prev, QQi_prev, QQnl_prev, QQni_prev, &
    !$acc             QQw_prog, QQi_prog, QQnl_prog, QQni_prog, &
    !$acc             QQ_final, QQw_final, QQi_final, QQnl_final, QQni_final, &
    !$acc             QQw_all, QQi_all, QQnl_all, QQni_all, &
    !$acc             U, U_nc, G_nc, F_nc, qsat_a, qvwb_aw, fstat, diag)

    !$acc serial default(present)
    diag(:) = 0
    !$acc end serial

    ! ----------------------------------------
    ! Section 1: Compute advective tendencies
    ! (from macrop_driver lines 931-982)
    ! ----------------------------------------
    rdtime = 1._kind_phys/dtime

    !$acc parallel loop gang vector collapse(2) default(present)
    do k = top_lev, pver
      do i = 1, ncol
        qc(i, k) = cldliq(i, k)
        qi_loc(i, k) = cldice(i, k)
        ! Operator-split reconstruction of the post-detrainment working droplet number.
        ! The prognostic numliq passed in carries only the pre-detrainment value: the
        ! detrainment number tendency is delivered separately (numliq_tend_detrain) instead
        ! of being applied to the prognostic, so that it can be summed with the macrophysics
        ! tendency below into a single update. This avoids the catastrophic cancellation of
        ! two large, nearly equal-and-opposite tendencies (detrainment injection vs. macro
        ! removal) that a sequential detrain-then-macro update suffers at cloud edges. The
        ! floor here matches physics_update so nc is bit-for-bit with CAM's detrained state_loc.
        nc(i, k) = min(1.e10_kind_phys, max(1.e-12_kind_phys, &
             numliq(i, k) + numliq_tend_detrain(i, k) * dtime))
        ni_loc(i, k) = numice(i, k)
      end do
    end do

    ! In CAM5, 'microphysical forcing' ( CC_... ) and 'the other advective forcings' ( ttend, ... )
    ! are separately provided into the prognostic microp_driver macrophysics scheme. This is an
    ! attempt to resolve in-cloud and out-cloud forcings.

    ! Make local copies of CC arrays since mmacro_pcond may need to zero them on nstep<=1
    !$acc parallel loop gang vector collapse(2) default(present)
    do k = 1, pver
      do i = 1, ncol
        if (nstep <= 1) then
          ttend(i, k) = 0._kind_phys
          qtend(i, k) = 0._kind_phys
          ltend(i, k) = 0._kind_phys
          itend(i, k) = 0._kind_phys
          nltend(i, k) = 0._kind_phys
          nitend(i, k) = 0._kind_phys
          CC_T_loc(i, k) = 0._kind_phys
          CC_qv_loc(i, k) = 0._kind_phys
          CC_ql_loc(i, k) = 0._kind_phys
          CC_qi_loc(i, k) = 0._kind_phys
          CC_nl_loc(i, k) = 0._kind_phys
          CC_ni_loc(i, k) = 0._kind_phys
          CC_qlst_loc(i, k) = 0._kind_phys
        else
          CC_T_loc(i, k) = CC_T(i, k)
          CC_qv_loc(i, k) = CC_qv(i, k)
          CC_ql_loc(i, k) = CC_ql(i, k)
          CC_qi_loc(i, k) = CC_qi(i, k)
          CC_nl_loc(i, k) = CC_nl(i, k)
          CC_ni_loc(i, k) = CC_ni(i, k)
          CC_qlst_loc(i, k) = CC_qlst(i, k)
        end if
      end do
    end do

    !$acc parallel loop gang vector collapse(2) default(present)
    do k = top_lev, pver
      do i = 1, ncol
        if (nstep <= 1) then
          tcwat(i, k) = t(i, k)
          qcwat(i, k) = q_wv(i, k)
          lcwat(i, k) = qc(i, k) + qi_loc(i, k)
          iccwat(i, k) = qi_loc(i, k)
          nlwat(i, k) = nc(i, k)
          niwat(i, k) = ni_loc(i, k)
        else
          ttend(i, k) = (t(i, k) - tcwat(i, k))*rdtime &
                        - CC_T_loc(i, k)
          qtend(i, k) = (q_wv(i, k) - qcwat(i, k))*rdtime &
                        - CC_qv_loc(i, k)
          ltend(i, k) = (qc(i, k) + qi_loc(i, k) - lcwat(i, k))*rdtime &
                        - (CC_ql_loc(i, k) + CC_qi_loc(i, k))
          itend(i, k) = (qi_loc(i, k) - iccwat(i, k))*rdtime &
                        - CC_qi_loc(i, k)
          nltend(i, k) = (nc(i, k) - nlwat(i, k))*rdtime &
                         - CC_nl_loc(i, k)
          nitend(i, k) = (ni_loc(i, k) - niwat(i, k))*rdtime &
                         - CC_ni_loc(i, k)
        end if
        lmitend(i, k) = ltend(i, k) - itend(i, k)

        t_inout(i, k) = tcwat(i, k)
        qv_inout(i, k) = qcwat(i, k)
        ql_inout(i, k) = lcwat(i, k) - iccwat(i, k)
        qi_inout(i, k) = iccwat(i, k)
        nl_inout(i, k) = nlwat(i, k)
        ni_inout(i, k) = niwat(i, k)
      end do
    end do

    ! -------------------------------------------------------
    ! Section 2: mmacro_pcond body
    ! (from cldwat2m_macro.F90 mmacro_pcond, lines 444-1220)
    ! The call maps are:
    !   T0 -> t_inout, qv0 -> qv_inout, etc.
    !   A_T -> ttend, A_qv -> qtend, A_ql -> lmitend
    !   A_qi -> itend, A_nl -> nltend, A_ni -> nitend
    !   C_T -> CC_T_loc, etc.
    !   D_T -> dlf_T, etc.
    !   a_cud -> concld_old, a_cu0 -> concld
    !   p -> pmid, dp -> pdel, dt -> dtime
    !   al_st_star -> alst, ai_st_star -> aist
    !   ql_st_star -> qlst, qi_st_star -> qist
    !   s_tendout -> tlat, qv_tendout -> qvlat
    !   ql_tendout -> qcten, qi_tendout -> qiten
    !   nl_tendout -> ncten, ni_tendout -> niten
    !   qme -> cmeliq
    ! -------------------------------------------------------

    ! Global initialization of main output and of internal 2D variables, then
    ! cumulus-related properties, levels above top_lev set to zero, and the
    ! copy of the input state checked by 'positive_moisture' below.
    !$acc parallel loop gang vector collapse(2) default(present)
    do k = 1, pver
      do i = 1, ncol
        tlat(i, k) = 0._kind_phys
        qvlat(i, k) = 0._kind_phys
        qcten(i, k) = 0._kind_phys
        qiten(i, k) = 0._kind_phys
        ncten(i, k) = 0._kind_phys
        niten(i, k) = 0._kind_phys
        nlwat_bfb(i, k) = 0._kind_phys

        cmeliq(i, k) = 0._kind_phys

        cld(i, k) = 0._kind_phys
        alst(i, k) = 0._kind_phys
        aist(i, k) = 0._kind_phys
        qlst(i, k) = 0._kind_phys
        qist(i, k) = 0._kind_phys

        T_loc(i, k) = 0._kind_phys
        T_0(i, k) = 0._kind_phys
        T_05(i, k) = 0._kind_phys
        T_prime0(i, k) = 0._kind_phys
        T_dprime(i, k) = 0._kind_phys
        T_star(i, k) = 0._kind_phys

        qv(i, k) = 0._kind_phys
        qv_0(i, k) = 0._kind_phys
        qv_05(i, k) = 0._kind_phys
        qv_prime0(i, k) = 0._kind_phys
        qv_dprime(i, k) = 0._kind_phys
        qv_star(i, k) = 0._kind_phys

        ql(i, k) = 0._kind_phys
        ql_0(i, k) = 0._kind_phys
        ql_05(i, k) = 0._kind_phys
        ql_prime0(i, k) = 0._kind_phys
        ql_dprime(i, k) = 0._kind_phys
        ql_star(i, k) = 0._kind_phys

        qi_mm(i, k) = 0._kind_phys
        qi_0(i, k) = 0._kind_phys
        qi_05(i, k) = 0._kind_phys
        qi_prime0(i, k) = 0._kind_phys
        qi_dprime(i, k) = 0._kind_phys
        qi_star(i, k) = 0._kind_phys

        nl(i, k) = 0._kind_phys
        nl_0(i, k) = 0._kind_phys
        nl_05(i, k) = 0._kind_phys
        nl_prime0(i, k) = 0._kind_phys
        nl_dprime(i, k) = 0._kind_phys
        nl_star(i, k) = 0._kind_phys

        ni(i, k) = 0._kind_phys
        ni_0(i, k) = 0._kind_phys
        ni_05(i, k) = 0._kind_phys
        ni_prime0(i, k) = 0._kind_phys
        ni_dprime(i, k) = 0._kind_phys
        ni_star(i, k) = 0._kind_phys

        a_st_0(i, k) = 0._kind_phys
        a_st_star(i, k) = 0._kind_phys

        al_st(i, k) = 0._kind_phys
        al_st_0(i, k) = 0._kind_phys
        al_st_nc(i, k) = 0._kind_phys

        ai_st(i, k) = 0._kind_phys
        ai_st_0(i, k) = 0._kind_phys
        ai_st_nc(i, k) = 0._kind_phys

        ql_st(i, k) = 0._kind_phys
        ql_st_0(i, k) = 0._kind_phys

        qi_st(i, k) = 0._kind_phys
        qi_st_0(i, k) = 0._kind_phys

        ! Cumulus properties
        dacudt(i, k) = 0._kind_phys
        a_cu(i, k) = 0._kind_phys

        ! Adjustment tendency in association with 'positive_moisture'
        nlten_pwi1(i, k) = 0._kind_phys
        niten_pwi1(i, k) = 0._kind_phys

        nlten_pwi2(i, k) = 0._kind_phys
        niten_pwi2(i, k) = 0._kind_phys

        A_T_adj(i, k) = 0._kind_phys
        A_qv_adj(i, k) = 0._kind_phys
        A_ql_adj(i, k) = 0._kind_phys
        A_qi_adj(i, k) = 0._kind_phys
        A_nl_adj(i, k) = 0._kind_phys
        A_ni_adj(i, k) = 0._kind_phys

        qvadj(i, k) = 0._kind_phys
        qladj(i, k) = 0._kind_phys
        qiadj(i, k) = 0._kind_phys

        ! Adjustment tendency in association with 'instratus_condensate'
        QQw1(i, k) = 0._kind_phys
        QQi1(i, k) = 0._kind_phys
        QQw2(i, k) = 0._kind_phys
        QQi2(i, k) = 0._kind_phys

        QQnl1(i, k) = 0._kind_phys
        QQni1(i, k) = 0._kind_phys
        QQnl2(i, k) = 0._kind_phys
        QQni2(i, k) = 0._kind_phys

        ! Macrophysical process tendency variables
        QQ(i, k) = 0._kind_phys
        QQw(i, k) = 0._kind_phys
        QQi(i, k) = 0._kind_phys
        QQnl(i, k) = 0._kind_phys
        QQni(i, k) = 0._kind_phys
        ACnl(i, k) = 0._kind_phys
        ACni(i, k) = 0._kind_phys

        QQw_prev(i, k) = 0._kind_phys
        QQi_prev(i, k) = 0._kind_phys
        QQnl_prev(i, k) = 0._kind_phys
        QQni_prev(i, k) = 0._kind_phys

        QQw_prog(i, k) = 0._kind_phys
        QQi_prog(i, k) = 0._kind_phys
        QQnl_prog(i, k) = 0._kind_phys
        QQni_prog(i, k) = 0._kind_phys

        QQ_final(i, k) = 0._kind_phys
        QQw_final(i, k) = 0._kind_phys
        QQi_final(i, k) = 0._kind_phys
        QQnl_final(i, k) = 0._kind_phys
        QQni_final(i, k) = 0._kind_phys

        QQw_all(i, k) = 0._kind_phys
        QQi_all(i, k) = 0._kind_phys
        QQnl_all(i, k) = 0._kind_phys
        QQni_all(i, k) = 0._kind_phys

        ! Coefficient for computing QQ and related processes
        U(i, k) = 0._kind_phys
        U_nc(i, k) = 0._kind_phys
        G_nc(i, k) = 0._kind_phys
        F_nc(i, k) = 0._kind_phys

        ! ---------------------------------- !
        ! Compute cumulus-related properties !
        ! ---------------------------------- !
        if (k >= top_lev) then
          dacudt(i, k) = (concld(i, k) - concld_old(i, k))/dtime
        end if

        ! ---------------------------------------------------------------------- !
        ! set to zero for levels above
        ! ---------------------------------------------------------------------- !
        if (k < top_lev) then
          ql_inout(i, k) = 0._kind_phys
          qi_inout(i, k) = 0._kind_phys
          nl_inout(i, k) = 0._kind_phys
          ni_inout(i, k) = 0._kind_phys
        end if

        ! ---------------------------------------------------------------------- !
        ! Check if input non-cumulus pixels satisfie a non-negative constraint.  !
        ! If not, force all water vapor substances to be positive in all layers. !
        ! We should use 'old' cumulus properties for this routine.               !
        ! ---------------------------------------------------------------------- !
        T1(i, k) = t_inout(i, k)
        qv1(i, k) = qv_inout(i, k)
        ql1(i, k) = ql_inout(i, k)
        qi1(i, k) = qi_inout(i, k)
        nl1(i, k) = nl_inout(i, k)
        ni1(i, k) = ni_inout(i, k)
      end do
    end do

    call positive_moisture(ncol, pver, top_lev, dtime, qmin_q, qmin_l, qmin_i, pdel, &
                           qv1, ql1, qi1, T1, qvten_pwi1, qlten_pwi1, &
                           qiten_pwi1, Tten_pwi1, do_cldice, diag)

    ! Per point: droplet and crystal numbers of empty layers, then the
    ! 'in-stratus condensate amount constraint' and the '_05' state.
    !$acc parallel loop gang vector collapse(2) default(present) private(ierr)
    do k = top_lev, pver
      do i = 1, ncol
        if (ql1(i, k) .lt. qsmall) then
          nlten_pwi1(i, k) = -nl1(i, k)/dtime
          nl1(i, k) = 0._kind_phys
        end if
        if (qi1(i, k) .lt. qsmall) then
          niten_pwi1(i, k) = -ni1(i, k)/dtime
          ni1(i, k) = 0._kind_phys
        end if

        ! ------------------------------------------------------------- !
        ! Impose 'in-stratus condensate amount constraint'              !
        ! such that it is bounded by two limiting values.               !
        ! This should also use 'old' cumulus properties since it is     !
        ! before applying external forcings.                            !
        ! Below 'QQw1,QQi1' are effective adjustive condensation        !
        ! Although this process also involves freezing of cloud         !
        ! liquid into ice, they can be and only can be expressed        !
        ! in terms of effective condensation.                           !
        ! ------------------------------------------------------------- !
        call instratus_condensate(pmid(i, k), T1(i, k), qv1(i, k), ql1(i, k), qi1(i, k), &
                                  ni1(i, k), concld_old(i, k), landfrac(i), snowh(i), &
                                  rhmaxi_c, rhmini_c, rhminl_c, rhminl_adj_land_c, rhminh_c, &
                                  T_0(i, k), qv_0(i, k), ql_0(i, k), qi_0(i, k), &
                                  al_st_0(i, k), ai_st_0(i, k), ql_st_0(i, k), qi_st_0(i, k), ierr)
        if (ierr == 1) diag(diag_instratus_case1) = 1
        if (ierr == 2) diag(diag_instratus_case2) = 1
        a_st_0(i, k) = max(al_st_0(i, k), ai_st_0(i, k))
        QQw1(i, k) = (ql_0(i, k) - ql1(i, k))/dtime
        QQi1(i, k) = (qi_0(i, k) - qi1(i, k))/dtime
        ! -------------------------------------------------- !
        ! Reduce droplet concentration if evaporation occurs !
        ! Set a limit such that negative state not happens.  !
        ! -------------------------------------------------- !
        if (QQw1(i, k) <= 0._kind_phys) then
          if (ql1(i, k) .gt. qsmall) then
            QQnl1(i, k) = QQw1(i, k)*nl1(i, k)/ql1(i, k)
            QQnl1(i, k) = min(0._kind_phys, cone*max(QQnl1(i, k), -nl1(i, k)/dtime))
          else
            QQnl1(i, k) = 0._kind_phys
          end if
        end if
        if (QQi1(i, k) <= 0._kind_phys) then
          if (qi1(i, k) .gt. qsmall) then
            QQni1(i, k) = QQi1(i, k)*ni1(i, k)/qi1(i, k)
            QQni1(i, k) = min(0._kind_phys, cone*max(QQni1(i, k), -ni1(i, k)/dtime))
          else
            QQni1(i, k) = 0._kind_phys
          end if
        end if
        nl_0(i, k) = max(0._kind_phys, nl1(i, k) + QQnl1(i, k)*dtime)
        ni_0(i, k) = max(0._kind_phys, ni1(i, k) + QQni1(i, k)*dtime)

        ! ----------------------------------------------------------------------------- !
        ! Check if non-cumulus pixels of '_05' state satisfies non-negative constraint. !
        ! If not, force all water substances of '_05' state to be positive by imposing  !
        ! adjustive advection. We should use 'new' cumulus properties for this routine. !
        ! ----------------------------------------------------------------------------- !

        T_05(i, k) = T_0(i, k) + (ttend(i, k) + CC_T_loc(i, k))*dtime
        qv_05(i, k) = qv_0(i, k) + (qtend(i, k) + CC_qv_loc(i, k))*dtime
        ql_05(i, k) = ql_0(i, k) + (lmitend(i, k) + CC_ql_loc(i, k))*dtime
        qi_05(i, k) = qi_0(i, k) + (itend(i, k) + CC_qi_loc(i, k))*dtime
        nl_05(i, k) = max(0._kind_phys, nl_0(i, k) + (nltend(i, k) + CC_nl_loc(i, k))*dtime)
        ni_05(i, k) = max(0._kind_phys, ni_0(i, k) + (nitend(i, k) + CC_ni_loc(i, k))*dtime)
      end do
    end do

    call positive_moisture(ncol, pver, top_lev, dtime, qmin_q, qmin_l, qmin_i, pdel, &
                           qv_05, ql_05, qi_05, T_05, A_qv_adj, &
                           A_ql_adj, A_qi_adj, A_T_adj, do_cldice, diag)

    ! -------------------------------------------------------------- !
    ! Define reference state at the first iteration. This will be    !
    ! continuously updated within the iteration loop below.          !
    ! While equlibrium state properties are already output from the  !
    ! 'instratus_condensate', they will be re-computed within the    !
    ! each iteration process. At the first iteration, they will      !
    ! produce exactly identical results. Note that except at the     !
    ! very first iteration iter = 1, we must use updated cumulus     !
    ! properties at all the other iteration processes. Even at the   !
    ! first iteration, we should use updated cumulus properties      !
    ! when computing limiters for (Q,P,E).                           !
    ! -------------------------------------------------------------- !

    !$acc parallel loop gang vector collapse(2) default(present) private(Twb_s, esat_s)
    do k = top_lev, pver
      do i = 1, ncol
        ! -------------------------------------------------------------- !
        ! Define variables at the reference state of the first iteration !
        ! -------------------------------------------------------------- !
        T_loc(i, k) = T_0(i, k)
        qv(i, k) = qv_0(i, k)
        ql(i, k) = ql_0(i, k)
        qi_mm(i, k) = qi_0(i, k)
        al_st(i, k) = al_st_0(i, k)
        ai_st(i, k) = ai_st_0(i, k)
        ql_st(i, k) = ql_st_0(i, k)
        qi_st(i, k) = qi_st_0(i, k)
        nl(i, k) = nl_0(i, k)
        ni(i, k) = ni_0(i, k)

        ! Wet-bulb and saturation humidity of the '_05' state (findsp_vc per point)
        call findsp(qv_05(i, k), T_05(i, k), pmid(i, k), .false., &
                    Twb_s, qvwb_aw(i, k), fstat(i, k))
        if (fstat(i, k) == 2 .or. fstat(i, k) == 8) diag(diag_findsp) = 1
        call qsat_water(T_05(i, k), pmid(i, k), esat_s, qsat_a(i, k))
      end do
    end do

    ! -------------------------- !
    ! Main iterative computation !
    ! -------------------------- !

    do iter = 1, niter

      ! ------------------------------------------ !
      ! Initialize array within the iteration loop !
      ! ------------------------------------------ !

      !$acc parallel loop gang vector collapse(2) default(present)
      do k = 1, pver
        do i = 1, ncol
          QQ(i, k) = 0._kind_phys
          QQw(i, k) = 0._kind_phys
          QQi(i, k) = 0._kind_phys
          QQnl(i, k) = 0._kind_phys
          QQni(i, k) = 0._kind_phys
          QQw2(i, k) = 0._kind_phys
          QQi2(i, k) = 0._kind_phys
          QQnl2(i, k) = 0._kind_phys
          QQni2(i, k) = 0._kind_phys
          nlten_pwi2(i, k) = 0._kind_phys
          niten_pwi2(i, k) = 0._kind_phys
          ACnl(i, k) = 0._kind_phys
          ACni(i, k) = 0._kind_phys
        end do
      end do

      !$acc parallel loop gang vector collapse(2) default(present) &
      !$acc   private(esat_s, qsat_s, dqsdT_s, alpha, beta, betast, gammal, gammai, &
      !$acc           A_Tc, A_qt, C_Tc, C_qt, dTcdt, dqtdt, dqtstldt, dqidt, dqlstdt, dalstdt, &
      !$acc           anic, GG, aa, bb, QQmax, QQmin, QQwmin, QQimin, singular)
      do k = top_lev, pver
        do i = 1, ncol
          call qsat_water(T_loc(i, k), pmid(i, k), esat_s, qsat_s, dqsdt=dqsdT_s)
          if (iter == 1) then
            a_cu(i, k) = concld_old(i, k)
          else
            a_cu(i, k) = concld(i, k)
          end if
          U(i, k) = qv(i, k)/qsat_s
          U_nc(i, k) = U(i, k)
          !REMOVECAM: this is no longer needed when CAM is retired and pcols no longer exists
          al_st_nc(i, k) = 0._kind_phys
          G_nc(i, k) = 0._kind_phys
          !REMOVECAM_END
          if (CAMstfrac) then
            call astG_RHU_single(U_nc(i, k), pmid(i, k), qv(i, k), landfrac(i), snowh(i), &
                                 al_st_nc(i, k), G_nc(i, k), &
                                 rhminl=rhminl_c, rhminl_adj_land=rhminl_adj_land_c, rhminh=rhminh_c)
          else
            call astG_PDF_single(U_nc(i, k), pmid(i, k), qv(i, k), landfrac(i), snowh(i), &
                                 al_st_nc(i, k), G_nc(i, k), &
                                 rhminl=rhminl_c, rhminl_adj_land=rhminl_adj_land_c, rhminh=rhminh_c)
          end if
          !REMOVECAM: this is no longer needed when CAM is retired and pcols no longer exists
          ai_st_nc(i, k) = 0._kind_phys
          !REMOVECAM_END
          call aist_point(qv(i, k), T_loc(i, k), pmid(i, k), qi_mm(i, k), ni(i, k), &
                          landfrac(i), snowh(i), ai_st_nc(i, k), &
                          rhmaxi_c, rhmini_c, rhminl_c, rhminl_adj_land_c, rhminh_c)

          ai_st(i, k) = (1._kind_phys - a_cu(i, k))*ai_st_nc(i, k)
          al_st(i, k) = (1._kind_phys - a_cu(i, k))*al_st_nc(i, k)

          ! -------------------------------------------------------- !
          ! Compute basic thermodynamic coefficients for computing Q !
          ! -------------------------------------------------------- !

          alpha = 1._kind_phys/qsat_s
          beta = dqsdT_s*(qv(i, k)/qsat_s**2)
          betast = alpha*dqsdT_s
          gammal = alpha + (latvap/cpair)*beta
          gammai = alpha + ((latvap + latice)/cpair)*beta
          A_Tc   =  ttend(i,k)+A_T_adj(i,k)-&
                    (latvap/cpair)*(lmitend(i,k)+A_ql_adj(i,k))-&
                    ((latvap+latice)/cpair)*(itend(i,k)+A_qi_adj(i,k))
          A_qt = qtend(i, k) + A_qv_adj(i, k) + lmitend(i, k) + A_ql_adj(i, k) + itend(i, k) + A_qi_adj(i, k)
          C_Tc = CC_T_loc(i, k) - (latvap/cpair)*CC_ql_loc(i, k) - ((latvap + latice)/cpair)*CC_qi_loc(i, k)
          C_qt = CC_qv_loc(i, k) + CC_ql_loc(i, k) + CC_qi_loc(i, k)
          dTcdt = A_Tc + C_Tc
          dqtdt = A_qt + C_qt
          dqtstldt = A_qt - itend(i, k) - A_qi_adj(i, k) + CC_qlst_loc(i, k)
          dqidt = itend(i, k) + A_qi_adj(i, k) + CC_qi_loc(i, k)

          anic = max(1.e-8_kind_phys, (1._kind_phys - a_cu(i, k)))
          GG = G_nc(i, k)/anic
          aa(1, 1) = gammal*al_st(i, k)
          aa(1, 2) = GG + gammal*cc*ql_st(i, k)
          aa(2, 1) = alpha + (latvap/cpair)*betast*al_st(i, k)
          aa(2, 2) = (latvap/cpair)*betast*cc*ql_st(i, k)
          bb(1, 1) = alpha*dqtdt - beta*dTcdt - gammai*dqidt - GG*al_st_nc(i, k)*dacudt(i, k) + F_nc(i, k)
          bb(2, 1) = alpha*dqtstldt - betast*(dTcdt + ((latvap + latice)/cpair)*dqidt)
          call gaussj(aa, 2, 2, bb, 1, 1, singular)
          if (singular) diag(diag_gaussj_singular) = 1
          dqlstdt = bb(1, 1)
          dalstdt = bb(2, 1)
          QQ(i, k) = al_st(i, k)*dqlstdt + cc*ql_st(i, k)*dalstdt - (lmitend(i, k) + A_ql_adj(i, k) + CC_ql_loc(i, k))

          ! ------------------------------------------------------------
          ! Limiter for QQ
          ! Here, 'fice' should be from the reference equilibrium state
          ! since QQ itself is computed from the reference state.
          ! From the assumption used for derivation of QQ(i), it must be
          ! that QQw(i) = QQ(i)*(1._kind_phys-fice(i)), QQi(i) = QQ(i)*fice(i)
          ! ------------------------------------------------------------

          if (QQ(i, k) >= 0._kind_phys) then
            QQmax = (qv_05(i, k) - qmin_q)/dtime ! For ghost cumulus & semi-ghost ice stratus
            QQmax = max(0._kind_phys, QQmax)
            QQ(i, k) = min(QQ(i, k), QQmax)
            QQw(i, k) = QQ(i, k)
            QQi(i, k) = 0._kind_phys
          else
            QQmin = 0._kind_phys
            if (qv_05(i, k) .lt. qsat_a(i, k)) QQmin = min(0._kind_phys, cone*(qv_05(i, k) - qvwb_aw(i, k))/dtime)
            QQ(i, k) = max(QQ(i, k), QQmin)
            QQw(i, k) = QQ(i, k)
            QQi(i, k) = 0._kind_phys
            QQwmin = min(0._kind_phys, -cone*ql_05(i, k)/dtime)
            QQimin = min(0._kind_phys, -cone*qi_05(i, k)/dtime)
            QQw(i, k) = min(0._kind_phys, max(QQw(i, k), QQwmin))
            QQi(i, k) = min(0._kind_phys, max(QQi(i, k), QQimin))
          end if

          ! -------------------------------------------------- !
          ! Reduce droplet concentration if evaporation occurs !
          ! Note 'QQnl1,QQni1' are computed from the reference !
          ! equilibrium state but limiter is from 'nl_05'.     !
          ! -------------------------------------------------- !

          if (QQw(i, k) .lt. 0._kind_phys) then
            if (ql_05(i, k) .gt. qsmall) then
              QQnl(i, k) = QQw(i, k)*nl_05(i, k)/ql_05(i, k)
              QQnl(i, k) = min(0._kind_phys, cone*max(QQnl(i, k), -nl_05(i, k)/dtime))
            else
              QQnl(i, k) = 0._kind_phys
            end if
          end if

          if (QQi(i, k) .lt. 0._kind_phys) then
            if (qi_05(i, k) .gt. qsmall) then
              QQni(i, k) = QQi(i, k)*ni_05(i, k)/qi_05(i, k)
              QQni(i, k) = min(0._kind_phys, cone*max(QQni(i, k), -ni_05(i, k)/dtime))
            else
              QQni(i, k) = 0._kind_phys
            end if
          end if

        end do
      end do

      ! -------------------------------------------------------------------- !
      ! Until now, we have finished computing all necessary tendencies       !
      ! from the equilibrium input state (T_0).                              !
      ! If ramda = 0 : fully explicit scheme                                 !
      !    ramda = 1 : fully implicit scheme                                 !
      ! Note that 'ramda = 0.5 with niter = 2' can mimic                     !
      ! -------------------------------------------------------------------- !

      !$acc parallel loop gang vector collapse(2) default(present)
      do k = top_lev, pver
        do i = 1, ncol
          if (iter == 1) then
            QQw_prev(i, k) = QQw(i, k)
            QQi_prev(i, k) = QQi(i, k)
            QQnl_prev(i, k) = QQnl(i, k)
            QQni_prev(i, k) = QQni(i, k)
          end if

          QQw_prog(i, k) = ramda*QQw(i, k) + (1._kind_phys - ramda)*QQw_prev(i, k)
          QQi_prog(i, k) = ramda*QQi(i, k) + (1._kind_phys - ramda)*QQi_prev(i, k)
          QQnl_prog(i, k) = ramda*QQnl(i, k) + (1._kind_phys - ramda)*QQnl_prev(i, k)
          QQni_prog(i, k) = ramda*QQni(i, k) + (1._kind_phys - ramda)*QQni_prev(i, k)

          QQw_prev(i, k) = QQw_prog(i, k)
          QQi_prev(i, k) = QQi_prog(i, k)
          QQnl_prev(i, k) = QQnl_prog(i, k)
          QQni_prev(i, k) = QQni_prog(i, k)

          ! -------------------------------------------------------- !
          ! Compute final prognostic state on which final diagnostic !
          ! in-stratus condensate adjustment is applied in the below.!
          ! Important : I must check whether there are any external  !
          !             advective forcings of 'A_nl(i,k),A_ni(i,k)'. !
          !             Even they are (i.e., advection of aerosol),  !
          !             actual droplet activation will be performd   !
          !             in microphysics, so it will be completely    !
          !             reasonable to 'A_nl(i,k)=A_ni(i,k)=0'.       !
          ! -------------------------------------------------------- !

          T_prime0(i, k) = T_0(i, k) + dtime*(ttend(i, k) + A_T_adj(i, k) + CC_T_loc(i, k) + &
                                              (latvap*QQw_prog(i, k) + (latvap + latice)*QQi_prog(i, k))/cpair)
          qv_prime0(i, k) = qv_0(i, k) + dtime*(qtend(i, k) + A_qv_adj(i, k) + CC_qv_loc(i, k) - QQw_prog(i, k) - QQi_prog(i, k))
          ql_prime0(i, k) = ql_0(i, k) + dtime*(lmitend(i, k) + A_ql_adj(i, k) + CC_ql_loc(i, k) + QQw_prog(i, k))
          qi_prime0(i, k) = qi_0(i, k) + dtime*(itend(i, k) + A_qi_adj(i, k) + CC_qi_loc(i, k) + QQi_prog(i, k))
          nl_prime0(i, k) = max(0._kind_phys, nl_0(i, k) + dtime*(nltend(i, k) + CC_nl_loc(i, k) + QQnl_prog(i, k)))
          ni_prime0(i, k) = max(0._kind_phys, ni_0(i, k) + dtime*(nitend(i, k) + CC_ni_loc(i, k) + QQni_prog(i, k)))
          if (ql_prime0(i, k) .lt. qsmall) nl_prime0(i, k) = 0._kind_phys
          if (qi_prime0(i, k) .lt. qsmall) ni_prime0(i, k) = 0._kind_phys

          ! -------------------------------------------------- !
          ! Perform diagnostic 'positive_moisture' constraint. !
          ! -------------------------------------------------- !

          T_dprime(i, k) = T_prime0(i, k)
          qv_dprime(i, k) = qv_prime0(i, k)
          ql_dprime(i, k) = ql_prime0(i, k)
          qi_dprime(i, k) = qi_prime0(i, k)
          nl_dprime(i, k) = nl_prime0(i, k)
          ni_dprime(i, k) = ni_prime0(i, k)
        end do
      end do

      call positive_moisture(ncol, pver, top_lev, dtime, qmin_q, qmin_l, qmin_i, pdel, &
                             qv_dprime, ql_dprime, qi_dprime, T_dprime, &
                             qvten_pwi2, qlten_pwi2, qiten_pwi2, Tten_pwi2, do_cldice, diag)

      !$acc parallel loop gang vector collapse(2) default(present) private(ierr)
      do k = top_lev, pver
        do i = 1, ncol
          if (ql_dprime(i, k) .lt. qsmall) then
            nlten_pwi2(i, k) = -nl_dprime(i, k)/dtime
            nl_dprime(i, k) = 0._kind_phys
          end if
          if (qi_dprime(i, k) .lt. qsmall) then
            niten_pwi2(i, k) = -ni_dprime(i, k)/dtime
            ni_dprime(i, k) = 0._kind_phys
          end if

          ! -------------------------------------------------------------- !
          ! Add tendency associated with detrainment of cumulus condensate !
          ! This tendency is not used in computing Q                       !
          ! Since D_ql,D_qi,D_nl,D_ni > 0, don't need to worry about       !
          ! negative scalar.                                               !
          ! This tendency is not reflected into Fzs2, which is OK.         !
          ! -------------------------------------------------------------- !

          T_dprime(i, k) = T_dprime(i, k) + dlf_T(i, k)*dtime
          qv_dprime(i, k) = qv_dprime(i, k) + dlf_qv(i, k)*dtime
          ql_dprime(i, k) = ql_dprime(i, k) + dlf_ql(i, k)*dtime
          qi_dprime(i, k) = qi_dprime(i, k) + dlf_qi(i, k)*dtime
          nl_dprime(i, k) = nl_dprime(i, k) + dlf_nl(i, k)*dtime
          ni_dprime(i, k) = ni_dprime(i, k) + dlf_ni(i, k)*dtime

          ! ---------------------------------------------------------- !
          ! Impose diagnostic upper and lower limits on the in-stratus !
          ! condensate amount. This produces a final equilibrium state !
          ! at the end of each iterative process.                      !
          ! ---------------------------------------------------------- !

          call instratus_condensate(pmid(i, k), T_dprime(i, k), qv_dprime(i, k), ql_dprime(i, k), &
                                    qi_dprime(i, k), ni_dprime(i, k), concld(i, k), landfrac(i), snowh(i), &
                                    rhmaxi_c, rhmini_c, rhminl_c, rhminl_adj_land_c, rhminh_c, &
                                    T_star(i, k), qv_star(i, k), ql_star(i, k), qi_star(i, k), &
                                    alst(i, k), aist(i, k), qlst(i, k), qist(i, k), ierr)
          if (ierr == 1) diag(diag_instratus_case1) = 1
          if (ierr == 2) diag(diag_instratus_case2) = 1
          a_st_star(i, k) = max(alst(i, k), aist(i, k))
          QQw2(i, k) = (ql_star(i, k) - ql_dprime(i, k))/dtime
          QQi2(i, k) = (qi_star(i, k) - qi_dprime(i, k))/dtime
          ! -------------------------------------------------- !
          ! Reduce droplet concentration if evaporation occurs !
          ! -------------------------------------------------- !
          if (QQw2(i, k) <= 0._kind_phys) then
            if (ql_dprime(i, k) >= qsmall) then
              QQnl2(i, k) = QQw2(i, k)*nl_dprime(i, k)/ql_dprime(i, k)
              QQnl2(i, k) = min(0._kind_phys, cone*max(QQnl2(i, k), -nl_dprime(i, k)/dtime))
            else
              QQnl2(i, k) = 0._kind_phys
            end if
          end if
          if (QQi2(i, k) <= 0._kind_phys) then
            if (qi_dprime(i, k) .gt. qsmall) then
              QQni2(i, k) = QQi2(i, k)*ni_dprime(i, k)/qi_dprime(i, k)
              QQni2(i, k) = min(0._kind_phys, cone*max(QQni2(i, k), -ni_dprime(i, k)/dtime))
            else
              QQni2(i, k) = 0._kind_phys
            end if
          end if
          nl_star(i, k) = max(0._kind_phys, nl_dprime(i, k) + QQnl2(i, k)*dtime)
          ni_star(i, k) = max(0._kind_phys, ni_dprime(i, k) + QQni2(i, k)*dtime)

          ! ------------------------------------------ !
          ! Final adjustment of droplet concentration. !
          ! Set # to zero if there is no cloud.        !
          ! ------------------------------------------ !

          if (ql_star(i, k) .lt. qsmall) then
            ACnl(i, k) = -nl_star(i, k)/dtime
            nl_star(i, k) = 0._kind_phys
          end if
          if (qi_star(i, k) .lt. qsmall) then
            ACni(i, k) = -ni_star(i, k)/dtime
            ni_star(i, k) = 0._kind_phys
          end if

          ! ----------------------------------------------------- !
          ! Define equilibrium reference state for next iteration !
          ! ----------------------------------------------------- !

          T_loc(i, k) = T_star(i, k)
          qv(i, k) = qv_star(i, k)
          ql(i, k) = ql_star(i, k)
          qi_mm(i, k) = qi_star(i, k)
          al_st(i, k) = alst(i, k)
          ai_st(i, k) = aist(i, k)
          ql_st(i, k) = qlst(i, k)
          qi_st(i, k) = qist(i, k)
          nl(i, k) = nl_star(i, k)
          ni(i, k) = ni_star(i, k)
        end do
      end do

    end do ! End of 'iter' prognostic iterative computation

    ! ------------------------------------------------------------------------ !
    ! Compute final tendencies of main output variables and diagnostic outputs !
    ! Note that the very input state [T0,qv0,ql0,qi0] are                      !
    ! marched to [T_star,qv_star,ql_star,qi_star] with equilibrium             !
    ! stratus informations of [a_st_star,ql_st_star,qi_st_star] by             !
    ! below final tendencies and [A_T,A_qv,A_ql,A_qi]                          !
    ! ------------------------------------------------------------------------ !

    !$acc parallel loop gang vector collapse(2) default(present)
    do k = top_lev, pver
      do i = 1, ncol
        ! ------------------ !
        ! Process tendencies !
        ! ------------------ !

        QQw_final(i, k) = QQw_prog(i, k)
        QQi_final(i, k) = QQi_prog(i, k)
        QQ_final(i, k) = QQw_final(i, k) + QQi_final(i, k)
        QQw_all(i, k) = QQw_prog(i, k) + QQw1(i, k) + QQw2(i, k) + &
                        qlten_pwi1(i, k) + qlten_pwi2(i, k) + A_ql_adj(i, k)
        QQi_all(i, k) = QQi_prog(i, k) + QQi1(i, k) + QQi2(i, k) + &
                        qiten_pwi1(i, k) + qiten_pwi2(i, k) + A_qi_adj(i, k)
        QQnl_final(i, k) = QQnl_prog(i, k)
        QQni_final(i, k) = QQni_prog(i, k)
        QQnl_all(i, k) = QQnl_prog(i, k) + QQnl1(i, k) + QQnl2(i, k) + &
                         nlten_pwi1(i, k) + nlten_pwi2(i, k) + ACnl(i, k) + A_nl_adj(i, k)
        QQni_all(i, k) = QQni_prog(i, k) + QQni1(i, k) + QQni2(i, k) + &
                         niten_pwi1(i, k) + niten_pwi2(i, k) + ACni(i, k) + A_ni_adj(i, k)
        cmeliq(i, k) = QQ_final(i, k)
        qvadj(i, k) = qvten_pwi1(i, k) + qvten_pwi2(i, k) + A_qv_adj(i, k)
        qladj(i, k) = qlten_pwi1(i, k) + qlten_pwi2(i, k) + A_ql_adj(i, k)
        qiadj(i, k) = qiten_pwi1(i, k) + qiten_pwi2(i, k) + A_qi_adj(i, k)
        qllim(i, k) = QQw1(i, k) + QQw2(i, k)
        qilim(i, k) = QQi1(i, k) + QQi2(i, k)

        ! ----------------- !
        ! Output tendencies !
        ! ----------------- !

        tlat(i, k) = cpair*(T_star(i, k) - t_inout(i, k))/dtime - &
                     cpair*(ttend(i, k) + CC_T_loc(i, k))
        qvlat(i, k) = (qv_star(i, k) - qv_inout(i, k))/dtime - &
                      (qtend(i, k) + CC_qv_loc(i, k))
        qcten(i, k) = (ql_star(i, k) - ql_inout(i, k))/dtime - &
                      (lmitend(i, k) + CC_ql_loc(i, k))
        qiten(i, k) = (qi_star(i, k) - qi_inout(i, k))/dtime - &
                      (itend(i, k) + CC_qi_loc(i, k))
        ncten(i, k) = (nl_star(i, k) - nl_inout(i, k))/dtime - &
                      (nltend(i, k) + CC_nl_loc(i, k))
        niten(i, k) = (ni_star(i, k) - ni_inout(i, k))/dtime - &
                      (nitend(i, k) + CC_ni_loc(i, k))

        ! Sequential (cancellation-collapsed) post-macrophysics droplet number, reproducing
        ! CAM's state_loc after the macro physics_update: the detrained working number nc plus
        ! the macro-only tendency, floored as in physics_update. This feeds the equilibrium
        ! nlwat save so the reference state stays bit-for-bit with CAM, which derives nlwat from
        ! this collapsed value. Must use the macro-only ncten, i.e. evaluated before the
        ! combine below.
        nlwat_bfb(i, k) = min(1.e10_kind_phys, max(1.e-12_kind_phys, &
             nc(i, k) + ncten(i, k) * dtime))

        ! Combine the detrainment and macrophysics number tendencies into the single tendency
        ! that is applied to the pre-detrainment prognostic. Summing the two near-canceling
        ! tendencies before applying preserves the small net that the sequential update loses
        ! to round-off at cloud edges (see the nc reconstruction above).
        ncten(i, k) = numliq_tend_detrain(i, k) + ncten(i, k)

        if (.not. do_cldice) then
          ! Don't want either qi or ni tendencies, but the code above is somewhat convoluted and
          ! is trying to adjust both (small numbers). Just force it to zero here.
          qiten(i, k) = 0._kind_phys
          niten(i, k) = 0._kind_phys
        end if

        ! ------------------ !
        ! Net cloud fraction !
        ! ------------------ !

        cld(i, k) = a_st_star(i, k) + concld(i, k)

        ! --------------------------------- !
        ! Updated grid-mean state variables !
        ! --------------------------------- !

        t_inout(i, k) = T_star(i, k)
        qv_inout(i, k) = qv_star(i, k)
        ql_inout(i, k) = ql_star(i, k)
        qi_inout(i, k) = qi_star(i, k)
        nl_inout(i, k) = nl_star(i, k)
        ni_inout(i, k) = ni_star(i, k)

        ! --------------------------------------------------------- !
        ! Section 3: Update equilibrium state storage and compute   !
        ! ast from alst and aist                                    !
        ! --------------------------------------------------------- !

        tcwat(i, k) = T_star(i, k)
        qcwat(i, k) = qv_star(i, k)
        lcwat(i, k) = ql_star(i, k) + qi_star(i, k)
        iccwat(i, k) = qi_star(i, k)
        nlwat(i, k) = nl_star(i, k)
        niwat(i, k) = ni_star(i, k)

        ! Compute net stratus fraction using maximum over-lapping assumption
        ast(i, k) = max(alst(i, k), aist(i, k))
      end do
    end do

    ! Compute default critical RH diagnostics
    !$acc parallel loop gang vector collapse(2) default(present) private(land, tmp)
    do k = 1, pver
      do i = 1, ncol
        if (k < top_lev) ast(i, k) = 0._kind_phys
        rhmin_liq(i, k) = 0._kind_phys
        if (k >= top_lev) then
          land = nint(landfrac(i)) == 1
          if (pmid(i, k) >= premib_c) then
            if (land .and. (snowh(i) <= 0.000001_kind_phys)) then
              rhmin_liq(i, k) = rhminl_c - rhminl_adj_land_c
            else
              rhmin_liq(i, k) = rhminl_c
            end if
          elseif (pmid(i, k) .lt. premit_c) then
            rhmin_liq(i, k) = rhminh_c
          else
            tmp = (premib_c - (max(pmid(i, k), premit_c)))/(premib_c - premit_c)
            rhmin_liq(i, k) = rhminh_c*tmp + rhminl_c*(1.0_kind_phys - tmp)
          end if
        end if
        rhmin_ice(i, k) = rhminh_c
      end do
    end do

    ! Messages and errors found on the device (one transfer)
    !$acc update self(diag)
    if (diag(diag_findsp) /= 0) then
      ! Same report as findsp_vc: the first failing point, levels top to bottom
      !$acc update self(fstat, qv_05, T_05, qvwb_aw)
      ie = 0
      ke = 0
      find_point: do k = top_lev, pver
        do i = 1, ncol
          if (fstat(i, k) == 2 .or. fstat(i, k) == 8) then
            ie = i
            ke = k
            exit find_point
          end if
        end do
      end do find_point
      perr = 0._kind_phys
      !$acc serial default(present) copyout(perr)
      perr = pmid(ie, ke)
      !$acc end serial
      errflg = 1
      if (fstat(ie, ke) == 2) then
        write(errmsg,*) 'wv_saturation::FINDSP -- not converging at i = ', ie, &
             '; t, q, p ', T_05(ie, ke), qv_05(ie, ke), perr, '; qsp ', qvwb_aw(ie, ke)
      else
        write(errmsg,*) 'wv_saturation::FINDSP -- enthalpy is not conserved at i = ', ie, &
             '; t, q, p ', T_05(ie, ke), qv_05(ie, ke), perr, '; qsp ', qvwb_aw(ie, ke)
      end if
    end if

    !$acc end data
    !$acc end data

    if (diag(diag_instratus_case1) /= 0) write (iulog, *) 'Impossible case1 in instratus_condensate'
    if (diag(diag_instratus_case2) /= 0) write (iulog, *) 'Impossible case2 in instratus_condensate'
    if (diag(diag_gaussj_singular) /= 0) write (iulog, *) 'singular matrix in gaussj'
    if (diag(diag_positive_moisture) /= 0) write (iulog, *) 'Full positive_moisture is impossible in Park Macro'

  end subroutine park_macrophysics_run

  ! Diagnostically force in-stratus condensate to be
  ! in the range of 'qlst_min < qc_st < qlst_max'
  ! whenever stratus exists in the equilibrium state
  ! One point (column, layer); callable from GPU kernels. ierr: 0, or
  ! 1 / 2 for the 'impossible' cases (the caller writes the message).
  subroutine instratus_condensate(p_in, T0_in, qv0_in, ql0_in, qi0_in, &
                                  ni0_in, &
                                  a_dc_in, &
                                  landfrac, snowh, &
                                  rhmaxi_in, rhmini_in, rhminl_in, rhminl_adj_land_in, rhminh_in, &
                                  T_out, qv_out, ql_out, qi_out, &
                                  al_st_out, ai_st_out, ql_st_out, qi_st_out, ierr)
    !$acc routine seq

    real(kind_phys), intent(in)  :: p_in                  ! Pressure [Pa]
    real(kind_phys), intent(in)  :: T0_in                 ! Temperature [K]
    real(kind_phys), intent(in)  :: qv0_in                ! Grid-mean water vapor [kg kg-1]
    real(kind_phys), intent(in)  :: ql0_in                ! Grid-mean LWC [kg kg-1]
    real(kind_phys), intent(in)  :: qi0_in                ! Grid-mean IWC [kg kg-1]
    real(kind_phys), intent(in)  :: ni0_in

    real(kind_phys), intent(in)  :: a_dc_in               ! Deep cumulus cloud fraction
                                                          ! (shallow cumulus fraction and in-cumulus
                                                          ! condensate are zero here, as in the callers)

    real(kind_phys), intent(in)  :: landfrac              ! Land fraction
    real(kind_phys), intent(in)  :: snowh                 ! Snow depth (liquid water equivalent)

    real(kind_phys), intent(in)  :: rhmaxi_in
    real(kind_phys), intent(in)  :: rhmini_in
    real(kind_phys), intent(in)  :: rhminl_in
    real(kind_phys), intent(in)  :: rhminl_adj_land_in
    real(kind_phys), intent(in)  :: rhminh_in

    real(kind_phys), intent(out) :: T_out                 ! Temperature [K]
    real(kind_phys), intent(out) :: qv_out                ! Grid-mean water vapor [kg kg-1]
    real(kind_phys), intent(out) :: ql_out                ! Grid-mean LWC [kg kg-1]
    real(kind_phys), intent(out) :: qi_out                ! Grid-mean IWC [kg kg-1]

    real(kind_phys), intent(out) :: al_st_out             ! Liquid stratus fraction
    real(kind_phys), intent(out) :: ai_st_out             ! Ice stratus fraction
    real(kind_phys), intent(out) :: ql_st_out             ! In-stratus LWC [kg kg-1]
    real(kind_phys), intent(out) :: qi_st_out             ! In-stratus IWC [kg kg-1]
    integer,         intent(out) :: ierr

    ! Local variables

    real(kind_phys) :: p
    real(kind_phys) :: T0
    real(kind_phys) :: qv0
    real(kind_phys) :: ql0
    real(kind_phys) :: qi0
    real(kind_phys) :: a_dc
    real(kind_phys) :: ql_dc
    real(kind_phys) :: qi_dc
    real(kind_phys) :: a_sc
    real(kind_phys) :: ql_sc
    real(kind_phys) :: qi_sc
    real(kind_phys) :: esat0
    real(kind_phys) :: qsat0
    real(kind_phys) :: U0
    real(kind_phys) :: U0_nc
    real(kind_phys) :: G0_nc
    real(kind_phys) :: al0_st_nc
    real(kind_phys) :: al0_st
    real(kind_phys) :: ai0_st_nc
    real(kind_phys) :: ai0_st
    real(kind_phys) :: ql0_nc
    real(kind_phys) :: qi0_nc
    real(kind_phys) :: T
    real(kind_phys) :: qv
    real(kind_phys) :: ql
    real(kind_phys) :: qi
    real(kind_phys) :: ql_st
    real(kind_phys) :: qi_st
    real(kind_phys) :: es
    real(kind_phys) :: qs
    real(kind_phys) :: esat_in
    real(kind_phys) :: qsat_in
    real(kind_phys) :: U0_in
    real(kind_phys) :: al0_st_nc_in
    real(kind_phys) :: ai0_st_nc_in
    real(kind_phys) :: G0_nc_in
    integer :: idxmod
    real(kind_phys) :: U
    real(kind_phys) :: U_nc
    real(kind_phys) :: al_st_nc
    real(kind_phys) :: ai_st_nc
    real(kind_phys) :: G_nc
    real(kind_phys) :: al_st
    real(kind_phys) :: ai_st
    real(kind_phys) :: Tmin0
    real(kind_phys) :: Tmax0
    real(kind_phys) :: Tmin
    real(kind_phys) :: Tmax
    integer :: caseid

    real(kind_phys) :: rhmaxi
    real(kind_phys) :: rhmini
    real(kind_phys) :: rhminl
    real(kind_phys) :: rhminl_adj_land
    real(kind_phys) :: rhminh

    ! ---------------- !
    ! Main Computation !
    ! ---------------- !

    ierr = 0

    call qsat_water(T0_in, p_in, esat_in, qsat_in)
    U0_in = qv0_in/qsat_in
    al0_st_nc_in = 0._kind_phys
    G0_nc_in = 0._kind_phys
    if (CAMstfrac) then
      call astG_RHU_single(U0_in, p_in, qv0_in, landfrac, snowh, &
                           al0_st_nc_in, G0_nc_in, &
                           rhminl=rhminl_in, rhminl_adj_land=rhminl_adj_land_in, &
                           rhminh=rhminh_in)
    else
      call astG_PDF_single(U0_in, p_in, qv0_in, landfrac, snowh, &
                           al0_st_nc_in, G0_nc_in, &
                           rhminl=rhminl_in, rhminl_adj_land=rhminl_adj_land_in, &
                           rhminh=rhminh_in)
    end if
    ai0_st_nc_in = 0._kind_phys
    call aist_point(qv0_in, T0_in, p_in, qi0_in, ni0_in, &
                    landfrac, snowh, ai0_st_nc_in, &
                    rhmaxi_in, rhmini_in, rhminl_in, rhminl_adj_land_in, rhminh_in)

    ! ---------------------- !
    ! Define local variables !
    ! ---------------------- !

    p = p_in

    T0 = T0_in
    qv0 = qv0_in
    ql0 = ql0_in
    qi0 = qi0_in

    a_dc = a_dc_in

    a_sc = 0._kind_phys

    ql_dc = 0._kind_phys
    qi_dc = 0._kind_phys
    ql_sc = 0._kind_phys
    qi_sc = 0._kind_phys

    es = esat_in
    qs = qsat_in

    rhmaxi = rhmaxi_in
    rhmini = rhmini_in
    rhminl = rhminl_in
    rhminl_adj_land = rhminl_adj_land_in
    rhminh = rhminh_in

    idxmod = 0
    caseid = -1

    ! ------------------------------------------------------------ !
    ! Force the grid-mean RH to be smaller than 1 if oversaturated !
    ! In order to be compatible with reduced 3x3 QQ, condensation  !
    ! should occur only into the liquid in gridmean_RH.            !
    ! ------------------------------------------------------------ !

    if (qv0 .gt. qs) then
      call gridmean_RH(p, T0, qv0, ql0, qi0, &
                       a_dc, ql_dc, qi_dc, a_sc, ql_sc, qi_sc, &
                       landfrac, snowh)
      call qsat_water(T0, p, esat0, qsat0)
      U0 = (qv0/qsat0)
      U0_nc = U0
      if (CAMstfrac) then
        call astG_RHU_single(U0_nc, p, qv0, landfrac, snowh, al0_st_nc, G0_nc, &
                             rhminl=rhminl, rhminl_adj_land=rhminl_adj_land, rhminh=rhminh)
      else
        call astG_PDF_single(U0_nc, p, qv0, landfrac, snowh, al0_st_nc, G0_nc, &
                             rhminl=rhminl, rhminl_adj_land=rhminl_adj_land, rhminh=rhminh)
      end if
      call aist_single(qv0, T0, p, qi0, landfrac, snowh, ai0_st_nc, &
                       rhmaxi=rhmaxi, rhmini=rhmini, rhminl=rhminl, &
                       rhminl_adj_land=rhminl_adj_land, rhminh=rhminh)
      ai0_st = (1._kind_phys - a_dc - a_sc)*ai0_st_nc
      al0_st = (1._kind_phys - a_dc - a_sc)*al0_st_nc
      idxmod = 1
    else
      ai0_st = (1._kind_phys - a_dc - a_sc)*ai0_st_nc_in
      al0_st = (1._kind_phys - a_dc - a_sc)*al0_st_nc_in
    end if

    ! ----------------------- !
    ! Handling of input state !
    ! ----------------------- !

    ql0_nc = max(0._kind_phys, ql0 - a_dc*ql_dc - a_sc*ql_sc)
    qi0_nc = max(0._kind_phys, qi0 - a_dc*qi_dc - a_sc*qi_sc)

    Tmin0 = T0 - (latvap/cpair)*ql0
    Tmax0 = T0 + ((latvap + latice)/cpair)*qv0

    ! ------------------------------------------------------------- !
    ! Do nothing and just exit if generalized in-stratus condensate !
    ! condition is satisfied. This includes the case I.             !
    ! For 4x4 liquid stratus, a0_st --> al0_st.                     !
    ! ------------------------------------------------------------- !
    if ((ql0_nc >= qlst_min*al0_st) .and. (ql0_nc <= qlst_max*al0_st)) then

      ! ------------------ !
      ! This is the case I !
      ! ------------------ !
      T = T0
      qv = qv0
      ql = ql0
      qi = qi0
      caseid = 0
    else
      ! ----------------------------- !
      ! This is case II : Dense Cloud !
      ! ----------------------------- !
      if (al0_st == 0._kind_phys .and. ql0_nc .gt. 0._kind_phys) then
        ! ------------------------------------- !
        ! Compute hypothetical full evaporation !
        ! ------------------------------------- !
        T = Tmin0
        qv = qv0 + ql0
        call qsat_water(T, p, es, qs)
        U = qv/qs
        U_nc = U
        if (CAMstfrac) then
          call astG_RHU_single(U_nc, p, qv, landfrac, snowh, al_st_nc, G_nc, &
                               rhminl=rhminl, rhminl_adj_land=rhminl_adj_land, rhminh=rhminh)
        else
          call astG_PDF_single(U_nc, p, qv, landfrac, snowh, al_st_nc, G_nc, &
                               rhminl=rhminl, rhminl_adj_land=rhminl_adj_land, rhminh=rhminh)
        end if
        al_st = (1._kind_phys - a_dc - a_sc)*al_st_nc
        caseid = 0

        if (al_st == 0._kind_phys) then
          ql = 0._kind_phys
          qi = qi0
          idxmod = 1
          caseid = 1
        else
          ! ------------------------------------------- !
          ! Evaporate until qc_st decreases to qlst_max !
          ! ------------------------------------------- !
          Tmin = Tmin0
          Tmax = T0
          call instratus_core(p, &
                              T0, qv0, ql0, 0._kind_phys, &
                              a_dc, ql_dc, qi_dc, &
                              a_sc, ql_sc, qi_sc, ai0_st, &
                              qlst_max, Tmin, Tmax, landfrac, snowh, &
                              rhminl, rhminl_adj_land, rhminh, &
                              T, qv, ql, qi)
          idxmod = 1
          caseid = 2
        end if
        ! ------------------------------ !
        ! This is case III : Empty Cloud !
        ! ------------------------------ !
      elseif (al0_st .gt. 0._kind_phys .and. ql0_nc == 0._kind_phys) then
        ! ------------------------------------------ !
        ! Condense until qc_st increases to qlst_min !
        ! ------------------------------------------ !
        Tmin = Tmin0
        Tmax = Tmax0
        call instratus_core(p, &
                            T0, qv0, ql0, 0._kind_phys, &
                            a_dc, ql_dc, qi_dc, &
                            a_sc, ql_sc, qi_sc, ai0_st, &
                            qlst_min, Tmin, Tmax, landfrac, snowh, &
                            rhminl, rhminl_adj_land, rhminh, &
                            T, qv, ql, qi)
        idxmod = 1
        caseid = 3
        ! --------------- !
        ! This is case IV !
        ! --------------- !
      elseif (al0_st .gt. 0._kind_phys .and. ql0_nc .gt. 0._kind_phys) then

        if (ql0_nc .gt. qlst_max*al0_st) then
          ! --------------------------------------- !
          ! Evaporate until qc_st drops to qlst_max !
          ! --------------------------------------- !
          Tmin = Tmin0
          Tmax = Tmax0
          call instratus_core(p, &
                              T0, qv0, ql0, 0._kind_phys, &
                              a_dc, ql_dc, qi_dc, &
                              a_sc, ql_sc, qi_sc, ai0_st, &
                              qlst_max, Tmin, Tmax, landfrac, snowh, &
                              rhminl, rhminl_adj_land, rhminh, &
                              T, qv, ql, qi)
          idxmod = 1
          caseid = 4
        elseif (ql0_nc .lt. qlst_min*al0_st) then
          ! -------------------------------------------- !
          ! Condensate until qc_st increases to qlst_min !
          ! -------------------------------------------- !
          Tmin = Tmin0
          Tmax = Tmax0
          call instratus_core(p, &
                              T0, qv0, ql0, 0._kind_phys, &
                              a_dc, ql_dc, qi_dc, &
                              a_sc, ql_sc, qi_sc, ai0_st, &
                              qlst_min, Tmin, Tmax, landfrac, snowh, &
                              rhminl, rhminl_adj_land, rhminh, &
                              T, qv, ql, qi)
          idxmod = 1
          caseid = 5
        else
          ! ------------------------------------------------ !
          ! This case should not happen. Issue error message !
          ! ------------------------------------------------ !
          ierr = 1
          return
        end if
        ! ------------------------------------------------ !
        ! This case should not happen. Issue error message !
        ! ------------------------------------------------ !
      else
        ierr = 2
        return
      end if
    end if

    ! -------------------------------------------------- !
    ! Force final energy-moisture conserving consistency !
    ! -------------------------------------------------- !

    qi = qi0

    if (idxmod == 1) then
      call aist_single(qv, T, p, qi, landfrac, snowh, ai_st_nc, &
                       rhmaxi=rhmaxi, rhmini=rhmini, rhminl=rhminl, &
                       rhminl_adj_land=rhminl_adj_land, rhminh=rhminh)
      ai_st = (1._kind_phys - a_dc - a_sc)*ai_st_nc
      call qsat_water(T, p, es, qs)
      U = (qv/qs)
      U_nc = U
      if (CAMstfrac) then
        call astG_RHU_single(U_nc, p, qv, landfrac, snowh, al_st_nc, G_nc, &
                             rhminl=rhminl, rhminl_adj_land=rhminl_adj_land, rhminh=rhminh)
      else
        call astG_PDF_single(U_nc, p, qv, landfrac, snowh, al_st_nc, G_nc, &
                             rhminl=rhminl, rhminl_adj_land=rhminl_adj_land, rhminh=rhminh)
      end if
      al_st = (1._kind_phys - a_dc - a_sc)*al_st_nc
    else
      ai_st = (1._kind_phys - a_dc - a_sc)*ai0_st_nc_in
      al_st = (1._kind_phys - a_dc - a_sc)*al0_st_nc_in
    end if

    if (al_st == 0._kind_phys) then
      ql_st = 0._kind_phys
    else
      ql_st = ql/al_st
      ql_st = min(qlst_max, max(qlst_min, ql_st)) ! PJR
    end if
    if (ai_st == 0._kind_phys) then
      qi_st = 0._kind_phys
    else
      qi_st = qi/ai_st
    end if

    qi = ai_st*qi_st
    ql = al_st*ql_st

    T = T0 - (latvap/cpair)*(ql0 - ql) - ((latvap + latice)/cpair)*(qi0 - qi)
    qv = qv0 + ql0 - ql + qi0 - qi

    ! -------------- !
    ! Send to output !
    ! -------------- !

    T_out = T
    qv_out = qv
    ql_out = ql
    qi_out = qi
    al_st_out = al_st
    ai_st_out = ai_st
    ql_st_out = ql_st
    qi_st_out = qi_st

  end subroutine instratus_condensate

  subroutine instratus_core(p, &
                            T0, qv0, ql0, qi0, &
                            a_dc, ql_dc, qi_dc, &
                            a_sc, ql_sc, qi_sc, ai_st, &
                            qcst_crit, Tmin, Tmax, landfrac, snowh, &
                            rhminl, rhminl_adj_land, rhminh, &
                            T, qv, ql, qi)
    !$acc routine seq

    ! ------------------------------------------------------ !
    ! Subroutine to find saturation equilibrium state using  !
    ! a Newton iteration method, so that 'qc_st = qcst_crit' !
    ! is satisfied.                                          !
    ! ------------------------------------------------------ !

    real(kind_phys), intent(in)  :: p                      ! Pressure [Pa]
    real(kind_phys), intent(in)  :: T0                     ! Temperature [K]
    real(kind_phys), intent(in)  :: qv0                    ! Grid-mean water vapor [kg kg-1]
    real(kind_phys), intent(in)  :: ql0                    ! Grid-mean LWC [kg kg-1]
    real(kind_phys), intent(in)  :: qi0                    ! Grid-mean IWC [kg kg-1]

    real(kind_phys), intent(in)  :: a_dc                   ! Deep cumulus cloud fraction
    real(kind_phys), intent(in)  :: ql_dc                  ! In-deep cumulus LWC [kg kg-1]
    real(kind_phys), intent(in)  :: qi_dc                  ! In-deep cumulus IWC [kg kg-1]
    real(kind_phys), intent(in)  :: a_sc                   ! Shallow cumulus cloud fraction
    real(kind_phys), intent(in)  :: ql_sc                  ! In-shallow cumulus LWC [kg kg-1]
    real(kind_phys), intent(in)  :: qi_sc                  ! In-shallow cumulus IWC [kg kg-1]

    real(kind_phys), intent(in)  :: ai_st                  ! Ice stratus fraction (fixed)

    real(kind_phys), intent(in)  :: Tmin                   ! Minimum temperature system can have [K]
    real(kind_phys), intent(in)  :: Tmax                   ! Maximum temperature system can have [K]
    real(kind_phys), intent(in)  :: qcst_crit              ! Critical in-stratus condensate [kg kg-1]
    real(kind_phys), intent(in)  :: landfrac               ! Land fraction
    real(kind_phys), intent(in)  :: snowh                  ! Snow depth (liquid water equivalent)

    real(kind_phys), intent(in)  :: rhminl
    real(kind_phys), intent(in)  :: rhminl_adj_land
    real(kind_phys), intent(in)  :: rhminh

    real(kind_phys), intent(out) :: T                      ! Temperature [K]
    real(kind_phys), intent(out) :: qv                     ! Grid-mean water vapor [kg kg-1]
    real(kind_phys), intent(out) :: ql                     ! Grid-mean LWC [kg kg-1]
    real(kind_phys), intent(out) :: qi                     ! Grid-mean IWC [kg kg-1]

    ! Local variables

    integer :: i                           ! Iteration index

    real(kind_phys) :: muQ0, muQ
    real(kind_phys) :: ql_nc0, qi_nc0, qc_nc0, qc_nc
    real(kind_phys) :: fice0, fice
    real(kind_phys) :: qsat0
    real(kind_phys) :: dqcncdt, dUdt
    real(kind_phys) :: alpha, beta
    real(kind_phys) :: U, U_nc
    real(kind_phys) :: al_st_nc, G_nc
    real(kind_phys) :: al_st

    ! Variables for root-finding algorithm

    integer :: j
    real(kind_phys) :: x1, x2
    real(kind_phys) :: rtsafe
    real(kind_phys) :: df, dx, dxold, f, fh, fl, temp, xh, xl
    real(kind_phys), parameter   :: xacc = 1.e-3_kind_phys
    logical :: converged

    ! ---------------- !
    ! Main computation !
    ! ---------------- !

    ql_nc0 = max(0._kind_phys, ql0 - a_dc*ql_dc - a_sc*ql_sc)
    qi_nc0 = max(0._kind_phys, qi0 - a_dc*qi_dc - a_sc*qi_sc)
    qc_nc0 = max(0._kind_phys, ql0 + qi0 - a_dc*(ql_dc + qi_dc) - a_sc*(ql_sc + qi_sc))
    fice0 = 0._kind_phys
    muQ0 = 1._kind_phys

    ! ------------ !
    ! Root finding !
    ! ------------ !

    x1 = Tmin
    x2 = Tmax
    call funcd_instratus(x1, p, T0, qv0, ql0, qi0, fice0, muQ0, qc_nc0, &
                         a_dc, ql_dc, qi_dc, a_sc, ql_sc, qi_sc, ai_st, &
                         qcst_crit, landfrac, snowh, &
                         rhminl, rhminl_adj_land, rhminh, &
                         fl, df, qc_nc, fice, al_st)
    call funcd_instratus(x2, p, T0, qv0, ql0, qi0, fice0, muQ0, qc_nc0, &
                         a_dc, ql_dc, qi_dc, a_sc, ql_sc, qi_sc, ai_st, &
                         qcst_crit, landfrac, snowh, &
                         rhminl, rhminl_adj_land, rhminh, &
                         fh, df, qc_nc, fice, al_st)
    converged = .false.
    if ((fl > 0._kind_phys .and. fh > 0._kind_phys) .or. (fl < 0._kind_phys .and. fh < 0._kind_phys)) then
      call funcd_instratus(T0, p, T0, qv0, ql0, qi0, fice0, muQ0, qc_nc0, &
                           a_dc, ql_dc, qi_dc, a_sc, ql_sc, qi_sc, ai_st, &
                           qcst_crit, landfrac, snowh, &
                           rhminl, rhminl_adj_land, rhminh, &
                           fl, df, qc_nc, fice, al_st)
      rtsafe = T0
      converged = .true.
    end if
    if (.not. converged) then
      if (fl == 0._kind_phys) then
        rtsafe = x1
        converged = .true.
      elseif (fh == 0._kind_phys) then
        rtsafe = x2
        converged = .true.
      elseif (fl < 0._kind_phys) then
        xl = x1
        xh = x2
      else
        xh = x1
        xl = x2
      end if
    end if
    if (.not. converged) then
      rtsafe = 0.5_kind_phys*(x1 + x2)
      dxold = abs(x2 - x1)
      dx = dxold
      call funcd_instratus(rtsafe, p, T0, qv0, ql0, qi0, fice0, muQ0, qc_nc0, &
                           a_dc, ql_dc, qi_dc, a_sc, ql_sc, qi_sc, ai_st, &
                           qcst_crit, landfrac, snowh, &
                           rhminl, rhminl_adj_land, rhminh, &
                           f, df, qc_nc, fice, al_st)
      newton_iter: do j = 1, 20
        if (((rtsafe - xh)*df - f)*((rtsafe - xl)*df - f) > 0._kind_phys .or. abs(2.0_kind_phys*f) > abs(dxold*df)) then
          dxold = dx
          dx = 0.5_kind_phys*(xh - xl)
          rtsafe = xl + dx
          if (xl == rtsafe) exit newton_iter
        else
          dxold = dx
          dx = f/df
          temp = rtsafe
          rtsafe = rtsafe - dx
          if (temp == rtsafe) exit newton_iter
        end if
        ! if(abs(dx) < xacc) exit newton_iter
        call funcd_instratus(rtsafe, p, T0, qv0, ql0, qi0, fice0, muQ0, qc_nc0, &
                             a_dc, ql_dc, qi_dc, a_sc, ql_sc, qi_sc, ai_st, &
                             qcst_crit, landfrac, snowh, &
                             rhminl, rhminl_adj_land, rhminh, &
                             f, df, qc_nc, fice, al_st)
        ! Sep.21.2010. Sungsu modified to enhance convergence and guarantee 'qlst_min <  qlst < qlst_max'.
        if (qcst_crit < 0.5_kind_phys*(qlst_min + qlst_max)) then
          if ((qc_nc*(1._kind_phys - fice) .gt. qlst_min*al_st .and. &
               qc_nc*(1._kind_phys - fice) .lt. 1.1_kind_phys*qlst_min*al_st)) exit newton_iter
        else
          if ((qc_nc*(1._kind_phys - fice) .gt. 0.9_kind_phys*qlst_max*al_st .and. &
               qc_nc*(1._kind_phys - fice) .lt. qlst_max*al_st)) exit newton_iter
        end if
        if (f < 0._kind_phys) then
          xl = rtsafe
        else
          xh = rtsafe
        end if

      end do newton_iter
    end if

    ! ------------------------------------------- !
    ! Final safety check before sending to output !
    ! ------------------------------------------- !

    qc_nc = max(0._kind_phys, qc_nc)

    T = rtsafe
    ql = qc_nc*(1._kind_phys - fice) + a_dc*ql_dc + a_sc*ql_sc
    qi = qc_nc*fice + a_dc*qi_dc + a_sc*qi_sc
    qv = qv0 + ql0 + qi0 - (qc_nc + a_dc*(ql_dc + qi_dc) + a_sc*(ql_sc + qi_sc))
    qv = max(qv, 1.e-12_kind_phys)
  end subroutine instratus_core


  subroutine funcd_instratus(T, p, T0, qv0, ql0, qi0, fice0, muQ0, qc_nc0, &
                             a_dc, ql_dc, qi_dc, a_sc, ql_sc, qi_sc, ai_st, &
                             qcst_crit, landfrac, snowh, &
                             rhminl, rhminl_adj_land, rhminh, &
                             f, fg, qc_nc, fice, al_st)
    !$acc routine seq

    real(kind_phys), intent(in)  :: T               ! Iteration temperature [K]

    real(kind_phys), intent(in)  :: p               ! Pressure [Pa]
    real(kind_phys), intent(in)  :: T0              ! Initial temperature [K]
    real(kind_phys), intent(in)  :: qv0             ! Grid-mean water vapor [kg kg-1]
    real(kind_phys), intent(in)  :: ql0             ! Grid-mean LWC [kg kg-1]
    real(kind_phys), intent(in)  :: qi0             ! Grid-mean IWC [kg kg-1]
    real(kind_phys), intent(in)  :: fice0           !
    real(kind_phys), intent(in)  :: muQ0            !
    real(kind_phys), intent(in)  :: qc_nc0          !

    real(kind_phys), intent(in)  :: a_dc            ! Deep cumulus cloud fraction
    real(kind_phys), intent(in)  :: ql_dc           ! In-deep cumulus LWC [kg kg-1]
    real(kind_phys), intent(in)  :: qi_dc           ! In-deep cumulus IWC [kg kg-1]
    real(kind_phys), intent(in)  :: a_sc            ! Shallow cumulus cloud fraction
    real(kind_phys), intent(in)  :: ql_sc           ! In-shallow cumulus LWC [kg kg-1]
    real(kind_phys), intent(in)  :: qi_sc           ! In-shallow cumulus IWC [kg kg-1]

    real(kind_phys), intent(in)  :: ai_st           ! Ice stratus fraction (fixed)

    real(kind_phys), intent(in)  :: qcst_crit       ! Critical in-stratus condensate [kg kg-1]
    real(kind_phys), intent(in)  :: landfrac        ! Land fraction
    real(kind_phys), intent(in)  :: snowh           ! Snow depth (liquid water equivalent)

    real(kind_phys), intent(in)  :: rhminl
    real(kind_phys), intent(in)  :: rhminl_adj_land
    real(kind_phys), intent(in)  :: rhminh

    real(kind_phys), intent(out) :: f               ! Value of minimization function at T
    real(kind_phys), intent(out) :: fg              ! Gradient of minimization function
    real(kind_phys), intent(out) :: qc_nc           !
    real(kind_phys), intent(out) :: al_st           !
    real(kind_phys), intent(out) :: fice            !

    ! Local variables

    real(kind_phys) :: es
    real(kind_phys) :: qs
    real(kind_phys) :: dqsdT
    real(kind_phys) :: dqcncdt
    real(kind_phys) :: alpha
    real(kind_phys) :: beta
    real(kind_phys) :: U
    real(kind_phys) :: U_nc
    real(kind_phys) :: al_st_nc
    real(kind_phys) :: G_nc
    real(kind_phys) :: dUdt
    real(kind_phys) :: dalstdt
    real(kind_phys) :: qv

    ! ---------------- !
    ! Main computation !
    ! ---------------- !

    call qsat_water(T, p, es, qs, dqsdt=dqsdT)

    fice = fice0
    qc_nc = (cpair/latvap)*(T - T0) + muQ0*qc_nc0
    dqcncdt = (cpair/latvap)
    qv = (qv0 + ql0 + qi0 - (qc_nc + a_dc*(ql_dc + qi_dc) + a_sc*(ql_sc + qi_sc)))
    alpha = (1._kind_phys/qs)
    beta = (qv/qs**2._kind_phys)*dqsdT

    U = (qv/qs)
    U_nc = U
    if (CAMstfrac) then
      call astG_RHU_single(U_nc, p, qv, landfrac, snowh, al_st_nc, G_nc, &
                           rhminl=rhminl, rhminl_adj_land=rhminl_adj_land, rhminh=rhminh)
    else
      call astG_PDF_single(U_nc, p, qv, landfrac, snowh, al_st_nc, G_nc, &
                           rhminl=rhminl, rhminl_adj_land=rhminl_adj_land, rhminh=rhminh)
    end if
    al_st = (1._kind_phys - a_dc - a_sc)*al_st_nc
    dUdt = -(alpha*dqcncdt + beta)
    dalstdt = (1._kind_phys/G_nc)*dUdt
    if (U_nc == 1._kind_phys) dalstdt = 0._kind_phys

    f = qc_nc - qcst_crit*al_st
    fg = dqcncdt - qcst_crit*dalstdt
  end subroutine funcd_instratus

  ! Subroutine to force grid-mean RH = 1 when RH > 1
  ! This is condensation process similar to instratus_condensate.
  ! During condensation, we assume 'fice' is maintained in this
  ! verison for MG not for RK.
  subroutine gridmean_RH(p, T, qv, ql, qi, &
                         a_dc, ql_dc, qi_dc, a_sc, ql_sc, qi_sc, &
                         landfrac, snowh)
    !$acc routine seq

    real(kind_phys), intent(in)    :: p                      ! Pressure [Pa]
    real(kind_phys), intent(inout) :: T                      ! Temperature [K]
    real(kind_phys), intent(inout) :: qv                     ! Grid-mean water vapor [kg kg-1]
    real(kind_phys), intent(inout) :: ql                     ! Grid-mean LWC [kg kg-1]
    real(kind_phys), intent(inout) :: qi                     ! Grid-mean IWC [kg kg-1]

    real(kind_phys), intent(in)    :: a_dc                   ! Deep cumulus cloud fraction
    real(kind_phys), intent(in)    :: ql_dc                  ! In-deep cumulus LWC [kg kg-1]
    real(kind_phys), intent(in)    :: qi_dc                  ! In-deep cumulus IWC [kg kg-1]
    real(kind_phys), intent(in)    :: a_sc                   ! Shallow cumulus cloud fraction
    real(kind_phys), intent(in)    :: ql_sc                  ! In-shallow cumulus LWC [kg kg-1]
    real(kind_phys), intent(in)    :: qi_sc                  ! In-shallow cumulus IWC [kg kg-1]

    real(kind_phys), intent(in)    :: landfrac               ! Land fraction
    real(kind_phys), intent(in)    :: snowh                  ! Snow depth (liquid water equivalent)

    ! Local variables
    integer :: m                             ! Iteration index

    real(kind_phys) :: ql_nc0, qi_nc0, qc_nc0
    real(kind_phys) :: Tscale
    real(kind_phys) :: Tc, qt, qc, dqcdt, qc_nc
    real(kind_phys) :: es, qs, dqsdT
    real(kind_phys) :: al_st_nc, G_nc
    real(kind_phys) :: f, fg
    real(kind_phys), parameter     :: xacc = 1.e-3_kind_phys

    ! ---------------- !
    ! Main computation !
    ! ---------------- !

    ql_nc0 = max(0._kind_phys, ql - a_dc*ql_dc - a_sc*ql_sc)
    qi_nc0 = max(0._kind_phys, qi - a_dc*qi_dc - a_sc*qi_sc)
    qc_nc0 = max(0._kind_phys, ql + qi - a_dc*(ql_dc + qi_dc) - a_sc*(ql_sc + qi_sc))
    Tc = T - (latvap/cpair)*ql
    qt = qv + ql

    convergence_iter: do m = 1, 20
      call qsat_water(T, p, es, qs, dqsdt=dqsdT)
      Tscale = latvap/cpair
      qc = (T - Tc)/Tscale
      dqcdt = 1._kind_phys/Tscale
      f = qs + qc - qt
      fg = dqsdT + dqcdt
      fg = sign(1._kind_phys, fg)*max(1.e-10_kind_phys, abs(fg))
      ! Sungsu modified convergence criteria to speed up convergence and guarantee RH <= 1.
      if (qc >= 0._kind_phys .and. (qt - qc) >= 0.999_kind_phys*qs .and. (qt - qc) <= 1._kind_phys*qs) then
        exit convergence_iter
      end if
      T = T - f/fg
    end do convergence_iter
    ! write(iulog,*) 'Convergence in gridmean_RH is not reached. RH = ', ( qt - qc ) / qs

    call qsat_water(T, p, es, qs)
    ! Sungsu modified 'qv = qs' in consistent with the modified convergence criteria above.
    qv = min(qt, qs) ! Modified
    ql = qt - qv
    T = Tc + (latvap/cpair)*ql
  end subroutine gridmean_RH

  ! If any 'ql < qlmin, qi < qimin, qv < qvmin' are developed in any layer,
  ! force them to be larger than minimum value by (1) condensating water vapor
  ! into liquid or ice, and (2) by transporting water vapor from the very lower
  ! layer. '2._kind_phys' is multiplied to the minimum values for safety.
  ! Update final state variables and tendencies associated with this correction.
  ! If any condensation happens, update (s,t) too.
  ! Note that (qv,ql,qi,t,s) are final state variables after applying corresponding
  ! input tendencies.
  ! Be careful the order of k : '1': top layer, 'pver' : near-surface layer
  ! One GPU thread per column, levels in order. The minimum values are the
  ! same for every point (qmin of each constituent). The arrays are on the
  ! device (the caller's data region).
  subroutine positive_moisture(ncol, pver, top_lev, dt, qvmin, qlmin, qimin, dp, &
                               qv, ql, qi, t, qvten, &
                               qlten, qiten, tten, do_cldice, diag)
    integer,         intent(in)    :: ncol
    integer,         intent(in)    :: pver
    integer,         intent(in)    :: top_lev
    real(kind_phys), intent(in)    :: dt
    real(kind_phys), intent(in)    :: qvmin, qlmin, qimin
    real(kind_phys), intent(in)    :: dp(:, :)
    real(kind_phys), intent(inout) :: qv(:, :), ql(:, :), qi(:, :), t(:, :)
    real(kind_phys), intent(out)   :: qvten(:, :), qlten(:, :), qiten(:, :), tten(:, :)
    logical,         intent(in)    :: do_cldice
    integer,         intent(inout) :: diag(:)
    integer :: i, k
    real(kind_phys) :: dql, dqi, dqv, psum, aa, dum
    logical :: needs_fix

    !$acc parallel loop gang vector default(present) &
    !$acc   private(dql, dqi, dqv, psum, aa, dum, needs_fix)
    column_loop: do i = 1, ncol
      !$acc loop seq
      do k = 1, pver
        tten(i, k) = 0._kind_phys
        qvten(i, k) = 0._kind_phys
        qlten(i, k) = 0._kind_phys
        qiten(i, k) = 0._kind_phys
      end do

      needs_fix = .false.
      !$acc loop seq
      scan_loop: do k = top_lev, pver
        if (qv(i, k) .lt. qvmin .or. ql(i, k) .lt. qlmin .or. qi(i, k) .lt. qimin) then
          needs_fix = .true.
          exit scan_loop
        end if
      end do scan_loop
      if (needs_fix) then
        !$acc loop seq
        do k = top_lev, pver    ! From the top to the 1st (lowest) layer from the surface
          dql = max(0._kind_phys, 1._kind_phys*qlmin - ql(i, k))

          if (do_cldice) then
            dqi = max(0._kind_phys, 1._kind_phys*qimin - qi(i, k))
          else
            dqi = 0._kind_phys
          end if

          qlten(i, k) = qlten(i, k) + dql/dt
          qiten(i, k) = qiten(i, k) + dqi/dt
          qvten(i, k) = qvten(i, k) - (dql + dqi)/dt
          tten(i, k) = tten(i, k) + (latvap/cpair)*(dql/dt) + ((latvap + latice)/cpair)*(dqi/dt)
          ql(i, k) = ql(i, k) + dql
          qi(i, k) = qi(i, k) + dqi
          qv(i, k) = qv(i, k) - dql - dqi
          t(i, k) = t(i, k) + (latvap*dql + (latvap + latice)*dqi)/cpair
          dqv = max(0._kind_phys, 1._kind_phys*qvmin - qv(i, k))
          qvten(i, k) = qvten(i, k) + dqv/dt
          qv(i, k) = qv(i, k) + dqv
          if (k .ne. pver) then
            qv(i, k + 1) = qv(i, k + 1) - dqv*dp(i, k)/dp(i, k + 1)
            qvten(i, k + 1) = qvten(i, k + 1) - dqv*dp(i, k)/dp(i, k + 1)/dt
          end if
          qv(i, k) = max(qv(i, k), qvmin)
          ql(i, k) = max(ql(i, k), qlmin)
          qi(i, k) = max(qi(i, k), qimin)
        end do
        ! Extra moisture used to satisfy 'qv(i,pver)=qvmin' is proportionally
        ! extracted from all the layers that has 'qv > 2*qvmin'. This fully
        ! preserves column moisture.
        if (dqv .gt. 1.e-20_kind_phys) then
          psum = 0._kind_phys
          !$acc loop seq
          do k = top_lev, pver
            if (qv(i, k) .gt. 2._kind_phys*qvmin) psum = psum + qv(i, k)*dp(i, k)
          end do
          aa = dqv*dp(i, pver)/max(1.e-20_kind_phys, psum)
          if (aa .lt. 0.5_kind_phys) then
            !$acc loop seq
            do k = top_lev, pver
              if (qv(i, k) .gt. 2._kind_phys*qvmin) then
                dum = aa*qv(i, k)
                qv(i, k) = qv(i, k) - dum
                qvten(i, k) = qvten(i, k) - dum/dt
              end if
            end do
          else
            ! 'Full positive_moisture is impossible in Park Macro' (written by the caller)
            diag(diag_positive_moisture) = 1
          end if
        end if
      end if
    end do column_loop

  end subroutine positive_moisture

  ! Gauss-Jordan elimination for the small systems of park_macrophysics_run.
  ! singular: .true. if the matrix is singular (the caller writes the message).
  subroutine gaussj(a, n, np, b, m, mp, singular)
    !$acc routine seq
    INTEGER :: m, mp, n, np, NMAX
    real(kind_phys) :: a(np, np), b(np, mp)
    logical, intent(out) :: singular
    PARAMETER(NMAX=50)
    INTEGER :: i, icol, irow, j, k, l, ll, indxc(NMAX), indxr(NMAX), ipiv(NMAX)
    real(kind_phys) :: big, dum, pivinv

    singular = .false.

    do j = 1, n
      ipiv(j) = 0
    end do
    elimination_loop: do i = 1, n
      big = 0._kind_phys
      do j = 1, n
        if (ipiv(j) .ne. 1) then
          do k = 1, n
            if (ipiv(k) == 0) then
              if (abs(a(j, k)) >= big) then
                big = abs(a(j, k))
                irow = j
                icol = k
              end if
            else if (ipiv(k) .gt. 1) then
              singular = .true.
              return
            end if
          end do
        end if
      end do
      ipiv(icol) = ipiv(icol) + 1
      if (irow .ne. icol) then
        do l = 1, n
          dum = a(irow, l)
          a(irow, l) = a(icol, l)
          a(icol, l) = dum
        end do
        do l = 1, m
          dum = b(irow, l)
          b(irow, l) = b(icol, l)
          b(icol, l) = dum
        end do
      end if
      indxr(i) = irow
      indxc(i) = icol
      if (a(icol, icol) == 0._kind_phys) then
        singular = .true.
        return
      end if
      pivinv = 1._kind_phys/a(icol, icol)
      a(icol, icol) = 1._kind_phys
      do l = 1, n
        a(icol, l) = a(icol, l)*pivinv
      end do
      do l = 1, m
        b(icol, l) = b(icol, l)*pivinv
      end do
      do ll = 1, n
        if (ll .ne. icol) then
          dum = a(ll, icol)
          a(ll, icol) = 0._kind_phys
          do l = 1, n
            a(ll, l) = a(ll, l) - a(icol, l)*dum
          end do
          do l = 1, m
            b(ll, l) = b(ll, l) - b(icol, l)*dum
          end do
        end if
      end do
    end do elimination_loop
    do l = n, 1, -1
      if (indxr(l) .ne. indxc(l)) then
        do k = 1, n
          dum = a(k, indxr(l))
          a(k, indxr(l)) = a(k, indxc(l))
          a(k, indxc(l)) = dum
        end do
      end if
    end do
  end subroutine gaussj

end module park_macrophysics
