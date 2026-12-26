! This module handles gravity waves from frontal sources, and was extracted
! from gw_drag in May 2013.
module gravity_wave_drag_frontogenesis
  use ccpp_kinds, only: kind_phys
  use gw_common, only: GWBand

  implicit none
  private

  public :: gravity_wave_drag_frontogenesis_init
  public :: gravity_wave_drag_frontogenesis_run
  public :: gravity_wave_drag_frontogenesis_inertial_init
  public :: gravity_wave_drag_frontogenesis_inertial_run

  ! Tuneable settings.
  type CMSourceDesc
    ! Source level.
    integer :: ksrc
    ! Level at which to check whether the frontogenesis function is above
    ! the critical threshold.
    integer :: kfront
    ! Frontogenesis function critical threshold.
    real(kind_phys) :: frontgfc = huge(1._kind_phys)
    ! The stress spectrum to produce at the source level.
    real(kind_phys), allocatable :: src_tau(:)
  end type CMSourceDesc

  ! Frontogenesis wave settings.
  type(CMSourceDesc) :: cm_desc
  type(CMSourceDesc) :: cm_igw_desc

  type(GWBand)       :: band_mid
  type(GWBand)       :: band_long

  ! Parameters for the IGW polar taper.
  real(kind_phys) :: degree2radian
  real(kind_phys) :: al0
  real(kind_phys) :: dlat0

contains

!> \section arg_table_gravity_wave_drag_frontogenesis_init Argument Table
!! \htmlinclude gravity_wave_drag_frontogenesis_init.html
  subroutine gravity_wave_drag_frontogenesis_init(&
             pver, pi, &
             masterproc, iulog, &
             pref_edge, frontgfc, &
             gw_delta_c, &
             pgwv, &
             taubgnd, &
             effgw_cm, &
             front_gaussian_width, &
             errmsg, errflg)

    use gw_common, only: wavelength_mid
    use gw_common, only: unset_kind_phys

    integer,            intent(in)                :: pver
    real(kind_phys),    intent(in)                :: pi                       ! pi_constant [1]
    logical,            intent(in)                :: masterproc
    integer,            intent(in)                :: iulog
    real(kind_phys),    intent(in)                :: pref_edge(:)             ! Reference pressure at interfaces [Pa]
    real(kind_phys),    intent(in)                :: frontgfc                 ! Frontogenesis function critical threshold [K2 m-2 s-1]
    real(kind_phys),    intent(in)                :: gw_delta_c               ! Gravity wave phase speed interval (mid)  [m s-1]
    integer,            intent(in)                :: pgwv                     ! Gravity wave spectrum dimension (wave numbers are from -pgwv to pgwv).
    real(kind_phys),    intent(in)                :: taubgnd                  ! Background source strength (used for waves from frontogenesis). waves [N m-2]
    real(kind_phys),    intent(in)                :: effgw_cm                 ! Efficiency associated with gravity waves from frontogenesis. [1]
    real(kind_phys),    intent(in)                :: front_gaussian_width     ! Width of gaussian used to create frontogenesis tau profile [m s-1]
    character(len=512), intent(out)               :: errmsg
    integer,            intent(out)               :: errflg

    integer :: k, l

    ! Bottom level for frontal waves.
    integer :: kbot_front

    ! Index for levels at specific pressures.
    integer :: kfront

    character(len=*), parameter :: sub = 'gravity_wave_drag_frontogenesis_init'

    ! Initialize error variables
    errmsg = ''
    errflg = 0

    if (frontgfc == unset_kind_phys) then
      errmsg = sub // ": Frontogenesis enabled, but frontgfc was not set!"
      errflg = 1
      return
    end if

    do k = 0, pver
      ! Check frontogenesis at 600 hPa.
      if (pref_edge(k + 1) < 60000._kind_phys) kfront = k + 1
    end do

    ! Source waves from 500 hPa.
    kbot_front = maxloc(pref_edge, 1, (pref_edge < 50000._kind_phys)) - 1

    if (masterproc) then
      write (iulog, *) 'KFRONT      =', kfront
      write (iulog, *) 'KBOT_FRONT  =', kbot_front
      write (iulog, *) ' '
    end if

    band_mid = GWBand(pgwv, gw_delta_c, 1.0_kind_phys, wavelength_mid)
    if (masterproc) then
      write (iulog, *) ' '
      write (iulog, *) sub // ": band_mid%ngwv = ", band_mid%ngwv
      do l = -band_mid%ngwv, band_mid%ngwv
        write (iulog, '(A,I0,A,F7.2)') &
          sub // ": band_mid%cref(", l, ") = ", band_mid%cref(l)
      end do
      write (iulog, *) sub // ': band_mid%kwv = ', band_mid%kwv
      write (iulog, *) sub // ': band_mid%fcrit2 = ', band_mid%fcrit2
    end if

    ! Check that deep gw file is set in namelist
    if (taubgnd == unset_kind_phys .or. effgw_cm == unset_kind_phys) then
      errmsg = sub // ": Frontogenesis mid-scale waves enabled, but not all required namelist variables were set!"
      errflg = 1
      return
    end if

    if (masterproc) then
      write (iulog, *) sub // ': gw spectrum taubgnd, effgw_cm = ', taubgnd, effgw_cm
    end if

    cm_desc = gaussian_cm_desc(band_mid, pi, kbot_front, kfront, frontgfc, &
                               taubgnd, front_gaussian_width, errmsg, errflg)
    if(errflg /= 0) return

  end subroutine gravity_wave_drag_frontogenesis_init

!> \section arg_table_gravity_wave_drag_frontogenesis_inertial_init Argument Table
!! \htmlinclude gravity_wave_drag_frontogenesis_inertial_init.html
  subroutine gravity_wave_drag_frontogenesis_inertial_init(&
             pver, pi, &
             masterproc, iulog, &
             pref_edge, frontgfc, &
             gw_delta_c_long, &
             pgwv_long, &
             taubgnd_igw, &
             effgw_cm_igw, &
             front_gaussian_width, &
             errmsg, errflg)

    use gw_common, only: wavelength_long
    use gw_common, only: unset_kind_phys

    integer,            intent(in)                :: pver
    real(kind_phys),    intent(in)                :: pi                       ! pi_constant [1]
    logical,            intent(in)                :: masterproc
    integer,            intent(in)                :: iulog
    real(kind_phys),    intent(in)                :: pref_edge(:)             ! Reference pressure at interfaces [Pa]
    real(kind_phys),    intent(in)                :: frontgfc                 ! Frontogenesis function critical threshold [K2 m-2 s-1]
    real(kind_phys),    intent(in)                :: gw_delta_c_long          ! Gravity wave phase speed interval (long) [m s-1]
    integer,            intent(in)                :: pgwv_long                ! Gravity wave spectrum dimension (wave numbers are from -pgwv to pgwv).
    real(kind_phys),    intent(in)                :: taubgnd_igw              ! Background source strength (used for inertial waves from frontogenesis). [N m-2]
    real(kind_phys),    intent(in)                :: effgw_cm_igw             ! Efficiency associated with inertial gravity waves from frontogenesis. [1]
    real(kind_phys),    intent(in)                :: front_gaussian_width     ! Width of gaussian used to create frontogenesis tau profile [m s-1]
    character(len=512), intent(out)               :: errmsg
    integer,            intent(out)               :: errflg

    integer :: k, l

    ! Bottom level for frontal waves.
    integer :: kbot_front

    ! Index for levels at specific pressures.
    integer :: kfront

    character(len=*), parameter :: sub = 'gravity_wave_drag_frontogenesis_inertial_init'

    ! Initialize error variables
    errmsg = ''
    errflg = 0

    if (frontgfc == unset_kind_phys) then
      errmsg = sub // ": Frontogenesis enabled, but frontgfc was not set!"
      errflg = 1
      return
    end if

    do k = 0, pver
      ! Check frontogenesis at 600 hPa.
      if (pref_edge(k + 1) < 60000._kind_phys) kfront = k + 1
    end do

    ! Source waves from 500 hPa.
    kbot_front = maxloc(pref_edge, 1, (pref_edge < 50000._kind_phys)) - 1

    if (masterproc) then
      write (iulog, *) 'KFRONT      =', kfront
      write (iulog, *) 'KBOT_FRONT  =', kbot_front
      write (iulog, *) ' '
    end if

    band_long = GWBand(pgwv_long, gw_delta_c_long, 1.0_kind_phys, wavelength_long)
    if (masterproc) then
      write (iulog, *) ' '
      write (iulog, *) sub // ": band_long%ngwv = ", band_long%ngwv
      do l = -band_long%ngwv, band_long%ngwv
        write (iulog, '(A,I2,A,F7.2)') &
          sub // ": band_long%cref(", l, ") = ", band_long%cref(l)
      end do
      write (iulog, *) sub // ': band_long%kwv = ', band_long%kwv
      write (iulog, *) sub // ': band_long%fcrit2 = ', band_long%fcrit2
      write (iulog, *) ' '
    end if

    ! Check that deep gw file is set in namelist
    if (effgw_cm_igw == unset_kind_phys .or. taubgnd_igw == unset_kind_phys) then
      errmsg = sub // ": Frontogenesis inertial waves enabled, but not all required namelist variables were set!"
      errflg = 1
      return
    end if

    if (masterproc) then
      write (iulog, *) sub // ': gw spectrum taubgnd_igw, effgw_cm_igw = ', taubgnd_igw, effgw_cm_igw
    end if

    cm_igw_desc = gaussian_cm_desc(band_long, pi, kbot_front, kfront, frontgfc, &
                                   taubgnd_igw, front_gaussian_width, errmsg, errflg)
    if(errflg /= 0) return

    ! Parameters for the IGW polar taper.
    degree2radian = pi/180._kind_phys
    al0 = 82.5_kind_phys * degree2radian
    dlat0 = 5.0_kind_phys * degree2radian

  end subroutine gravity_wave_drag_frontogenesis_inertial_init

  ! Frontally generated gravity waves
  ! Column kernels (GPU), the arithmetic per column that of the former array
  ! code: pressure coordinates from pint, the C&M source, the drag profile (gw_drag_prof_column), directional
  ! stresses, the momentum fixer, the binned wind tendencies and the energy
  ! fixer. The data clauses copy only what is not already on the device.
!> \section arg_table_gravity_wave_drag_frontogenesis_run Argument Table
!! \htmlinclude gravity_wave_drag_frontogenesis_run.html
  subroutine gravity_wave_drag_frontogenesis_run( &
             ncol, pver, pcnst, &
             dt, &
             cpair, &
             pint, vramp, &
             piln, rhoi, nm, ni, &
             effgw_cm, gw_polar_taper, gw_apply_tndmax, &
             lat, &
             u, v, t, q, dse, &
             frontgf, &
             kvt_gw, &
             tend_q, tend_u, tend_v, tend_s, egwdffi_tot, &
             flx_heat, &
             src_level, tend_level, ubm, ubi, xv, yv, &
             utgw, vtgw, ttgw, qtgw, &
             dttdf, dttke, &
             taucd_west, taucd_east, taucd_south, taucd_north, &
             utend1, utend2, utend3, utend4, utend5, &
             errmsg, errflg)

    use gw_common, only: gw_drag_prof_column, energy_change_column
    use gw_common, only: calc_taucd_column, momentum_fixer_column, energy_fixer_column
    use gw_common, only: west, east, south, north
    use gw_common, only: find_bin
    use atmos_phys_fin_vol_solver, only: fin_vol_coords_column

    integer,            intent(in)    :: ncol
    integer,            intent(in)    :: pver
    integer,            intent(in)    :: pcnst
    real(kind_phys),    intent(in)    :: dt                       ! Physics timestep [s]
    real(kind_phys),    intent(in)    :: cpair                    ! Specific heat of dry air at constant pressure [J kg-1 K-1]
    real(kind_phys),    intent(in)    :: pint(:, :)               ! Air pressure at interfaces [Pa]
    real(kind_phys),    intent(in)    :: vramp(:)                 ! Gravity wave drag tapering coefficients [1]
    real(kind_phys),    intent(in)    :: piln(:, :)               ! Natural log of pressure at interfaces [ln(Pa)]
    real(kind_phys),    intent(in)    :: rhoi(:, :)               ! Density at interfaces [kg m-3]
    real(kind_phys),    intent(in)    :: nm(:, :)                 ! Brunt-Vaisalla frequency at midpoints [s-1]
    real(kind_phys),    intent(in)    :: ni(:, :)                 ! Brunt-Vaisalla frequency at interfaces [s-1]
    real(kind_phys),    intent(in)    :: effgw_cm                 ! Efficiency factor for frontogenesis gravity waves [1]
    logical,            intent(in)    :: gw_polar_taper           ! Apply polar tapering to frontogenesis efficiency [flag]
    logical,            intent(in)    :: gw_apply_tndmax          ! Maximum wind tendency limiter from stress divergence [flag]
    real(kind_phys),    intent(in)    :: lat(:)                   ! Latitude [rad]
    real(kind_phys),    intent(in)    :: u(:,:)                   ! Zonal wind at midpoints [m s-1]
    real(kind_phys),    intent(in)    :: v(:,:)                   ! Meridional wind at midpoints [m s-1]
    real(kind_phys),    intent(in)    :: t(:,:)                   ! Temperature at midpoints [K]
    real(kind_phys),    intent(in)    :: q(:,:,:)                 ! Constituent mixing ratios [kg kg-1]
    real(kind_phys),    intent(in)    :: dse(:,:)                 ! Dry static energy [J kg-1]
    real(kind_phys),    intent(in)    :: frontgf(:, :)            ! Frontogenesis function [K2 m-2 s-1]
    real(kind_phys),    intent(in)    :: kvt_gw(:,:)              ! Eddy diffusion coefficient for heat [m2 s-1]

    real(kind_phys),    intent(inout) :: tend_q(:, :, :)          ! Constituent tendencies [kg kg-1 s-1]
    real(kind_phys),    intent(inout) :: tend_u(:, :)             ! Zonal wind tendency [m s-2]
    real(kind_phys),    intent(inout) :: tend_v(:, :)             ! Meridional wind tendency [m s-2]
    real(kind_phys),    intent(inout) :: tend_s(:, :)             ! Dry static energy tendency [J kg-1 s-1]
    real(kind_phys),    intent(inout) :: egwdffi_tot(:, :)        ! Effective diffusivity coefficient from gravity waves, interfaces [m2 s-1]
    real(kind_phys),    intent(inout) :: flx_heat(:)              ! Surface heat flux for energy conservation check [W m-2]

    integer,            intent(out)   :: src_level(:)             ! Vertical level index of gravity wave source [index]
    integer,            intent(out)   :: tend_level(:)            ! Lowest vertical level index where tendencies are applied [index]
    real(kind_phys),    intent(out)   :: ubm(:, :)                ! Wind projection at midpoints along source wind direction [m s-1]
    real(kind_phys),    intent(out)   :: ubi(:, :)                ! Wind projection at interfaces along source wind direction [m s-1]
    real(kind_phys),    intent(out)   :: xv(:)                    ! Zonal component of source wind unit vector [1]
    real(kind_phys),    intent(out)   :: yv(:)                    ! Meridional component of source wind unit vector [1]
    real(kind_phys),    intent(out)   :: utgw(:, :)               ! Zonal wind tendency from gravity waves [m s-2]
    real(kind_phys),    intent(out)   :: vtgw(:, :)               ! Meridional wind tendency from gravity waves [m s-2]
    real(kind_phys),    intent(out)   :: ttgw(:, :)               ! Temperature tendency from gravity waves [K s-1]
    real(kind_phys),    intent(out)   :: qtgw(:, :, :)            ! Constituent tendencies from gravity waves [kg kg-1 s-1]
    real(kind_phys),    intent(out)   :: dttdf(:, :)              ! Dry air enthalpy tendency from diffusion [J kg-1 s-1]
    real(kind_phys),    intent(out)   :: dttke(:, :)              ! Dry air enthalpy tendency from kinetic energy dissipation [J kg-1 s-1]

    ! Copies of taucd in each direction for diagnostic.
    real(kind_phys),    intent(out)   :: taucd_west(:, :)         ! Reynolds stress for waves in W direction, interfaces [N m-2]
    real(kind_phys),    intent(out)   :: taucd_east(:, :)         ! Reynolds stress for waves in E direction, interfaces [N m-2]
    real(kind_phys),    intent(out)   :: taucd_south(:, :)        ! Reynolds stress for waves in S direction, interfaces [N m-2]
    real(kind_phys),    intent(out)   :: taucd_north(:, :)        ! Reynolds stress for waves in N direction, interfaces [N m-2]

    ! Wind tendencies broken across five spectral bins for diagnostic.
    real(kind_phys),    intent(out)   :: utend1(:, :)             ! U tendency c < -40 [m s-2]
    real(kind_phys),    intent(out)   :: utend2(:, :)             ! U tendency -40 < c < -15 [m s-2]
    real(kind_phys),    intent(out)   :: utend3(:, :)             ! U tendency -15 < c < 15 [m s-2]
    real(kind_phys),    intent(out)   :: utend4(:, :)             ! U tendency 15 < c < 40 [m s-2]
    real(kind_phys),    intent(out)   :: utend5(:, :)             ! U tendency c > 40 [m s-2]

    character(len=512), intent(out)   :: errmsg
    integer,            intent(out)   :: errflg

    ! Local variables
    integer :: i, k, m, l, ib

    ! Wavenumber fields
    real(kind_phys) :: tau(ncol, -band_mid%ngwv:band_mid%ngwv, pver + 1)
    real(kind_phys) :: gwut(ncol, pver, -band_mid%ngwv:band_mid%ngwv)
    real(kind_phys) :: phase_speeds(ncol, -band_mid%ngwv:band_mid%ngwv)

    real(kind_phys) :: utend(ncol, pver, 5)

    real(kind_phys) :: egwdffi(ncol, pver+1)
    real(kind_phys) :: effgw(ncol)
    real(kind_phys) :: taucd(ncol, pver+1, 4)
    real(kind_phys) :: um_flux, vm_flux
    real(kind_phys) :: de(ncol)

    ! Heating tendency including the gravity wave heating (energy check).
    real(kind_phys) :: dsdt(ncol, pver)

    ! Pressure coordinates from pint (Coords1D's mid, del, rdel, rdst).
    real(kind_phys) :: mid(ncol, pver), del(ncol, pver), rdel(ncol, pver)
    real(kind_phys) :: rdst(ncol, pver-1)

    ! Work arrays of gw_drag_prof_column.
    real(kind_phys) :: egwdffm(ncol, pver), dpidz_sq(ncol, pver+1)
    real(kind_phys) :: ca(ncol, pver), ze(ncol, pver), dnom(ncol, pver)
    real(kind_phys) :: qwork(ncol, pver)

    ! Band and source description as kernel scalars and arrays.
    integer         :: ngwv
    real(kind_phys) :: kwv, effkwv
    real(kind_phys) :: cref(-band_mid%ngwv:band_mid%ngwv)
    real(kind_phys) :: src_tau(-band_mid%ngwv:band_mid%ngwv)
    integer         :: ksrc, kfront
    real(kind_phys) :: frontgfc

    ! Lowest source and tendency levels over all columns.
    integer :: kbot_src, kbot_tend

    errmsg = ''
    errflg = 0

    ngwv     = band_mid%ngwv
    kwv      = band_mid%kwv
    effkwv   = band_mid%effkwv
    cref(:)  = band_mid%cref(:)
    src_tau(:) = cm_desc%src_tau(:)
    ksrc     = cm_desc%ksrc
    kfront   = cm_desc%kfront
    frontgfc = cm_desc%frontgfc

    ! present-or-copy clauses: no transfer when the cap keeps the arrays on the device
    !$acc data copyin(pint, vramp, piln, rhoi, nm, ni, lat, &
    !$acc             u, v, t, q, dse, frontgf, kvt_gw, cref, src_tau) &
    !$acc      copy(tend_q, tend_u, tend_v, tend_s, egwdffi_tot, flx_heat) &
    !$acc      copyout(src_level, tend_level, ubm, ubi, xv, yv, utgw, vtgw, ttgw, qtgw, &
    !$acc              dttdf, dttke, taucd_west, taucd_east, taucd_south, taucd_north, &
    !$acc              utend1, utend2, utend3, utend4, utend5) &
    !$acc      create(tau, gwut, phase_speeds, utend, egwdffi, effgw, taucd, de, dsdt, &
    !$acc             mid, del, rdel, rdst, egwdffm, dpidz_sq, ca, ze, dnom, qwork)

    ! Efficiency of gravity wave momentum transfer (frontogenesis is too
    ! high at the poles, at least for the FV dycore, so optionally a polar
    ! taper), the pressure coordinates, and the C&M source.
    kbot_src = -huge(1)
    kbot_tend = -huge(1)
    !$acc parallel loop gang vector default(present) reduction(max:kbot_src, kbot_tend)
    do i = 1, ncol
      effgw(i) = effgw_cm
      if (gw_polar_taper) then
        effgw(i) = effgw(i)*cos(lat(i))
      endif

      call fin_vol_coords_column(i, pver, pint, mid, del, rdel, rdst)

      call gw_cm_src_column(i, pver, ngwv, cref, &
                            ksrc, kfront, frontgfc, src_tau, &
                            u, v, frontgf, &
                            src_level, tend_level, tau, ubm, ubi, xv, yv, phase_speeds)

      kbot_src = max(kbot_src, src_level(i))
      kbot_tend = max(kbot_tend, tend_level(i))
    end do

    !$acc parallel loop gang vector default(present) private(k, l, m, ib, um_flux, vm_flux)
    do i = 1, ncol
      ! Solve for the drag profile with C&M source spectrum
      call gw_drag_prof_column(i, ngwv, kwv, effkwv, kbot_src, kbot_tend, &
                               src_level, tend_level, dt, &
                               t, vramp, piln, rhoi, nm, ni, ubm, ubi, xv, yv, &
                               effgw, phase_speeds, kvt_gw, q, dse, del, rdel, rdst, &
                               tau, utgw, vtgw, ttgw, qtgw, egwdffi, gwut, dttdf, dttke, &
                               egwdffm, dpidz_sq, ca, ze, dnom, qwork, &
                               lapply_effgw_in=gw_apply_tndmax)

      ! Project stress into directional components
      call calc_taucd_column(i, ngwv, tend_level, tau, phase_speeds, xv, yv, ubi, taucd)

      ! Make copies for diagnostics.
      !$acc loop seq
      do k = 1, pver + 1
        taucd_west(i, k)  = taucd(i, k, west)
        taucd_east(i, k)  = taucd(i, k, east)
        taucd_south(i, k) = taucd(i, k, south)
        taucd_north(i, k) = taucd(i, k, north)
      end do

      ! Add the diffusion coefficients
      !$acc loop seq
      do k = 1, pver + 1
        egwdffi_tot(i, k) = egwdffi_tot(i, k) + egwdffi(i, k)
      end do

      ! Add the constituent tendencies
      !$acc loop seq
      do m = 1, pcnst
        !$acc loop seq
        do k = 1, pver
          tend_q(i, k, m) = tend_q(i, k, m) + qtgw(i, k, m)
        end do
      end do

      ! Find momentum flux, and use it to fix the wind tendencies below
      ! the gravity wave region (momentum_flux, momentum_fixer).
      um_flux = taucd(i, tend_level(i) + 1, east) + &
                taucd(i, tend_level(i) + 1, west)
      vm_flux = taucd(i, tend_level(i) + 1, north) + &
                taucd(i, tend_level(i) + 1, south)
      call momentum_fixer_column(i, pver, tend_level, pint, um_flux, vm_flux, utgw, vtgw)

      ! Add the momentum tendencies to the output tendency arrays
      !$acc loop seq
      do k = 1, pver
        tend_u(i, k) = tend_u(i, k) + utgw(i, k)
        tend_v(i, k) = tend_v(i, k) + vtgw(i, k)
      end do

      ! Diagnostic: accumulate wind tendencies binned according to phase
      ! speed (phase speeds in order, as the former loop).
      !$acc loop seq
      do ib = 1, 5
        !$acc loop seq
        do k = 1, pver
          utend(i, k, ib) = 0._kind_phys
        end do
      end do
      !$acc loop seq
      do l = -ngwv, ngwv
        ib = find_bin(phase_speeds(i, l))
        !$acc loop seq
        do k = 1, pver
          utend(i, k, ib) = utend(i, k, ib) + gwut(i, k, l)
        end do
      end do

      ! Get the zonal part, and copy into sub-tendency arrays for export
      !$acc loop seq
      do k = 1, pver
        utend1(i, k) = utend(i, k, 1) * xv(i)
        utend2(i, k) = utend(i, k, 2) * xv(i)
        utend3(i, k) = utend(i, k, 3) * xv(i)
        utend4(i, k) = utend(i, k, 4) * xv(i)
        utend5(i, k) = utend(i, k, 5) * xv(i)
        dsdt(i, k) = tend_s(i, k) + ttgw(i, k)
      end do

      ! Find energy change in the current state, and use fixer to apply
      ! the difference in lower levels
      call energy_change_column(i, pver, dt, del, u, v, tend_u, tend_v, dsdt, de)
      call energy_fixer_column(i, pver, tend_level, pint, de(i) - flx_heat(i), ttgw)

      !$acc loop seq
      do k = 1, pver
        tend_s(i, k) = tend_s(i, k) + ttgw(i, k)
        ! Convert dry static energy tendency to temperature tendency for output
        ! FIXME: some places use cpairv (e.g., orographic) but cpair is used here. hplin 8/14/25
        ttgw(i, k) = ttgw(i, k) / cpair
      end do
    end do

    !$acc end data

  end subroutine gravity_wave_drag_frontogenesis_run

  ! Frontaly generated intertial gravity waves
!> \section arg_table_gravity_wave_drag_frontogenesis_inertial_run Argument Table
!! \htmlinclude gravity_wave_drag_frontogenesis_inertial_run.html
  subroutine gravity_wave_drag_frontogenesis_inertial_run( &
             ncol, pver, pcnst, &
             dt, &
             cpair, &
             p, vramp, &
             piln, rhoi, nm, ni, &
             effgw_cm_igw, gw_polar_taper, gw_apply_tndmax, &
             lat, &
             u, v, t, q, dse, &
             frontgf, &
             kvt_gw, &
             tend_q, tend_u, tend_v, tend_s, egwdffi_tot, &
             flx_heat, &
             src_level, tend_level, ubm, ubi, xv, yv, &
             utgw, vtgw, ttgw, qtgw, &
             dttdf, dttke, &
             errmsg, errflg)

    use coords_1d, only: Coords1D
    use gw_common, only: energy_change, energy_fixer
    use gw_common, only: momentum_flux, momentum_fixer
    use gw_common, only: gw_drag_prof
    use gw_common, only: calc_taucd
    use gw_common, only: coriolis_speed, adjust_inertial

    integer,            intent(in)    :: ncol
    integer,            intent(in)    :: pver
    integer,            intent(in)    :: pcnst
    real(kind_phys),    intent(in)    :: dt                       ! Physics timestep [s]
    real(kind_phys),    intent(in)    :: cpair                    ! Specific heat of dry air at constant pressure [J kg-1 K-1]
    type(coords1d),     intent(in)    :: p                        ! Pressure coordinates [Pa]
    real(kind_phys),    intent(in)    :: vramp(:)                 ! Gravity wave drag tapering coefficients [1]
    real(kind_phys),    intent(in)    :: piln(:, :)               ! Natural log of pressure at interfaces [ln(Pa)]
    real(kind_phys),    intent(in)    :: rhoi(:, :)               ! Density at interfaces [kg m-3]
    real(kind_phys),    intent(in)    :: nm(:, :)                 ! Brunt-Vaisalla frequency at midpoints [s-1]
    real(kind_phys),    intent(in)    :: ni(:, :)                 ! Brunt-Vaisalla frequency at interfaces [s-1]
    real(kind_phys),    intent(in)    :: effgw_cm_igw             ! Efficiency factor for inertial frontogenesis gravity waves [1]
    logical,            intent(in)    :: gw_polar_taper           ! Apply polar tapering to frontogenesis efficiency [flag]
    logical,            intent(in)    :: gw_apply_tndmax          ! Maximum wind tendency limiter from stress divergence [flag]

    real(kind_phys),    intent(in)    :: lat(:)                   ! Latitude [rad]
    real(kind_phys),    intent(in)    :: u(:,:)                   ! Zonal wind at midpoints [m s-1]
    real(kind_phys),    intent(in)    :: v(:,:)                   ! Meridional wind at midpoints [m s-1]
    real(kind_phys),    intent(in)    :: t(:,:)                   ! Temperature at midpoints [K]
    real(kind_phys),    intent(in)    :: q(:,:,:)                 ! Constituent mixing ratios [kg kg-1]
    real(kind_phys),    intent(in)    :: dse(:,:)                 ! Dry static energy [J kg-1]
    real(kind_phys),    intent(in)    :: frontgf(:, :)            ! Frontogenesis function [1]
    real(kind_phys),    intent(in)    :: kvt_gw(:,:)              ! Eddy diffusion coefficient for heat [m2 s-1]

    real(kind_phys),    intent(inout) :: tend_q(:, :, :)          ! Constituent tendencies [kg kg-1 s-1]
    real(kind_phys),    intent(inout) :: tend_u(:, :)             ! Zonal wind tendency [m s-2]
    real(kind_phys),    intent(inout) :: tend_v(:, :)             ! Meridional wind tendency [m s-2]
    real(kind_phys),    intent(inout) :: tend_s(:, :)             ! Dry static energy tendency [J kg-1 s-1]
    real(kind_phys),    intent(inout) :: egwdffi_tot(:, :)        ! Effective diffusivity coefficient from gravity waves, interfaces [m2 s-1]
    real(kind_phys),    intent(inout) :: flx_heat(:)              ! Surface heat flux for energy conservation check [W m-2]

    integer,            intent(out)   :: src_level(:)             ! Vertical level index of gravity wave source [index]
    integer,            intent(out)   :: tend_level(:)            ! Lowest vertical level index where tendencies are applied [index]
    real(kind_phys),    intent(out)   :: ubm(:, :)                ! Wind projection at midpoints along source wind direction [m s-1]
    real(kind_phys),    intent(out)   :: ubi(:, :)                ! Wind projection at interfaces along source wind direction [m s-1]
    real(kind_phys),    intent(out)   :: xv(:)                    ! Zonal component of source wind unit vector [1]
    real(kind_phys),    intent(out)   :: yv(:)                    ! Meridional component of source wind unit vector [1]
    real(kind_phys),    intent(out)   :: utgw(:, :)               ! Zonal wind tendency from gravity waves [m s-2]
    real(kind_phys),    intent(out)   :: vtgw(:, :)               ! Meridional wind tendency from gravity waves [m s-2]
    real(kind_phys),    intent(out)   :: ttgw(:, :)               ! Temperature tendency from gravity waves [K s-1]
    real(kind_phys),    intent(out)   :: qtgw(:, :, :)            ! Constituent tendencies from gravity waves [kg kg-1 s-1]
    real(kind_phys),    intent(out)   :: dttdf(:, :)              ! Dry air enthalpy tendency from diffusion [J kg-1 s-1]
    real(kind_phys),    intent(out)   :: dttke(:, :)              ! Dry air enthalpy tendency from kinetic energy dissipation [J kg-1 s-1]
    character(len=512), intent(out)   :: errmsg
    integer,            intent(out)   :: errflg

    ! Local variables
    integer :: k, m

    ! Wavenumber fields
    real(kind_phys) :: tau(ncol, -band_long%ngwv:band_long%ngwv, pver + 1)
    real(kind_phys) :: gwut(ncol, pver, -band_long%ngwv:band_long%ngwv)
    real(kind_phys) :: phase_speeds(ncol, -band_long%ngwv:band_long%ngwv)
    real(kind_phys) :: ro_adjust(ncol, -band_long%ngwv:band_long%ngwv, pver + 1) ! Adjustment for inertial gravity waves.

    ! Coriolis characteristic speed.
    real(kind_phys) :: u_coriolis(ncol)

    real(kind_phys) :: egwdffi(ncol, pver+1)
    real(kind_phys) :: effgw(ncol)                              ! Efficiency factor for gravity wave source.
    real(kind_phys) :: taucd(ncol, pver+1, 4)
    real(kind_phys) :: um_flux(ncol)
    real(kind_phys) :: vm_flux(ncol)
    real(kind_phys) :: de(ncol)

    character(len=*), parameter :: sub = 'gravity_wave_drag_frontogenesis_inertial_run'

    errmsg = ''
    errflg = 0

    ! Efficiency of gravity wave momentum transfer
    effgw(:) = effgw_cm_igw

    ! Frontogenesis is too high at the poles (at least for the FV dycore), so introduce a polar taper
    if (gw_polar_taper) then
      where (abs(lat(:ncol)) <= 89._kind_phys * degree2radian)
        effgw = effgw * 0.25_kind_phys * &
                (1._kind_phys + tanh((lat(:ncol) + al0) / dlat0)) * &
                (1._kind_phys - tanh((lat(:ncol) - al0) / dlat0))
      elsewhere
        effgw = 0._kind_phys
      end where
    end if

    call gw_cm_src(ncol, pver, band_long, &
                   cm_igw_desc, &
                   u, v, frontgf(:, :), &
                   src_level, tend_level, tau, ubm, ubi, xv, yv, phase_speeds)

    u_coriolis = coriolis_speed(band_long, lat(:))
    call adjust_inertial(band_long, tend_level, u_coriolis, phase_speeds, ubi, &
                         tau, ro_adjust)

    ! Solve for the drag profile with C&M source spectrum
    call gw_drag_prof(ncol, band_long, p, src_level, tend_level, dt, &
                      t, vramp, &
                      piln, rhoi, nm, ni, ubm, ubi, xv, yv, &
                      effgw, phase_speeds, kvt_gw, q, dse, tau, utgw, vtgw, &
                      ttgw, qtgw, egwdffi, gwut, dttdf, dttke, &
                      ro_adjust=ro_adjust, lapply_effgw_in=gw_apply_tndmax)

    ! Project stress into directional components
    taucd = calc_taucd(ncol, band_long%ngwv, tend_level, tau, phase_speeds, xv, yv, ubi)

    ! Add the diffusion coefficients
    do k = 1, pver + 1
      egwdffi_tot(:, k) = egwdffi_tot(:, k) + egwdffi(:, k)
    end do

    ! Add the constituent tendencies
    do m = 1, pcnst
      do k = 1, pver
        tend_q(:, k, m) = tend_q(:, k, m) + qtgw(:, k, m)
      end do
    end do

    ! Find momentum flux, and use it to fix the wind tendencies below
    ! the gravity wave region
    call momentum_flux(tend_level, taucd, um_flux, vm_flux)
    call momentum_fixer(tend_level, p, um_flux, vm_flux, utgw, vtgw)

    ! Add the momentum tendencies to the output tendency arrays
    do k = 1, pver
      tend_u(:, k) = tend_u(:, k) + utgw(:, k)
      tend_v(:, k) = tend_v(:, k) + vtgw(:, k)
    end do

    ! Find energy change in the current state, and use fixer to apply
    ! the difference in lower levels
    call energy_change(dt, p, u, v, tend_u(:, :), &
                       tend_v(:, :), tend_s(:, :) + ttgw, de)
    call energy_fixer(tend_level, p, de - flx_heat(:), ttgw)

    do k = 1, pver
      tend_s(:, k) = tend_s(:, k) + ttgw(:, k)
    end do

    ! Convert dry static energy tendency to temperature tendency for output
    ! FIXME: some places use cpairv (e.g., orographic) but cpair is used here. hplin 8/14/25
    ttgw = ttgw / cpair

  end subroutine gravity_wave_drag_frontogenesis_inertial_run


!==========================================================================

  ! Create a source tau profile that is a gaussian over wavenumbers (l=0 is
  ! excluded).
  function gaussian_cm_desc(band, pi, ksrc, kfront, frontgfc, height, width, errmsg, errflg) &
    result(desc)

    use shr_spfn_mod, only: erfc => shr_spfn_erfc

    ! Wavelengths triggered by frontogenesis.
    type(GWBand),       intent(in)  :: band
    real(kind_phys),    intent(in)  :: pi
    ! The following are used to set the corresponding object components.
    integer,            intent(in)  :: ksrc
    integer,            intent(in)  :: kfront
    real(kind_phys),    intent(in)  :: frontgfc
    ! Parameters of gaussian.
    real(kind_phys),    intent(in)  :: height
    real(kind_phys),    intent(in)  :: width

    character(len=512), intent(out) :: errmsg
    integer,            intent(out) :: errflg

    type(CMSourceDesc) :: desc

    ! Bounds used to average bins of the gaussian.
    real(kind_phys) :: gaussian_bounds(2*band%ngwv + 2)

    ! Wavenumber index.
    integer :: l

    desc%ksrc = ksrc
    desc%kfront = kfront
    desc%frontgfc = frontgfc

    allocate (desc%src_tau(-band%ngwv:band%ngwv), stat=errflg, errmsg=errmsg)
    if(errflg /= 0) return

    ! Find the boundaries of each bin.
    gaussian_bounds(:2*band%ngwv + 1) = band%cref - 0.5_kind_phys*band%dc
    gaussian_bounds(2*band%ngwv + 2) = band%cref(band%ngwv) + 0.5_kind_phys*band%dc

    ! Integral of the gaussian at bin interfaces (from the point to
    ! positive infinity).
    gaussian_bounds = &
      [(erfc(gaussian_bounds(l)/width)*height*width*sqrt(pi)/2._kind_phys, &
        l=1, 2*band%ngwv + 2)]

    ! Get average in each bin using integral from right to left side.
    desc%src_tau = &
      (gaussian_bounds(:2*band%ngwv + 1) - gaussian_bounds(2:))/band%dc

    ! Prohibit wavenumber 0.
    desc%src_tau(0) = 0._kind_phys

  end function gaussian_cm_desc

  ! Host loop over gw_cm_src_column (all columns).
  subroutine gw_cm_src(ncol, pver, band, &
                       desc, &
                       u, v, frontgf, &
                       src_level, tend_level, tau, ubm, ubi, xv, yv, c)
    ! The parameterization is assumed to operate only where water vapor
    ! concentrations are negligible in determining the density.

    !------------------------------Arguments--------------------------------
    ! Column dimension.
    integer, intent(in) :: ncol
    integer, intent(in) :: pver

    ! Wavelengths triggered by frontogenesis.
    type(CMSourceDesc), intent(in)  :: desc
    type(GWBand), intent(in)        :: band

    ! Midpoint zonal/meridional winds.
    real(kind_phys), intent(in) :: u(ncol, pver), v(ncol, pver)
    ! Frontogenesis function.
    real(kind_phys), intent(in) :: frontgf(:, :)

    ! Indices of top gravity wave source level and lowest level where wind
    ! tendencies are allowed.
    integer, intent(out) :: src_level(ncol)
    integer, intent(out) :: tend_level(ncol)

    ! Wave Reynolds stress.
    real(kind_phys), intent(out) :: tau(ncol, -band%ngwv:band%ngwv, pver + 1)
    ! Projection of wind at midpoints and interfaces.
    real(kind_phys), intent(out) :: ubm(ncol, pver), ubi(ncol, pver + 1)
    ! Unit vectors of source wind (zonal and meridional components).
    real(kind_phys), intent(out) :: xv(ncol), yv(ncol)
    ! Phase speeds.
    real(kind_phys), intent(out) :: c(ncol, -band%ngwv:band%ngwv)

    integer :: i

    do i = 1, ncol
      call gw_cm_src_column(i, pver, band%ngwv, band%cref, &
                            desc%ksrc, desc%kfront, desc%frontgfc, desc%src_tau, &
                            u, v, frontgf, &
                            src_level, tend_level, tau, ubm, ubi, xv, yv, c)
    end do

  end subroutine gw_cm_src

  ! C&M frontogenesis source for column icol: the arithmetic of the former
  ! all-column code, per column. Arrays are passed whole, (ncol, ...); only
  ! column icol is read or written. The source description (desc) is passed
  ! as its components.
  subroutine gw_cm_src_column(icol, pver, ngwv, cref, &
                              ksrc, kfront, frontgfc, src_tau, &
                              u, v, frontgf, &
                              src_level, tend_level, tau, ubm, ubi, xv, yv, c)
    !$acc routine seq

    !------------------------------Arguments--------------------------------
    ! Column index, number of levels.
    integer, intent(in) :: icol, pver
    ! Band: waves either side of zero, reference phase speeds (GWBand's
    ! ngwv, cref).
    integer, intent(in) :: ngwv
    real(kind_phys), intent(in) :: cref(-ngwv:)
    ! Source description (CMSourceDesc's ksrc, kfront, frontgfc, src_tau).
    integer, intent(in) :: ksrc, kfront
    real(kind_phys), intent(in) :: frontgfc
    real(kind_phys), intent(in) :: src_tau(-ngwv:)

    ! Midpoint zonal/meridional winds.
    real(kind_phys), intent(in) :: u(:, :), v(:, :)
    ! Frontogenesis function.
    real(kind_phys), intent(in) :: frontgf(:, :)

    ! Indices of top gravity wave source level and lowest level where wind
    ! tendencies are allowed.
    integer, intent(inout) :: src_level(:)
    integer, intent(inout) :: tend_level(:)

    ! Wave Reynolds stress.
    real(kind_phys), intent(inout) :: tau(:, -ngwv:, :)
    ! Projection of wind at midpoints and interfaces.
    real(kind_phys), intent(inout) :: ubm(:, :), ubi(:, :)
    ! Unit vectors of source wind (zonal and meridional components).
    real(kind_phys), intent(inout) :: xv(:), yv(:)
    ! Phase speeds.
    real(kind_phys), intent(inout) :: c(:, -ngwv:)

    !---------------------------Local Storage-------------------------------
    ! Level and wavenumber indices.
    integer :: k, l

    ! Whether or not to launch waves in this column.
    logical :: launch_wave

    ! Zonal/meridional wind averaged over source region.
    real(kind_phys) :: usrc, vsrc
    ! Source wind magnitude and unit vector (gw_utils' get_unit_vector).
    real(kind_phys) :: mag, xvi, yvi

    !------------------------------------------------------------------------
    ! Determine the source layer wind and unit vectors, then project winds.
    !------------------------------------------------------------------------

    ! Just use the source level interface values for the source wind speed
    ! and direction (unit vector).
    src_level(icol) = ksrc
    tend_level(icol) = ksrc
    ! Only the levels down to the source level are set below; the rest are
    ! not used, but are defined at return.
    do k = 1, pver
      ubm(icol, k) = 0._kind_phys
    end do
    do k = 1, pver + 1
      ubi(icol, k) = 0._kind_phys
    end do
    usrc = 0.5_kind_phys*(u(icol, ksrc + 1) + u(icol, ksrc))
    vsrc = 0.5_kind_phys*(v(icol, ksrc + 1) + v(icol, ksrc))

    ! Get the unit vector components and magnitude at the surface.
    mag = sqrt(usrc*usrc + vsrc*vsrc)
    if (mag > 0._kind_phys) then
      xvi = usrc/mag
      yvi = vsrc/mag
    else
      xvi = 0._kind_phys
      yvi = 0._kind_phys
    end if
    xv(icol) = xvi
    yv(icol) = yvi
    ubi(icol, ksrc + 1) = mag

    ! Project the local wind at midpoints onto the source wind.
    do k = 1, ksrc
      ubm(icol, k) = u(icol, k)*xvi + v(icol, k)*yvi
    end do

    ! Compute the interface wind projection by averaging the midpoint winds.
    ! Use the top level wind at the top interface.
    ubi(icol, 1) = ubm(icol, 1)

    do k = 1, ksrc - 1
      ubi(icol, k + 1) = 0.5_kind_phys*(ubm(icol, k) + ubm(icol, k + 1))
    end do

    !-----------------------------------------------------------------------
    ! Gravity wave sources
    !-----------------------------------------------------------------------

    do k = 1, pver + 1
      do l = -ngwv, ngwv
        tau(icol, l, k) = 0._kind_phys
      end do
    end do

    ! GW generation depends on frontogenesis at specified level (may be below
    ! actual source level).
    launch_wave = (frontgf(icol, kfront) > frontgfc)

    if (launch_wave) then
      do l = -ngwv, ngwv
        tau(icol, l, ksrc + 1) = src_tau(l)
      end do
    end if

    ! Set phase speeds as reference speeds plus the wind speed at the source
    ! level.
    do l = -ngwv, ngwv
      c(icol, l) = cref(l) + ubi(icol, ksrc + 1)
    end do

  end subroutine gw_cm_src_column

end module gravity_wave_drag_frontogenesis
