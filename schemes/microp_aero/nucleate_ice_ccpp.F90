! Unified CCPP scheme for ice nucleation via the nucleati kernel.
! Uses the abstract interface to support BAM, MAM, and CARMA.
!
! This scheme replaces nucleate_ice_cam_calc for CAM-SIMA.
module nucleate_ice_ccpp
  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: nucleate_ice_ccpp_init
  public :: nucleate_ice_ccpp_run

  ! Module state from init
  logical :: use_preexisting_ice_ = .false.
  logical :: nucleate_ice_use_troplev_ = .false.
  real(kind_phys) :: nucleate_ice_subgrid_
  real(kind_phys) :: nucleate_ice_subgrid_strat_
  real(kind_phys) :: nucleate_ice_strat_

  ! Hardcoded scheme constants (previously CAM-side parameters/flags).
  ! mincld_: floor for cloud fraction used in ice nucleation. CAM value was
  !          real(r8), parameter :: mincld = 0.0001_r8 in microp_aero.F90.
  ! use_nucleati_tendencies_: PUMAS v1.21+ (CAM7+) tendency path. Only supported
  !          path in the CCPP version; legacy path will abort as not implemented.
  real(kind_phys), parameter :: mincld_ = 0.0001_kind_phys
  logical,         parameter :: use_nucleati_tendencies_ = .true.

  ! Unit conversions
  real(kind_phys), parameter :: per_cm3 = 1.e-6_kind_phys  ! m-3 to cm-3
  real(kind_phys), parameter :: per_m3  = 1.e6_kind_phys   ! cm-3 to m-3

  ! Aerosol model flags (determined at init from aerosol_instances)
  logical :: clim_modal_aero_ = .false.
  logical :: clim_carma_aero_ = .false.

  ! index into aerosol_instances
  ! NOTE: this replicates the microp_aero flow where only one aerosol
  ! model/state is selected for use by microp_aero (ice nucleation, activation)
  ! even if multiple aerosol models are active at the same time.
  ! If modal or CARMA are active, they are used, otherwise bulk. (hplin, 4/7/26)
  !
  ! This module also can run without an aerosol model, in aquaplanet compsets
  ! with two-moment microphysics; nucleatei runs Meyers nucleation deposition
  ! even without aerosol, in which case iaermod_selected_ is -1.
  integer :: iaermod_selected_ = -1

  ! Modal/CARMA-specific: whether cloud-borne tendencies are needed
  logical :: clim_modal_carma_ = .false.

  ! Aerosol bins/species dimensions (set in init, used in run for transfer)
  integer :: nbins_   = 0
  integer :: nmaxspc_ = 0

  ! Constituent tendency indices for interstitial-to-cloud-borne aerosol transfer.
  ! Allocated in init if clim_modal_carma_ .and. use_preexisting_ice_.
  ! aer_cnst_idx_(ibin, 0)    = index for bin number/MMR (species 0)
  ! aer_cnst_idx_(ibin, ispc) = index for species ispc MMR
  integer, parameter   :: aer_cnst_idx_unset_ = -1
  ! Index is into the CCPP constituent array: -1 means not updated by ice nucleation.
  integer, allocatable :: aer_cnst_idx_(:,:)

contains

!> \section arg_table_nucleate_ice_ccpp_init Argument Table
!! \htmlinclude nucleate_ice_ccpp_init.html
  subroutine nucleate_ice_ccpp_init( &
    iulog, &
    use_preexisting_ice, use_hetfrz_classnuc, &
    nucleate_ice_incloud, &
    pi, &
    nucleate_ice_subgrid, nucleate_ice_subgrid_strat, &
    nucleate_ice_strat, nucleate_ice_use_troplev, &
    errmsg, errflg)

    use nucleate_ice,           only: nucleati_init
    use aerosol_instances_mod,  only: aerosol_instances_is_active, &
                                      aerosol_instances_get_props, &
                                      aerosol_instances_get_num_models
    use aerosol_properties_mod, only: aerosol_properties

    ! framework dependency to get constituent index
    use ccpp_scheme_utils,      only: ccpp_constituent_index

    ! Input arguments
    integer,          intent(in)  :: iulog
    logical,          intent(in)  :: use_preexisting_ice
    logical,          intent(in)  :: use_hetfrz_classnuc
    logical,          intent(in)  :: nucleate_ice_incloud
    real(kind_phys),  intent(in)  :: pi
    real(kind_phys),  intent(in)  :: nucleate_ice_subgrid
    real(kind_phys),  intent(in)  :: nucleate_ice_subgrid_strat
    real(kind_phys),  intent(in)  :: nucleate_ice_strat
    logical,          intent(in)  :: nucleate_ice_use_troplev

    character(len=*),   intent(out) :: errmsg
    integer,            intent(out) :: errflg

    ! Local variables
    integer :: iaermod
    integer :: ibin, ispc, idxtmp
    class(aerosol_properties), pointer :: aprops
    character(len=32) :: tmpname

    character(len=*), parameter :: subname = 'nucleate_ice_ccpp_init'

    errmsg = ''
    errflg = 0

    ! Store namelist parameters as module state
    use_preexisting_ice_        = use_preexisting_ice
    nucleate_ice_use_troplev_   = nucleate_ice_use_troplev
    nucleate_ice_subgrid_       = nucleate_ice_subgrid
    nucleate_ice_subgrid_strat_ = nucleate_ice_subgrid_strat
    nucleate_ice_strat_         = nucleate_ice_strat

    ! Query aerosol model availability
    clim_modal_aero_ = aerosol_instances_is_active('modal')
    clim_carma_aero_ = aerosol_instances_is_active('carma')

    ! Select aerosol model (modal > CARMA > BAM > none).
    ! aprops is nullified first so that it has a defined association status
    ! when no aerosol model is present (e.g. aquaplanet).
    nullify(aprops)
    iaermod_selected_ = -1
    do iaermod = 1, aerosol_instances_get_num_models()
      aprops => aerosol_instances_get_props(iaermod, list_idx=0)
      if (.not. associated(aprops)) cycle

      if (aprops%model_is('modal') .or. aprops%model_is('CARMA')) then
        iaermod_selected_ = iaermod
        clim_modal_carma_ = .true.
        exit
      else if (aprops%model_is('BAM')) then
        iaermod_selected_ = iaermod
      end if
    end do

    ! Set up aerosol dimensions and constituent indices for transfer
    nbins_ = 0
    nmaxspc_ = 0
    if (iaermod_selected_ > 0) then
      aprops => aerosol_instances_get_props(iaermod_selected_, list_idx=0)
      nbins_ = aprops%nbins()
      nmaxspc_ = maxval(aprops%nspecies())
    end if

    ! Set up constituent tendency indices for interstitial-to-cloud-borne
    ! aerosol transfer (MAM/CARMA + use_preexisting_ice only).
    if (clim_modal_carma_ .and. use_preexisting_ice_ .and. associated(aprops)) then

      allocate(aer_cnst_idx_(nbins_, 0:nmaxspc_), stat=errflg, errmsg=errmsg)
      if(errflg /= 0) return
      aer_cnst_idx_ = aer_cnst_idx_unset_

      do ibin = 1, nbins_
        if (aprops%icenuc_updates_num(ibin)) then

          ! Get constituent name for this bin (species index 0 indicates bin MMR)
          if (aprops%icenuc_updates_mmr(ibin, 0)) then
            call aprops%amb_mmr_name(ibin, 0, tmpname)
          else
            call aprops%amb_num_name(ibin, tmpname)
          end if

          ! Look up CCPP constituent index by name (standard_name = constituent name).
          ! Interstitial aerosol is always a constituent in CAM-SIMA, so a miss
          ! here means the aerosol model is misconfigured rather than that the
          ! species is untransported.
          call ccpp_constituent_index(trim(tmpname), idxtmp, errflg, errmsg)
          if (errflg /= 0) return
          if (idxtmp <= 0) then
            errmsg = subname//': interstitial aerosol '//trim(tmpname)// &
                     ' is not a registered constituent (prognostic modal aerosol required)'
            errflg = 1
            return
          end if
          aer_cnst_idx_(ibin, 0) = idxtmp

          ! Iterate over species within the bin
          do ispc = 1, aprops%nspecies(ibin)
            if (aprops%icenuc_updates_mmr(bin_ndx=ibin, species_ndx=ispc)) then
              call aprops%amb_mmr_name(bin_ndx=ibin, species_ndx=ispc, name=tmpname)
              call ccpp_constituent_index(trim(tmpname), idxtmp, errflg, errmsg)
              if (errflg /= 0) return
              if (idxtmp <= 0) then
                errmsg = subname//': interstitial aerosol '//trim(tmpname)// &
                         ' is not a registered constituent (prognostic modal aerosol required)'
                errflg = 1
                return
              end if
              aer_cnst_idx_(ibin, ispc) = idxtmp
            end if
          end do

        end if
      end do

    end if

    ! Initialize the nucleati kernel
    call nucleati_init(use_preexisting_ice, use_hetfrz_classnuc, &
                       nucleate_ice_incloud, iulog, pi, mincld_)

  end subroutine nucleate_ice_ccpp_init


!> \section arg_table_nucleate_ice_ccpp_run Argument Table
!! \htmlinclude nucleate_ice_ccpp_run.html
  subroutine nucleate_ice_ccpp_run( &
    ncol, pver, top_lev, dtime,          &
    t, pmid, qv, qc, qi, num_ice,        &
    rair, tmelt, pi,                     &
    wsubi,                               &
    aist,                             &
    tropLev_chem,                        &
    qsatfac,                             &
    lat,                                 &
    constituents,                        &
    naai, naai_hom,                      &
    nihf, niimm, nidep, nimey,           &
    regm, subgrid, trop_pd,              &
    fhom, wice, weff,                    &
    INnso4, INnbc, INndust, INondust,    &
    INhet, INhom, INFrehom, INFreIN,     &
    ptend_q,                             &
    scheme_name, errmsg, errflg)

    ! portable core science code:
    use nucleate_ice,           only: nucleati

    ! to_be_ccppized dependency:
    use wv_saturation,          only: qsat_water

    ! abstract aerosol interface:
    use aerosol_instances_mod,  only: aerosol_instances_get_props, &
                                      aerosol_instances_get_state
    use aerosol_properties_mod, only: aerosol_properties
    use aerosol_state_mod,      only: aerosol_state

    ! Input arguments
    integer,          intent(in)  :: ncol
    integer,          intent(in)  :: pver
    integer,          intent(in)  :: top_lev        ! top vertical level for cloud physics [index]
    real(kind_phys),  intent(in)  :: dtime          ! timestep [s]
    real(kind_phys),  intent(in)  :: t(:, :)        ! temperature [K]
    real(kind_phys),  intent(in)  :: pmid(:, :)     ! pressure at layer midpoints [Pa]
    real(kind_phys),  intent(in)  :: qv(:, :)       ! water vapor mixing ratio [kg kg-1]
    real(kind_phys),  intent(in)  :: qc(:, :)       ! cloud liquid mixing ratio [kg kg-1]
    real(kind_phys),  intent(in)  :: qi(:, :)       ! cloud ice mixing ratio [kg kg-1]
    real(kind_phys),  intent(in)  :: num_ice(:, :)  ! cloud ice number concentration [1 kg-1]

    real(kind_phys),  intent(in)  :: rair           ! gas constant for dry air [J kg-1 K-1]
    real(kind_phys),  intent(in)  :: tmelt          ! freezing point of water [K]
    real(kind_phys),  intent(in)  :: pi             ! pi

    real(kind_phys),  intent(in)  :: wsubi(:, :)    ! subgrid vertical velocity for ice nucleation [m s-1]
    real(kind_phys),  intent(in)  :: aist(:, :)     ! ice cloud fraction [fraction]
    integer,          intent(in)  :: tropLev_chem(:)! chemical tropopause level [index]
    real(kind_phys),  intent(in)  :: qsatfac(:, :)  ! subgrid saturation scaling factor [1]
    real(kind_phys),  intent(in)  :: lat(:)         ! latitude [radians]

    ! CCPP constituents: not read here, but the aerosol objects read the aerosol
    ! mixing ratios from the host copy of this array, which is brought up to date
    ! below before they are called.
    real(kind_phys),  intent(in)  :: constituents(:, :, :)

    ! Note: below units for naai...nimey are tendencies (with s-1)
    ! as is convention for CAM7 PUMASv1.21+
    ! The legacy path is not supported in CCPP version of nucleate_ice; if it were
    ! to be supported the units will be concentrations (no s-1); they would not be
    ! divided by /dtime in this run phase.

    ! Output arguments
    real(kind_phys),  intent(out) :: naai(:, :)      ! nucleated ice number [kg-1 s-1]
    real(kind_phys),  intent(out) :: naai_hom(:, :)  ! nucleated ice number, hom. freezing only [kg-1 s-1]

    ! Diagnostic outputs
    real(kind_phys),  intent(out) :: nihf(:, :)     ! ice nuclei from hom. freezing [m-3 s-1]
    real(kind_phys),  intent(out) :: niimm(:, :)    ! ice nuclei from immersion freezing [m-3 s-1]
    real(kind_phys),  intent(out) :: nidep(:, :)    ! ice nuclei from deposition nucleation [m-3 s-1]
    real(kind_phys),  intent(out) :: nimey(:, :)    ! ice nuclei from Meyers deposition [m-3 s-1]
    real(kind_phys),  intent(out) :: regm(:, :)     ! nucleation regime temperature threshold [C]
    real(kind_phys),  intent(out) :: subgrid(:, :)  ! ice nucleation subgrid saturation factor [1]
    real(kind_phys),  intent(out) :: trop_pd(:, :)  ! chemical tropopause probability [1]

    ! Pre-existing ice diagnostics (output regardless, zeroed if not use_preexisting_ice_)
    real(kind_phys),  intent(out) :: fhom(:, :)     ! fraction of cirrus with hom. freezing [fraction]
    real(kind_phys),  intent(out) :: wice(:, :)     ! vertical velocity reduction from preexisting ice [m/s]
    real(kind_phys),  intent(out) :: weff(:, :)     ! effective vertical velocity for ice nucleation [m/s]

    ! Pre-existing ice aerosol diagnostics (zeroed if not use_preexisting_ice_)
    real(kind_phys),  intent(out) :: INnso4(:, :)   ! so4 number conc. tendency to ice nucleation [m-3 s-1]
    real(kind_phys),  intent(out) :: INnbc(:, :)    ! bc number conc. tendency to ice nucleation [m-3 s-1]
    real(kind_phys),  intent(out) :: INndust(:, :)  ! dust number conc. tendency available for ice nucleation [m-3 s-1]
    real(kind_phys),  intent(out) :: INondust(:, :) ! dust number conc. tendency output from ice nucleation [m-3 s-1]
    real(kind_phys),  intent(out) :: INhet(:, :)    ! heterogeneous IN number tendency [m-3 s-1]
    real(kind_phys),  intent(out) :: INhom(:, :)    ! homogeneous IN number tendency [m-3 s-1]
    real(kind_phys),  intent(out) :: INFrehom(:, :) ! homogeneous ice nucleation frequency [1]
    real(kind_phys),  intent(out) :: INFreIN(:, :)  ! ice nucleation frequency [1]

    ! Constituent tendencies: CCPP framework applies these via tendency updater.
    ! For MAM/CARMA + use_preexisting_ice: interstitial-to-cloud-borne transfer.
    ! For BAM and aquaplanet: zeroed (no constituent tendencies).
    real(kind_phys),  intent(out) :: ptend_q(:, :, :)  ! constituent tendencies [kg kg-1 s-1] (ncol, pver, pcnst)

    ! Scheme name for the following qneg (CAM ptend name for nucleate_ice,
    ! mirroring physics_update's qneg3 label)
    character(len=64),  intent(out) :: scheme_name
    character(len=*),   intent(out) :: errmsg
    integer,            intent(out) :: errflg

    ! Local variables
    class(aerosol_properties), pointer :: aeroprops
    class(aerosol_state),      pointer :: aerostate

    integer :: i, k, m

    real(kind_phys) :: rho(ncol,pver)
    real(kind_phys) :: relhum(ncol,pver)
    real(kind_phys) :: icldm(ncol,pver)

    real(kind_phys) :: dust_num_col(ncol,pver)
    real(kind_phys) :: sulf_num_col(ncol,pver)
    real(kind_phys) :: soot_num_col(ncol,pver)
    real(kind_phys) :: sulf_num_tot_col(ncol,pver)

    real(kind_phys) :: es, qs
    real(kind_phys) :: so4_num, dst_num, soot_num
    real(kind_phys) :: oso4_num, odst_num, osoot_num
    real(kind_phys) :: so4_num_st_cr_tot

    ! Local copies of module settings for the device kernels
    logical         :: use_preexisting_ice, use_troplev, modal_carma
    real(kind_phys) :: subgrid_trop, subgrid_strat, strat

    !-------------------------------------------------------------------------------

    errmsg = ''
    errflg = 0
    scheme_name = 'nucleatei'

    if (.not. use_nucleati_tendencies_) then
      ! Legacy path (CAM5/6): unsupported in CAM-SIMA CCPP. If needed, restore
      ! the concentration outputs (no s-1) in nucleate_ice_cell_finish.
      errflg = 1
      errmsg = 'non-CAM7 path for nucleate_ice is unsupported in CCPP'
      return
    end if

    nullify(aeroprops)
    nullify(aerostate)

    !---------------------------------------------------------------------------
    ! Prepare abstract aerosol properties and state object.
    !---------------------------------------------------------------------------
    if (iaermod_selected_ > 0) then
      aeroprops => aerosol_instances_get_props(iaermod_selected_, list_idx=0)
      aerostate => aerosol_instances_get_state(iaermod_selected_, list_idx=0)
    end if

    ! The aerosol objects read the aerosol mixing ratios from the host copy of
    ! the constituents.
    if (associated(aerostate)) then
      !$acc update self(constituents) if_present
    end if

    use_preexisting_ice = use_preexisting_ice_
    use_troplev         = nucleate_ice_use_troplev_
    modal_carma         = clim_modal_carma_
    subgrid_trop        = nucleate_ice_subgrid_
    subgrid_strat       = nucleate_ice_subgrid_strat_
    strat               = nucleate_ice_strat_

    !$acc data copyin(t, pmid, qv, qc, qi, num_ice, wsubi, aist, tropLev_chem, qsatfac, lat) &
    !$acc      copyout(naai, naai_hom, nihf, niimm, nidep, nimey, regm, subgrid, trop_pd, &
    !$acc              fhom, wice, weff, INnso4, INnbc, INndust, INondust, INhet, INhom, &
    !$acc              INFrehom, INFreIN, ptend_q) &
    !$acc      create(rho, relhum, icldm, dust_num_col, sulf_num_col, soot_num_col, sulf_num_tot_col)

    if (modal_carma) then

      ! MAM / CARMA: the interstitial-to-cloud-borne transfer goes through the
      ! aerosol objects for every grid cell, so this path runs on the host.
      call nucleate_ice_run_host(ncol, pver, top_lev, dtime, t, pmid, qv, qc, qi, num_ice, &
        rair, tmelt, pi, wsubi, aist, tropLev_chem, qsatfac, lat, aeroprops, aerostate, &
        naai, naai_hom, nihf, niimm, nidep, nimey, regm, subgrid, trop_pd, fhom, wice, weff, &
        INnso4, INnbc, INndust, INondust, INhet, INhom, INFrehom, INFreIN, ptend_q, &
        errmsg, errflg)

    else

      ! BAM, or no aerosol model: everything but the aerosol object calls runs
      ! on the device.

      ! Initialize all outputs; air density; zero number densities
      !$acc parallel loop gang vector collapse(2) default(present)
      do k = 1, pver
        do i = 1, ncol
          naai(i,k)     = 0._kind_phys
          naai_hom(i,k) = 0._kind_phys
          nihf(i,k)     = 0._kind_phys
          niimm(i,k)    = 0._kind_phys
          nidep(i,k)    = 0._kind_phys
          nimey(i,k)    = 0._kind_phys
          regm(i,k)     = 0._kind_phys
          trop_pd(i,k)  = 0._kind_phys
          fhom(i,k)     = 0._kind_phys
          wice(i,k)     = 0._kind_phys
          weff(i,k)     = 0._kind_phys
          INnso4(i,k)   = 0.0_kind_phys
          INnbc(i,k)    = 0.0_kind_phys
          INndust(i,k)  = 0.0_kind_phys
          INondust(i,k) = 0.0_kind_phys
          INhet(i,k)    = 0.0_kind_phys
          INhom(i,k)    = 0.0_kind_phys
          INFrehom(i,k) = 0.0_kind_phys
          INFreIN(i,k)  = 0.0_kind_phys
          subgrid(i,k)  = 0._kind_phys

          rho(i,k) = pmid(i,k) / (rair * t(i,k))

          dust_num_col(i,k)     = 0._kind_phys
          sulf_num_col(i,k)     = 0._kind_phys
          sulf_num_tot_col(i,k) = 0._kind_phys
          soot_num_col(i,k)     = 0._kind_phys
        end do
      end do

      !$acc parallel loop gang vector collapse(3) default(present)
      do m = 1, size(ptend_q, 3)
        do k = 1, size(ptend_q, 2)
          do i = 1, size(ptend_q, 1)
            ptend_q(i,k,m) = 0._kind_phys
          end do
        end do
      end do

      ! Chemical tropopause
      !$acc parallel loop gang vector default(present)
      do i = 1, ncol
        trop_pd(i, tropLev_chem(i)) = 1._kind_phys
      end do

      ! Subgrid saturation factor from the tropopause level, relative humidity
      ! and ice cloud fraction
      !$acc parallel loop gang vector collapse(2) default(present) private(es, qs)
      do k = top_lev, pver
        do i = 1, ncol
          if (k <= tropLev_chem(i)) then
            if (subgrid_strat == -1._kind_phys) then
              subgrid(i, k) = 1._kind_phys / qsatfac(i, k)
            else
              subgrid(i, k) = subgrid_strat
            end if
          else
            if (subgrid_trop == -1._kind_phys) then
              subgrid(i, k) = 1._kind_phys / qsatfac(i, k)
            else
              subgrid(i, k) = subgrid_trop
            end if
          end if

          call qsat_water(t(i,k), pmid(i,k), es, qs)
          relhum(i,k) = qv(i,k) / qs
          icldm(i,k) = max(aist(i,k), mincld_)
        end do
      end do

      ! Number densities [# cm-3] for dust, sulfate, and soot from the aerosol
      ! objects (host; they read the host constituents updated above).
      if (associated(aeroprops) .and. associated(aerostate)) then
        !$acc update self(rho)
        call aerostate%nuclice_get_numdens( aeroprops, use_preexisting_ice_, &
                                            ncol, pver, rho, &
                                            dust_num_col, sulf_num_col, &
                                            soot_num_col, sulf_num_tot_col )
        !$acc update device(dust_num_col, sulf_num_col, soot_num_col, sulf_num_tot_col)
      end if

      ! Column loop: nucleati kernel
      !$acc parallel loop gang vector collapse(2) default(present) &
      !$acc   private(so4_num, dst_num, soot_num, oso4_num, odst_num, osoot_num, so4_num_st_cr_tot)
      do k = top_lev, pver
        do i = 1, ncol
          if (t(i,k) < tmelt - 5._kind_phys) then

            ! Set aerosol number for so4, soot, and dust [#/cm3]
            so4_num = sulf_num_col(i,k)
            dst_num = dust_num_col(i,k)
            so4_num_st_cr_tot = sulf_num_tot_col(i,k)

            ! *** Turn off soot nucleation ***
            ! this mod is reproduced verbatim from CAM as of cam6_4_162
            ! (hplin, 4/7/26)
            soot_num = 0.0_kind_phys

            ! PUMAS v1.21+ path (CAM7+)
            call nucleati( &
              wsubi(i,k), t(i,k), pmid(i,k), relhum(i,k), icldm(i,k), &
              qc(i,k), qi(i,k), num_ice(i,k), rho(i,k), &
              so4_num, dst_num, soot_num, subgrid(i,k), &
              naai(i,k), nihf(i,k), niimm(i,k), nidep(i,k), nimey(i,k), &
              wice(i,k), weff(i,k), fhom(i,k), regm(i,k), &
              oso4_num, odst_num, osoot_num, &
              call_frm_zm_in=.false., add_preexisting_ice_in=.false.)

            call nucleate_ice_cell_finish(k, tropLev_chem(i), modal_carma, use_troplev, &
              use_preexisting_ice, strat, pmid(i,k), lat(i), pi, rho(i,k), dtime, &
              so4_num, so4_num_st_cr_tot, soot_num, dst_num, oso4_num, odst_num, &
              naai(i,k), naai_hom(i,k), nihf(i,k), niimm(i,k), nidep(i,k), nimey(i,k), &
              wice(i,k), weff(i,k), fhom(i,k), INnso4(i,k), INnbc(i,k), INndust(i,k), &
              INondust(i,k), INhet(i,k), INhom(i,k), INFrehom(i,k), INFreIN(i,k))

          end if ! T < tmelt - 5
        end do ! i
      end do ! k

    end if

    !$acc end data

  end subroutine nucleate_ice_ccpp_run

  !=============================================================================

  subroutine nucleate_ice_run_host(ncol, pver, top_lev, dtime, t, pmid, qv, qc, qi, num_ice, &
    rair, tmelt, pi, wsubi, aist, tropLev_chem, qsatfac, lat, aeroprops, aerostate, &
    naai, naai_hom, nihf, niimm, nidep, nimey, regm, subgrid, trop_pd, fhom, wice, weff, &
    INnso4, INnbc, INndust, INondust, INhet, INhom, INFrehom, INFreIN, ptend_q, &
    errmsg, errflg)

    ! Host path of nucleate_ice_ccpp_run for MAM and CARMA, whose
    ! interstitial-to-cloud-borne transfer goes through the aerosol objects for
    ! every grid cell. The arguments are device data in OpenACC builds: the
    ! inputs are copied to the host first and the outputs back to the device at
    ! the end. The constituents read by the aerosol objects were brought up to
    ! date on the host by the caller.

    use nucleate_ice,           only: nucleati
    use wv_saturation,          only: qsat_water
    use aerosol_properties_mod, only: aerosol_properties
    use aerosol_state_mod,      only: aerosol_state

    integer,          intent(in)  :: ncol, pver, top_lev
    real(kind_phys),  intent(in)  :: dtime
    real(kind_phys),  intent(in)  :: t(:, :), pmid(:, :), qv(:, :), qc(:, :), qi(:, :)
    real(kind_phys),  intent(in)  :: num_ice(:, :)
    real(kind_phys),  intent(in)  :: rair, tmelt, pi
    real(kind_phys),  intent(in)  :: wsubi(:, :), aist(:, :)
    integer,          intent(in)  :: tropLev_chem(:)
    real(kind_phys),  intent(in)  :: qsatfac(:, :), lat(:)
    class(aerosol_properties), pointer :: aeroprops
    class(aerosol_state),      pointer :: aerostate
    real(kind_phys),  intent(out) :: naai(:, :), naai_hom(:, :)
    real(kind_phys),  intent(out) :: nihf(:, :), niimm(:, :), nidep(:, :), nimey(:, :)
    real(kind_phys),  intent(out) :: regm(:, :), subgrid(:, :), trop_pd(:, :)
    real(kind_phys),  intent(out) :: fhom(:, :), wice(:, :), weff(:, :)
    real(kind_phys),  intent(out) :: INnso4(:, :), INnbc(:, :), INndust(:, :), INondust(:, :)
    real(kind_phys),  intent(out) :: INhet(:, :), INhom(:, :), INFrehom(:, :), INFreIN(:, :)
    real(kind_phys),  intent(out) :: ptend_q(:, :, :)
    character(len=*), intent(inout) :: errmsg
    integer,          intent(inout) :: errflg

    ! Local variables
    integer :: i, k, m, l
    integer :: idxtmp

    real(kind_phys) :: rho(ncol,pver)
    real(kind_phys) :: qs(ncol)
    real(kind_phys) :: es(ncol)
    real(kind_phys) :: gammas(ncol)
    real(kind_phys) :: relhum(ncol,pver)
    real(kind_phys) :: icldm(ncol,pver)

    real(kind_phys) :: dust_num_col(ncol,pver)
    real(kind_phys) :: sulf_num_col(ncol,pver)
    real(kind_phys) :: soot_num_col(ncol,pver)
    real(kind_phys) :: sulf_num_tot_col(ncol,pver)

    real(kind_phys) :: so4_num, dst_num, soot_num
    real(kind_phys) :: oso4_num, odst_num, osoot_num
    real(kind_phys) :: so4_num_st_cr_tot

    ! Aerosol transfer working arrays
    real(kind_phys), allocatable :: size_wght(:,:,:,:)  ! (ncol,pver,nbins,nmaxspc)
    real(kind_phys), allocatable :: amb_num_bins(:,:,:) ! (ncol,pver,nbins)
    real(kind_phys), pointer :: num_col(:,:)
    real(kind_phys), pointer :: amb_mmr(:,:)
    real(kind_phys), pointer :: cld_mmr(:,:)

    character(len=32) :: spectype
    real(kind_phys) :: wght
    real(kind_phys) :: delmmr, delmmr_sum
    real(kind_phys) :: delnum, delnum_sum

    !$acc update self(t, pmid, qv, qc, qi, num_ice, wsubi, aist, tropLev_chem, qsatfac, lat)

    ! Initialize all outputs
    naai(:,:)     = 0._kind_phys
    naai_hom(:,:) = 0._kind_phys
    nihf(:,:)     = 0._kind_phys
    niimm(:,:)    = 0._kind_phys
    nidep(:,:)    = 0._kind_phys
    nimey(:,:)    = 0._kind_phys
    regm(:,:)     = 0._kind_phys
    trop_pd(:,:)  = 0._kind_phys
    fhom(:,:)     = 0._kind_phys
    wice(:,:)     = 0._kind_phys
    weff(:,:)     = 0._kind_phys
    ptend_q(:,:,:) = 0._kind_phys

    INnso4(:,:)   = 0.0_kind_phys
    INnbc(:,:)    = 0.0_kind_phys
    INndust(:,:)  = 0.0_kind_phys
    INondust(:,:) = 0.0_kind_phys
    INhet(:,:)    = 0.0_kind_phys
    INhom(:,:)    = 0.0_kind_phys
    INFrehom(:,:) = 0.0_kind_phys
    INFreIN(:,:)  = 0.0_kind_phys

    ! Allocate aerosol transfer arrays if needed
    if (associated(aeroprops) .and. nbins_ > 0) then
      allocate(size_wght(ncol, pver, nbins_, nmaxspc_), stat=errflg, errmsg=errmsg)
      if(errflg /= 0) return
      allocate(amb_num_bins(ncol, pver, nbins_), stat=errflg, errmsg=errmsg)
      if(errflg /= 0) return
    end if

    !---------------------------------------------------------------------------
    ! Prepare derived input quantities
    !---------------------------------------------------------------------------
    rho(:ncol,:) = pmid(:ncol,:) / (rair * t(:ncol,:))

    ! Compute subgrid saturation factor from tropopause level
    subgrid(:,:) = 0._kind_phys
    do k = top_lev, pver
      do i = 1, ncol
        trop_pd(i, tropLev_chem(i)) = 1._kind_phys

        if (k <= tropLev_chem(i)) then
          if (nucleate_ice_subgrid_strat_ == -1._kind_phys) then
            subgrid(i, k) = 1._kind_phys / qsatfac(i, k)
          else
            subgrid(i, k) = nucleate_ice_subgrid_strat_
          end if
        else
          if (nucleate_ice_subgrid_ == -1._kind_phys) then
            subgrid(i, k) = 1._kind_phys / qsatfac(i, k)
          else
            subgrid(i, k) = nucleate_ice_subgrid_
          end if
        end if
      end do
    end do

    ! Compute relative humidity and ice cloud fraction
    do k = top_lev, pver
      call qsat_water(t(1:ncol,k), pmid(1:ncol,k), &
                      es(1:ncol), qs(1:ncol), ncol, gam=gammas(1:ncol))
      do i = 1, ncol
        relhum(i,k) = qv(i,k) / qs(i)
        icldm(i,k) = max(aist(i,k), mincld_)
      end do
    end do

    ! Collect number densities [# cm-3] for dust, sulfate, and soot.
    ! Unified for all aerosol models via the abstract interface.
    dust_num_col = 0._kind_phys
    sulf_num_col = 0._kind_phys
    sulf_num_tot_col = 0._kind_phys
    soot_num_col = 0._kind_phys

    if (associated(aeroprops) .and. associated(aerostate)) then
      call aerostate%nuclice_get_numdens( aeroprops, use_preexisting_ice_, &
                                          ncol, pver, rho, &
                                          dust_num_col, sulf_num_col, &
                                          soot_num_col, sulf_num_tot_col )

      ! Prepare per-bin ambient numbers and size weights for aerosol transfer
      do m = 1, nbins_
        call aerostate%get_ambient_num(m, num_col)
        amb_num_bins(:ncol,:,m) = num_col(:ncol,:)
        do l = 1, aeroprops%nspecies(m)
          call aeroprops%species_type(bin_ndx=m, species_ndx=l, spectype=spectype)
          call aerostate%icenuc_size_wght(bin_ndx=m, ncol=ncol, nlev=pver, species_type=spectype, &
                                          use_preexisting_ice=use_preexisting_ice_, wght=size_wght(:,:,m,l))
        end do
      end do
    end if

    !---------------------------------------------------------------------------
    ! Column loop: call nucleati kernel
    !---------------------------------------------------------------------------
    do k = top_lev, pver
      do i = 1, ncol
        so4_num_st_cr_tot = 0._kind_phys
        if (t(i,k) < tmelt - 5._kind_phys) then

          ! Set aerosol number for so4, soot, and dust [#/cm3]
          so4_num = sulf_num_col(i,k)
          dst_num = dust_num_col(i,k)
          so4_num_st_cr_tot = sulf_num_tot_col(i,k)

          ! *** Turn off soot nucleation ***
          ! this mod is reproduced verbatim from CAM as of cam6_4_162
          ! (hplin, 4/7/26)
          soot_num = 0.0_kind_phys

          ! PUMAS v1.21+ path (CAM7+)
          call nucleati( &
            wsubi(i,k), t(i,k), pmid(i,k), relhum(i,k), icldm(i,k), &
            qc(i,k), qi(i,k), num_ice(i,k), rho(i,k), &
            so4_num, dst_num, soot_num, subgrid(i,k), &
            naai(i,k), nihf(i,k), niimm(i,k), nidep(i,k), nimey(i,k), &
            wice(i,k), weff(i,k), fhom(i,k), regm(i,k), &
            oso4_num, odst_num, osoot_num, &
            call_frm_zm_in=.false., add_preexisting_ice_in=.false.)

          !---------------------------------------------------------------------
          ! MAM / CARMA only:
          ! Move aerosol used for nucleation from interstitial to cloud-borne,
          ! otherwise the same coarse mode aerosols will be available again in
          ! the next timestep and will suppress homogeneous freezing.
          !---------------------------------------------------------------------
          if (clim_modal_carma_ .and. use_preexisting_ice_) then

            bin_loop: do m = 1, nbins_

              if (aeroprops%icenuc_updates_num(m)) then

                if (amb_num_bins(i,k,m) > 0._kind_phys) then
                  delmmr_sum = 0._kind_phys
                  delnum_sum = 0._kind_phys

                  ! iterate over the species within the bin
                  species_loop: do l = 1, aeroprops%nspecies(m)
                    if (aeroprops%icenuc_updates_mmr(bin_ndx=m, species_ndx=l)) then

                      call aeroprops%species_type(bin_ndx=m, species_ndx=l, spectype=spectype)

                      wght = size_wght(i,k,m,l)

                      if (wght > 0._kind_phys) then

                        idxtmp = aer_cnst_idx_(m, l)

                        call aerostate%get_ambient_mmr(species_ndx=l, bin_ndx=m, mmr=amb_mmr)
                        call aerostate%get_cldbrne_mmr(species_ndx=l, bin_ndx=m, mmr=cld_mmr)

                        ! determine change in aerosol mass
                        delmmr = 0._kind_phys
                        delnum = 0._kind_phys
                        if (trim(spectype) == 'dust') then
                          if (dst_num > 0._kind_phys) then
                            delmmr = (odst_num / dst_num) * icldm(i,k) * amb_mmr(i,k) * wght
                            delnum = (odst_num * icldm(i,k)) / rho(i,k) / per_cm3
                          end if
                        else if (trim(spectype) == 'sulfate') then
                          if (so4_num > 0._kind_phys) then
                            delmmr = (oso4_num / so4_num) * icldm(i,k) * amb_mmr(i,k) * wght
                            delnum = (oso4_num * icldm(i,k)) / rho(i,k) / per_cm3
                          end if
                        end if

                        ! Interstitial aerosol is always a constituent (checked
                        ! in init), so the loss is applied as a tendency.
                        ptend_q(i,k,idxtmp) = -delmmr / dtime

                        ! Cloud-borne aerosol is updated in place.
                        cld_mmr(i,k) = cld_mmr(i,k) + delmmr

                        delmmr_sum = delmmr_sum + delmmr
                        delnum_sum = delnum_sum + delnum
                      end if ! wght > 0
                    end if ! icenuc_updates_mmr
                  end do species_loop

                  ! species index 0 indicates the bin number/MMR constituent
                  idxtmp = aer_cnst_idx_(m, 0)

                  ! update aerosol state bin and tendency for grid box i,k
                  call aerostate%update_bin(m, i, k, delmmr_sum, delnum_sum, &
                                            idxtmp, dtime, ptend_q)

                end if ! amb_num_bins > 0

              end if ! icenuc_updates_num
            end do bin_loop

          end if ! clim_modal_carma_ .and. use_preexisting_ice_

          call nucleate_ice_cell_finish(k, tropLev_chem(i), clim_modal_carma_, &
            nucleate_ice_use_troplev_, use_preexisting_ice_, nucleate_ice_strat_, &
            pmid(i,k), lat(i), pi, rho(i,k), dtime, &
            so4_num, so4_num_st_cr_tot, soot_num, dst_num, oso4_num, odst_num, &
            naai(i,k), naai_hom(i,k), nihf(i,k), niimm(i,k), nidep(i,k), nimey(i,k), &
            wice(i,k), weff(i,k), fhom(i,k), INnso4(i,k), INnbc(i,k), INndust(i,k), &
            INondust(i,k), INhet(i,k), INhom(i,k), INFrehom(i,k), INFreIN(i,k))

        end if ! T < tmelt - 5
      end do ! i
    end do ! k

    ! Clean up
    if (allocated(size_wght)) deallocate(size_wght)
    if (allocated(amb_num_bins)) deallocate(amb_num_bins)

    !$acc update device(naai, naai_hom, nihf, niimm, nidep, nimey, regm, subgrid, trop_pd, &
    !$acc               fhom, wice, weff, INnso4, INnbc, INndust, INondust, INhet, INhom, &
    !$acc               INFrehom, INFreIN, ptend_q)

  end subroutine nucleate_ice_run_host

  !=============================================================================

  subroutine nucleate_ice_cell_finish(k, troplev, modal_carma, use_troplev, &
    use_preexisting_ice, strat, pmid, lat, pi, rho, dtime, &
    so4_num, so4_num_st_cr_tot, soot_num, dst_num, oso4_num, odst_num, &
    naai, naai_hom, nihf, niimm, nidep, nimey, wice, weff, fhom, &
    INnso4, INnbc, INndust, INondust, INhet, INhom, INFrehom, INFreIN)

    ! One grid cell after nucleati (and, for MAM/CARMA, the aerosol transfer):
    ! polar stratospheric sulfate enhancement, then conversion to tendencies.
    ! Shared by the device path and the host path of nucleate_ice_ccpp_run.
    !$acc routine seq

    integer,         intent(in)    :: k            ! vertical level [index]
    integer,         intent(in)    :: troplev      ! chemical tropopause level [index]
    logical,         intent(in)    :: modal_carma  ! MAM or CARMA aerosol
    logical,         intent(in)    :: use_troplev  ! nucleate_ice_use_troplev
    logical,         intent(in)    :: use_preexisting_ice
    real(kind_phys), intent(in)    :: strat        ! nucleate_ice_strat
    real(kind_phys), intent(in)    :: pmid, lat, pi, rho, dtime
    real(kind_phys), intent(in)    :: so4_num, so4_num_st_cr_tot, soot_num, dst_num
    real(kind_phys), intent(in)    :: oso4_num, odst_num
    real(kind_phys), intent(inout) :: naai, naai_hom, nihf, niimm, nidep, nimey
    real(kind_phys), intent(inout) :: wice, weff, fhom
    real(kind_phys), intent(inout) :: INnso4, INnbc, INndust, INondust
    real(kind_phys), intent(inout) :: INhet, INhom, INFrehom, INFreIN

    real(kind_phys) :: dso4_num, ramp

    !---------------------------------------------------------------------
    ! Polar strat SO4 enhancement
    !---------------------------------------------------------------------
    ! Liu&Penner does not generate enough nucleation in the polar winter
    ! stratosphere, which affects surface area density, dehydration and
    ! ozone chemistry. Part of this is that there are a larger number of
    ! particles in the accumulation mode than in the Aitken mode. In volcanic
    ! periods, the coarse mode may also be important. As a short
    ! term work around, include the accumulation and coarse mode particles
    ! and assume a larger fraction of the sulfates nucleate in the polar
    ! stratosphere.
    !
    ! Do not include the tropopause level, as stratospheric aerosols
    ! only exist above the tropopause level.
    !
    ! NOTE: This may still not represent the proper particles that
    ! participate in nucleation, because it doesn't include STS and NAT
    ! particles. It may not represent the proper saturation threshold for
    ! nucleation, and wsubi from CLUBB is probably not representative of
    ! wave driven variability in the polar stratosphere.
    if (use_troplev .and. modal_carma) then
      if ((k < troplev) .and. &
          (strat > 0._kind_phys) .and. &
          (oso4_num > 0._kind_phys)) then
        dso4_num = max(0._kind_phys, &
          (strat * so4_num_st_cr_tot - oso4_num) &
          * per_m3 / rho)
        naai = naai + dso4_num
        nihf = nihf + dso4_num
      end if
    else
      ! Fallback: pressure/latitude heuristic (maintains backwards compatibility)
      if (pmid <= 12500._kind_phys .and. &
          pmid > 100._kind_phys .and. &
          abs(lat) >= 60._kind_phys * pi / 180._kind_phys) then
        ramp = 1._kind_phys - min(1._kind_phys, &
          max(0._kind_phys, (pmid - 10000._kind_phys) / 2500._kind_phys))

        if (oso4_num > 0._kind_phys) then
          dso4_num = (max(oso4_num, ramp * strat * so4_num) &
            - oso4_num) * per_m3 / rho
          naai = naai + dso4_num
          nihf = nihf + dso4_num
        end if
      end if
    end if

    !---------------------------------------------------------------------
    ! Convert to tendencies for PUMAS (CAM7+)
    ! PUMAS v1.21+ path: convert to tendencies [1/kg/s] and [1/m3/s]
    !---------------------------------------------------------------------
    naai_hom = nihf / dtime
    naai = naai / dtime

    ! output activated ice (convert from # kg-1 to # m-3 s-1)
    nihf  = nihf  * rho / dtime
    niimm = niimm * rho / dtime
    nidep = nidep * rho / dtime
    nimey = nimey * rho / dtime

    if (use_preexisting_ice) then
      INnso4  = so4_num  * per_m3 / dtime  ! # cm-3 -> # m-3 s-1
      INnbc   = soot_num * per_m3 / dtime
      INndust = dst_num  * per_m3 / dtime
      INondust= odst_num * per_m3 / dtime
      INFreIN = 1.0_kind_phys        ! 1, ice nucleation occurred
      INhet = (niimm + nidep)        ! # m-3 s-1, nimey not in cirrus
      INhom = nihf                   ! # m-3 s-1
      if (INhom > 1e3_kind_phys) then     ! > 1/L
        INFrehom = 1.0_kind_phys          ! 1, hom freezing occurred
      end if

      ! exclude no ice nucleation
      if ((INFrehom < 0.5_kind_phys) .and. &
          (INhet    < 1.0_kind_phys)) then
        INnso4   = 0.0_kind_phys
        INnbc    = 0.0_kind_phys
        INndust  = 0.0_kind_phys
        INondust = 0.0_kind_phys
        INFreIN  = 0.0_kind_phys
        INhet    = 0.0_kind_phys
        INhom    = 0.0_kind_phys
        INFrehom = 0.0_kind_phys
        wice     = 0.0_kind_phys
        weff     = 0.0_kind_phys
        fhom     = 0.0_kind_phys
      end if
    end if

  end subroutine nucleate_ice_cell_finish

end module nucleate_ice_ccpp
