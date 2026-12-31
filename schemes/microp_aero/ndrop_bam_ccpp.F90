! CCPP wrapper for BAM droplet activation (ndrop_bam).
! Looks up BAM aerosol objects from aerosol_instances and delegates to the
! portable ndrop_bam driver.
module ndrop_bam_ccpp
  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: ndrop_bam_ccpp_init
  public :: ndrop_bam_ccpp_run

  ! smallest mixing ratio considered in microphysics
  real(kind_phys), parameter :: qsmall = 1.e-18_kind_phys

contains

!> \section arg_table_ndrop_bam_ccpp_init Argument Table
!! \htmlinclude ndrop_bam_ccpp_init.html
  subroutine ndrop_bam_ccpp_init(&
    amIRoot, iulog, &
    mwh2o, r_universal, tmelt, rhoh2o, &
    naer_all, psat, &
    errmsg, errflg)

    use ndrop_bam, only: ndrop_bam_init
    use ndrop_bam, only: psat_driver => psat

    logical,         intent(in)  :: amIRoot
    integer,         intent(in)  :: iulog
    real(kind_phys), intent(in)  :: mwh2o
    real(kind_phys), intent(in)  :: r_universal
    real(kind_phys), intent(in)  :: tmelt
    real(kind_phys), intent(in)  :: rhoh2o
    integer,         intent(out) :: naer_all
    integer,         intent(out) :: psat

    character(len=*),   intent(out) :: errmsg
    integer,            intent(out) :: errflg

    errmsg = ''
    errflg = 0

    call ndrop_bam_init(amIRoot, iulog, mwh2o, r_universal, tmelt, rhoh2o, &
      naer_all, errmsg, errflg)
    if (errflg /= 0) return

    psat = psat_driver

  end subroutine ndrop_bam_ccpp_init

!> \section arg_table_ndrop_bam_ccpp_run Argument Table
!! \htmlinclude ndrop_bam_ccpp_run.html
  subroutine ndrop_bam_ccpp_run( &
    ncol, pver, top_lev, &
    gravit, rair, tmelt, cpair, rh2o, rhoh2o, latvap, &
    pmid, t, wsub, qcld, ast, numliq, deltatin, &
    constituents, &
    npccn, nacon, ccn, naer2_diag, &
    errmsg, errflg)

    use ndrop_bam,              only: ndrop_bam_calc
    use aerosol_instances_mod,  only: aerosol_instances_get_props, &
                                      aerosol_instances_get_state, &
                                      aerosol_instances_get_num_models
    use aerosol_properties_mod, only: aerosol_properties
    use aerosol_state_mod,      only: aerosol_state

    integer,         intent(in)  :: ncol
    integer,         intent(in)  :: pver
    integer,         intent(in)  :: top_lev
    real(kind_phys), intent(in)  :: gravit
    real(kind_phys), intent(in)  :: rair
    real(kind_phys), intent(in)  :: tmelt
    real(kind_phys), intent(in)  :: cpair
    real(kind_phys), intent(in)  :: rh2o
    real(kind_phys), intent(in)  :: rhoh2o
    real(kind_phys), intent(in)  :: latvap
    real(kind_phys), intent(in)  :: pmid(:, :)
    real(kind_phys), intent(in)  :: t(:, :)
    real(kind_phys), intent(in)  :: wsub(:, :)
    real(kind_phys), intent(in)  :: qcld(:, :)
    real(kind_phys), intent(in)  :: ast(:, :)
    real(kind_phys), intent(in)  :: numliq(:, :)
    real(kind_phys), intent(in)  :: deltatin
    ! CCPP constituents: the bulk aerosol mass mixing ratios are read from here
    ! (located once through the aerosol objects).
    real(kind_phys), target, intent(in) :: constituents(:, :, :)
    real(kind_phys), intent(out) :: npccn(:, :)
    real(kind_phys), intent(out) :: nacon(:, :, :) ! ncol, pver, num_dust=4
    real(kind_phys), intent(out) :: ccn(:, :, :) ! ncol, pver, psat
    real(kind_phys), intent(out) :: naer2_diag(:, :, :) ! ncol, pver, naer_all

    character(len=*),   intent(out) :: errmsg
    integer,            intent(out) :: errflg

    ! Local variables
    integer :: i, k, m, iaermod
    real(kind_phys) :: rho(ncol, pver)
    logical :: have_bam
    class(aerosol_properties), pointer :: aero_props_bam
    class(aerosol_state),      pointer :: aero_state_bam

    errmsg = ''
    errflg = 0

    ! Find BAM properties and state from aerosol instances
    aero_props_bam => null()
    aero_state_bam => null()
    do iaermod = 1, aerosol_instances_get_num_models()
      aero_props_bam => aerosol_instances_get_props(iaermod, list_idx=0)
      if (associated(aero_props_bam)) then
        if (aero_props_bam%model_is('BAM')) then
          aero_state_bam => aerosol_instances_get_state(iaermod, list_idx=0)
          exit
        end if
      end if
      aero_props_bam => null()
    end do
    have_bam = associated(aero_props_bam) .and. associated(aero_state_bam)

    ! Device data in OpenACC builds: the aerosol number and mass come from the
    ! device constituents (ndrop_bam_calc), so nothing is copied to the host.
    ! constituents is mapped first, in its own region: qcld and numliq are
    ! slices of it, and mapping the whole array after a slice aborts
    ! ("partially present") when the cap has not put it on the device.
    !$acc data copyin(constituents)
    !$acc data copyin(pmid, t, wsub, qcld, ast, numliq) &
    !$acc      copyout(npccn, nacon, ccn, naer2_diag) create(rho)

    if (.not. have_bam) then

      ! No BAM model found but microp_aero is active (i.e., aquaplanet).
      ! Zero outputs.
      !$acc parallel loop gang vector collapse(2) default(present) private(m)
      do k = 1, pver
        do i = 1, ncol
          npccn(i, k) = 0._kind_phys
          !$acc loop seq
          do m = 1, size(nacon, 3)
            nacon(i, k, m) = 0._kind_phys
          end do
          !$acc loop seq
          do m = 1, size(ccn, 3)
            ccn(i, k, m) = 0._kind_phys
          end do
          !$acc loop seq
          do m = 1, size(naer2_diag, 3)
            naer2_diag(i, k, m) = 0._kind_phys
          end do
        end do
      end do

    else

      ! Air density on every level (the aerosol mass and number diagnostics
      ! cover all levels; activation uses top_lev to pver)
      !$acc parallel loop gang vector collapse(2) default(present)
      do k = 1, pver
        do i = 1, ncol
          rho(i,k) = pmid(i,k)/(rair*t(i,k))
        end do
      end do

      call ndrop_bam_calc( &
        aero_state = aero_state_bam, &
        ncol       = ncol,           &
        pver       = pver,           &
        top_lev    = top_lev,        &
        gravit     = gravit,         &
        rair       = rair,           &
        tmelt      = tmelt,          &
        cpair      = cpair,          &
        rh2o       = rh2o,           &
        rhoh2o     = rhoh2o,         &
        latvap     = latvap,         &
        rho        = rho,            &
        tair       = t,              &
        wsub       = wsub,           &
        qcld       = qcld,           &
        qsmall_in  = qsmall,         &
        ast        = ast,            &
        numliq     = numliq,         &
        deltatin   = deltatin,       &
        constituents = constituents, & ! below output:
        npccn      = npccn,          &
        nacon      = nacon,          &
        ccn        = ccn,            &
        naer2_diag = naer2_diag,     &
        errmsg     = errmsg,         &
        errflg     = errflg)

    end if

    !$acc end data
    !$acc end data

  end subroutine ndrop_bam_ccpp_run

end module ndrop_bam_ccpp
