! read and provide prescribed ozone for radiation
! this is a simple example of a CCPP scheme using the CAM-SIMA tracer_data utility.
!
! Based on original CAM version from: Francis Vitt
module prescribed_ozone
  use ccpp_kinds,  only: kind_phys

  ! CAM-SIMA host model dependency to read chemistry data.
  use tracer_data, only: trfile     ! data information and file read state.
  use tracer_data, only: trfld      ! tracer data container.

  implicit none
  private

  ! public CCPP-compliant subroutines
  public :: prescribed_ozone_register
  public :: prescribed_ozone_init
  public :: prescribed_ozone_run

  ! fields to store tracer_data state and information.
  type(trfld), pointer :: tracer_data_fields(:)
  type(trfile)         :: tracer_data_file

  ! parameters for ozone
  ! TODO - this should use a centralized chemistry species database
  real(kind_phys),  parameter :: ozone_mw = 47.9981995_kind_phys

  ! namelist options
  logical                     :: has_prescribed_ozone = .false.
  character(len=8), parameter :: ozone_name = 'O3' ! standard name of the output field

contains

  ! Register the prescribed ozone constituent in the CCPP constituent properties object.
!> \section arg_table_prescribed_ozone_register  Argument Table
!! \htmlinclude prescribed_ozone_register.html
  subroutine prescribed_ozone_register( &
    amIRoot, iulog, &
    filename, &
    ozone_constituents, &
    errmsg, errflg)

    use ccpp_constituent_prop_mod, only: ccpp_constituent_properties_t

    use ccpp_chem_utils, only: chem_constituent_qmin

    logical,            intent(in)  :: amIRoot
    integer,            intent(in)  :: iulog
    character(len=*),   intent(in)  :: filename   ! input filename

    ! prescribed ozone runtime CCPP constituent
    type(ccpp_constituent_properties_t), allocatable, intent(out) :: ozone_constituents(:)

    character(len=*),   intent(out) :: errmsg
    integer,            intent(out) :: errflg

    errmsg = ''
    errflg = 0

    ! check if user has specified an input dataset
    if(filename /= 'UNSET' .and. len_trim(filename) > 0) then
      has_prescribed_ozone = .true.

      if(amIRoot) then
        write(iulog,*) 'prescribed_ozone_register: ozone is prescribed in: ' // trim(filename)
      end if
    else
      allocate(ozone_constituents(0), stat=errflg, errmsg=errmsg)
      if (errflg /= 0) then
        errmsg = "prescribed_ozone_register: " // trim(errmsg)
      end if
      return
    end if

    ! allocate CCPP dynamic constituents object for prescribed ozone.
    ! if we are prescribing ozone, this module is responsible for registering the constituent.
    allocate(ozone_constituents(1), stat=errflg, errmsg=errmsg)
    if (errflg /= 0) then
      errmsg = "prescribed_ozone_register: " // trim(errmsg)
      return
    end if

    call ozone_constituents(1)%instantiate( &
         std_name          = trim(ozone_name), &
         diag_name         = trim(ozone_name), &
         long_name         = 'prescribed ozone (O3)', &
         units             = 'kg kg-1', &
         vertical_dim      = 'vertical_layer_dimension', &
         min_value         = chem_constituent_qmin(trim(ozone_name)), &
         advected          = .false., &
         water_species     = .false., &
         mixing_ratio_type = 'dry', &
         errcode           = errflg, &
         errmsg            = errmsg)
    if(errflg /= 0) return

  end subroutine prescribed_ozone_register

!> \section arg_table_prescribed_ozone_init  Argument Table
!! \htmlinclude prescribed_ozone_init.html
  subroutine prescribed_ozone_init( &
    amIRoot, iulog, &
    fld_name, filename, filelist, datapath, &
    data_type, &
    cycle_yr, fixed_ymd, fixed_tod, &
    errmsg, errflg)

    use cam_history, only: history_add_field
    use tracer_data, only: trcdata_init

    logical,            intent(in)  :: amIRoot
    integer,            intent(in)  :: iulog

    ! input fields from namelist to initialize tracer_data
    character(len=*),   intent(in)  :: fld_name   ! field name
    character(len=*),   intent(in)  :: filename   ! input filename
    character(len=*),   intent(in)  :: filelist   ! input filelist
    character(len=*),   intent(in)  :: datapath   ! input datapath
    character(len=*),   intent(in)  :: data_type  ! data type
    integer,            intent(in)  :: cycle_yr   ! cycle year
    integer,            intent(in)  :: fixed_ymd  ! fixed year-month-day (YYYYMMDD) [1]
    integer,            intent(in)  :: fixed_tod  ! fixed time of day [s]
    character(len=*),   intent(out) :: errmsg
    integer,            intent(out) :: errflg

    character(len=32) :: tracer_data_specifier(1)

    errmsg = ''
    errflg = 0

    if(.not. has_prescribed_ozone) return

    ! initialize dataset in tracer_data module.
    ! construct field specifier - one field
    ! format is (internal field name):(netCDF name)
    ! the latter is namelist-configurable together with the file source.
    tracer_data_specifier(1) = trim(ozone_name)//':'//trim(fld_name)

    call trcdata_init( &
      specifier      = tracer_data_specifier(:), &
      filename       = filename, &
      filelist       = filelist, &
      datapath       = datapath, &
      flds           = tracer_data_fields, & ! ptr
      file           = tracer_data_file, &
      data_cycle_yr  = cycle_yr, &
      data_fixed_ymd = fixed_ymd, &
      data_fixed_tod = fixed_tod, &
      data_type      = data_type)

    ! add history field for diagnostic purposes
    call history_add_field('ozone', 'prescribed_ozone', 'lev', 'inst', 'mol mol-1')

  end subroutine prescribed_ozone_init

!> \section arg_table_prescribed_ozone_run  Argument Table
!! \htmlinclude prescribed_ozone_run.html
  subroutine prescribed_ozone_run( &
    ncol, pver, &
    mwdry, boltz, &
    t, pmiddry, &
    pmid, pint, phis, zi, & ! necessary fields for trcdata read.
    constituents, &
    errmsg, errflg)

    ! host model dependency for tracer_data
    use tracer_data, only: advance_trcdata

    ! host model dependency for history output
    use cam_history, only: history_out_field

    ! framework dependency to get constituent index
    use ccpp_scheme_utils,         only: ccpp_constituent_index

    integer,            intent(in)    :: ncol
    integer,            intent(in)    :: pver
    real(kind_phys),    intent(in)    :: mwdry               ! molecular_weight_of_dry_air [g mol-1]
    real(kind_phys),    intent(in)    :: boltz               ! boltzmann_constant [J K-1]
    real(kind_phys),    intent(in)    :: t(:,:)              ! air temperature [K]
    real(kind_phys),    intent(in)    :: pmiddry(:,:)        ! dry air pressure [Pa]
    real(kind_phys),    intent(in)    :: pmid(:,:)           ! air pressure [Pa]
    real(kind_phys),    intent(in)    :: pint(:,:)           ! air pressure at interfaces [Pa]
    real(kind_phys),    intent(in)    :: phis(:)             ! surface geopotential [m2 s-2]
    real(kind_phys),    intent(in)    :: zi(:,:)             ! geopotential height above surface, interfaces [m]

    real(kind_phys),    intent(inout) :: constituents(:,:,:) ! constituent array (ncol, pver, pcnst)

    character(len=*),   intent(out)   :: errmsg
    integer,            intent(out)   :: errflg

    ! how the conversion to kg kg-1 is computed: 1 = 1, 2 = ozone_mw/mwdry,
    ! 3 = from t and pmiddry
    integer :: unit_kind

    ! prescribed ozone volume mixing ratio [mol mol-1 dry], diagnostic output
    real(kind_phys) :: ozone_vmr(ncol, pver)

    ! units from file
    character(len=32) :: units_str

    integer :: id_o3

    errmsg = ''
    errflg = 0

    if(.not. has_prescribed_ozone) then
      return
    end if

    ! check for 'O3' constituent where prescribed ozone will be written to
    ! which will be read by radiation.
    call ccpp_constituent_index(trim(ozone_name), &
         id_o3, errmsg=errmsg, errcode=errflg)
    if (errflg /= 0) return

    ! could not find the constituent, but the specifier is active.
    ! throw an error.
    if (id_o3 < 0) then
      errmsg = 'prescribed_ozone: could not find constituent ' // trim(ozone_name)
      errflg = 1
      return
    end if

    ! advance data in tracer_data to current time. In GPU builds tracer_data
    ! interpolates on the device and leaves the field there. The data
    ! clauses here (in the entry point) also tell the cap generator that
    ! these arguments are device data; they copy only when the caller keeps
    ! the arguments on the host.
    !$acc data copyin(pmid, pint, phis, zi)
    call advance_trcdata(tracer_data_fields, tracer_data_file, &
                         pmid, pint, phis, zi)
    !$acc end data
    units_str = trim(tracer_data_fields(1)%units)

    ! unit conversions needed for this field to be in kg kg-1 dry?
    select case(units_str)
      case('kg/kg', 'mmr')
        unit_kind = 1
      case('mol/mol', 'mole/mole', 'vmr', 'fraction')
        unit_kind = 2
      case('molec/cm3', '/cm3', 'molecules/cm3', 'cm^-3', 'cm**-3')
        unit_kind = 3
      case default
        errflg = 1
        errmsg = 'prescribed_ozone_run: unit' // units_str //' are not recognized'
        return
    end select

    ! Convert to kg kg-1 (dry) into the constituent array, and to mol mol-1
    ! (dry) for the diagnostic output, on the device from tracer_data's field.
    !$acc data copyin(t, pmiddry) copy(constituents) create(ozone_vmr)
    call convert_ozone(ncol, pver, size(tracer_data_fields(1)%data, 1), unit_kind, &
                       mwdry, boltz, tracer_data_fields(1)%data, t, pmiddry, &
                       id_o3, constituents, ozone_vmr)

    !$acc data present(ozone_vmr)
    call history_out_field('ozone', ozone_vmr)
    !$acc end data
    !$acc end data

  end subroutine prescribed_ozone_run

  !> Converts the interpolated ozone field to kg kg-1 (dry) into the
  !> constituent array and to mol mol-1 (dry) for the diagnostic. Explicit-shape
  !> dummies: the field is a derived-type component in the caller, used here as
  !> a plain (device-resident) array.
  subroutine convert_ozone(ncol, pver, ldf, unit_kind, mwdry, boltz, fld, t, pmiddry, &
                           id_o3, constituents, ozone_vmr)
    integer,         intent(in)    :: ncol, pver, ldf, unit_kind, id_o3
    real(kind_phys), intent(in)    :: mwdry, boltz
    real(kind_phys), intent(in)    :: fld(ldf, pver)         ! from tracer_data, file units
    real(kind_phys), intent(in)    :: t(:,:), pmiddry(:,:)
    real(kind_phys), intent(inout) :: constituents(:,:,:)
    real(kind_phys), intent(out)   :: ozone_vmr(ncol, pver)

    ! conversion factor to mass mixing ratio (kg kg-1 dry), per point
    real(kind_phys) :: to_mmr
    ! converted ozone at one point
    real(kind_phys) :: o3
    integer :: i, k

    !$acc parallel loop gang vector collapse(2) private(to_mmr, o3) &
    !$acc   present(fld, ozone_vmr, t, pmiddry, constituents)
    do k = 1, pver
      do i = 1, ncol
        select case (unit_kind)
        case (1)
          to_mmr = 1._kind_phys
        case (2)
          to_mmr = ozone_mw/mwdry
        case default
          to_mmr = (ozone_mw*1e6_kind_phys*boltz*t(i,k))/&
                   (mwdry*pmiddry(i,k))
        end select
        o3 = to_mmr * fld(i,k)
        constituents(i, k, id_o3) = o3
        ozone_vmr(i,k) = o3*(mwdry/ozone_mw)
      end do
    end do
  end subroutine convert_ozone

end module prescribed_ozone
