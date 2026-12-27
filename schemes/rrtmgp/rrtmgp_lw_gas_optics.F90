!> \file rrtmgp_lw_gas_optics.F90
!!

!> This module contains a run routine to compute gas optics during the radiation subcycle
module rrtmgp_lw_gas_optics

  implicit none
  private

  public :: rrtmgp_lw_gas_optics_init
  public :: rrtmgp_lw_gas_optics_run

contains

!> \section arg_table_rrtmgp_lw_gas_optics_init Argument Table
!! \htmlinclude rrtmgp_lw_gas_optics_init.html
!!
  subroutine rrtmgp_lw_gas_optics_init(lw_filename, available_gases, kdist, &
                  errmsg, errflg)
    use ccpp_kinds,              only: kind_phys
    use ccpp_gas_optics_rrtmgp,  only: ty_gas_optics_rrtmgp_ccpp
    use ccpp_gas_concentrations, only: ty_gas_concs_ccpp
    use radiation_tools,         only: check_error_msg
    use ccpp_io_reader,          only: abstract_netcdf_reader_t, create_netcdf_reader_t
    use mo_rte_kind,             only: wl

    ! Inputs
    character(len=*),                    intent(in) :: lw_filename                        ! Full path to RRTMGP longwave coefficients file
    class(ty_gas_concs_ccpp),            intent(in) :: available_gases                    ! Gas concentrations object
 
    ! Outputs
    class(ty_gas_optics_rrtmgp_ccpp),    intent(out) :: kdist                             ! RRTMGP gas optics object
    character(len=*),                    intent(out) :: errmsg                            ! CCPP error message
    integer,                             intent(out) :: errflg                           ! CCPP error code

    ! Local variables
    class(abstract_netcdf_reader_t),     pointer     :: file_reader
    character(len=:),  dimension(:),     allocatable :: gas_names                          ! Names of absorbing gases
    character(len=:),  dimension(:),     allocatable :: gas_minor                          ! Name of absorbing minor gas
    character(len=:),  dimension(:),     allocatable :: identifier_minor                   ! Unique string identifying minor gas
    character(len=:),  dimension(:),     allocatable :: minor_gases_lower                  ! Names of minor absorbing gases in lower atmosphere
    character(len=:),  dimension(:),     allocatable :: minor_gases_upper                  ! Names of minor absorbing gases in upper atmosphere
    character(len=:),  dimension(:),     allocatable :: scaling_gas_lower                  ! Absorption also depends on the concentration of this gas in the lower atmosphere
    character(len=:),  dimension(:),     allocatable :: scaling_gas_upper                  ! Absorption also depends on the concentration of this gas in the upper atmosphere
    integer,        dimension(:,:,:),    allocatable :: key_species                        ! Key species pair for each band
    integer,        dimension(:,:),      allocatable :: band2gpt                           ! Array for converting shortwave band limits to g-points
    integer,        dimension(:,:),      allocatable :: minor_limits_gpt_lower             ! Beginning and ending gpoint for each minor interval in lower atmosphere
    integer,        dimension(:,:),      allocatable :: minor_limits_gpt_upper             ! Beginning and ending gpoint for each minor interval in upper atmosphere
    integer,        dimension(:),        allocatable :: kminor_start_lower                 ! Starting index in the [1,nContributors] vector for a contributor given by "minor_gases_lower"
    integer,        dimension(:),        allocatable :: kminor_start_upper                 ! Starting index in the [1,nContributors] vector for a contributor given by "minor_gases_upper"
    logical(wl),     dimension(:),       allocatable :: minor_scales_with_density_lower    ! Density scaling is applied to minor absorption coefficients in the lower atmosphere
    logical(wl),     dimension(:),       allocatable :: scale_by_complement_lower          ! Absorption is scaled by concentration of scaling_gas (F) or its complement (T) in the lower atmosphere
    logical(wl),     dimension(:),       allocatable :: minor_scales_with_density_upper    ! Density scaling is applied to minor absorption coefficients in the upper atmosphere
    logical(wl),     dimension(:),       allocatable :: scale_by_complement_upper          ! Absorption is scaled by concentration of scaling_gas (F) or its complement (T) in the upper atmosphere
    real(kind_phys), dimension(:,:,:,:), allocatable :: kmajor                      ! Stored absorption coefficients due to major absorbing gases
    real(kind_phys), dimension(:,:,:,:), allocatable :: planck_frac                 ! Fraction of band-integrated Planck energy associated with each g-point
    real(kind_phys), dimension(:,:,:),   allocatable :: kminor_lower                  ! Transformed from [nTemp x nEta x nGpt x nAbsorbers] array to [nTemp x nEta x nContributors] array
    real(kind_phys), dimension(:,:,:),   allocatable :: kminor_upper                  ! Transformed from [nTemp x nEta x nGpt x nAbsorbers] array to [nTemp x nEta x nContributors] array
    real(kind_phys), dimension(:,:,:),   allocatable :: vmr_ref                       ! Volume mixing ratios for reference atmosphere
    real(kind_phys), dimension(:,:),     allocatable :: band_lims_wavenum             ! Beginning and ending wavenumber for each band [cm-1]
    real(kind_phys), dimension(:,:),     allocatable :: totplnk                       ! Integrated Planck function by band
    real(kind_phys), dimension(:,:),     allocatable :: optimal_angle_fit             ! Coefficients for linear fit used in longwave optimal angle RT calculation
    real(kind_phys), dimension(:),       allocatable :: press_ref                     ! Pressures for reference atmosphere [Pa]
    real(kind_phys), dimension(:),       allocatable :: temp_ref                      ! Temperatures for reference atmosphere [K]
    real(kind_phys),                     allocatable :: press_ref_trop                ! Reference pressure separating the lower and upper atmosphere [Pa]
    real(kind_phys),                     allocatable :: temp_ref_p                    ! Standard spectroscopic reference pressure [Pa]
    real(kind_phys),                     allocatable :: temp_ref_t                    ! Standard spectroscopic reference temperature [K]
    real(kind_phys), dimension(:,:,:),   allocatable :: rayl_lower                    ! Stored coefficients due to rayleigh scattering contribution in lower part of atmosphere
    real(kind_phys), dimension(:,:,:),   allocatable :: rayl_upper                    ! Stored coefficients due to rayleigh scattering contribution in upper part of atmosphere
    integer,             dimension(:),   allocatable :: int2log                       ! use this to convert integer-to-logical.
    real(kind_phys), dimension(:,:,:), allocatable   :: rayl_lower_allocatable
    real(kind_phys), dimension(:,:,:), allocatable   :: rayl_upper_allocatable
    integer,                           parameter     :: missing_variable_error_code = 3
    character(len=256)                               :: alloc_errmsg
    integer                                          :: idx

    ! Initialize error variables
    errmsg = ''
    errflg = 0

    file_reader => create_netcdf_reader_t()

    ! Open the longwave coefficients file
    call file_reader%open_file(lw_filename, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if

    ! Read the coefficients from the file
    call file_reader%get_var('gas_names', gas_names, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('key_species', key_species, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('bnd_limits_gpt', band2gpt, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('bnd_limits_wavenumber', band_lims_wavenum, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('press_ref', press_ref, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('press_ref_trop', press_ref_trop, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('temp_ref', temp_ref, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('absorption_coefficient_ref_T', temp_ref_t, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('absorption_coefficient_ref_P', temp_ref_p, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('vmr_ref', vmr_ref, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('kmajor', kmajor, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('kminor_lower', kminor_lower, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('kminor_upper', kminor_upper, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('totplnk', totplnk, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('plank_fraction', planck_frac, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('optimal_angle_fit', optimal_angle_fit, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('rayl_lower', rayl_lower, errmsg, errflg)
    ! OK if variable is not on file
    if (errflg /= 0 .and. errflg /= missing_variable_error_code) then
       return
    end if
    if (errflg /= missing_variable_error_code) then
       allocate(rayl_lower_allocatable(size(rayl_lower,1), size(rayl_lower,2), size(rayl_lower,3)))
       rayl_lower_allocatable = rayl_lower
    end if
    call file_reader%get_var('rayl_upper', rayl_upper, errmsg, errflg)
    ! OK if variable is not on file
    if (errflg /= 0 .and. errflg /= missing_variable_error_code) then
       return
    end if
    if (errflg /= missing_variable_error_code) then
       allocate(rayl_upper_allocatable(size(rayl_upper,1), size(rayl_upper,2), size(rayl_upper,3)))
       rayl_upper_allocatable = rayl_upper
    end if
    call file_reader%get_var('gas_minor', gas_minor, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('identifier_minor', identifier_minor, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('minor_gases_lower', minor_gases_lower, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('minor_gases_upper', minor_gases_upper, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('minor_limits_gpt_lower', minor_limits_gpt_lower, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('minor_limits_gpt_upper', minor_limits_gpt_upper, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('minor_scales_with_density_lower', int2log, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    allocate(minor_scales_with_density_lower(size(int2log)), stat=errflg, errmsg=alloc_errmsg)
    if (errflg /= 0) then
       write(errmsg, '(a,a)') 'Error allocating "minor_scales_with_density_lower" - message: ', alloc_errmsg
       return
    end if
    do idx = 1, size(int2log)
       if (int2log(idx) == 0) then
           minor_scales_with_density_lower(idx) = .false.
       else
           minor_scales_with_density_lower(idx) = .true.
       end if
    end do
    deallocate(int2log)
    call file_reader%get_var('scale_by_complement_lower', int2log, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    allocate(scale_by_complement_lower(size(int2log)), stat=errflg, errmsg=alloc_errmsg)
    if (errflg /= 0) then
       write(errmsg, '(a,a)') 'Error allocating "scale_by_complement_lower" - message: ', alloc_errmsg
       return
    end if
    do idx = 1, size(int2log)
       if (int2log(idx) == 0) then
           scale_by_complement_lower(idx) = .false.
       else
           scale_by_complement_lower(idx) = .true.
       end if
    end do
    deallocate(int2log)
    call file_reader%get_var('minor_scales_with_density_upper', int2log, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    allocate(minor_scales_with_density_upper(size(int2log)), stat=errflg, errmsg=alloc_errmsg)
    if (errflg /= 0) then
       write(errmsg, '(a,a)') 'Error allocating "minor_scales_with_density_upper" - message: ', alloc_errmsg
       return
    end if
    do idx = 1, size(int2log)
       if (int2log(idx) == 0) then
           minor_scales_with_density_upper(idx) = .false.
       else
           minor_scales_with_density_upper(idx) = .true.
       end if
    end do
    deallocate(int2log)
    call file_reader%get_var('scale_by_complement_upper', int2log, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    allocate(scale_by_complement_upper(size(int2log)), stat=errflg, errmsg=alloc_errmsg)
    if (errflg /= 0) then
       write(errmsg, '(a,a)') 'Error allocating "scale_by_complement_upper" - message: ', alloc_errmsg
       return
    end if
    do idx = 1, size(int2log)
       if (int2log(idx) == 0) then
           scale_by_complement_upper(idx) = .false.
       else
           scale_by_complement_upper(idx) = .true.
       end if
    end do
    deallocate(int2log)
    call file_reader%get_var('scaling_gas_lower', scaling_gas_lower, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('scaling_gas_upper', scaling_gas_upper, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('kminor_start_lower', kminor_start_lower, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('kminor_start_upper', kminor_start_upper, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if

    ! Close the longwave coefficients file
    call file_reader%close_file(errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    deallocate(file_reader)
    nullify(file_reader)

    ! Initialize the gas optics object with data.
    errmsg = kdist%gas_props%load( &
         available_gases%gas_concs, gas_names, key_species,    &
         band2gpt, band_lims_wavenum,                          &
         press_ref, press_ref_trop, temp_ref,                  &
         temp_ref_p, temp_ref_t, vmr_ref,                      &
         kmajor, kminor_lower, kminor_upper,                   &
         gas_minor, identifier_minor,                          &
         minor_gases_lower, minor_gases_upper,                 &
         minor_limits_gpt_lower, minor_limits_gpt_upper,       &
         minor_scales_with_density_lower,                      &
         minor_scales_with_density_upper,                      &
         scaling_gas_lower, scaling_gas_upper,                 &
         scale_by_complement_lower, scale_by_complement_upper, &
         kminor_start_lower, kminor_start_upper,               &
         totplnk, planck_frac, rayl_lower_allocatable, rayl_upper_allocatable,         &
         optimal_angle_fit)

    call check_error_msg('rrtmgp_lw_gas_optics_init_load', errmsg)
    if (len_trim(errmsg) > 0) then
       errflg = 1
       return
    end if

  end subroutine rrtmgp_lw_gas_optics_init

!> \section arg_table_rrtmgp_lw_gas_optics_run Argument Table
!! \htmlinclude rrtmgp_lw_gas_optics_run.html
!!
  subroutine rrtmgp_lw_gas_optics_run(dolw, ncol, p_lay, p_lev, t_lay, tsfg, &
             gas_concs, lw_optical_props_clrsky, sources, t_lev, include_interface_temp, lw_gas_props,    &
             errmsg, errflg)
   use ccpp_kinds,              only: kind_phys
   use ccpp_gas_optics_rrtmgp,  only: ty_gas_optics_rrtmgp_ccpp
   use ccpp_gas_concentrations, only: ty_gas_concs_ccpp
   use ccpp_optical_props,      only: ty_optical_props_1scl_ccpp
   use ccpp_source_functions,   only: ty_source_func_lw_ccpp
   use radiation_tools,         only: check_error_msg
   ! Inputs
   logical,                           intent(in) :: dolw                        !< Flag for whether to perform longwave calculation
   logical,                           intent(in) :: include_interface_temp      !< Flag for whether to include interface temperature in calculation
   integer,                           intent(in) :: ncol                        !< Total number of columns
   real(kind_phys), dimension(:,:),   intent(in) :: p_lay                       !< Air pressure at midpoints [Pa]
   real(kind_phys), dimension(:,:),   intent(in) :: p_lev                       !< Air pressure at interfaces [Pa]
   real(kind_phys), dimension(:,:),   intent(in) :: t_lay                       !< Air temperature at midpoints [K]
   real(kind_phys), dimension(:),     intent(in) :: tsfg                        !< Surface skin temperature [K]
   real(kind_phys), dimension(:,:),   intent(in) :: t_lev                       !< Air temperature at interfaces [K]
   type(ty_gas_concs_ccpp),           intent(in) :: gas_concs                   !< RRTMGP gas concentrations object

   ! Outputs
   type(ty_optical_props_1scl_ccpp),  intent(inout) :: lw_optical_props_clrsky  !< Clearsky optical properties
   type(ty_gas_optics_rrtmgp_ccpp),   intent(inout) :: lw_gas_props             !< RRTMGP gas optics object
   type(ty_source_func_lw_ccpp),      intent(inout) :: sources                  !< Longwave sources object
   character(len=*),                  intent(out)   :: errmsg
   integer,                           intent(out)   :: errflg

   ! Local variables
   ! Contiguous copies of the column inputs. The dummies may be a block of
   ! columns of a larger array (x(its:ite,:), not contiguous), and RRTMGP's
   ! gas optics passes p_lay, p_lev, t_lay and t_lev on to explicit-shape
   ! dummies (source() in mo_gas_optics_rrtmgp, interpolation,
   ! compute_tau_absorption and compute_Planck_source in the kernels). There a
   ! non-contiguous actual becomes a host temporary: absent on the device, or
   ! stale there when the data lives on the device. tsfg is 1-D, so its
   ! column block is contiguous already.
   real(kind_phys), allocatable :: p_lay_c(:,:), p_lev_c(:,:), t_lay_c(:,:)
   real(kind_phys), allocatable :: t_lev_c(:,:)
   integer :: icol, ilay, nlay, nlev

   ! Set error variables
   errmsg = ''
   errflg = 0

   if (.not. dolw) then
      return
   end if

   nlay = size(p_lay, 2)
   nlev = size(p_lev, 2)
   allocate(p_lay_c(ncol, nlay), p_lev_c(ncol, nlev), t_lay_c(ncol, nlay))

   !$acc data copyin(lw_gas_props%gas_props, p_lay, p_lev, t_lay,  &
   !$acc             tsfg, gas_concs%gas_concs)  &
   !$acc        copy(sources%sources, sources%sources%lay_source,                  &
   !$acc             sources%sources%sfc_source,                  &
   !$acc             sources%sources%lev_source,                  &
   !$acc             sources%sources%sfc_source_jac)              &
   !$acc      create(p_lay_c, p_lev_c, t_lay_c)

   ! The copies are made where the inputs live (rrtmgp_inputs writes p_lay,
   ! p_lev and t_lay on the device); a copy changes no values.
   !$acc parallel loop gang vector collapse(2) default(present)
   do ilay = 1, nlay
      do icol = 1, ncol
         p_lay_c(icol,ilay) = p_lay(icol,ilay)
         t_lay_c(icol,ilay) = t_lay(icol,ilay)
      end do
   end do
   !$acc parallel loop gang vector collapse(2) default(present)
   do ilay = 1, nlev
      do icol = 1, ncol
         p_lev_c(icol,ilay) = p_lev(icol,ilay)
      end do
   end do

   if (include_interface_temp) then
      ! t_lev is host data (rrtmgp_variables_init sets it on the host; no
      ! scheme uses it on the device), so its contiguous copy is made on the
      ! host; RRTMGP copies that in.
      allocate(t_lev_c(ncol, size(t_lev, 2)))
      t_lev_c(:,:) = t_lev(1:ncol,:)
      errmsg = lw_gas_props%gas_props%gas_optics(&
            p_lay_c,                               & ! IN  - Pressure @ layer-centers (Pa)
            p_lev_c,                               & ! IN  - Pressure @ layer-interfaces (Pa)
            t_lay_c,                               & ! IN  - Temperature @ layer-centers (K)
            tsfg,                                  & ! IN  - Skin-temperature (K)
            gas_concs%gas_concs,                   & ! IN  - RRTMGP DDT: trace gas volume mixing-ratios
            lw_optical_props_clrsky%optical_props, & ! OUT - RRTMGP DDT: longwave optical properties
            sources%sources,                       & ! OUT - RRTMGP DDT: source functions
            tlev=t_lev_c)                            ! IN  - Temperature @ layer-interfaces (K) (optional)
      call check_error_msg('rrtmgp_lw_main_gas_optics', errmsg)
      if (len_trim(errmsg) /= 0) then
         errflg = 1
      end if
      deallocate(t_lev_c)
   else
      errmsg = lw_gas_props%gas_props%gas_optics(&
            p_lay_c,                               & ! IN  - Pressure @ layer-centers (Pa)
            p_lev_c,                               & ! IN  - Pressure @ layer-interfaces (Pa)
            t_lay_c,                               & ! IN  - Temperature @ layer-centers (K)
            tsfg,                                  & ! IN  - Skin-temperature (K)
            gas_concs%gas_concs,                   & ! IN  - RRTMGP DDT: trace gas volumne mixing-ratios
            lw_optical_props_clrsky%optical_props, & ! OUT - RRTMGP DDT: longwave optical properties
            sources%sources)                         ! OUT - RRTMGP DDT: source functions
      call check_error_msg('rrtmgp_lw_main_gas_optics', errmsg)
      if (len_trim(errmsg) /= 0) then
         errflg = 1
      end if
   end if
   !$acc end data
   deallocate(p_lay_c, p_lev_c, t_lay_c)

  end subroutine rrtmgp_lw_gas_optics_run

end module rrtmgp_lw_gas_optics
