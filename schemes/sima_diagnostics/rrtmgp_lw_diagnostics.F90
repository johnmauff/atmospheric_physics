module rrtmgp_lw_diagnostics
   use ccpp_kinds, only:  kind_phys

   implicit none
   private

   public :: rrtmgp_lw_diagnostics_init ! init routine
   public :: rrtmgp_lw_diagnostics_run  ! main routine

   integer, parameter :: N_DIAG=10
   character(len=4) :: diag(0:N_DIAG) =(/'    ','_d1 ','_d2 ','_d3 ','_d4 ','_d5 ',&
                                      '_d6 ','_d7 ','_d8 ','_d9 ','_d10'/)

CONTAINS

   !> \section arg_table_rrtmgp_lw_diagnostics_init  Argument Table
   !! \htmlinclude rrtmgp_lw_diagnostics_init.html
   subroutine rrtmgp_lw_diagnostics_init(num_diag_subcycles, active_calls, errmsg, errflg)
      use cam_history,         only: history_add_field
      use cam_history_support, only: horiz_only

      integer,             intent(in) :: num_diag_subcycles  ! Number of diagnostic subcycles
      logical,             intent(in) :: active_calls(:)     ! Logical array of flags for whether a specified subcycle is active

      character(len=512), intent(out) :: errmsg
      integer,            intent(out) :: errflg

      ! Local variables:
      integer :: icall

      errmsg = ''
      errflg = 0

      ! Loop over number of diagnostics subcycles
      !  and add the relevant fields for each cycle if it's active
      do icall = 1, num_diag_subcycles
         if (active_calls(icall)) then
            call history_add_field('QRL'//diag(icall-1),     'Longwave heating rate',                            'lev',      'avg',  'K s-1')
            call history_add_field('QRLC'//diag(icall-1),    'Clearsky longwave heating rate',                   'lev',      'avg',  'K s-1')
            call history_add_field('FLNT'//diag(icall-1),    'Net longwave flux at top of model',                horiz_only, 'avg',  'W m-2')
            call history_add_field('FLNTC'//diag(icall-1),   'Clearky net longwave flux at top of model',        horiz_only, 'avg',  'W m-2')
            call history_add_field('FLUT'//diag(icall-1),    'Upwelling longwave flux at top of model',          horiz_only, 'avg',  'W m-2')
            call history_add_field('FLUTC'//diag(icall-1),   'Clearsky upwelling longwave flux at top of model', horiz_only, 'avg',  'W m-2')
            call history_add_field('LWCF'//diag(icall-1),    'Longwave cloud forcing',                           horiz_only, 'avg',  'W m-2')
            call history_add_field('FLN200'//diag(icall-1),  'Net longwave flux at 200 mb',                      horiz_only, 'avg',  'W m-2')
            call history_add_field('FLN200C'//diag(icall-1), 'Clearsky net longwave flux at 200 mb',             horiz_only, 'avg',  'W m-2')
            call history_add_field('FLNR'//diag(icall-1),    'Net longwave flux at tropopause',                  horiz_only, 'avg',  'W m-2')
            call history_add_field('FLNS'//diag(icall-1),    'Net longwave flux at surface',                     horiz_only, 'avg',  'W m-2')
            call history_add_field('FLNSC'//diag(icall-1),   'Clearsky net longwave flux at surface',            horiz_only, 'avg',  'W m-2')
            call history_add_field('FLDS'//diag(icall-1),    'Downwelling longwave flux at surface',             horiz_only, 'avg',  'W m-2')
            call history_add_field('FLDSC'//diag(icall-1),   'Clearky Downwelling longwave flux at surface',     horiz_only, 'avg',  'W m-2')

            ! Fluxes on CAM grid
            call history_add_field('FUL'//diag(icall-1),     'Longwave upward flux',                             'ilev',     'inst', 'W m-2')
            call history_add_field('FDL'//diag(icall-1),     'Longwave downward flux',                           'ilev',     'inst', 'W m-2')
            call history_add_field('FULC'//diag(icall-1),    'Longwave clear-sky upward flux',                   'ilev',     'inst', 'W m-2')
            call history_add_field('FDLC'//diag(icall-1),    'Longwave clear-sky downward flux',                 'ilev',     'inst', 'W m-2')
         end if
      end do

   end subroutine rrtmgp_lw_diagnostics_init

   !> \section arg_table_rrtmgp_lw_diagnostics_run  Argument Table
   !! \htmlinclude rrtmgp_lw_diagnostics_run.html
   subroutine rrtmgp_lw_diagnostics_run(num_diag_subcycles, icall, active_calls, flw, flwc, rpdel, ncol, &
                  nlay, pver, pverp, pint, gravit, cpair, p_trop, fnl, fcnl, qrl, qrlc, ktopcam, ktoprad, &
                  write_output, dolw, errmsg, errflg)

      use cam_history,        only: history_out_field
      use ccpp_fluxes,        only: ty_fluxes_broadband_ccpp
      use ccpp_fluxes_byband, only: ty_fluxes_byband_ccpp
      use atmos_phys_interp_utils, only: vertinterp_column
      !------------------------------------------------
      !   Input / output parameters
      !------------------------------------------------
      integer,                        intent(in) :: num_diag_subcycles  ! Number of diagnostics subcycles
      integer,                        intent(in) :: icall               ! Current diagnostic subcycle
      integer,                        intent(in) :: ncol                ! Number of horizontal points
      integer,                        intent(in) :: nlay                ! Number of vertical layers used in radiation calcluation
      integer,                        intent(in) :: pver                ! Number of vertical layers
      integer,                        intent(in) :: pverp               ! Number of vertical layer interfaces
      integer,                        intent(in) :: ktopcam             ! Index in CAM arrays of top level (layer or interface) at which RRTMGP is active
      integer,                        intent(in) :: ktoprad             ! Index in RRTMGP array corresponding to top layer or interface of CAM arrays
      logical,                        intent(in) :: active_calls(:)     ! Logical array of flags for whether a specified subcycle is active
      logical,                        intent(in) :: write_output        ! Flag to write output for radiation
      logical,                        intent(in) :: dolw                ! Flag for whether longwave radiation was calculated this timestep
      real(kind_phys),                intent(in) :: gravit              ! Standard gravitiational acceleration
      real(kind_phys),                intent(in) :: cpair
      real(kind_phys),                intent(in) :: pint(:,:)           ! Air pressure at layer interfaces [Pa]
      real(kind_phys),                intent(in) :: p_trop(:)           ! Tropopause air pressure [Pa]
      real(kind_phys),                intent(in) :: rpdel(:,:)          ! Reciprocal of layer thickness [Pa-1]
      real(kind_phys),                intent(in) :: fnl(:,:)            ! Net allsky longwave flux [W m-2]
      real(kind_phys),                intent(in) :: fcnl(:,:)           ! Net clearsky longwave flux [W m-2]
      real(kind_phys),                intent(in) :: qrl(:,:)            ! Heating rate (longwave, all-sky) [J kg-1 s-1]
      real(kind_phys),                intent(in) :: qrlc(:,:)           ! Heating rate (longwave, clear-sky) [J kg-2 s-1]
      type(ty_fluxes_byband_ccpp),    intent(in) :: flw                 ! Longwave all-sky flux object
      type(ty_fluxes_broadband_ccpp), intent(in) :: flwc                ! Longwave clear-sky flux object
      
      ! CCPP error handling variables
      character(len=512), intent(out) :: errmsg
      integer,            intent(out) :: errflg

      ! Local variables
      integer :: diag_index, i, k, nbad
      logical :: ok200, ok200c, okr
      real(kind_phys) :: fln200(ncol)
      real(kind_phys) :: fln200c(ncol)
      real(kind_phys) :: flnr(ncol)
      real(kind_phys) :: lwcf(ncol)
      real(kind_phys) :: qrl_cp(size(qrl,1), size(qrl,2))   ! qrl/cpair
      real(kind_phys) :: qrlc_cp(size(qrlc,1), size(qrlc,2)) ! qrlc/cpair

      errmsg = ''
      errflg = 0

      ! Diagnostic indices are reversed
      diag_index = num_diag_subcycles - icall

      ! Don't do anything if this subcycle is inactive,
      !  we're not configured to write radiation output, or
      !  radiation was not run this timestep.
      !
      ! The flux objects are zeroed on non-radiation timesteps so they should not be
      ! written to accumulated history fields on non-radiation timesteps.
      if ((.not. dolw) .or. (.not. active_calls(diag_index+1)) .or. (.not. write_output)) then
         return
      end if

      ! Everything below runs on the device: the inputs are device data, the
      ! flux object arrays too (rrtmgp_pre), and every field goes to the
      ! history buffer as a device array (a local created here, a contiguous
      ! section of an input, or a flux array section). The flux arrays are
      ! only read through plain-array dummies (difference_at_level), not as
      ! components in a kernel (nvfortran "partially present").
      ! The outer copyin makes the inputs present for any cap (it copies only
      ! when the caller keeps them on the host); the inner present tells the
      ! cap generator they are device data, as this scheme also uses them
      ! outside the region.
      !$acc data copyin(pint, p_trop, fnl, fcnl, qrl, qrlc)
      !$acc data present(pint, p_trop, fnl, fcnl, qrl, qrlc) &
      !$acc      create(qrl_cp, qrlc_cp, lwcf, fln200, fln200c, flnr)

      !$acc parallel loop async collapse(2)
      do k = 1, size(qrl, 2)
         do i = 1, size(qrl, 1)
            qrl_cp(i,k) = qrl(i,k)/cpair
            qrlc_cp(i,k) = qrlc(i,k)/cpair
         end do
      end do

      !$acc wait  ! the helper's kernels are synchronous
      call difference_at_level(flwc%fluxes%flux_up, flw%fluxes%flux_up, ktoprad, lwcf)

      ! FLN200 and FLNR (vertinterp, default method, one column at a time)
      nbad = 0
      !$acc wait
      !$acc parallel loop reduction(+:nbad)
      do i = 1, ncol
         call vertinterp_column(i, pverp, pint, 20000._kind_phys, fnl,  fln200(i),  ok200)
         call vertinterp_column(i, pverp, pint, 20000._kind_phys, fcnl, fln200c(i), ok200c)
         call vertinterp_column(i, pverp, pint, p_trop(i),        fnl,  flnr(i),    okr)
         if (.not. (ok200 .and. ok200c .and. okr)) nbad = nbad + 1
      end do

      if (nbad == 0) then
         ! History out field calls
         call history_out_field('QRL'//diag(diag_index),     qrl_cp)
         call history_out_field('QRLC'//diag(diag_index),    qrlc_cp)

         call history_out_field('FLNT'//diag(diag_index),    fnl(:,ktopcam))
         call history_out_field('FLNTC'//diag(diag_index),   fcnl(:,ktopcam))

         call history_out_field('FLUT'//diag(diag_index),    flw%fluxes%flux_up(:, ktoprad))
         call history_out_field('FLUTC'//diag(diag_index),   flwc%fluxes%flux_up(:, ktoprad))

         call history_out_field('LWCF'//diag(diag_index),    lwcf)

         call history_out_field('FLN200'//diag(diag_index),  fln200)
         call history_out_field('FLN200C'//diag(diag_index), fln200c)

         call history_out_field('FLNR'//diag(diag_index),    flnr)

         call history_out_field('FLNS'//diag(diag_index),    fnl(:,pverp))
         call history_out_field('FLNSC'//diag(diag_index),   fcnl(:,pverp))

         call history_out_field('FLDS'//diag(diag_index),    flw%fluxes%flux_dn(:, nlay+1))
         call history_out_field('FLDSC'//diag(diag_index),   flwc%fluxes%flux_dn(:, nlay+1))

         call history_out_field('FDL'//diag(diag_index),     flw%fluxes%flux_dn( :, ktoprad:))
         call history_out_field('FDLC'//diag(diag_index),    flwc%fluxes%flux_dn(:, ktoprad:))
         call history_out_field('FUL'//diag(diag_index),     flw%fluxes%flux_up( :, ktoprad:))
         call history_out_field('FULC'//diag(diag_index),    flwc%fluxes%flux_up(:, ktoprad:))
      end if

      ! OpenACC: kernels on the async queue; history_out_field's accumulate follows them on it
      !$acc wait
      !$acc end data
      !$acc end data

      if (nbad > 0) then
         errmsg = 'VERTINTERP: output pressure not bracketed by the input levels'
         errflg = 1
      end if

   end subroutine rrtmgp_lw_diagnostics_run

   !=========================================================================================

   subroutine difference_at_level(flux_a, flux_b, ilev, diff)
      ! diff(:) = flux_a(:, ilev) - flux_b(:, ilev) on the device (all present)
      real(kind_phys), intent(in)  :: flux_a(:,:)
      real(kind_phys), intent(in)  :: flux_b(:,:)
      integer,         intent(in)  :: ilev
      real(kind_phys), intent(out) :: diff(:)

      integer :: i

      !$acc data present(flux_a, flux_b, diff)
      !$acc parallel loop
      do i = 1, size(diff)
         diff(i) = flux_a(i, ilev) - flux_b(i, ilev)
      end do
      !$acc end data

   end subroutine difference_at_level

end module rrtmgp_lw_diagnostics
