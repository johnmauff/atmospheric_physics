module rrtmgp_pre
 implicit none
 private

 public :: rrtmgp_pre_init
 public :: rrtmgp_pre_timestep_init
 public :: rrtmgp_pre_run
 public :: radiation_do_ccpp ! Public because it needs to be accessed elsewhere in CAM

CONTAINS

!> \section arg_table_rrtmgp_pre_init Argument Table
!! \htmlinclude rrtmgp_pre_init.html
!!
  subroutine rrtmgp_pre_init(nradgas, available_gases, gaslist, gaslist_lc, errmsg, errflg)
     use ccpp_gas_concentrations, only: ty_gas_concs_ccpp
     use atmos_phys_string_utils, only: to_lower
     integer,                    intent(in) :: nradgas          ! Number of radiatively active gases
     character(len=5),           intent(in) :: gaslist(:)       ! Radiatively active gas list
     type(ty_gas_concs_ccpp),   intent(out) :: available_gases  ! Gas concentrations object
     character(len=5),          intent(out) :: gaslist_lc(:)    ! Lowercase verison of radiatively active gas list
     character(len=*),          intent(out) :: errmsg
     integer,                   intent(out) :: errflg

     ! Local variables
     integer :: idx

     ! Set error variables
     errmsg = ''
     errflg = 0

     ! Create lowercase version of the gaslist for RRTMGP.  The ty_gas_concs_ccpp objects
     ! work with CAM's uppercase names, but other objects that get input from the gas
     ! concs objects don't work.
     do idx = 1, nradgas
        gaslist_lc(idx) = to_lower(gaslist(idx))
     end do

     errmsg = available_gases%init(gaslist_lc)
     if (len_trim(errmsg) /= 0) then
        errflg = 1
     end if

  end subroutine rrtmgp_pre_init

!> \section arg_table_rrtmgp_pre_timestep_init Argument Table
!! \htmlinclude rrtmgp_pre_timestep_init.html
!!
  subroutine rrtmgp_pre_timestep_init(nstep, dtime, iradsw, irad_always, trick_rrtmgp, &
                  nlay, pverp, pint, offset, ltrick_rrtmgp, errmsg, errflg)
     use ccpp_kinds, only: kind_phys
     integer,               intent(in)  :: nstep        ! Current timestep number
     real(kind_phys),       intent(in)  :: dtime        ! Timestep size
     integer,               intent(in)  :: iradsw       ! Freq. of shortwave radiation calc in time steps (positive) or hours (negative)
     integer,               intent(in)  :: irad_always  ! Number of time steps to execute radiation continuously
     logical,               intent(in)  :: trick_rrtmgp ! Namelist flag: trick RRTMGP levels where needed and possible
     integer,               intent(in)  :: nlay         ! Number of vertical layers used in radiation calculation
     integer,               intent(in)  :: pverp        ! Number of vertical interfaces
     real(kind_phys),       intent(in)  :: pint(:,:)    ! Air pressure at interfaces, all columns of the task [Pa]
     integer,               intent(out) :: offset       ! Offset for next SW radiation timestep
     logical,               intent(out) :: ltrick_rrtmgp ! Trick RRTMGP levels this timestep
     integer,               intent(out) :: errflg
     character(len=*),      intent(out) :: errmsg

     logical :: dosw_next
     integer :: nstepsw_next, idx
     real(kind_phys) :: pint_min1, pint_min2

     ! Set before any return: rrtmgp_inputs_run reads it on every radiation step.
     ltrick_rrtmgp = .false.

     ! Get timestep of next radiation calculation
     dosw_next = .false.
     nstepsw_next = nstep
     offset = 0
     do while (.not. dosw_next)
        nstepsw_next = nstepsw_next + 1
        offset = offset + dtime
        call radiation_do_ccpp('sw', nstepsw_next, iradsw, irad_always, dosw_next, errmsg, errflg)
        if (errflg /= 0) then
           return
        end if
     end do

     !------------------------------------------------------------------------------
     ! Whether it is necessary AND possible to 'trick' rrtmgp to violate its own
     ! validity limits by hacking its vertical grid (used by rrtmgp_inputs_run).
     ! Conditions:
     !   1) top CAM interface (k=1) is above 1 Pa
     !   2) next interface (k=2) is below 1 Pa
     !   3) RRTMGP is asked to active over ALL CAM layers
     !      (nlay=pverp, e.g., set by spec p_top_for_equil_rad=0.)
     !   4) dycore is NOT MPAS (namelist default of trick_rrtmgp)
     ! Decided once per timestep over all columns of the task, so the answer
     ! does not depend on how the radiation run phase is split into column
     ! blocks. Before column blocking it was the same reduction in
     ! rrtmgp_inputs_run over the run phase's columns, i.e. all columns of the
     ! task; pint is not changed between timestep_init and the radiation run
     ! phase (dme_adjust, its only scheme writer, is disabled in every suite).
     !------------------------------------------------------------------------------
     if (trick_rrtmgp .and. (nlay==pverp)) then
        ! minval(pint(:,1)) and minval(pint(:,2)), on the device (min is exact
        ! in any order)
        pint_min1 = huge(1._kind_phys)
        pint_min2 = huge(1._kind_phys)
        !$acc data copyin(pint)
        !$acc wait
        !$acc parallel loop default(present) reduction(min:pint_min1, pint_min2)
        do idx = 1, size(pint, 1)
           pint_min1 = min(pint_min1, pint(idx,1))
           pint_min2 = min(pint_min2, pint(idx,2))
        end do
        !$acc end data
        ! we can and need to trick rrtmgp
        ltrick_rrtmgp = (pint_min1 < 1._kind_phys) .and. (pint_min2 > 1._kind_phys)
     end if

  end subroutine rrtmgp_pre_timestep_init

!> \section arg_table_rrtmgp_pre_run Argument Table
!! \htmlinclude rrtmgp_pre_run.html
!!
  subroutine rrtmgp_pre_run(nstep, dtime, iradsw, iradlw, irad_always, ncol, &
                  coszrs, next_cday, nday, idxday, nnite, idxnite, nlay, nlwbands, nswbands, &
                  spectralflux, nextsw_cday, dosw, dolw, dosw_heat, dolw_heat, fsw,  &
                  fswc, flw, flwc, errmsg, errflg)
     use ccpp_kinds,              only: kind_phys
     use ccpp_fluxes,             only: ty_fluxes_broadband_ccpp
     use ccpp_fluxes_byband,      only: ty_fluxes_byband_ccpp
     ! Inputs
     real(kind_phys),                  intent(in) :: next_cday     ! The calendar day of the next timestep
     real(kind_phys),                  intent(in) :: dtime         ! Timestep size [s]
     integer,                          intent(in) :: nstep         ! Timestep number
     integer,                          intent(in) :: iradsw        ! Freq. of shortwave radiation calc in time steps (positive) or hours (negative)
     integer,                          intent(in) :: iradlw        ! Freq. of longwave radiation calc in time steps (positive) or hours (negative)
     integer,                          intent(in) :: irad_always   ! Number of time steps to execute radiation continuously
     integer,                          intent(in) :: ncol          ! Number of columns
     real(kind_phys),                  intent(in) :: coszrs(:)     ! Cosine solar zenith angle
     integer,                          intent(in) :: nlay          ! Number of vertical layers
     integer,                          intent(in) :: nlwbands      ! Number of longwave bands
     integer,                          intent(in) :: nswbands      ! Number of shortwave bands
     logical,                          intent(in) :: spectralflux  ! Flag to calculate fluxes (up and down) per band
     ! Outputs
     integer,                         intent(out) :: nday          ! Number of daylight columns
     integer,                         intent(out) :: nnite         ! Number of nighttime columns
     integer,                         intent(out) :: idxday(:)     ! Indices of daylight columns (1..ncol)
     integer,                         intent(out) :: idxnite(:)    ! Indices of nighttime columns (1..ncol)
     real(kind_phys),               intent(inout) :: nextsw_cday   ! The next calendar day during which calculation will be performed
     class(ty_fluxes_broadband_ccpp), intent(out) :: fswc          ! Clear-sky shortwave flux object
     class(ty_fluxes_byband_ccpp),    intent(out) :: fsw           ! All-sky shortwave flux object
     class(ty_fluxes_broadband_ccpp), intent(out) :: flwc          ! Clear-sky longwave flux object
     class(ty_fluxes_byband_ccpp),    intent(out) :: flw           ! All-sky longwave flux object
     logical,                         intent(out) :: dosw          ! Flag to do shortwave calculation
     logical,                         intent(out) :: dolw          ! Flag to do longwave calculation
     logical,                         intent(out) :: dosw_heat     ! Flag to calculate net shortwave heating
     logical,                         intent(out) :: dolw_heat     ! Flag to calculate net longwave heating
     character(len=*),                intent(out) :: errmsg
     integer,                         intent(out) :: errflg

     ! Local variables
     integer :: idx
     integer :: nday_loc, nnite_loc   ! counts, computed on the device
     ! column chunks of the device compaction: per-chunk counts, then offsets
     integer, parameter :: chunk = 128
     integer :: nchunk, ic, i0, i1, nd, nn, tmp
     integer, allocatable :: chunk_day(:), chunk_nite(:)

     ! Set error variables
     errflg = 0
     errmsg = ''

     ! Determine if we're going to do longwave and/or shortwave this timestep
     call radiation_do_ccpp('sw', nstep, iradsw, irad_always, dosw, errmsg, errflg)
     if (errflg /= 0) then
        return
     end if
     call radiation_do_ccpp('lw', nstep, iradlw, irad_always, dolw, errmsg, errflg)
     if (errflg /= 0) then
        return
     end if

     dosw_heat = (.not. dosw)
     dolw_heat = (.not. dolw)

     ! determine if next radiation time-step not equal to next time-step
     if (nstep >= 1) then
        if (next_cday /= nextsw_cday) nextsw_cday = -1._kind_phys
     end if

     ! Gather night/day column indices of the columns this call covers (one
     ! column block, or all columns of the task): indices 1..ncol into this
     ! call's columns, which every consumer indexes (horizontal_loop_extent
     ! arrays). nday then sizes the SW flux objects below and the daylight
     ! arrays the cap allocates after this call.
     ! OpenACC: the lists are in column order (running counts). On the device
     ! in three steps, the same lists as the host loop: (1) count the day and
     ! night columns of each chunk of columns, a thread per chunk; (2) turn the
     ! counts into each chunk's starting offsets (a sequential scan over the
     ! chunks); (3) each chunk's thread fills its part of the lists in column
     ! order. Only the two counts return to the host (host code sizes arrays
     ! with them); the lists stay on the device.
     nchunk = (ncol + chunk - 1) / chunk
     allocate(chunk_day(nchunk), chunk_nite(nchunk))
     !$acc data copyin(coszrs) copyout(idxday, idxnite) create(chunk_day, chunk_nite)
     !$acc parallel loop
     do idx = 1, size(idxday)
        idxday(idx) = 0
     end do
     !$acc parallel loop
     do idx = 1, size(idxnite)
        idxnite(idx) = 0
     end do
     !$acc parallel loop gang vector private(i0, i1, nd)
     do ic = 1, nchunk
        i0 = (ic - 1)*chunk + 1
        i1 = min(ic*chunk, ncol)
        nd = 0
        !$acc loop seq
        do idx = i0, i1
           if ( coszrs(idx) > 0.0_kind_phys ) nd = nd + 1
        end do
        chunk_day(ic) = nd
        chunk_nite(ic) = (i1 - i0 + 1) - nd
     end do
     !$acc serial copyout(nday_loc, nnite_loc)
     nd = 0
     nn = 0
     do ic = 1, nchunk
        tmp = chunk_day(ic)
        chunk_day(ic) = nd
        nd = nd + tmp
        tmp = chunk_nite(ic)
        chunk_nite(ic) = nn
        nn = nn + tmp
     end do
     nday_loc = nd
     nnite_loc = nn
     !$acc end serial
     !$acc parallel loop gang vector private(i0, i1, nd, nn)
     do ic = 1, nchunk
        i0 = (ic - 1)*chunk + 1
        i1 = min(ic*chunk, ncol)
        nd = chunk_day(ic)
        nn = chunk_nite(ic)
        !$acc loop seq
        do idx = i0, i1
           if ( coszrs(idx) > 0.0_kind_phys ) then
              nd = nd + 1
              idxday(nd) = idx
           else
              nn = nn + 1
              idxnite(nn) = idx
           end if
        end do
     end do
     !$acc end data
     deallocate(chunk_day, chunk_nite)
     nday = nday_loc
     nnite = nnite_loc

     ! Allocate the flux arrays and init to zero.
     ! A block can be all night (nday = 0): the zero-size SW flux arrays are
     ! not made device data (reset_broadband_components, reset_fluxes_byband).
     call initialize_rrtmgp_fluxes_byband(nday, nlay+1, nswbands, nswbands, spectralflux, fsw, errmsg, errflg, do_direct=.true.)
     if (errflg /= 0) then
        return
     end if
     call initialize_rrtmgp_fluxes_broadband(nday, nlay+1, nswbands, nswbands, spectralflux, fswc, errmsg, errflg, do_direct=.true.)
     if (errflg /= 0) then
        return
     end if
     call initialize_rrtmgp_fluxes_byband(ncol, nlay+1, nlwbands, nswbands, spectralflux, flw, errmsg, errflg)
     if (errflg /= 0) then
        return
     end if
     call initialize_rrtmgp_fluxes_broadband(ncol, nlay+1, nlwbands, nswbands, spectralflux, flwc, errmsg, errflg)
     if (errflg /= 0) then
        return
     end if

  end subroutine rrtmgp_pre_run

!================================================================================================

subroutine radiation_do_ccpp(op, nstep, irad, irad_always, radiation_do, errmsg, errflg)

   ! Return radiation_do set to .true. if the specified operation is done this timestep.

   character(len=*),  intent(in) :: op             ! name of operation
   integer,           intent(in) :: nstep
   integer,           intent(in) :: irad
   integer,           intent(in) :: irad_always
   integer,          intent(out) :: errflg
   character(len=*), intent(out) :: errmsg
   logical,          intent(out) :: radiation_do   ! return value

   !-----------------------------------------------------------------------

   ! Set error variables
   errflg = 0
   errmsg = ''

   select case (op)
      case ('sw') ! do a shortwave heating calc this timestep?
         radiation_do = nstep == 0  .or.  irad == 1                     &
                     .or. (mod(nstep-1,irad) == 0  .and.  nstep /= 1)   &
                     .or. nstep <= irad_always
      case ('lw') ! do a longwave heating calc this timestep?
         radiation_do = nstep == 0  .or.  irad == 1                     &
                     .or. (mod(nstep-1,irad) == 0  .and.  nstep /= 1)   &
                     .or. nstep <= irad_always
      case default
         errflg = 1
         errmsg = 'radiation_do_ccpp: unknown operation:'//op
   end select

end subroutine radiation_do_ccpp

!=========================================================================================

subroutine initialize_rrtmgp_fluxes_broadband(ncol, nlevels, nbands, nswbands, spectralflux, fluxes, errmsg, errflg, do_direct)
   use ccpp_fluxes,             only: ty_fluxes_broadband_ccpp

   ! Allocate flux arrays and set values to zero.

   ! Arguments
   integer,                    intent(in)    :: ncol, nlevels, nbands, nswbands
   logical,                    intent(in)    :: spectralflux
   class(ty_fluxes_broadband_ccpp), intent(inout) :: fluxes
   logical, optional,          intent(in)    :: do_direct
   character(len=*),           intent(out)   :: errmsg
   integer,                    intent(out)   :: errflg

   ! Local variables
   logical :: do_direct_local
   character(len=256) :: alloc_errmsg
   character(len=*), parameter :: sub = 'initialize_rrtmgp_fluxes'
   !----------------------------------------------------------------------------

   if (present(do_direct)) then
      do_direct_local = .true.
   else
      do_direct_local = .false.
   end if

   ! Broadband fluxes
   allocate(fluxes%fluxes%flux_up(ncol, nlevels), stat=errflg, errmsg=alloc_errmsg)
   if (errflg /= 0) then
      write(errmsg, '(a,a,a)') sub, ': ERROR: failed to allocate "fluxes%fluxes%flux_up". Message: ', &
              alloc_errmsg
      return
   end if
   allocate(fluxes%fluxes%flux_dn(ncol, nlevels), stat=errflg, errmsg=alloc_errmsg)
   if (errflg /= 0) then
      write(errmsg, '(a,a,a)') sub, ': ERROR: failed to allocate "fluxes%fluxes%flux_dn". Message: ', &
              alloc_errmsg
      return
   end if
   allocate(fluxes%fluxes%flux_net(ncol, nlevels), stat=errflg, errmsg=alloc_errmsg)
   if (errflg /= 0) then
      write(errmsg, '(a,a,a)') sub, ': ERROR: failed to allocate "fluxes%fluxes%flux_net". Message: ', &
              alloc_errmsg
      return
   end if
   if (do_direct_local) then
      allocate(fluxes%fluxes%flux_dn_dir(ncol, nlevels), stat=errflg, errmsg=alloc_errmsg)
      if (errflg /= 0) then
         write(errmsg, '(a,a,a)') sub, ': ERROR: failed to allocate "fluxes%fluxes%flux_dn_dir". Message: ', &
                 alloc_errmsg
         return
      end if
   end if

   ! Initialize
   call reset_fluxes_broadband(fluxes)

end subroutine initialize_rrtmgp_fluxes_broadband

!=========================================================================================

subroutine initialize_rrtmgp_fluxes_byband(ncol, nlevels, nbands, nswbands, spectralflux, fluxes, errmsg, errflg, do_direct)
   use ccpp_fluxes_byband,      only: ty_fluxes_byband_ccpp

   ! Allocate flux arrays and set values to zero.

   ! Arguments
   integer,                    intent(in)    :: ncol, nlevels, nbands, nswbands
   logical,                    intent(in)    :: spectralflux
   class(ty_fluxes_byband_ccpp), intent(inout) :: fluxes
   logical, optional,          intent(in)    :: do_direct
   character(len=*),           intent(out)   :: errmsg
   integer,                    intent(out)   :: errflg

   ! Local variables
   logical :: do_direct_local
   character(len=256) :: alloc_errmsg
   character(len=*), parameter :: sub = 'initialize_rrtmgp_fluxes_byband'
   !----------------------------------------------------------------------------

   if (present(do_direct)) then
      do_direct_local = .true.
   else
      do_direct_local = .false.
   end if

   ! Broadband fluxes
   allocate(fluxes%fluxes%flux_up(ncol, nlevels), stat=errflg, errmsg=alloc_errmsg)
   if (errflg /= 0) then
      write(errmsg, '(a,a,a)') sub, ': ERROR: failed to allocate "fluxes%fluxes%flux_up". Message: ', &
              alloc_errmsg
      return
   end if
   allocate(fluxes%fluxes%flux_dn(ncol, nlevels), stat=errflg, errmsg=alloc_errmsg)
   if (errflg /= 0) then
      write(errmsg, '(a,a,a)') sub, ': ERROR: failed to allocate "fluxes%fluxes%flux_dn". Message: ', &
              alloc_errmsg
      return
   end if
   allocate(fluxes%fluxes%flux_net(ncol, nlevels), stat=errflg, errmsg=alloc_errmsg)
   if (errflg /= 0) then
      write(errmsg, '(a,a,a)') sub, ': ERROR: failed to allocate "fluxes%fluxes%flux_net". Message: ', &
              alloc_errmsg
      return
   end if
   if (do_direct_local) then
      allocate(fluxes%fluxes%flux_dn_dir(ncol, nlevels), stat=errflg, errmsg=alloc_errmsg)
      if (errflg /= 0) then
         write(errmsg, '(a,a,a)') sub, ': ERROR: failed to allocate "fluxes%fluxes%flux_dn_dir". Message: ', &
                 alloc_errmsg
         return
      end if
   end if

   ! Fluxes by band always needed for SW.  Only allocate for LW
   ! when spectralflux is true.
   ! The only reader without spectralflux is rrtmgp_sw_calculate_fluxes
   ! (surface bnd_flux_dn and bnd_flux_dn_dir), so the up and net fluxes by
   ! band, which RTE computes only when allocated, are allocated only with
   ! spectralflux (per-band diagnostics).
   if (nbands == nswbands .or. spectralflux) then
      if (spectralflux) then
         allocate(fluxes%fluxes%bnd_flux_up(ncol, nlevels, nbands), stat=errflg, errmsg=alloc_errmsg)
         if (errflg /= 0) then
            write(errmsg, '(a,a,a)') sub, ': ERROR: failed to allocate "fluxes%fluxes%bnd_flux_up". Message: ', &
                   alloc_errmsg
            return
         end if
      end if
      allocate(fluxes%fluxes%bnd_flux_dn(ncol, nlevels, nbands), stat=errflg, errmsg=alloc_errmsg)
      if (errflg /= 0) then
         write(errmsg, '(a,a,a)') sub, ': ERROR: failed to allocate "fluxes%fluxes%bnd_flux_dn". Message: ', &
                 alloc_errmsg
         return
      end if
      if (spectralflux) then
         allocate(fluxes%fluxes%bnd_flux_net(ncol, nlevels, nbands), stat=errflg, errmsg=alloc_errmsg)
         if (errflg /= 0) then
            write(errmsg, '(a,a,a)') sub, ': ERROR: failed to allocate "fluxes%fluxes%bnd_flux_net". Message: ', &
                    alloc_errmsg
            return
         end if
      end if
      if (do_direct_local) then
         allocate(fluxes%fluxes%bnd_flux_dn_dir(ncol, nlevels, nbands), stat=errflg, errmsg=alloc_errmsg)
         if (errflg /= 0) then
            write(errmsg, '(a,a,a)') sub, ': ERROR: failed to allocate "fluxes%fluxes%bnd_flux_dn_dir". Message: ', &
                    alloc_errmsg
            return
         end if
      end if
   end if

   ! Initialize
   call reset_fluxes_byband(fluxes)

end subroutine initialize_rrtmgp_fluxes_byband

!=========================================================================================

subroutine reset_fluxes_broadband(fluxes)
   use ccpp_fluxes,             only: ty_fluxes_broadband_ccpp

   ! Reset flux arrays to zero.

   class(ty_fluxes_broadband_ccpp), intent(inout) :: fluxes
   !----------------------------------------------------------------------------

   call reset_broadband_components(fluxes%fluxes)

end subroutine reset_fluxes_broadband

!=========================================================================================

subroutine reset_broadband_components(fluxes)
   use mo_fluxes,               only: ty_fluxes_broadband
   use mo_rte_util_array,       only: zero_array

   ! Make the broadband flux arrays device data and zero them there (also the
   ! broadband part of a by-band flux object, which extends this type). RTE
   ! writes them on the device (mo_fluxes reduce: sum_broadband/net_broadband,
   ! copyout finds them present), rrtmgp_sw/lw_calculate_fluxes and
   ! rrtmgp_post read them there, and rrtmgp_post deletes them. zero_array's
   ! copyout finds them present, so the zeros stay on the device (on the host
   ! in a build without OpenACC). A zero-size array (no daylit columns) is
   ! not created: its present-table entry would cover memory it does not own.

   class(ty_fluxes_broadband), intent(inout) :: fluxes
   !----------------------------------------------------------------------------

   if (associated(fluxes%flux_up)) then
      if (size(fluxes%flux_up) > 0) then
         !$acc enter data create(fluxes%flux_up)
         call zero_array(size(fluxes%flux_up, 1), size(fluxes%flux_up, 2), fluxes%flux_up)
      end if
   end if
   if (associated(fluxes%flux_dn)) then
      if (size(fluxes%flux_dn) > 0) then
         !$acc enter data create(fluxes%flux_dn)
         call zero_array(size(fluxes%flux_dn, 1), size(fluxes%flux_dn, 2), fluxes%flux_dn)
      end if
   end if
   if (associated(fluxes%flux_net)) then
      if (size(fluxes%flux_net) > 0) then
         !$acc enter data create(fluxes%flux_net)
         call zero_array(size(fluxes%flux_net, 1), size(fluxes%flux_net, 2), fluxes%flux_net)
      end if
   end if
   if (associated(fluxes%flux_dn_dir)) then
      if (size(fluxes%flux_dn_dir) > 0) then
         !$acc enter data create(fluxes%flux_dn_dir)
         call zero_array(size(fluxes%flux_dn_dir, 1), size(fluxes%flux_dn_dir, 2), fluxes%flux_dn_dir)
      end if
   end if

end subroutine reset_broadband_components

!=========================================================================================

subroutine reset_fluxes_byband(fluxes)
   use ccpp_fluxes_byband,      only: ty_fluxes_byband_ccpp
   use mo_rte_util_array,       only: zero_array

   ! Reset flux arrays to zero.

   class(ty_fluxes_byband_ccpp), intent(inout) :: fluxes
   !----------------------------------------------------------------------------

   ! Reset broadband fluxes (device data, as for a broadband flux object)
   call reset_broadband_components(fluxes%fluxes)

   ! Reset band-by-band fluxes. They are made device data and zeroed there:
   ! RTE writes them on the device (mo_fluxes_byband sum_byband/net_byband,
   ! copyout finds them present) and rrtmgp_sw_calculate_fluxes reads them
   ! there, so the host copy is never needed (rrtmgp_post deletes them).
   ! zero_array's copyout finds them present, so the zeros stay on the device
   ! (on the host in a build without OpenACC). A zero-size array (no daylit
   ! columns) is not created: its present-table entry would cover memory it
   ! does not own.
   if (associated(fluxes%fluxes%bnd_flux_up)) then
      if (size(fluxes%fluxes%bnd_flux_up) > 0) then
         !$acc enter data create(fluxes%fluxes%bnd_flux_up)
         call zero_array(size(fluxes%fluxes%bnd_flux_up, 1), size(fluxes%fluxes%bnd_flux_up, 2), &
                         size(fluxes%fluxes%bnd_flux_up, 3), fluxes%fluxes%bnd_flux_up)
      end if
   end if
   if (associated(fluxes%fluxes%bnd_flux_dn)) then
      if (size(fluxes%fluxes%bnd_flux_dn) > 0) then
         !$acc enter data create(fluxes%fluxes%bnd_flux_dn)
         call zero_array(size(fluxes%fluxes%bnd_flux_dn, 1), size(fluxes%fluxes%bnd_flux_dn, 2), &
                         size(fluxes%fluxes%bnd_flux_dn, 3), fluxes%fluxes%bnd_flux_dn)
      end if
   end if
   if (associated(fluxes%fluxes%bnd_flux_net)) then
      if (size(fluxes%fluxes%bnd_flux_net) > 0) then
         !$acc enter data create(fluxes%fluxes%bnd_flux_net)
         call zero_array(size(fluxes%fluxes%bnd_flux_net, 1), size(fluxes%fluxes%bnd_flux_net, 2), &
                         size(fluxes%fluxes%bnd_flux_net, 3), fluxes%fluxes%bnd_flux_net)
      end if
   end if
   if (associated(fluxes%fluxes%bnd_flux_dn_dir)) then
      if (size(fluxes%fluxes%bnd_flux_dn_dir) > 0) then
         !$acc enter data create(fluxes%fluxes%bnd_flux_dn_dir)
         call zero_array(size(fluxes%fluxes%bnd_flux_dn_dir, 1), size(fluxes%fluxes%bnd_flux_dn_dir, 2), &
                         size(fluxes%fluxes%bnd_flux_dn_dir, 3), fluxes%fluxes%bnd_flux_dn_dir)
      end if
   end if

end subroutine reset_fluxes_byband

!=========================================================================================

end module rrtmgp_pre
