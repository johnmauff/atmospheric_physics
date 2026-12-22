module kessler_update

   use ccpp_kinds, only: kind_phys

   implicit none
   private

   public :: kessler_update_init
   public :: kessler_update_timestep_init
   public :: kessler_update_run
   public :: kessler_update_timestep_final

   ! Private module variables
   real(kind_phys)    :: gravit

CONTAINS

   !> \section arg_table_kessler_update_init  Argument Table
   !! \htmlinclude kessler_update_init.html
   subroutine kessler_update_init(gravit_in, errmsg, errflg)
      real(kind_phys),    intent(in)  :: gravit_in
      character(len=512), intent(out) :: errmsg
      integer,            intent(out) :: errflg

      errmsg = ''
      errflg = 0

      gravit = gravit_in

   end subroutine kessler_update_init

   !> \section arg_table_kessler_update_timestep_init  Argument Table
   !! \htmlinclude kessler_update_timestep_init.html
   subroutine kessler_update_timestep_init(ncol, nz, temp, temp_prev, ttend_t, &
        errmsg, errflg)

      integer,            intent(in)  :: ncol, nz
      real(kind_phys),    intent(in)  :: temp(:,:)
      real(kind_phys),    intent(out) :: temp_prev(:,:)
      real(kind_phys),    intent(out) :: ttend_t(:,:)
      character(len=512), intent(out) :: errmsg
      integer,            intent(out) :: errflg

      integer :: i, k
      errmsg = ''
      errflg = 0

      !   Initialize the previous temperature and its tendency to zero
      !!$acc parallel loop collapse(2) present(temp, temp_prev, ttend_t)
      !$acc parallel loop collapse(2)
      do k=1,nz
        do i=1,ncol
          temp_prev(i,k)  = temp(i,k)
          ttend_t(i,k)    = 0._kind_phys
        enddo
      enddo

   end subroutine kessler_update_timestep_init

   !> \section arg_table_kessler_update_run  Argument Table
   !! \htmlinclude kessler_update_run.html
   subroutine kessler_update_run(nz, ncol, dt, theta, exner,                  &
        temp_prev, ttend_t, errmsg, errflg)

      integer,            intent(in)    :: nz
      integer,            intent(in)    :: ncol
      real(kind_phys),    intent(in)    :: dt             !time step
      real(kind_phys),    intent(in)    :: theta(:,:)     !potential temperature
      real(kind_phys),    intent(in)    :: exner(:,:)     !Exner function
      real(kind_phys),    intent(in)    :: temp_prev(:,:) !air temperature before kessler physics

      real(kind_phys),    intent(inout) :: ttend_t(:,:)   !total air temperature tendency due to
                                                              !kessler physics

      character(len=512), intent(out)   :: errmsg
      integer,            intent(out)   :: errflg

      !Local variables
      integer                           :: klev, i



      errmsg = ''
      errflg = 0

      ! Back out tendencies from updated fields
      ! Copy the arguments in (present-or-copy: no transfer when the cap keeps them on the device)
      !$acc data copyin(theta, exner, temp_prev) copy(ttend_t)
      !$acc parallel loop collapse(2) present(theta, exner, temp_prev, ttend_t)
      do klev = 1, nz
         do i=1,ncol
           ttend_t(i,klev) = ttend_t(i,klev) &
               + ((theta(i,klev) * exner(i,klev) - temp_prev(i,klev)) / dt)
         enddo
      end do
      !$acc end data

   end subroutine kessler_update_run

   !> \section arg_table_kessler_update_timestep_final  Argument Table
   !! \htmlinclude kessler_update_timestep_final.html
   subroutine kessler_update_timestep_final(nz, ncol, cpair, temp, zm, phis, st_energy, &
        errmsg, errflg)

      ! Dummy arguments
      integer,            intent(in)    :: nz
      integer,            intent(in)    :: ncol
      real(kind_phys),    intent(in)    :: cpair(:,:) ! Specific_heat_of_dry_air_at_constant_pressure (J/kg/K)
      real(kind_phys),    intent(in)    :: temp(:,:)  ! Temperature
      real(kind_phys),    intent(in)    :: zm(:,:)
      real(kind_phys),    intent(in)    :: phis(:)
      real(kind_phys),    intent(out)   :: st_energy(:,:)

      character(len=512), intent(out)   :: errmsg
      integer,            intent(out)   :: errflg

      ! Local variable
      integer :: klev, i

      errmsg = ''
      errflg = 0

      ! Copy the arguments in (present-or-copy: no transfer when the cap keeps them on the device)
      !$acc data copyin(cpair, temp, zm, phis) copyout(st_energy)
      !$acc parallel loop collapse(2) present(cpair, temp, zm, phis, st_energy)
      do klev = 1, nz
         do i=1,ncol
            st_energy(i,klev) = (temp(i,klev) * cpair(i,klev)) + (gravit * zm(i,klev)) + &
              phis(i)
         enddo
      end do
      !$acc end data

   end subroutine kessler_update_timestep_final


end module kessler_update
