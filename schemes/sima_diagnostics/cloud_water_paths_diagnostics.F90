! Diagnostics for cloud_water_paths: the cloud water path history fields.
! - The in-cloud mixing ratios, water contents and water paths are the
!   cloud_water_paths outputs. The grid-box and vertically integrated
!   paths are diagnostic-only quantities derived here from the in-cloud
!   paths weighted by cloud fraction.
! - The snow/graupel adjusted cloud fractions are output. The in-cloud
!   snow/graupel water paths (icswp, icgrauwp) are radiation inputs only
!   and have no history field.
module cloud_water_paths_diagnostics
   implicit none
   private

   public :: cloud_water_paths_diagnostics_init
   public :: cloud_water_paths_diagnostics_run

contains

   !> \section arg_table_cloud_water_paths_diagnostics_init  Argument Table
   !! \htmlinclude cloud_water_paths_diagnostics_init.html
   subroutine cloud_water_paths_diagnostics_init(one_mom_clouds, errmsg, errflg)
      use cam_history,         only: history_add_field
      use cam_history_support, only: horiz_only

      logical,            intent(in)  :: one_mom_clouds ! is_one_moment_cloud_microphysics [flag]
      character(len=*),   intent(out) :: errmsg
      integer,            intent(out) :: errflg

      errmsg = ''
      errflg = 0

      ! History add field calls
      ! The in-cloud mixing ratios and water contents here are the two-moment
      ! estimators; with a one-moment (RK) microphysics the same history
      ! names are owned by rk_stratiform_diagnostics, so skip them to avoid
      ! duplicate registration.
      if (.not. one_mom_clouds) then
         call history_add_field('ICWMR',    'in_cloud_liquid_water_mixing_ratio_wrt_moist_air_and_condensed_water', 'lev', 'avg', 'kg kg-1')
         call history_add_field('ICIMR',    'in_cloud_ice_mixing_ratio_wrt_moist_air_and_condensed_water', 'lev', 'avg', 'kg kg-1')
         call history_add_field('IWC',      'gridbox_mean_ice_water_content', 'lev', 'avg', 'kg m-3')
         call history_add_field('LWC',      'gridbox_mean_liquid_water_content', 'lev', 'avg', 'kg m-3')
      end if
      call history_add_field('ICLDIWP',  'in_cloud_ice_water_path', 'lev', 'avg', 'kg m-2')
      call history_add_field('ICLDTWP',  'in_cloud_total_water_path', 'lev', 'avg', 'kg m-2')
      call history_add_field('GCLDLWP',  'gridbox_total_water_path', 'lev', 'avg', 'kg m-2')
      call history_add_field('TGCLDIWP', 'vertically_integrated_gridbox_ice_water_path', horiz_only, 'avg', 'kg m-2')
      call history_add_field('TGCLDLWP', 'vertically_integrated_gridbox_liquid_water_path', horiz_only, 'avg', 'kg m-2')
      call history_add_field('TGCLDCWP', 'vertically_integrated_gridbox_total_water_path', horiz_only, 'avg', 'kg m-2')

      ! Snow/graupel adjusted cloud fractions
      call history_add_field('CLDFSNOW', 'liquid_plus_snow_stratiform_cloud_area_fraction', 'lev', 'avg', 'fraction')
      call history_add_field('CLDFGRAU', 'liquid_plus_graupel_stratiform_cloud_area_fraction', 'lev', 'avg', 'fraction')

   end subroutine cloud_water_paths_diagnostics_init

   !> \section arg_table_cloud_water_paths_diagnostics_run  Argument Table
   !! \htmlinclude cloud_water_paths_diagnostics_run.html
   subroutine cloud_water_paths_diagnostics_run( &
      ncol, pver, &
      cld, iclwp, iciwp, &
      icimr, icwmr, iwc, lwc, &
      cldfsnow, cldfgrau, &
      one_mom_clouds, &
      errmsg, errflg)

      use ccpp_kinds, only: kind_phys
      use cam_history, only: history_out_field

      ! Input parameters
      integer,            intent(in)  :: ncol
      integer,            intent(in)  :: pver
      real(kind_phys),    intent(in)  :: cld(:,:)        ! Total cloud fraction [fraction]
      real(kind_phys),    intent(in)  :: iclwp(:,:)      ! In-cloud cloud liquid water path [kg m-2]
      real(kind_phys),    intent(in)  :: iciwp(:,:)      ! In-cloud cloud ice water path [kg m-2]
      real(kind_phys),    intent(in)  :: icimr(:,:)      ! In-cloud ice mixing ratio [kg kg-1]
      real(kind_phys),    intent(in)  :: icwmr(:,:)      ! In-cloud water mixing ratio [kg kg-1]
      real(kind_phys),    intent(in)  :: iwc(:,:)        ! Grid box average ice water content [kg m-3]
      real(kind_phys),    intent(in)  :: lwc(:,:)        ! Grid box average liquid water content [kg m-3]
      real(kind_phys),    intent(in)  :: cldfsnow(:,:)   ! Cloud fraction adjusted for snow [fraction]
      real(kind_phys),    intent(in)  :: cldfgrau(:,:)   ! Cloud fraction adjusted for graupel [fraction]
      logical,            intent(in)  :: one_mom_clouds  ! is_one_moment_cloud_microphysics [flag]

      ! CCPP error handling variables
      character(len=*),   intent(out) :: errmsg
      integer,            intent(out) :: errflg

      ! Local variables
      real(kind_phys) :: gicewp(ncol,pver)  ! Grid-box cloud ice water path [kg m-2]
      real(kind_phys) :: gliqwp(ncol,pver)  ! Grid-box cloud liquid water path [kg m-2]
      real(kind_phys) :: gwp(ncol,pver)     ! Grid-box cloud (total) water path [kg m-2]
      real(kind_phys) :: cwp(ncol,pver)     ! In-cloud cloud (total) water path [kg m-2]
      real(kind_phys) :: tgicewp(ncol)      ! Vertically integrated ice water path [kg m-2]
      real(kind_phys) :: tgliqwp(ncol)      ! Vertically integrated liquid water path [kg m-2]
      real(kind_phys) :: tgwp(ncol)         ! Vertically integrated (total) cloud water path [kg m-2]

      integer :: i, k

      errmsg = ''
      errflg = 0

      ! Runs on the device: history_out_field accumulates device data in
      ! place (gpu-history-accumulate). Same arithmetic and sum order as before.
      ! The outer region makes the arguments present for any cap (it copies only
      ! when the caller keeps them on the host); the present region inside tells
      ! the cap generator they are device data.
      !$acc data copyin(cld, iciwp, iclwp)
      !$acc data present(cld, iciwp, iclwp) &
      !$acc      create(gicewp, gliqwp, gwp, cwp, tgicewp, tgliqwp, tgwp)

      ! The in-cloud ice/liquid paths are the radiation inputs iciwp/iclwp;
      ! the grid-box paths are those weighted by cloud fraction.
      !$acc parallel loop async collapse(2)
      do k = 1, pver
         do i = 1, ncol
            gicewp(i,k) = iciwp(i,k)*cld(i,k)
            gliqwp(i,k) = iclwp(i,k)*cld(i,k)
            gwp(i,k) = gicewp(i,k) + gliqwp(i,k)
            cwp(i,k) = iciwp(i,k) + iclwp(i,k)
         end do
      end do

      !$acc parallel loop async
      do i = 1, ncol
         tgicewp(i) = 0._kind_phys
         tgliqwp(i) = 0._kind_phys
         !$acc loop seq
         do k = 1, pver
            tgicewp(i) = tgicewp(i) + gicewp(i,k)
            tgliqwp(i) = tgliqwp(i) + gliqwp(i,k)
         end do
         tgwp(i) = tgicewp(i) + tgliqwp(i)
      end do

      ! History out field calls
      ! (one-moment: ICWMR/ICIMR/IWC/LWC are owned by rk_stratiform_diagnostics)
      if (.not. one_mom_clouds) then
         call history_out_field('IWC',      iwc)
         call history_out_field('LWC',      lwc)
         call history_out_field('ICIMR',    icimr)
         call history_out_field('ICWMR',    icwmr)
      end if
      call history_out_field('GCLDLWP',  gwp)
      call history_out_field('TGCLDCWP', tgwp)
      call history_out_field('TGCLDLWP', tgliqwp)
      call history_out_field('TGCLDIWP', tgicewp)
      call history_out_field('ICLDTWP',  cwp)
      call history_out_field('ICLDIWP',  iciwp)
      ! OpenACC: kernels on the async queue; history_out_field's accumulate follows them on it
      !$acc wait
      !$acc end data
      !$acc end data
      call history_out_field('CLDFSNOW', cldfsnow)
      call history_out_field('CLDFGRAU', cldfgrau)

   end subroutine cloud_water_paths_diagnostics_run

end module cloud_water_paths_diagnostics
