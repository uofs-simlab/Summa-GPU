module device_data_types
use cudafor 
use nr_type

  integer(i4b),parameter        :: nLook=500            ! number of elements in the lookup table

 type, public :: dlength_device
  real(rkind),device,allocatable                :: dat(:,:)                        ! dat(:)
 endtype dlength_device

 type, public :: dlength_device_stat
  real(rkind),device,allocatable                :: dat(:,:)                        ! dat(:)
  integer(i4b),device,allocatable :: statIndex(:)
 endtype dlength_device_stat


 type, public :: ilength_device
  integer(i4b),device,allocatable                :: dat(:,:)                        ! dat(:)
 endtype ilength_device

 type, public :: index_device
  integer(i4b) :: ixStart
  integer(i4b) :: ixEnd
 endtype index_device

 type, public :: var_dlength_index_device
  type(index_device),allocatable :: var(:)
  real(rkind),device,allocatable :: dat(:,:)
  integer(i4b) :: numScalarData
  integer(i4b) :: numData
  endtype var_dlength_index_device

 type, public :: var_ilength_index_device
  type(index_device),allocatable :: var(:)
  integer(i4b),device,allocatable :: dat(:,:)
  integer(i4b) :: numScalarData
  integer(i4b) :: numData
  endtype var_ilength_index_device

 type, public :: var_flagVec_index_device
  type(index_device),allocatable :: var(:)
  logical(lgt),device,allocatable :: dat(:,:)
  integer(i4b) :: numScalarData
  integer(i4b) :: numData
  endtype var_flagVec_index_device

 type, public :: var_stateVec_index_device
  type(index_device),allocatable :: var(:)
  integer(i4b),device,allocatable :: state1(:)
  integer(i4b),device,allocatable :: state2(:)
  integer(i4b) :: numScalarData
  integer(i4b) :: numData
  endtype var_stateVec_index_device


 type, public :: d_device
   real(rkind),device,allocatable :: dat(:)
 endtype d_device

 type, public :: i_device
   integer(i4b),device,allocatable :: dat(:)
 endtype i_device


 type, public :: var_d_device
  type(d_device),allocatable :: var(:)
 endtype var_d_device

 type, public :: var_i_device
  type(i_device),allocatable :: var(:)
 endtype var_i_device

type,public:: var_ilength_device
  type(ilength_device),allocatable :: var(:)

end type var_ilength_device


! type,public:: forc_data_device
!   type(d_device),allocatable :: var(:)
! end type forc_data_device

! type,public :: bvar_data_device
!   type(dlength_device),allocatable :: var(:)
! end type bvar_data_device

type,public :: var_dlength_device_stat
  type(dlength_device_stat),allocatable :: var(:)
end type var_dlength_device_stat

type,public :: var_dlength_device
  type(dlength_device),allocatable :: var(:)
end type var_dlength_device


type,public :: decisions_device
  logical(lgt),device,allocatable :: true
  logical(lgt),device,allocatable :: false
  integer(i4b),device,allocatable :: one
  integer(i4b),device,allocatable :: soilCatTbl
integer(i4b),device,allocatable :: vegeParTbl
integer(i4b),device,allocatable :: soilStress
integer(i4b),device,allocatable :: stomResist
integer(i4b),device,allocatable :: bbTempFunc
integer(i4b),device,allocatable :: bbHumdFunc
integer(i4b),device,allocatable :: bbElecFunc
integer(i4b),device,allocatable :: bbCO2point
integer(i4b),device,allocatable :: bbNumerics
integer(i4b),device,allocatable :: bbAssimFnc
integer(i4b),device,allocatable :: bbCanIntg8
integer(i4b),device,allocatable :: num_method
integer(i4b),device,allocatable :: fDerivMeth
integer(i4b),device,allocatable :: LAI_method
integer(i4b),device,allocatable :: cIntercept
integer(i4b),device,allocatable :: f_Richards
integer(i4b),device,allocatable :: groundwatr
integer(i4b),device,allocatable :: hc_profile
integer(i4b),device,allocatable :: bcUpprTdyn
integer(i4b),device,allocatable :: bcLowrTdyn
integer(i4b),device,allocatable :: bcUpprSoiH
integer(i4b),device,allocatable :: bcLowrSoiH
integer(i4b),device,allocatable :: veg_traits
integer(i4b),device,allocatable :: rootProfil
integer(i4b),device,allocatable :: canopyEmis
integer(i4b),device,allocatable :: snowIncept
integer(i4b),device,allocatable :: snowUnload
integer(i4b),device,allocatable :: windPrfile
integer(i4b),device,allocatable :: astability
integer(i4b),device,allocatable :: canopySrad
integer(i4b),device,allocatable :: alb_method
integer(i4b),device,allocatable :: snowLayers
integer(i4b),device,allocatable :: compaction
integer(i4b),device,allocatable :: thCondSnow
integer(i4b),device,allocatable :: thCondSoil
integer(i4b),device,allocatable :: spatial_gw
integer(i4b),device,allocatable :: subRouting
integer(i4b),device,allocatable :: snowDenNew
integer(i4b),device,allocatable :: nrgConserv
integer(i4b),device,allocatable :: aquiferIni
integer(i4b),device,allocatable :: urbanVegCategory
integer(i4b),device,allocatable :: infRateMax
integer(i4b),device,allocatable :: surfRun_IE
integer(i4b),device,allocatable :: surfRun_SE

real(rkind),device,allocatable :: data_step
real(rkind),device,allocatable :: refJulDay
integer(i4b),device,allocatable :: NC_TIME_ZONE

end type decisions_device

! type,public :: type_data_device
! type(i_device),allocatable :: var(:)
! end type type_data_device

type,public :: veg_parameters
  real(rkind),device,allocatable :: bp(:)
  real(rkind),device,allocatable :: mp(:)
  real(rkind),device,allocatable :: c3psn(:)
  real(rkind),device,allocatable :: avcmx(:)
  real(rkind),device,allocatable :: vcmx25(:)
  real(rkind),device,allocatable :: ako(:)
  real(rkind),device,allocatable :: ko25(:)
  real(rkind),device,allocatable :: akc(:)
  real(rkind),device,allocatable :: kc25(:)
  real(rkind),device,allocatable :: qe25(:)
  real(rkind),device,allocatable :: folnmx(:)
  real(rkind),device,allocatable :: rgl_d(:)
  real(rkind),device,allocatable :: rsmin_d(:)
  real(rkind),device,allocatable :: rsmax_d(:)
  real(rkind),device,allocatable :: topt_d(:)
  real(rkind),device,allocatable :: hs_d(:)
  real(rkind),device,allocatable :: rhol(:,:)
  real(rkind),device,allocatable :: rhos(:,:)
  real(rkind),device,allocatable :: taul(:,:)
  real(rkind),device,allocatable :: taus(:,:)
  integer(i4b),device,allocatable :: opt_alb
  real(rkind),device,allocatable :: omegas(:)
  integer(i4b),device,allocatable :: opt_rad
  real(rkind),device,allocatable :: tfrz
  real(rkind),device,allocatable :: betais
  real(rkind),device,allocatable :: betads
  real(rkind),device,allocatable :: xl(:)
  real(rkind),device,allocatable :: hvt_(:,:)
  real(rkind),device,allocatable :: hvb_(:,:)
  real(rkind),device,allocatable :: rc(:)
  real(rkind),device,allocatable :: swemx
  real(rkind),device,allocatable :: albsat(:,:)
  real(rkind),device,allocatable :: albdry(:,:)
  real(rkind),device,allocatable :: alblak(:)
  integer(i4b),device,allocatable :: isbarren
integer(i4b),device,allocatable :: ISSNOW
integer(i4b),device,allocatable :: ISWATER
real(rkind),device,allocatable :: saim_(:,:,:)
real(rkind),device,allocatable :: laim_(:,:,:)
integer(i4b),device,allocatable :: dveg
real(rkind),device,allocatable :: tmin(:)
end type
type, public :: veg_param_tables
real(rkind),device,allocatable :: rgltbl(:), rstbl(:), hstbl(:)
real(rkind),device,allocatable :: TOPT_DATA,RSMAX_DATA
end type

! type,public :: attr_data_device
!   type(d_device), allocatable :: var(:)
! end type

type,public :: zLookup_device
real(rkind),device,allocatable :: temperature(:,:,:), psiLiq_int(:,:,:), deriv2(:,:,:)
real(rkind),device,allocatable :: h_lookup(:), t_lookup(:)

end type

contains

! ****
! bpar_data
! ****

  subroutine allocate_device_bpar_data(bpar_data_device,meta,nGRU)
      use data_types

    class(var_d_device) :: bpar_data_device
    type(var_info) :: meta(:)
    integer(i4b) :: nGRU
    integer(i4b) :: iVar
    allocate(bpar_data_device%var(size(meta)))
    do iVar=1,size(bpar_data_device%var)
      allocate(bpar_data_device%var(iVar)%dat(nGRU))
    end do
  end subroutine


  subroutine get_device_bpar_data(bpar_data_device,ixParam,parVector)
    USE var_lookup,only:iLookBPAR
    implicit none
    class(var_d_device) :: bpar_data_device
    integer(i4b) :: ixParam
    real(rkind),allocatable :: parVector(:)

    if (allocated(parVector)) deallocate(parVector)
    allocate(parVector(1))
    parVector = -9999_rkind
    parVector = bpar_data_device%var(ixParam)%dat

  end subroutine


  subroutine set_device_bpar_data(bpar_data_device,ixParam,parVector)
    USE var_lookup,only:iLookBPAR
    implicit none
    class(var_d_device) :: bpar_data_device
    integer(i4b) :: ixParam
    real(rkind) :: parVector(:)
    bpar_data_device%var(ixParam)%dat = parVector
  end subroutine

  subroutine set_device_bpar_data_fallback(bpar_data_device,iGRU,parVector)
    USE var_lookup,only:iLookBPAR
    implicit none
    class(var_d_device) :: bpar_data_device
    integer(i4b) :: iGRU,ixParam
    real(rkind) :: parVector(:)

    do ixParam=1,size(parVector)
      bpar_data_device%var(ixParam)%dat(iGRU) = parVector(ixParam)
    end do
  end subroutine



end module device_data_types