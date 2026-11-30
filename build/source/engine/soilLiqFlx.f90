! SUMMA - Structure for Unifying Multiple Modeling Alternatives
! Copyright (C) 2014-2020 NCAR/RAL; University of Saskatchewan; University of Washington
!
! This file is part of SUMMA
!
! For more information see: http://www.ral.ucar.edu/projects/summa
!
! This program is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.

module soilLiqFlx_module
! -----------------------------------------------------------------------------------------------------------

! data types
use nr_type
USE data_types,only:var_d                  ! x%var(:)       (rkind)
USE data_types,only:var_ilength            ! x%var(:)%dat   (i4b)
USE data_types,only:var_dlength            ! x%var(:)%dat   (rkind)
USE data_types,only:out_type_soilLiqFlux    ! derived type for intent(out) arguments
USE data_types,only:in_type_diagv_node     ! derived type for intent(in) arguments 
USE data_types,only:out_type_diagv_node    ! derived type for intent(out) arguments 
USE data_types,only:in_type_surfaceFlux     ! derived type for intent(in) arguments
USE data_types,only:io_type_surfaceFlux     ! derived type for intent(inout) arguments
USE data_types,only:out_type_surfaceFlux    ! derived type for intent(out) arguments
USE data_types,only:out_type_iLayerFlux    ! derived type for intent(out) arguments 
USE data_types,only:out_type_qDrainFlux    ! derived type for intent(out) arguments 

! missing values
USE globalData,only:integerMissing         ! missing integer
USE globalData,only:realMissing            ! missing real number
USE globalData,only:veryBig                ! a very big number
USE globalData,only:verySmall              ! a small number used as an additive constant to check if substantial difference among real numbers
USE globalData,only:verySmaller            ! a smaller number used as an additive constant to check if substantial difference among real numbers

! physical constants
USE multiconst,only:iden_water             ! intrinsic density of water    (kg m-3)

! named variables
USE var_lookup,only:iLookPROG              ! named variables for structure elements
USE var_lookup,only:iLookDIAG              ! named variables for structure elements
USE var_lookup,only:iLookFLUX              ! named variables for structure elements
USE var_lookup,only:iLookPARAM             ! named variables for structure elements
USE var_lookup,only:iLookINDEX             ! named variables for structure elements
USE var_lookup,only:iLookDERIV

! model decisions
USE globalData,only:model_decisions        ! model decision structure
USE var_lookup,only:iLookDECISIONS         ! named variables for elements of the decision structure

! provide access to look-up values for model decisions
USE mDecisions_module,only:   &
  ! look-up values for method used to compute derivative
  numerical,                  & ! numerical solution
  analytical,                 & ! analytical solution
  ! look-up values for the form of Richards' equation
  moisture,                   & ! moisture-based form of Richards' equation
  mixdform,                   & ! mixed form of Richards' equation
  ! look-up values for the type of hydraulic conductivity profile
  constant,                   & ! constant hydraulic conductivity with depth
  powerLaw_profile,           & ! power-law profile
  ! look-up values for the choice of groundwater parameterization
  qbaseTopmodel,              & ! TOPMODEL-ish baseflow parameterization
  bigBucket,                  & ! a big bucket (lumped aquifer model)
  noExplicit,                 & ! no explicit groundwater parameterization
  ! look-up values for the choice of boundary conditions for hydrology
  prescribedHead,             & ! prescribed head (volumetric liquid water content for mixed form of Richards' eqn)
  funcBottomHead,             & ! function of matric head in the lower-most layer
  freeDrainage,               & ! free drainage
  liquidFlux,                 & ! liquid water flux
  zeroFlux,                   & ! zero flux
  zero_IE,                    & ! zero infiltration excess surface runoff parameterization 
  zero_SE,                    & ! zero saturation excess surface runoff parameterization 
  homegrown_IE,               & ! homegrown infiltration excess surface runoff parameterization 
  homegrown_SE,               & ! homegrown saturation excess surface runoff parameterization 
  FUSEPRMS,                   & ! FUSE PRMS     surface runoff parameterization 
  FUSEAVIC,                   & ! FUSE ARNO/VIC surface runoff parameterization
  FUSETOPM,                   & ! FUSE TOPMODEL surface runoff parameterization 
  ! look-up values for the maximum infiltration rate parameterization
  GreenAmpt,                  & ! Green-Ampt parameterization
  topmodel_GA,                & ! Green-Ampt parameterization with conductivity profile from TOPMODEL-ish parameterization  
  noInfiltrationExcess          ! no infiltration excess runoff

! -----------------------------------------------------------------------------------------------------------
implicit none
private
public::soilLiqFlx
#ifdef _CUDA
#define HDATTR attributes(device)
#else
#define HDATTR
#endif

! flag to denote if updating infiltration during iterations for testing purposes
logical(lgt),parameter :: updateInfil=.true. 
real(rkind),device,allocatable :: iceImpedeFac(:,:)
real(rkind),device,allocatable :: mLayerTranspireFrac(:,:)
real(rkind),device,allocatable :: mLayerDiffuse(:,:)
real(rkind),device,allocatable :: dHydCond_dTemp(:,:)
real(rkind),device,allocatable :: iLayerHydCond(:,:)
integer(i4b),device,allocatable :: nRoots(:)
integer(i4b),device,allocatable :: ixIce(:)
real(rkind),device,allocatable :: tempVec(:,:,:)
contains


! ***************************************************************************************************************
! public subroutine soilLiqFlx: compute liquid water fluxes and their derivatives
! ***************************************************************************************************************
subroutine soilLiqFlx(&
                      nGRU, &
                      ! input: model control, trial state variables, derivatives, and fluxes
                      ! intent(in): model control, trial state variables, derivatives, and fluxes
                      ! input-output: data structures
                      decisions,&
                      mpar_data,                    & ! intent(in):    model parameters
                      indx_data,                    & ! intent(in):    model indices
                      prog_data,                    & ! intent(in):    model prognostic variables for a local HRU
                      diag_data,                    & ! intent(inout): model diagnostic variables for a local HRU
                      flux_data,                    & ! intent(inout): model fluxes for a local HRU
                      ! input-output: diagnostic variables, fluxes, and derivatives
                      ! output: error control
                      out_soilLiqFlx,deriv_data,dHydCond_dMatric,nSoil,firstSplitOper,scalarSolution, &
                      mLayerMatricHeadTrial,mLayerMatricHeadLiqTrial,mLayerVolFracIceTrial,nSnow,mLayerVolFracLiqTrial,nLayers,mLayerTempTrial)                 ! intent(out): error control
  ! utility modules
  USE soil_utils_module,only:volFracLiq               ! compute volumetric fraction of liquid water
  USE soil_utils_module,only:matricHead               ! compute matric head (m)
  USE soil_utils_module,only:dTheta_dPsi              ! compute derivative of the soil moisture characteristic w.r.t. psi (m-1)
  USE soil_utils_module,only:dPsi_dTheta              ! compute derivative of the soil moisture characteristic w.r.t. theta (m)
  USE soil_utils_module,only:hydCond_psi              ! compute hydraulic conductivity as a function of matric head
  USE soil_utils_module,only:hydCond_liq              ! compute hydraulic conductivity as a function of volumetric liquid water content
  USE soil_utils_module,only:hydCondMP_liq            ! compute hydraulic conductivity of macropores as a function of volumetric liquid water content
  use device_data_types
  use cudafor
  ! -------------------------------------------------------------------------------------------------------------------------------------------------
  implicit none
  ! input: model control, trial state variables, derivatives, and fluxes
  ! input-output: data structures
    type(decisions_device) :: decisions
  type(var_dlength_device),intent(in)           :: mpar_data                  ! model parameters
  type(var_ilength_device),intent(in)           :: indx_data                  ! state vector geometry
  type(var_dlength_device),intent(in)           :: prog_data                  ! prognostic variables for a local HRU
  type(var_dlength_device),intent(inout)        :: diag_data                  ! diagnostic variables for a local HRU
  type(var_dlength_index_device),intent(inout)        :: flux_data                  ! model fluxes for a local HRU
  type(var_dlength_device) :: deriv_data
  ! input-output: diagnostic variables, fluxes, and derivatives
  ! output: error control
  type(out_type_soilLiqFlux),intent(out)  :: out_soilLiqFlx             ! error code and error message
  real(rkind),device :: dHydCond_dMatric(:,:)
  logical(lgt) :: firstSplitOper
  logical(lgt) :: scalarSolution
  real(rkind),device :: mLayerMatricHeadTrial(:,:),mLayerMatricHeadLiqTrial(:,:),mLayerVolFracIceTrial(:,:),mLayerVolFracLiqTrial(:,:),mLayerTempTrial(:,:)
  integer(i4b),device :: nSnow(:),nLayers(:)
  ! -----------------------------------------------------------------------------------------------------------------------------------------------------
  ! local variables: general
  character(LEN=256)                  :: cmessage                      ! error message of downwind routine
  integer(i4b)                        :: nSoil                         ! number of soil layers
  ! integer(i4b)                        :: ibeg,iend                     ! start and end indices of the soil layers in concatanated snow-soil vector
  integer(i4b)                        :: iLayer,iSoil                  ! index of soil layer
  integer(i4b)                        :: ixLayerDesired(1)             ! layer desired (scalar solution)
   ! error control
  logical(lgt)                                    :: return_flag         ! flag for return statements
  integer(i4b) :: nGRU

  if (allocated(mLayerTranspireFrac)) then
    if (size(mLayerTranspireFrac,1).ne.nSoil .or. size(mLayerTranspireFrac,2).ne.nGRU) deallocate(mLayerTranspireFrac)
  end if
  if (.not. allocated(mLayerTranspireFrac)) allocate(mLayerTranspireFrac(nSoil,nGRU))
  if (allocated(iceImpedeFac)) then
    if (size(iceImpedeFac,1).ne.nSoil .or. size(iceImpedeFac,2).ne.nGRU) deallocate(iceImpedeFac)
  end if
  if (.not. allocated(iceImpedeFac)) allocate(iceImpedeFac(nSoil,nGRU))
  if (allocated(mLayerDiffuse)) then
    if (size(mLayerDiffuse,1) .ne. nSoil .or. size(mLayerDiffuse,2).ne.nGRU) deallocate(mLayerDiffuse)
  end if
  if (.not. allocated(mLayerDiffuse)) allocate(mLayerDiffuse(nSoil,nGRU))
  if (allocated(dHydCond_dTemp)) then
    if (size(dHydCond_dTemp,1) .ne. nSoil .or. size(dHydCond_dTemp,2).ne.nGRU) deallocate(dHydCond_dTemp)
  end if
  if (.not. allocated(dHydCond_dTemp)) allocate(dHydCond_dTemp(nSoil,nGRU))
  if (allocated(iLayerHydCond)) then
    if (size(iLayerHydCond,1).ne.nSoil+1 .or. size(iLayerHydCond,2).ne.nGRU) deallocate(iLayerHydCond)
  end if
  if (.not. allocated(iLayerHydCond)) allocate(iLayerHydCond(0:nSoil,nGRU))
  if (allocated(nRoots)) then
    if (size(nRoots).ne.nGRU) deallocate(nRoots)
  end if
  if (.not. allocated(nRoots)) allocate(nRoots(nGRU))
  if (allocated(ixIce)) then
    if (size(ixIce).ne.nGRU) deallocate(ixIce)
  end if
  if (.not. allocated(ixIce)) allocate(ixIce(nGRU))
  if (allocated(tempVec)) then
    if (size(tempVec,1).ne.nSoil .or. size(tempVec,3) .ne. nGRU) deallocate(tempVec)
  end if
  if (.not. allocated(tempVec)) allocate(tempVec(nSoil,22,nGRU))

  ! -------------------------------------------------------------------------------------------------------------------------------------------------

  ! ** Initialize indices, error control, and get layer information ** 
  call initialize_soilLiqFlx; if (return_flag) return 

  ! ** Compute transpiration, diagnostic variables, infiltration, and interface fluxes **
  call update_soilLiqFlx;     if (return_flag) return

  ! ** Final error control **
  call finalize_soilLiqFlx;   if (return_flag) return


contains

 subroutine initialize_soilLiqFlx
  use globalData,only:maxSnowLayers
  ! **** Initial operations for soilLiqFlx module subroutine ****
  type(dim3) :: threads, blocks

  ! ** initialize error control **
  return_flag=.false.
  associate(&
    err                   => out_soilLiqFlx % err,                  & ! intent(out): error code
    message               => out_soilLiqFlx % cmessage              & ! intent(out): error message
  &)
   err=0; message='soilLiqFlx/' ! initialize error control
  end associate

  ! ** get the indices for the soil layers **
  threads = dim3(128,1,1)
  blocks = dim3(nGRU/128+1,1,1)

  associate(rootingDepth => mpar_data%var(iLookPARAM%rootingDepth)%dat(1,:))
  call initialize_soilLiqFlx_kernel<<<blocks,threads>>>(nGRU,maxSnowLayers,nRoots,prog_data%var(iLookPROG%iLayerHeight)%dat,&
  nSnow,rootingDepth,nSoil,ixIce,mLayerVolFracIceTrial)
  end associate

 end subroutine initialize_soilLiqFlx

 subroutine update_soilLiqFlx
  use globalData,only:maxSnowLayers
  ! **** Main computations for soilLiqFlx module subroutine ****
    type(dim3) :: threads,blocks
  threads = dim3(128,1,1)
  blocks = dim3(nGRU/128+1,1,1)

  associate(scalarTranspireLim => diag_data%var(iLookDIAG%scalarTranspireLim)%dat(1,:), &
    dCanopyTrans_dCanWat => deriv_data%var(iLookDERIV%dCanopyTrans_dCanWat)%dat(1,:), &
    dCanopyTrans_dTCanair => deriv_data%var(iLookDERIV%dCanopyTrans_dTCanair)%dat(1,:), &
    dCanopyTrans_dTCanopy => deriv_data%var(iLookDERIV%dCanopyTrans_dTCanopy)%dat(1,:), &
    dCanopyTrans_dTGround => deriv_data%var(iLookDERIV%dCanopyTrans_dTGround)%dat(1,:))
call compute_transpiration_sink<<<blocks,threads>>>(nGRU, nSoil, &
    scalarTranspireLim, diag_data%var(iLookDIAG%mLayerRootDensity)%dat, diag_data%var(iLookDIAG%mLayerTranspireLim)%dat, mLayerTranspireFrac, &
    decisions%bcUpprSoiH, &
    flux_data%dat, &
    flux_data%var(iLookFLUX%ScalarCanopyTranspiration)%ixStart, flux_data%var(iLookFLUX%MLayerTranspire)%ixstart, &
    deriv_data%var(iLookDERIV%mLayerdTrans_dCanWat)%dat, deriv_data%var(iLookDERIV%mLayerdTrans_dTCanair)%dat, deriv_data%var(iLookDERIV%mLayerdTrans_dTCanopy)%dat, deriv_data%var(iLookDERIV%mLayerdTrans_dTGround)%dat, &
    dCanopyTrans_dCanWat, dCanopyTrans_dTCanair, dCanopyTrans_dTCanopy, dCanopyTrans_dTGround)
    end associate

    associate(f_impede => mpar_data%var(iLookPARAM%f_impede)%dat(1,:), &
      theta_mp => mpar_data%var(iLookPARAM%theta_mp)%dat(1,:), &
      mpExp => mpar_data%var(iLookPARAM%mpExp)%dat(1,:))
      call diagv_node<<<blocks,threads>>>(nGRU,nSoil,decisions%f_Richards,mLayerDiffuse,iceImpedeFac,dHydCond_dTemp,&
  f_impede,mpar_data%var(iLookPARAM%vGn_alpha)%dat,mpar_data%var(iLookPARAM%vGn_n)%dat,diag_data%var(iLookDIAG%scalarVGn_m)%dat,mpar_data%var(iLookPARAM%theta_res)%dat,mpar_data%var(iLookPARAM%theta_sat)%dat,mpExp,theta_mp,&
  flux_data%dat,flux_data%var(iLookFLUX%MLayerSatHydCond)%ixStart,flux_data%var(iLookFLUX%MLayerHydCond)%ixstart,flux_data%var(iLookFLUX%MLayerSatHydCondMP)%ixStart,&
  deriv_data%var(iLookDERIV%mLayerdPsi_dTheta)%dat,deriv_data%var(iLookDERIV%mLayerdTheta_dTk)%dat,deriv_data%var(iLookDERIV%dPsiLiq_dTemp)%dat,deriv_data%var(iLookDERIV%mLayerdTheta_dPsi)%dat,&
  dHydCond_dMatric,mLayerMatricHeadLiqTrial,mLayerVolFracIceTrial,nSnow,mLayerVolFracLiqTrial) 
  end associate


  associate(scalarTranspireLim => diag_data%var(iLookDIAG%scalarTranspireLim)%dat(1,:), &
    scalarSoilControl => diag_data%var(iLookDIAG%scalarSoilControl)%dat(1,:), &
    scalarInfilArea => diag_data%var(iLookDIAG%scalarInfilArea)%dat(1,:), &
    scalarSaturatedArea => diag_data%var(iLookDIAG%scalarSaturatedArea)%dat(1,:), &
    scalarFrozenArea => diag_data%var(iLookDIAG%scalarFrozenArea)%dat(1,:), &
    soilIceCV => mpar_data%var(iLookPARAM%soilIceCV)%dat(1,:), &
    soilIceScale => mpar_data%var(iLookPARAM%soilIceScale)%dat(1,:), &
    qSurfScale => mpar_data%var(iLookPARAM%qSurfScale)%dat(1,:), &
    zScale_TOPMODEL => mpar_data%var(iLookPARAM%zScale_TOPMODEL)%dat(1,:), &
    wettingFrontSuction => mpar_data%var(iLookPARAM%wettingFrontSuction)%dat(1,:), &
    rootingDepth => mpar_data%var(iLookPARAM%rootingDepth)%dat(1,:), &
    upperBoundHead => mpar_data%var(iLookPARAM%upperBoundHead)%dat(1,:), &
    theta_sat => mpar_data%var(iLookPARAM%theta_sat)%dat, &
    FUSE_b => mpar_data%var(iLookPARAM%FUSE_b)%dat(1,:), &
    FUSE_lambda => mpar_data%var(iLookPARAM%FUSE_lambda)%dat(1,:), &
    FUSE_phi_tens => mpar_data%var(iLookPARAM%FUSE_phi_tens)%dat(1,:), &
    FUSE_Ac_max => mpar_data%var(iLookPARAM%FUSE_Ac_max)%dat(1,:), &
    FUSE_chi => mpar_data%var(iLookPARAM%FUSE_chi)%dat(1,:), &
    FUSE_mu => mpar_data%var(iLookPARAM%FUSE_mu)%dat(1,:), &
    FUSE_n => mpar_data%var(iLookPARAM%FUSE_n)%dat(1,:), &
    vGn_alpha => mpar_data%var(iLookPARAM%vGn_alpha)%dat, &
    vGn_n => mpar_data%var(iLookPARAM%vGn_n)%dat, &
    scalarVGn_m => diag_data%var(iLookDIAG%scalarVGn_m)%dat, &
    mLayerDepth => prog_data%var(iLookPROG%mLayerDepth)%dat, &
    iLayerHeight => prog_data%var(iLookPROG%iLayerHeight)%dat, &
    ScalarRainPlusMelt => flux_data%var(iLookFLUX%ScalarRainPlusMelt)%ixStart, &
    ScalarMaxInfilRate =>  flux_data%var(iLookFLUX%ScalarMaxInfilRate)%ixStart, &
    dq_dHydStateLayerSurfVec => deriv_data%var(iLookDERIV%dq_dHydStateLayerSurfVec)%dat, &
    dq_dNrgStateLayerSurfVec => deriv_data%var(iLookDERIV%dq_dNrgStateLayerSurfVec)%dat, &
    mLayerdTheta_dTk => deriv_data%var(iLookDERIV%mLayerdTheta_dTk)%dat,&
    mLayerdTheta_dPsi => deriv_data%var(iLookDERIV%mLayerdTheta_dPsi)%dat, &
    dq_dHydStateBelow => deriv_data%var(iLookDERIV%dq_dHydStateBelow)%dat, &
    dq_dNrgStateBelow => deriv_data%var(iLookDERIV%dq_dNrgStateBelow)%dat, &
    dq_dHydStateAbove => deriv_data%var(iLookDERIV%dq_dHydStateAbove)%dat,&
    dq_dNrgStateAbove => deriv_data%var(iLookDERIV%dq_dNrgStateAbove)%dat, &
    ScalarGroundEvaporation => flux_data%var(iLookFLUX%ScalarGroundEvaporation)%ixStart)

    call compute_surface_infiltration<<<blocks,threads>>>(nGRU,firstSplitOper, decisions%bcUpprSoiH, decisions%surfRun_IE, decisions%surfRun_SE,decisions%infRateMax,decisions%groundwatr,decisions%bcLowrSoiH,nRoots,nSoil,ixIce,nSnow,nLayers,&
      FUSE_Ac_max, FUSE_phi_tens, FUSE_b, FUSE_lambda, FUSE_chi, FUSE_mu, FUSE_n, &
      scalarRainPlusMelt, &
      mLayerVolFracLiqTrial, mLayerTempTrial, mLayerMatricHeadTrial, mLayerVolFracIceTrial, &
      mLayerDepth, iLayerHeight, &
      upperBoundHead, &
      flux_data%var(iLookFLUX%iLayerSatHydCond)%ixStart, dHydCond_dTemp, iceImpedeFac, &
      vGn_alpha, vGn_n, scalarVGn_m, theta_sat, rootingDepth, &
      zScale_TOPMODEL, wettingFrontSuction, qSurfScale, soilIceScale, soilIceCV, &
      mLayerdTheta_dTk, mLayerdTheta_dPsi, &
      iLayerHydCond, &
      flux_data%var(iLookFLUX%ScalarSurfaceRunoff)%ixStart, flux_data%var(iLookFLUX%ScalarSurfaceRunoff_IE)%ixStart, flux_data%var(iLookFLUX%ScalarSurfaceRunoff_SE)%ixStart, flux_data%var(iLookFLUX%ScalarInfiltration)%ixStart, &
      ScalarMaxInfilRate, scalarInfilArea, scalarFrozenArea, scalarSaturatedArea, &
      scalarSoilControl, dq_dHydStateLayerSurfVec, dq_dNrgStateLayerSurfVec, &
      flux_data%var(iLookFLUX%ILayerLiqFluxSoil)%ixStart,flux_data%var(iLookFLUX%ILayerLiqFluxSoil)%ixEnd,&
      dq_dHydStateAbove,dq_dNrgStateAbove, &
      flux_data%dat, &
      scalarGroundEvaporation, dq_dHydStateBelow, dq_dNrgStateBelow,tempVec)


  end associate

  associate(&
    dPsiLiq_dTemp => deriv_data%var(iLookDERIV%dPsiLiq_dTemp)%dat,&
    mLayerHeight => prog_data%var(iLookPROG%mLayerHeight)%dat, &
    dq_dHydStateBelow => deriv_data%var(iLookDERIV%dq_dHydStateBelow)%dat, &
    dq_dNrgStateBelow => deriv_data%var(iLookDERIV%dq_dNrgStateBelow)%dat, &
    dq_dHydStateAbove => deriv_data%var(iLookDERIV%dq_dHydStateAbove)%dat,&
    dq_dNrgStateAbove => deriv_data%var(iLookDERIV%dq_dNrgStateAbove)%dat)
    call compute_interface_fluxes_derivatives<<<blocks,threads>>>(&
      nGRU, nSoil, nSnow, mLayerMatricHeadLiqTrial, mLayerHeight, &
      dPsiLiq_dTemp, dHydCond_dTemp, flux_data%dat,&
      flux_data%var(iLookFLUX%mLayerHydCond)%ixstart,flux_data%var(iLookFLUX%mLayerHydCond)%ixend, &
      dHydCond_dMatric,iLayerHydCond, &
      flux_data%var(iLookFLUX%ILayerLiqFluxSoil)%ixStart,flux_data%var(iLookFLUX%ILayerLiqFluxSoil)%ixEnd, &
      dq_dHydStateAbove, dq_dHydStateBelow, &
      dq_dNrgStateAbove, dq_dNrgStateBelow)
  end associate

  associate(&
    zScale_TOPMODEL => mpar_data%var(iLookPARAM%zScale_TOPMODEL)%dat(1,:), &
    kAnisotropic => mpar_data%var(iLookPARAM%kAnisotropic)%dat(1,:), &
    lowerBoundHead => mpar_data%var(iLookPARAM%lowerBoundHead)%dat(1,:), &
    vGn_alpha => mpar_data%var(iLookPARAM%vGn_alpha)%dat, &
    vGn_n => mpar_data%var(iLookPARAM%vGn_n)%dat, &
    scalarVGn_m => diag_data%var(iLookDIAG%scalarVGn_m)%dat, &
    mLayerDepth => prog_data%var(iLookPROG%mLayerDepth)%dat, &
    mLayerHeight => prog_data%var(iLookPROG%mLayerHeight)%dat, &
    mLayerdPsi_dTheta => deriv_data%var(iLookDERIV%mLayerdPsi_dTheta)%dat,&
    dPsiLiq_dTemp => deriv_data%var(iLookDERIV%dPsiLiq_dTemp)%dat,&
    dq_dHydStateBelow => deriv_data%var(iLookDERIV%dq_dHydStateBelow)%dat, &
    dq_dNrgStateBelow => deriv_data%var(iLookDERIV%dq_dNrgStateBelow)%dat, &
    dq_dHydStateAbove => deriv_data%var(iLookDERIV%dq_dHydStateAbove)%dat,&
    dq_dNrgStateAbove => deriv_data%var(iLookDERIV%dq_dNrgStateAbove)%dat)

      call compute_drainage_flux<<<blocks,threads>>>(nGRU,nSoil,decisions%bcLowrSoiH,iLayerHydCond, &
        iceImpedeFac,dHydCond_dTemp,dHydCond_dMatric,mLayerMatricHeadLiqTrial,nSnow,&
        kAnisotropic,vGn_alpha,vGn_n,scalarVGn_m,zScale_TOPMODEL,lowerBoundHead,&
        flux_data%dat,&
        flux_data%var(iLookFLUX%mLayerHydCond)%ixstart,flux_data%var(iLookFLUX%mLayerHydCond)%ixend,&
        flux_data%var(iLookFLUX%ILayerLiqFluxSoil)%ixStart,flux_data%var(iLookFLUX%ILayerLiqFluxSoil)%ixEnd,&
        flux_data%var(iLookFLUX%ILayerSatHydCond)%ixStart,flux_data%var(iLookFLUX%ILayerSatHydCond)%ixEnd,&
        mLayerHeight,mLayerDepth,&
        dq_dHydStateAbove,dq_dNrgStateAbove,mLayerdPsi_dTheta,dPsiLiq_dTemp,dq_dHydStateBelow,dq_dNrgStateBelow)
  end associate
  ! end if
 end subroutine update_soilLiqFlx

 subroutine finalize_soilLiqFlx
  ! **** Final operations for soilLiqFlx module subroutine ****
 
  ! final error control check for robustness
  associate(&
   err          => out_soilLiqFlx % err,                         & ! intent(out): error code
   message      => out_soilLiqFlx % cmessage                     & ! intent(out): error message
  &)
   if (err/=0) then; message=trim(message)//trim("finalize_soilLiqFlx: final error check failed"); return_flag=.true.; return; end if
  end associate
 end subroutine finalize_soilLiqFlx

end subroutine soilLiqFlx


attributes(global) subroutine initialize_soilLiqFlx_kernel(nGRU,maxSnowLayers,nRoots,iLayerHeight,nSnow,rootingDepth,nSoil,ixIce,mLayerVolFracIceTrial)
  use initialize_device,only:get_iGRU
  integer(i4b),value :: nGRU,nSoil,maxSnowLayers
  integer(i4b) :: nRoots(:),nSnow(:),ixIce(:)
  real(rkind) :: iLayerHeight(0:nSoil+maxSnowLayers+1,nGRU)
  real(rkind) :: rootingDepth(:)
  real(rkind) :: mLayerVolFracIceTrial(nSoil+maxSnowLayers+1,nGRU)

  integer(i4b) :: iGRU,iLayer

  iGRU = get_iGRU()

  if (iGRU .gt. nGRU) return

  ! ** identify the number of layers that contain roots **
  nRoots(iGRU) = 0
  do iLayer=0,nSoil-1
    if (iLayerHeight(nSnow(iGRU) + iLayer,iGRU) < rootingDepth(iGRU) - verySmall) nRoots(iGRU) = nRoots(iGRU) + 1
  end do

  ! ** identify lowest soil layer with ice **
  ! NOTE: cannot use count because there may be an unfrozen wedge
  ixIce(iGRU) = 0
  do iLayer=1,nSoil
    if (mLayerVolFracIceTrial(iLayer+nSnow(iGRU),iGRU) > verySmaller) ixIce(iGRU) = iLayer
   end do

end subroutine

  attributes(global) subroutine compute_transpiration_sink(nGRU, nSoil, &
    scalarTranspireLim, mLayerRootDensity, mLayerTranspireLim, mLayerTranspireFrac, &
    ixBcUpperSoilHydrology, &
    flux_data, &
    scalarCanopyTranspiration, mLayerTranspire_start, &
    mLayerdTrans_dCanWat, mLayerdTrans_dTCanair, mLayerdTrans_dTCanopy, mLayerdTrans_dTGround, &
    dCanopyTrans_dCanWat, dCanopyTrans_dTCanair, dCanopyTrans_dTCanopy, dCanopyTrans_dTGround)
    ! **** Compute the transpiration sink term ****
    integer(i4b),value :: nGRU, nSoil
    real(rkind),intent(in) :: scalarTranspireLim(:)  ! intent(in): weighted average of the transpiration limiting factor (-)
    real(rkind),intent(in) :: mLayerRootDensity(:,:)   ! intent(in): root density in each layer (-)
    real(rkind),intent(in) :: mLayerTranspireLim(:,:)  ! intent(in): transpiration limiting factor in each layer (-)
    real(rkind),intent(inout) :: mLayerTranspireFrac(:,:)
    ! intent(in): index of the upper boundary conditions for soil hydrology
    integer(i4b),intent(in) :: ixBcUpperSoilHydrology
    real(rkind),intent(inout) :: flux_data(:,:)
    ! intent(inout)
    integer(i4b),intent(in),value :: scalarCanopyTranspiration  ! canopy transpiration (kg m-2 s-1)
    integer(i4b),intent(in),value :: mLayerTranspire_start         ! transpiration loss from each soil layer (m s-1)
    ! intent(inout): derivatives in the soil layer transpiration flux ...
    real(rkind),intent(inout) :: mLayerdTrans_dCanWat(:,:)    ! ... w.r.t. canopy total water
    real(rkind),intent(inout) :: mLayerdTrans_dTCanair(:,:)   ! ... w.r.t. canopy air temperature
    real(rkind),intent(inout) :: mLayerdTrans_dTCanopy(:,:)   ! ... w.r.t. canopy temperature
    real(rkind),intent(inout) :: mLayerdTrans_dTGround(:,:)   ! ... w.r.t. ground temperature
    ! intent(in): derivative in canopy transpiration ...
    real(rkind),intent(in) :: dCanopyTrans_dCanWat(:)       ! ... w.r.t. canopy total water content (s-1)
    real(rkind),intent(in) :: dCanopyTrans_dTCanair(:)      ! ... w.r.t. canopy air temperature (kg m-2 s-1 K-1)
    real(rkind),intent(in) :: dCanopyTrans_dTCanopy(:)      ! ... w.r.t. canopy temperature (kg m-2 s-1 K-1)
    real(rkind),intent(in) :: dCanopyTrans_dTGround(:)      ! ... w.r.t. ground temperature (kg m-2 s-1 K-1)

    integer(i4b) :: iGRU

    iGRU = (blockidx%x-1) * blockdim%x + threadidx%x

    if (iGRU .gt. nGRU) return
    call update_transpiration_loss_fraction(scalarTranspireLim(iGRU), &
      mLayerRootDensity(:,iGRU), mLayerTranspireLim(:,iGRU), mLayerTranspireFrac(:,iGRU))

      call update_transpiration_loss(ixBcUpperSoilHydrology, &
      flux_data(scalarCanopyTranspiration,iGRU), flux_data(mLayerTranspire_start:mLayerTranspire_start+nSoil-1,iGRU), &
      mLayerdTrans_dCanWat(:,iGRU), mLayerdTrans_dTCanair(:,iGRU), mLayerdTrans_dTCanopy(:,iGRU), mLayerdTrans_dTGround(:,iGRU), &
      dCanopyTrans_dCanWat(iGRU), dCanopyTrans_dTCanair(iGRU), dCanopyTrans_dTCanopy(iGRU), dCanopyTrans_dTGround(iGRU), &
      mLayerTranspireFrac(:,iGRU))

  end subroutine compute_transpiration_sink


 HDATTR subroutine update_transpiration_loss_fraction &
#ifdef _CUDA
 (scalarTranspireLim,mLayerRootDensity,mLayerTranspireLim, mLayerTranspireFrac)
#else
  ()
#endif
  ! **** Update the fraction of transpiration loss from each soil layer *****
#ifdef _CUDA
  real(rkind) :: scalarTranspireLim
  real(rkind) :: mLayerRootDensity(:), mLayerTranspireLim(:)
  real(rkind) :: mLayerTranspireFrac(:)
#else
  associate(&
   scalarTranspireLim => diag_data%var(iLookDIAG%scalarTranspireLim)%dat(1), & ! intent(in): weighted average of the transpiration limiting factor (-)
   mLayerRootDensity  => diag_data%var(iLookDIAG%mLayerRootDensity)%dat,     & ! intent(in): root density in each layer (-)
   mLayerTranspireLim => diag_data%var(iLookDIAG%mLayerTranspireLim)%dat     & ! intent(in): transpiration limiting factor in each layer (-)
  &)
#endif
   ! transpiration may be non-zero even if the soil moisture limiting factor is zero
   if (scalarTranspireLim > tiny(scalarTranspireLim)) then 
    mLayerTranspireFrac(:) = mLayerRootDensity(:)*mLayerTranspireLim(:)/scalarTranspireLim
   else ! possibility of non-zero conductance and therefore transpiration in this case
    mLayerTranspireFrac(:) = mLayerRootDensity(:) / sum(mLayerRootDensity)
   end if
#ifndef _CUDA
  end associate
#endif
 end subroutine update_transpiration_loss_fraction

 HDATTR subroutine update_transpiration_loss &
#ifdef _CUDA
 (ixBcUpperSoilHydrology,scalarCanopyTranspiration,mLayerTranspire, &
 mLayerdTrans_dCanWat, mLayerdTrans_dTCanair, &
 mLayerdTrans_dTCanopy, mLayerdTrans_dTGround, &
 dCanopyTrans_dCanWat, dCanopyTrans_dTCanair, &
 dCanopyTrans_dTCanopy, dCanopyTrans_dTGround, &
 mLayerTranspireFrac)
#else
 ()
#endif
  ! **** Update transpiration loss from each soil layer (kg m-2 s-1 --> m s-1)*****
#ifdef _CUDA
  integer(i4b),intent(in) :: ixBcUpperSoilHydrology
  real(rkind) :: scalarCanopyTranspiration,mLayerTranspire(:)
  real(rkind) :: mLayerdTrans_dCanWat(:), mLayerdTrans_dTCanair(:)
  real(rkind) :: mLayerdTrans_dTCanopy(:), mLayerdTrans_dTGround(:)
  real(rkind) :: dCanopyTrans_dCanWat, dCanopyTrans_dTCanair
  real(rkind) :: dCanopyTrans_dTCanopy, dCanopyTrans_dTGround
  real(rkind) :: mLayerTranspireFrac(:)
#else
  associate(&
   scalarCanopyTranspiration => in_soilLiqFlux % scalarCanopyTranspiration, & ! canopy transpiration (kg m-2 s-1)
   mLayerTranspire           => io_soilLiqFlux % mLayerTranspire,   & ! transpiration loss from each soil layer (m s-1)
   ! intent(inout): derivatives in the soil layer transpiration flux ...
   mLayerdTrans_dCanWat  => io_soilLiqFlux % mLayerdTrans_dCanWat,  & ! ... w.r.t. canopy total water
   mLayerdTrans_dTCanair => io_soilLiqFlux % mLayerdTrans_dTCanair, & ! ... w.r.t. canopy air temperature
   mLayerdTrans_dTCanopy => io_soilLiqFlux % mLayerdTrans_dTCanopy, & ! ... w.r.t. canopy temperature
   mLayerdTrans_dTGround => io_soilLiqFlux % mLayerdTrans_dTGround, & ! ... w.r.t. ground temperature
   ! intent(in): derivative in canopy transpiration ...
   dCanopyTrans_dCanWat  => in_soilLiqFlux % dCanopyTrans_dCanWat,  & ! ... w.r.t. canopy total water content (s-1)
   dCanopyTrans_dTCanair => in_soilLiqFlux % dCanopyTrans_dTCanair, & ! ... w.r.t. canopy air temperature (kg m-2 s-1 K-1)
   dCanopyTrans_dTCanopy => in_soilLiqFlux % dCanopyTrans_dTCanopy, & ! ... w.r.t. canopy temperature (kg m-2 s-1 K-1)
   dCanopyTrans_dTGround => in_soilLiqFlux % dCanopyTrans_dTGround, & ! ... w.r.t. ground temperature (kg m-2 s-1 K-1)
   ! intent(in): index of the upper boundary conditions for soil hydrology
   ixBcUpperSoilHydrology => model_decisions(iLookDECISIONS%bcUpprSoiH)%iDecision & 
  &)
#endif
   if (ixBcUpperSoilHydrology==prescribedHead) then ! special case of prescribed head -- no transpiration
    mLayerTranspire(:)      = 0._rkind
    ! derivatives in transpiration w.r.t. canopy state variables
    mLayerdTrans_dCanWat(:) = 0._rkind
    mLayerdTrans_dTCanair(:)= 0._rkind
    mLayerdTrans_dTCanopy(:)= 0._rkind
    mLayerdTrans_dTGround(:)= 0._rkind
   else
    mLayerTranspire(:) = mLayerTranspireFrac(:)*scalarCanopyTranspiration/iden_water
    ! * derivatives in transpiration w.r.t. canopy state variables *
    mLayerdTrans_dCanWat(:)  = mLayerTranspireFrac(:)*dCanopyTrans_dCanWat /iden_water
    mLayerdTrans_dTCanair(:) = mLayerTranspireFrac(:)*dCanopyTrans_dTCanair/iden_water
    mLayerdTrans_dTCanopy(:) = mLayerTranspireFrac(:)*dCanopyTrans_dTCanopy/iden_water
    mLayerdTrans_dTGround(:) = mLayerTranspireFrac(:)*dCanopyTrans_dTGround/iden_water
   end if
#ifndef _CUDA
  end associate
#endif
 end subroutine update_transpiration_loss

  attributes(global) subroutine compute_surface_infiltration(nGRU,firstSplitOper, bc_upper, surfRun_IE, surfRun_SE,ixInfRateMax,ix_groundwatr,bc_lower,nRoots,nSoil,ixIce,nSnow,nLayers,&
    FUSE_Ac_max, FUSE_phi_tens, FUSE_b, FUSE_lambda, FUSE_chi, FUSE_mu, FUSE_n, &
    scalarRainPlusMelt, &
    mLayerVolFracLiq, mLayerTemp, mLayerMatricHead, mLayerVolFracIce, &
    mLayerDepth, iLayerHeight, &
    upperBoundHead, &
    surfaceSatHydCond_start, dHydCond_dTemp, iceImpedeFac, &
    vGn_alpha, vGn_n, vGn_m, theta_sat, rootingDepth, &
    zScale_TOPMODEL, wettingFrontSuction, qSurfScale, soilIceScale, soilIceCV, &
    dTheta_dTk, dTheta_dPsi, &
    surfaceHydCond, &
    scalarSurfaceRunoff, scalarSurfaceRunoff_IE, scalarSurfaceRunoff_SE, scalarSurfaceInfiltration, &
    xMaxInfilRate, scalarInfilArea, scalarFrozenArea,scalarSaturatedArea, &
    scalarSoilControl, dq_dHydStateVec, dq_dNrgStateVec, &
    iLayerLiqFluxSoil_start,iLayerLiqFluxSoil_end,dq_dHydStateAbove,dq_dNrgStateAbove, &
    flux_data, &
    scalarGroundEvaporation, dq_dHydStateBelow, dq_dNrgStateBelow,tempVec)
   use initialize_device,only:get_iGRU
   integer(i4b),value :: nGRU
   logical(lgt),intent(in),value :: firstSplitOper ! flag indicating if desire to compute infiltration
   integer(i4b),intent(in) :: bc_upper ! index defining the type of boundary conditions
   integer(i4b),intent(in) :: surfRun_IE ! index defining the infiltration excess surface runoff method
   integer(i4b),intent(in) :: surfRun_SE ! index defining the saturation excess surface runoff method
   integer(i4b),intent(in) :: ixInfRateMax ! index defining the maximum infiltration rate method (GreenAmpt, topmodel_GA, noInfiltrationExcess)
   integer(i4b),intent(in) :: ix_groundwatr, bc_lower
   integer(i4b),intent(in) :: nRoots(:)          ! number of layers that contain roots
   integer(i4b),intent(in),value :: nSoil           ! number of soil layers
   integer(i4b),intent(in) :: ixIce(:)           ! index of lowest ice layer
   integer(i4b),intent(in) :: nSnow(:),nLayers(:)
   ! input: parameters
   real(rkind),intent(in) :: FUSE_Ac_max(:), FUSE_phi_tens(:)
   real(rkind),intent(in) :: FUSE_b(:)
   real(rkind),intent(in) :: FUSE_lambda(:)
   real(rkind),intent(in) :: FUSE_chi(:)
   real(rkind),intent(in) :: FUSE_mu(:)
   real(rkind),intent(in) :: FUSE_n(:)
   ! input: rain plus melt
   integer(i4b),value :: scalarRainPlusMelt ! rain plus melt  (m s-1)
   ! input: state and diagnostic variables
   real(rkind),intent(in) :: mLayerVolFracLiq(:,:)  ! volumetric liquid water content in each soil layer (-)
   real(rkind),intent(in) :: mLayerTemp(:,:)          ! temperature (K)
   real(rkind),intent(in) :: mLayerMatricHead(:,:)    ! matric head in each soil layer (m)
   real(rkind),intent(in) :: mLayerVolFracIce(:,:)     ! volumetric ice content in each soil layer (-)
   ! input: depth of upper-most soil layer (m)
   real(rkind),intent(in) :: mLayerDepth(:,:)   ! depth of upper-most soil layer (m)
   real(rkind),intent(in) :: iLayerHeight(0:,:)      ! height at the interface of each layer for soil layers only (m)
   ! input: diriclet boundary conditions
   real(rkind),intent(in) :: upperBoundHead(:)    ! upper boundary condition for matric head (m)
   ! input: transmittance
   integer(i4b),intent(in),value :: surfaceSatHydCond_start
   real(rkind),intent(in) :: dHydCond_dTemp(:,:)     ! derivative in hydraulic conductivity w.r.t temperature (m s-1 K-1)
   real(rkind),intent(in) :: iceImpedeFac(:,:)       ! ice impedence factor in the upper-most soil layer (-)
   ! input: soil parameters
   real(rkind),intent(in) :: vGn_alpha(:,:)            ! van Genuchten "alpha" parameter (m-1)
   real(rkind),intent(in) :: vGn_n(:,:)                ! van Genuchten "n" parameter (-)
   real(rkind),intent(in) :: vGn_m(:,:)                ! van Genuchten "m" parameter (-)
   real(rkind),intent(in) :: theta_sat(:,:)            ! soil porosity (-)
   real(rkind),intent(in) :: rootingDepth(:)         ! rooting depth (m)
   real(rkind),intent(in) :: zScale_TOPMODEL(:)      ! scaling factor used to describe decrease in hydraulic conductivity with depth (m)
   real(rkind),intent(in) :: wettingFrontSuction(:)  ! Green-Ampt wetting front suction (m)
   real(rkind),intent(in) :: qSurfScale(:) ! scaling factor in the surface runoff parameterization (-)
   real(rkind),intent(in) :: soilIceScale(:)         ! soil ice scaling factor in Gamma distribution used to define frozen area (m)
   real(rkind),intent(in) :: soilIceCV(:)            ! soil ice CV in Gamma distribution used to define frozen area (-)
   ! input: pre-computed derivatives in ...
   real(rkind),intent(in) :: dTheta_dTk(:,:)          ! ... volumetric liquid water content w.r.t. temperature (K-1)
   real(rkind),intent(in) :: dTheta_dPsi(:,:)         ! ... the soil water characteristic w.r.t. psi (m-1)
   ! input-output: hydraulic conductivity and diffusivity at the surface
   ! NOTE: intent(inout) because infiltration may only be computed for the first iteration
   real(rkind),intent(inout) :: surfaceHydCond(0:,:)  ! hydraulic conductivity (m s-1)
   ! output: runoff and infiltration
   integer(i4b),value :: scalarSurfaceRunoff        ! surface runoff (m s-1)
   integer(i4b),value :: scalarSurfaceRunoff_IE     ! infiltration excess surface runoff (m s-1)
   integer(i4b),value :: scalarSurfaceRunoff_SE     ! saturation excess surface runoff (m s-1)
   integer(i4b),value :: scalarSurfaceInfiltration  ! surface infiltration (m s-1)
   ! input-output
   integer(i4b),value :: xMaxInfilRate
   real(rkind),intent(inout) :: scalarInfilArea(:), scalarFrozenArea(:),scalarSaturatedArea(:)
   ! output: derivatives in surface infiltration w.r.t. ...
   real(rkind),intent(inout) :: scalarSoilControl(:)   ! soil control on infiltration for derivative
   real(rkind),intent(inout) :: dq_dHydStateVec(0:,:)     ! ... hydrology state in above soil snow or canopy and every soil layer (m s-1 or s-1)
   real(rkind),intent(inout) :: dq_dNrgStateVec(0:,:)     ! ... energy state in above soil snow or canopy and every soil layer  (m s-1 K-1)
   integer(i4b),intent(in),value :: iLayerLiqFluxSoil_start, iLayerLiqFluxSoil_end
   real(rkind),intent(inout) :: dq_dHydStateAbove(0:,:), dq_dNrgStateAbove(0:,:)
   integer(i4b),intent(in),value :: scalarGroundEvaporation
   real(rkind),intent(inout) :: flux_data(:,:)
   real(rkind),intent(inout) :: dq_dHydStateBelow(0:,:), dq_dNrgStateBelow(0:,:)
   real(rkind),intent(inout) :: tempVec(:,:,:)

    integer(i4b) :: iGRU
    iGRU = get_iGRU()
    if (iGRU .gt. nGRU) return

    call initialize_compute_surface_infiltration(dq_dHydStateAbove(:,iGRU), dq_dNrgStateAbove(:,iGRU))
    call surfaceFlux(firstSplitOper, bc_upper, surfRun_IE, surfRun_SE,ixInfRateMax,ix_groundwatr,bc_lower,nRoots(iGRU),nSoil,ixIce(iGRU),&
  FUSE_Ac_max(iGRU), FUSE_phi_tens(iGRU), FUSE_b(iGRU), FUSE_lambda(iGRU), FUSE_chi(iGRU), FUSE_mu(iGRU), FUSE_n(iGRU), &
  flux_data(scalarRainPlusMelt,iGRU), &
  mLayerMatricHead(1,iGRU), mLayerVolFracLiq(nSnow(iGRU)+1:nLayers(iGRU),iGRU), mLayerTemp(nSnow(iGRU)+1:nLayers(iGRU),iGRU), mLayerMatricHead(:,iGRU), mLayerVolFracIce(nSnow(iGRU)+1:nLayers(iGRU),iGRU), &
  mLayerDepth(nSnow(iGRU)+1:nLayers(iGRU),iGRU), iLayerHeight(nSnow(iGRU):nLayers(iGRU),iGRU), &
  upperBoundHead(iGRU), &
  flux_data(surfaceSatHydCond_start,iGRU), dHydCond_dTemp(1,iGRU), iceImpedeFac(1,iGRU), &
  vGn_alpha(1,iGRU), vGn_n(1,iGRU), vGn_m(1,iGRU), theta_sat(1,iGRU), rootingDepth(iGRU), &
  zScale_TOPMODEL(iGRU), wettingFrontSuction(iGRU), qSurfScale(iGRU), soilIceScale(iGRU), soilIceCV(iGRU), &
  dTheta_dTk(:,iGRU), dTheta_dPsi(:,iGRU), &
  surfaceHydCond(0,iGRU), &
  flux_data(scalarSurfaceRunoff,iGRU), flux_data(scalarSurfaceRunoff_IE,iGRU), flux_data(scalarSurfaceRunoff_SE,iGRU), flux_data(scalarSurfaceInfiltration,iGRU), &
  flux_data(xMaxInfilRate,iGRU), scalarInfilArea(iGRU), scalarFrozenArea(iGRU), scalarSaturatedArea(iGRU), &
  scalarSoilControl(iGRU), dq_dHydStateVec(:,iGRU), dq_dNrgStateVec(:,iGRU),tempVec(:,:,iGRU))
    call finalize_compute_surface_infiltration(flux_data(iLayerLiqFluxSoil_start:iLayerLiqFluxSoil_end,iGRU), flux_data(scalarGroundEvaporation,iGRU), flux_data(scalarSurfaceInfiltration,iGRU), dq_dHydStateBelow(:,iGRU), dq_dNrgStateBelow(:,iGRU))
  end subroutine

  HDATTR subroutine initialize_compute_surface_infiltration &
#ifdef _CUDA
  (dq_dHydStateAbove, dq_dNrgStateAbove)
#else
  (in_surfaceFlux,io_surfaceFlux)
#endif
  ! **** Initialize operations for compute_surface_infiltration ****
#ifdef _CUDA
  real(rkind) :: dq_dHydStateAbove(0:), dq_dNrgStateAbove(0:)
#else
  type(in_type_surfaceFlux),intent(out) :: in_surfaceFlux
  type(io_type_surfaceFlux),intent(out) :: io_surfaceFlux
  ! set derivative w.r.t. state above to zero (does not exist)
  associate(&
   ! intent(inout): flux derivatives ... 
   dq_dHydStateAbove => io_soilLiqFlux % dq_dHydStateAbove,& ! ... in layer interfaces w.r.t. state variables in the layer above
   dq_dNrgStateAbove => io_soilLiqFlux % dq_dNrgStateAbove & ! ... w.r.t. temperature in the layer above (m s-1 K-1)
  &)
#endif
   dq_dHydStateAbove(0) = 0._rkind
   dq_dNrgStateAbove(0) = 0._rkind
#ifndef _CUDA
  end associate

  ! compute surface flux and its derivative...
  call in_surfaceFlux % initialize(nRoots,ixIce,nSoil,ibeg,iend,in_soilLiqFlux,io_soilLiqFlux,&
                                 &model_decisions,prog_data,mpar_data,flux_data,diag_data,&
                                 &iLayerHeight,dHydCond_dTemp,iceImpedeFac)
  call io_surfaceFlux % initialize(nSoil,io_soilLiqFlux,iLayerHydCond)
#endif
 end subroutine initialize_compute_surface_infiltration

 HDATTR subroutine finalize_compute_surface_infiltration&
#ifdef _CUDA
  (iLayerLiqFluxSoil,scalarGroundEvaporation,scalarSurfaceInfiltration,dq_dHydStateBelow,dq_dNrgStateBelow)
#else
 (io_surfaceFlux,out_surfaceFlux)
#endif
  ! **** Finalize operations for compute_surface_infiltration ****
#ifdef _CUDA
  real(rkind) :: iLayerLiqFluxSoil(0:)
  real(rkind) :: scalarGroundEvaporation, scalarSurfaceInfiltration
  real(rkind) :: dq_dHydStateBelow(0:), dq_dNrgStateBelow(0:)
#else
  type(io_type_surfaceFlux) ,intent(in) :: io_surfaceFlux
  type(out_type_surfaceFlux),intent(in) :: out_surfaceFlux
#endif

  ! interface object data components with local name space
#ifndef _CUDA
  call  io_surfaceFlux % finalize(nSoil,io_soilLiqFlux,iLayerHydCond)
  associate(&
   err     => out_soilLiqFlux % err,     & ! error code
   message => out_soilLiqFlux % cmessage & ! error message
  &)
   call out_surfaceFlux % finalize(io_soilLiqFlux,err,cmessage)
   if(err/=0)then; message=trim(message)//trim(cmessage); return_flag=.true.; return; end if
  end associate
  ! include base soil evaporation as the upper boundary flux
  associate(&
   iLayerLiqFluxSoil         => io_soilLiqFlux % iLayerLiqFluxSoil,      & ! liquid flux at soil layer interfaces (m s-1)
   scalarGroundEvaporation   => in_soilLiqFlux % scalarGroundEvaporation,& ! ground evaporation (kg m-2 s-1)
   scalarSurfaceInfiltration => io_soilLiqFlux % scalarInfiltration,     & ! surface infiltration rate (m s-1)
   dq_dHydStateBelow         => io_soilLiqFlux % dq_dHydStateBelow,      & ! derivative in the flux in layer interfaces w.r.t. state variables in the layer below
   dq_dNrgStateBelow         => io_soilLiqFlux % dq_dNrgStateBelow       & ! derivatives in the flux w.r.t. temperature in the layer below (m s-1 K-1)
  &)
#endif
   iLayerLiqFluxSoil(0) = scalarGroundEvaporation/iden_water + scalarSurfaceInfiltration

   dq_dHydStateBelow(0) = 0._rkind ! contribution will be in dq_dHydStateLayerSurfVec(1)
   dq_dNrgStateBelow(0) = 0._rkind ! contribution will be in dq_dNrgStateLayerSurfVec(1)
#ifndef _CUDA
  end associate
#endif
 end subroutine finalize_compute_surface_infiltration

attributes(global) subroutine compute_interface_fluxes_derivatives(&
  nGRU, nSoil, nSnow, mLayerMatricHeadLiqTrial, mLayerHeight, &
  dPsiLiq_dTemp, dHydCond_dTemp, flux_data,mLayerHydCond_start,mLayerHydCond_end, &
  dHydCond_dMatric,iLayerHydCond, &
  iLayerLiqFluxSoil_start,iLayerLiqFluxSoil_end, &
  dq_dHydStateAbove, dq_dHydStateBelow, &
  dq_dNrgStateAbove, dq_dNrgStateBelow)
  ! **** compute fluxes and derivatives at layer interfaces ****
  use initialize_device,only:get_iGRU

  integer(i4b),intent(in),value :: nGRU
  integer(i4b),intent(in),value :: nSoil
  integer(i4b),intent(in) :: nSnow(:)
  real(rkind) :: mLayerMatricHeadLiqTrial(:,:)
  real(rkind) :: mLayerHeight(0:,:)
  real(rkind) :: dPsiLiq_dTemp(:,:), dHydCond_dTemp(:,:)
  real(rkind) :: flux_data(:,:)
  integer(i4b),intent(in),value :: mLayerHydCond_start,mLayerHydCond_end
  real(rkind) :: dHydCond_dMatric(:,:), iLayerHydCond(:,:)
  integer(i4b),intent(in),value :: iLayerLiqFluxSoil_start,iLayerLiqFluxSoil_end
  real(rkind) :: dq_dHydStateAbove(0:,:), dq_dHydStateBelow(0:,:)
  real(rkind) :: dq_dNrgStateAbove(0:,:), dq_dNrgStateBelow(0:,:)

  integer(i4b) :: iGRU
  integer(i4b) :: iLayer
  iGRU = get_iGRU()

  if (iGRU .gt. nGRU) return
  
  ! computing flux at the bottom of the layer
  do iLayer=1,nSoil-1
    call update_compute_interface_fluxes_derivatives(iLayer,nSnow(iGRU),&
      mLayerMatricHeadLiqTrial(:,iGRU), mLayerHeight(:,iGRU), &
      dPsiLiq_dTemp(:,iGRU), dHydCond_dTemp(:,iGRU), &
      flux_data(mLayerHydCond_start:mLayerHydCond_end,iGRU), dHydCond_dMatric(:,iGRU), &
      iLayerHydCond(:,iGRU), flux_data(iLayerLiqFluxSoil_start:iLayerLiqFluxSoil_end,iGRU), &
      dq_dHydStateAbove(:,iGRU), dq_dHydStateBelow(:,iGRU), &
      dq_dNrgStateAbove(:,iGRU), dq_dNrgStateBelow(:,iGRU))
  end do

end subroutine compute_interface_fluxes_derivatives

#ifndef _CUDA
 subroutine initialize_compute_interface_fluxes_derivatives(in_iLayerFlux)
  ! **** Initialize operations for compute_interface_fluxes_derivatives subroutine ****
  type(in_type_iLayerFlux),intent(out) :: in_iLayerFlux  ! input data object for iLayerFlux
  ! interface local name space to iLayerFlux input object
  call in_iLayerFlux % initialize(iLayer,nSoil,ibeg,iend,in_soilLiqFlux,io_soilLiqFlux,&
                                 &prog_data,dHydCond_dTemp)
 end subroutine initialize_compute_interface_fluxes_derivatives
#endif

HDATTR subroutine update_compute_interface_fluxes_derivatives &
#ifdef _CUDA
  (iLayer,nSnow,mLayerMatricHeadLiqTrial, mLayerHeight, &
  dPsiLiq_dTemp, dHydCond_dTemp, &
  mLayerHydCond, dHydCond_dMatric, &
  iLayerHydCond, iLayerLiqFluxSoil, &
  dq_dHydStateAbove, dq_dHydStateBelow, &
  dq_dNrgStateAbove, dq_dNrgStateBelow)
#else
  (in_iLayerFlux,out_iLayerFlux)
#endif
  ! **** Update operations for compute_interface_fluxes_derivatives subroutine ****
#ifdef _CUDA
integer(i4b) :: iLayer, nSnow
real(rkind) :: mLayerMatricHeadLiqTrial(:), mLayerHeight(0:)
real(rkind) :: dPsiLiq_dTemp(:), dHydCond_dTemp(:)
real(rkind) :: mLayerHydCond(:), dHydCond_dMatric(:)
real(rkind) :: iLayerHydCond(0:), iLayerLiqFluxSoil(0:)
real(rkind) :: dq_dHydStateAbove(0:), dq_dHydStateBelow(0:)
real(rkind) :: dq_dNrgStateAbove(0:), dq_dNrgStateBelow(0:)
#else
  type(in_type_iLayerFlux) ,intent(in)  :: in_iLayerFlux  ! input data object for iLayerFlux
  type(out_type_iLayerFlux),intent(out) :: out_iLayerFlux ! output data object for iLayerFlux
#endif
  ! compute fluxes at layer interface
  call iLayerFlux(mLayerMatricHeadLiqTrial(iLayer:iLayer+1), &
    mLayerHeight(nSnow+iLayer:nSnow+iLayer+1), &
    dPsiLiq_dTemp(iLayer:iLayer+1), dHydCond_dTemp(iLayer:iLayer+1), &
    mLayerHydCond(iLayer:iLayer+1), &
    dHydCond_dMatric(iLayer:iLayer+1), &
    iLayerHydCond(iLayer), &
    iLayerLiqFluxSoil(iLayer), &
    dq_dHydStateAbove(iLayer), dq_dHydStateBelow(iLayer), &
    dq_dNrgStateAbove(iLayer), dq_dNrgStateBelow(iLayer))
 end subroutine update_compute_interface_fluxes_derivatives


#ifndef _CUDA
 subroutine finalize_compute_interface_fluxes_derivatives(out_iLayerFlux)
  ! **** Finalize operations for compute_interface_fluxes_derivatives subroutine
  type(out_type_iLayerFlux),intent(in) :: out_iLayerFlux ! output data object for iLayerFlux
  ! interface iLayerFlux output object to local name space
  associate(&
   err     => out_soilLiqFlux % err,                       & ! error code
   message => out_soilLiqFlux % cmessage                   & ! error message
  &)
   call out_iLayerFlux % finalize(iLayer,nSoil,io_soilLiqFlux,iLayerHydCond,err,cmessage)
   if(err/=0)then; message=trim(message)//trim(cmessage); return_flag=.true.; return; end if
  end associate
 end subroutine finalize_compute_interface_fluxes_derivatives
#endif


attributes(global) subroutine compute_drainage_flux(nGRU,nSoil,bc_lower,iLayerHydCond, &
  iceImpedeFac,dHydCond_dTemp,dHydCond_dMatric,mLayerMatricHeadLiqTrial,nSnow,&
  kAnisotropic,vGn_alpha,vGn_n,vGn_m,zScale_TOPMODEL,lowerBoundHead,&
  flux_data, &
  mLayerHydCond_start,mLayerHydCond_end,iLayerLiqFluxSoil_start,iLayerLiqFluxSoil_end,iLayerSatHydCond_start,iLayerSatHydCond_end,&
  mLayerHeight,mLayerDepth,&
  dq_dHydStateAbove,dq_dNrgStateAbove,mLayerdPsi_dTheta,dPsiLiq_dTemp,dq_dHydStateBelow,dq_dNrgStateBelow)
  use initialize_device,only:get_iGRU
  integer(i4b),intent(in),value :: nGRU
    integer(i4b),value :: nSoil,nGRU
  integer(i4b) :: bc_lower
  integer(i4b) :: nSnow(:)
  real(rkind) :: iLayerHydCond(0:,:)
  real(rkind) :: iceImpedeFac(:,:), dHydCond_dTemp(:,:),dHydCond_dMatric(:,:)
  real(rkind) :: mLayerMatricHeadLiqTrial(:,:)
  real(rkind) :: kAnisotropic(:),vGn_alpha(:,:),vGn_n(:,:),vGn_m(:,:),zScale_TOPMODEL(:),lowerBoundHead(:)
  real(rkind) :: flux_data(:,:)
  integer(i4b),intent(in),value :: mLayerHydCond_start,mLayerHydCond_end,iLayerLiqFluxSoil_start,iLayerLiqFluxSoil_end,iLayerSatHydCond_start,iLayerSatHydCond_end
  real(rkind) :: mLayerHeight(0:,:),mLayerDepth(:,:)
  real(rkind) :: dq_dHydStateAbove(0:,:),dq_dNrgStateAbove(0:,:),mLayerdPsi_dTheta(:,:),dPsiLiq_dTemp(:,:)
  real(rkind) :: dq_dHydStateBelow(0:,:), dq_dNrgStateBelow(0:,:)

  integer(i4b) :: iGRU
  iGRU = get_iGRU()
  if (iGRU .gt. nGRU) return
  call update_compute_drainage_flux(nGRU,nSoil,bc_lower,iLayerHydCond, &
  iceImpedeFac,dHydCond_dTemp,dHydCond_dMatric,mLayerMatricHeadLiqTrial,nSnow,&
  kAnisotropic,vGn_alpha,vGn_n,vGn_m,zScale_TOPMODEL,lowerBoundHead,&
  flux_data(mLayerHydCond_start:mLayerHydCond_end,:),flux_data(iLayerLiqFluxSoil_start:iLayerLiqFluxSoil_end,:),flux_data(iLayerSatHydCond_start:iLayerSatHydCond_end,:),&
  mLayerHeight,mLayerDepth,&
  dq_dHydStateAbove,dq_dNrgStateAbove,dPsiLiq_dTemp)

  call finalize_compute_drainage_flux(dq_dHydStateBelow(:,iGRU), dq_dNrgStateBelow(:,iGRU), nSoil)
end subroutine compute_drainage_flux

#ifndef _CUDA
 subroutine initialize_compute_drainage_flux(in_qDrainFlux)
  ! **** Initialize operations for compute_drainage_flux ****
  type(in_type_qDrainFlux),intent(out) :: in_qDrainFlux
  call in_qDrainFlux % initialize(nSoil,ibeg,iend,in_soilLiqFlux,io_soilLiqFlux,model_decisions,&
                                 &prog_data,mpar_data,flux_data,diag_data,iceImpedeFac,&
                                 &dHydCond_dTemp)
 end subroutine initialize_compute_drainage_flux
#endif

HDATTR subroutine update_compute_drainage_flux &
#ifdef _CUDA
  (nGRU,nSoil,bc_lower,iLayerHydCond, &
  iceImpedeFac,dHydCond_dTemp,dHydCond_dMatric,mLayerMatricHeadLiqTrial,nSnow,&
  kAnisotropic,vGn_alpha,vGn_n,vGn_m,zScale_TOPMODEL,lowerBoundHead,&
  mLayerHydCond,iLayerLiqFluxSoil,iLayerSatHydCond,&
  mLayerHeight,mLayerDepth,&
  dq_dHydStateAbove,dq_dNrgStateAbove,dPsiLiq_dTemp)
#else
  (in_qDrainFlux,out_qDrainFlux)
#endif
  ! **** Update operations for compute_drainage_flux ****
#ifdef _CUDA
  integer(i4b) :: nSoil,nGRU
  integer(i4b) :: bc_lower
  integer(i4b) :: nSnow(:)
  real(rkind) :: iLayerHydCond(0:,:)
  real(rkind) :: iceImpedeFac(:,:), dHydCond_dTemp(:,:),dHydCond_dMatric(:,:)
  real(rkind) :: mLayerMatricHeadLiqTrial(:,:)
  real(rkind) :: kAnisotropic(:),vGn_alpha(:,:),vGn_n(:,:),vGn_m(:,:),zScale_TOPMODEL(:),lowerBoundHead(:)
  real(rkind) :: mLayerHydCond(:,:),iLayerLiqFluxSoil(0:,:),iLayerSatHydCond(0:,:)
  real(rkind) :: mLayerHeight(0:,:),mLayerDepth(:,:)
  real(rkind) :: dq_dHydStateAbove(0:,:),dq_dNrgStateAbove(0:,:),dPsiLiq_dTemp(:,:)
#else
  type(in_type_qDrainFlux) ,intent(in)  :: in_qDrainFlux
  type(out_type_qDrainFlux),intent(out) :: out_qDrainFlux
#endif
  call qDrainFlux &
#ifdef _CUDA
  (nGRU,nSoil,bc_lower,iLayerHydCond, &
  iceImpedeFac,dHydCond_dTemp,dHydCond_dMatric,mLayerMatricHeadLiqTrial,nSnow,&
  kAnisotropic,vGn_alpha,vGn_n,vGn_m,zScale_TOPMODEL,lowerBoundHead,&
  mLayerHydCond,iLayerLiqFluxSoil,iLayerSatHydCond,&
  mLayerHeight,mLayerDepth,&
  dq_dHydStateAbove,dq_dNrgStateAbove,dPsiLiq_dTemp)
#else
  (in_qDrainFlux,out_qDrainFlux)
#endif
 end subroutine update_compute_drainage_flux


HDATTR subroutine finalize_compute_drainage_flux &
#ifdef _CUDA
  (dq_dHydStateBelow, dq_dNrgStateBelow, nSoil)
#else
( out_qDrainFlux)
#endif
  ! **** finalize operations for compute_drainage_flux ****
#ifdef _CUDA
  real(rkind) :: dq_dHydStateBelow(0:), dq_dNrgStateBelow(0:)
  integer(i4b) :: nSoil
#else
  type(out_type_qDrainFlux),intent(in) :: out_qDrainFlux
  associate(&
   err     => out_soilLiqFlux % err,                       & ! error code
   message => out_soilLiqFlux % cmessage                   & ! error message
  &)
   call out_qDrainFlux % finalize(nSoil,io_soilLiqFlux,iLayerHydCond,err,cmessage)
   if(err/=0)then; message=trim(message)//trim(cmessage); return_flag=.true.; return; end if
  end associate

  ! no dependence on the aquifer for drainage currently, but keep this here in case we want to couple some day
  associate(&
   ! derivatives in flux w.r.t. ...
   dq_dHydStateBelow => io_soilLiqFlux % dq_dHydStateBelow,& ! ... hydrology state variables in the layer below
   dq_dNrgStateBelow => io_soilLiqFlux % dq_dNrgStateBelow & ! ... temperature in the layer below (m s-1 K-1)
  &)
#endif
   dq_dHydStateBelow(nSoil) = 0._rkind  ! keep this here in case we want to couple some day....
   dq_dNrgStateBelow(nSoil) = 0._rkind  ! keep this here in case we want to couple some day....
#ifndef _CUDA
  end associate
#endif
 end subroutine finalize_compute_drainage_flux


! ***************************************************************************************************************
! private subroutine diagv_node: compute transmittance and derivatives for model nodes
! ***************************************************************************************************************
attributes(global) subroutine diagv_node(nGRU,nSoil,ixRichards,mLayerDiffuse,iceImpedeFac,dHydCond_dTemp,&
  f_impede,vGn_alpha,vGn_n,vGn_m,theta_res,theta_sat,mpExp,theta_mp,&
  flux_data,mLayerSatHydCond_start,mLayerHydCond_start,mLayerSatHydCondMP_start,&
  mLayerdPsi_dTheta,mLayerdTheta_dTk,dPsiLiq_dTemp,mLayerdTheta_dPsi,&
  dHydCond_dMatric,mLayerMatricHeadLiqTrial,mLayerVolFracIceTrial,nSnow,mLayerVolFracLiqTrial) 
  USE soil_utils_module,only:iceImpede            ! compute the ice impedence factor
  USE soil_utils_module,only:volFracLiq           ! compute volumetric fraction of liquid water as a function of matric head
  USE soil_utils_module,only:matricHead           ! compute matric head (m)
  USE soil_utils_module,only:hydCond_psi          ! compute hydraulic conductivity as a function of matric head
  USE soil_utils_module,only:hydCond_liq          ! compute hydraulic conductivity as a function of volumetric liquid water content
  USE soil_utils_module,only:hydCondMP_liq        ! compute hydraulic conductivity of macropores as a function of volumetric liquid water content
  USE soil_utils_module,only:dTheta_dPsi          ! compute derivative of the soil moisture characteristic w.r.t. psi (m-1)
  USE soil_utils_module,only:dPsi_dTheta          ! compute derivative of the soil moisture characteristic w.r.t. theta (m)
  USE soil_utils_module,only:dPsi_dTheta2         ! compute derivative in dPsi_dTheta (m)
  USE soil_utils_module,only:dHydCond_dLiq        ! compute derivative in hydraulic conductivity w.r.t. volumetric liquid water content (m s-1)
  USE soil_utils_module,only:dHydCond_dPsi        ! compute derivative in hydraulic conductivity w.r.t. matric head (s-1)
  USE soil_utils_module,only:dIceImpede_dTemp     ! compute the derivative in the ice impedance factor w.r.t. temperature (K-1)
  ! compute hydraulic transmittance and derivatives for all layers
  implicit none
  ! input: model control, variables, derivatives, and parameters
  ! output: characteristic derivatives, transmittance variables, and error control
  integer(i4b),value :: nGRU,nSoil
  integer(i4b) :: iSoil,nSnow(:),ixRichards
  real(rkind) :: mLayerDiffuse(:,:),iceImpedeFac(:,:),dHydCond_dTemp(:,:),dHydCond_dMatric(:,:)
  real(rkind) :: mLayerMatricHeadLiqTrial(:,:),mLayerVolFracIceTrial(:,:),mLayerVolFracLiqTrial(:,:)
  real(rkind) :: f_impede(:)
  real(rkind) :: vGn_alpha(:,:),vGn_n(:,:),vGn_m(:,:),theta_res(:,:),theta_sat(:,:)
  real(rkind) :: mpExp(:),theta_mp(:)
  real(rkind) :: flux_data(:,:)
  integer(i4b),intent(in),value :: mLayerSatHydCond_start,mLayerHydCond_start,mLayerSatHydCondMP_start
  real(rkind) :: mLayerdPsi_dTheta(:,:),mLayerdTheta_dTk(:,:),dPsiLiq_dTemp(:,:),mLayerdTheta_dPsi(:,:)
  ! local variables
  real(rkind)                      :: localVolFracLiq           ! local volumetric fraction of liquid water
  real(rkind)                      :: scalarHydCondMP           ! hydraulic conductivity of macropores at layer mid-points (m s-1)
  real(rkind)                      :: dIceImpede_dT             ! derivative in ice impedance factor w.r.t. temperature (K-1)
  real(rkind)                      :: dHydCondMacro_dVolLiq     ! derivative in hydraulic conductivity of macropores w.r.t volumetric liquid water content (m s-1)
  real(rkind)                      :: dHydCondMacro_dMatric     ! derivative in hydraulic conductivity of macropores w.r.t matric head (s-1)
  real(rkind)                      :: dHydCondMicro_dMatric     ! derivative in hydraulic conductivity of micropores w.r.t matric head (s-1)
  real(rkind)                      :: dHydCondMicro_dTemp       ! derivative in hydraulic conductivity of micropores w.r.t temperature (m s-1 K-1)
  real(rkind)                      :: dIceImpede_dLiq           ! derivative in ice impedence factor w.r.t. volumetric liquid water content (-)
  real(rkind)                      :: hydCond_noIce             ! hydraulic conductivity in the absence of ice (m s-1)
  real(rkind)                      :: dK_dPsi__noIce            ! derivative in hydraulic conductivity w.r.t matric head, in the absence of ice (s-1)
  real(rkind)                      :: relSatMP                  ! relative saturation of macropores (-)
  logical(lgt)                     :: return_flag               ! flag for return statements
  integer(i4b) :: iGRU
  iGRU = (blockidx%x-1) * blockdim%x + threadidx%x

  if (iGRU .gt. nGRU) return

  do iSoil=1,nSoil
    call update_diagv_node(&
  mLayerMatricHeadLiqTrial(iSoil,iGRU),mLayerVolFracLiqTrial(iSoil+nSnow(iGRU),iGRU),mLayerVolFracIceTrial(iSoil+nSnow(iGRU),iGRU),&
  mLayerdTheta_dTk(nSnow(iGRU)+iSoil,iGRU),dPsiLiq_dTemp(iSoil,iGRU), &
  vGn_alpha(iSoil,iGRU),vGn_n(iSoil,iGRU),vGn_m(iSoil,iGRU),mpExp(iGRU),&
  theta_sat(iSoil,iGRU),theta_res(iSoil,iGRU),theta_mp(iGRU),f_impede(iGRU),&
  flux_data(mLayerSatHydCond_start+iSoil-1,iGRU),flux_data(mLayerSatHydCondMP_start+iSoil-1,iGRU),&
  mLayerdTheta_dPsi(iSoil,iGRU),mLayerdPsi_dTheta(iSoil,iGRU),&
  flux_data(mLayerHydCond_start+iSoil-1,iGRU),mLayerDiffuse(iSoil,iGRU),iceImpedeFac(iSoil,iGRU),&
  dHydCond_dMatric(iSoil,iGRU),dHydCond_dTemp(iSoil,iGRU), &
  localVolFracLiq, scalarHydCondMP, &
  dIceImpede_dT, dHydCondMacro_dVolLiq, dHydCondMacro_dMatric, &
  dHydCondMicro_dMatric, dHydCondMicro_dTemp, &
  dIceImpede_dLiq, hydCond_noIce, dK_dPsi__noIce, relSatMP)
  end do
end subroutine diagv_node


 HDATTR subroutine update_diagv_node &
#ifdef _CUDA
  (scalarMatricHeadLiqTrial, scalarVolFracLiqTrial, scalarVolFracIceTrial, &
  dTheta_dTk, dPsiLiq_dTemp, &
  vGn_alpha, vGn_n, vGn_m, mpExp, &
  theta_sat, theta_res, theta_mp, f_impede, &
  scalarSatHydCond, scalarSatHydCondMP, &
  scalardTheta_dPsi, scalardPsi_dTheta, &
  scalarHydCond, scalarDiffuse, iceImpedeFac, &
  dHydCond_dMatric,dHydCond_dTemp, &
  localVolFracLiq, scalarHydCondMP, &
  dIceImpede_dT, dHydCondMacro_dVolLiq, dHydCondMacro_dMatric, &
  dHydCondMicro_dMatric, dHydCondMicro_dTemp, &
  dIceImpede_dLiq, hydCond_noIce, dK_dPsi__noIce, relSatMP)
#else
  ()
#endif
 ! **** Update operations for diagv_node ****
#ifdef _CUDA
  real(rkind),intent(in) :: scalarMatricHeadLiqTrial, scalarVolFracLiqTrial,scalarVolFracIceTrial
  real(rkind),intent(in) :: dTheta_dTk, dPsiLiq_dTemp
  real(rkind),intent(in) :: vGn_alpha, vGn_n, vGn_m, mpExp
  real(rkind),intent(in) :: theta_sat, theta_res, theta_mp, f_impede
  real(rkind),intent(in) :: scalarSatHydCond, scalarSatHydCondMP
  real(rkind),intent(inout) :: scalardTheta_dPsi, scalardPsi_dTheta
  real(rkind),intent(inout) :: scalarHydCond, scalarDiffuse, iceImpedeFac
  real(rkind),intent(inout) :: dHydCond_dMatric, dHydCond_dTemp
  ! local to diagv_node
  real(rkind),intent(inout) :: localVolFracLiq, scalarHydCondMP
  real(rkind),intent(inout) :: dIceImpede_dT, dHydCondMacro_dVolLiq, dHydCondMacro_dMatric
  real(rkind),intent(inout) :: dHydCondMicro_dMatric, dHydCondMicro_dTemp
  real(rkind),intent(inout) :: dIceImpede_dLiq, hydCond_noIce, dK_dPsi__noIce
  real(rkind),intent(inout) :: relSatMP
#endif
   call update_diagv_node_characteristic_derivatives(scalarMatricHeadLiqTrial, scalarVolFracLiqTrial, &
  vGn_alpha, vGn_n, vGn_m, mpExp, theta_sat, theta_res, &
  scalardPsi_dTheta,scalardTheta_dPsi)

   call update_diagv_node_hydraulic_conductivity(scalarMatricHeadLiqTrial, scalarVolFracIceTrial, &
  dTheta_dTk, dPsiLiq_dTemp, &
  vGn_alpha, vGn_n, vGn_m, mpExp, &
  theta_sat, theta_res, theta_mp, f_impede, &
  scalarSatHydCond, scalarSatHydCondMP, &
  scalardTheta_dPsi, &
  scalarHydCond, scalarDiffuse, iceImpedeFac, &
  dHydCond_dMatric,dHydCond_dTemp, &
  localVolFracLiq, scalarHydCondMP, &
  dIceImpede_dT, dHydCondMacro_dVolLiq, dHydCondMacro_dMatric, &
  dHydCondMicro_dMatric, dHydCondMicro_dTemp, &
  dIceImpede_dLiq, hydCond_noIce, dK_dPsi__noIce, relSatMP)
  ! ;     if (return_flag) return
 end subroutine update_diagv_node

 HDATTR  subroutine update_diagv_node_characteristic_derivatives &
#ifdef _CUDA
  (scalarMatricHeadLiqTrial, scalarVolFracLiqTrial, &
  vGn_alpha, vGn_n, vGn_m, mpExp, theta_sat, theta_res, &
  scalardPsi_dTheta,scalardTheta_dPsi)
  USE soil_utils_module,only:dTheta_dPsi          ! compute derivative of the soil moisture characteristic w.r.t. psi (m-1)
  USE soil_utils_module,only:dPsi_dTheta          ! compute derivative of the soil moisture characteristic w.r.t. theta (m)
#else
  ()
#endif
  ! **** Update operations for diagv_node: compute characteristic derivatives ****
  ! compute the derivative in the soil water characteristic
#ifdef _CUDA
  real(rkind),intent(in) :: scalarMatricHeadLiqTrial, scalarVolFracLiqTrial
  real(rkind),intent(in) :: vGn_alpha, vGn_n, vGn_m, mpExp, theta_sat, theta_res
  real(rkind),intent(inout) :: scalardPsi_dTheta,scalardTheta_dPsi
#else
  associate(&
   ! input: state and diagnostic variables
   scalarMatricHeadLiqTrial => in_diagv_node % scalarMatricHeadLiqTrial, & ! liquid matric head in each layer (m)
   scalarVolFracLiqTrial    => in_diagv_node % scalarVolFracLiqTrial   , & ! volumetric fraction of liquid water in a given layer (-)
   ! input: soil parameters
   vGn_alpha => in_diagv_node % vGn_alpha, & ! van Genuchten "alpha" parameter (m-1)
   vGn_n     => in_diagv_node % vGn_n    , & ! van Genuchten "n" parameter (-)
   vGn_m     => in_diagv_node % vGn_m    , & ! van Genuchten "m" parameter (-)
   mpExp     => in_diagv_node % mpExp    , & ! empirical exponent in macropore flow equation (-)
   theta_sat => in_diagv_node % theta_sat, & ! soil porosity (-)
   theta_res => in_diagv_node % theta_res, & ! soil residual volumetric water content (-)
   ! output: derivative in the soil water characteristic
   scalardPsi_dTheta => out_diagv_node % scalardPsi_dTheta, & ! derivative in the soil water characteristic
   scalardTheta_dPsi => out_diagv_node % scalardTheta_dPsi, & ! derivative in the soil water characteristic
   ! output: error control
   err     => out_diagv_node % err    , & ! error code
   message => out_diagv_node % message  & ! error message
  &)
#endif

   scalardTheta_dPsi = dTheta_dPsi(scalarMatricHeadLiqTrial,vGn_alpha,theta_res,theta_sat,vGn_n,vGn_m)
   scalardPsi_dTheta = dPsi_dTheta(scalarVolFracLiqTrial,vGn_alpha,theta_res,theta_sat,vGn_n,vGn_m)

#ifndef _CUDA
  end associate
#endif
 end subroutine update_diagv_node_characteristic_derivatives


 HDATTR subroutine update_diagv_node_hydraulic_conductivity &
#ifdef _CUDA
  (scalarMatricHeadLiqTrial, scalarVolFracIceTrial, &
  dTheta_dTk, dPsiLiq_dTemp, &
  vGn_alpha, vGn_n, vGn_m, mpExp, &
  theta_sat, theta_res, theta_mp, f_impede, &
  scalarSatHydCond, scalarSatHydCondMP, &
  scalardTheta_dPsi, &
  scalarHydCond, scalarDiffuse, iceImpedeFac, &
  dHydCond_dMatric,dHydCond_dTemp, &
  localVolFracLiq, scalarHydCondMP, &
  dIceImpede_dT, dHydCondMacro_dVolLiq, dHydCondMacro_dMatric, &
  dHydCondMicro_dMatric, dHydCondMicro_dTemp, &
  dIceImpede_dLiq, hydCond_noIce, dK_dPsi__noIce, relSatMP)
  USE soil_utils_module,only:iceImpede            ! compute the ice impedence factor
#else
  ()
#endif
  ! **** Update operations for diagv_node: compute hydraulic conductivity and derivatives ****
  ! compute hydraulic conductivity and its derivative in each soil layer
#ifdef _CUDA
  real(rkind),intent(in) :: scalarMatricHeadLiqTrial, scalarVolFracIceTrial
  real(rkind),intent(in) :: dTheta_dTk, dPsiLiq_dTemp
  real(rkind),intent(in) :: vGn_alpha, vGn_n, vGn_m, mpExp
  real(rkind),intent(in) :: theta_sat, theta_res, theta_mp, f_impede
  real(rkind),intent(in) :: scalarSatHydCond, scalarSatHydCondMP
  real(rkind),intent(inout) :: scalardTheta_dPsi
  real(rkind),intent(inout) :: scalarHydCond, scalarDiffuse, iceImpedeFac
  real(rkind),intent(inout) :: dHydCond_dMatric, dHydCond_dTemp
  ! local to diagv_node
  real(rkind),intent(inout) :: localVolFracLiq, scalarHydCondMP
  real(rkind),intent(inout) :: dIceImpede_dT, dHydCondMacro_dVolLiq, dHydCondMacro_dMatric
  real(rkind),intent(inout) :: dHydCondMicro_dMatric, dHydCondMicro_dTemp
  real(rkind),intent(inout) :: dIceImpede_dLiq, hydCond_noIce, dK_dPsi__noIce
  real(rkind),intent(inout) :: relSatMP
#else
  associate(&
   scalarVolFracIceTrial    => in_diagv_node % scalarVolFracIceTrial, & ! volumetric fraction of ice in a given layer (-)
   f_impede  => in_diagv_node % f_impede,                             & ! ice impedence factor (-)
   iceImpedeFac  => out_diagv_node % iceImpedeFac                     & ! ice impedence factor in each layer (-)
  &)
#endif
   ! compute the ice impedence factor and its derivative w.r.t. volumetric liquid water content (-)
   call iceImpede(scalarVolFracIceTrial,f_impede, &  ! input
                   iceImpedeFac,dIceImpede_dLiq)     ! output
#ifndef _CUDA
  end associate
#endif

#ifdef _CUDA
  call update_diagv_node_hydraulic_conductivity_mixed_form(scalarMatricHeadLiqTrial,scalarVolFracIceTrial,dTheta_dTk,&
       dPsiLiq_dTemp,vGn_alpha,vGn_n,vGn_m,mpExp,theta_sat, theta_res, theta_mp,f_impede,&
       scalarSatHydCond,scalarSatHydCondMP,&
       scalardTheta_dPsi,&
       scalarHydCond,scalarDiffuse,iceImpedeFac,&
       dHydCond_dMatric,dHydCond_dTemp,&
       localVolFracLiq,scalarHydCondMP,dIceImpede_dT,&
       dHydCondMacro_dVolLiq,dHydCondMacro_dMatric,&
       dHydCondMicro_dMatric,dHydCondMicro_dTemp,dIceImpede_dLiq,&
       hydCond_noIce,dK_dPsi__noIce,relSatMP)
#else
  call update_diagv_node_hydraulic_conductivity_mixed_form; if (return_flag) return
#endif
 end subroutine update_diagv_node_hydraulic_conductivity

 HDATTR subroutine update_diagv_node_hydraulic_conductivity_mixed_form &
#ifdef _CUDA
  (scalarMatricHeadLiqTrial, scalarVolFracIceTrial, &
  dTheta_dTk, dPsiLiq_dTemp, &
  vGn_alpha, vGn_n, vGn_m, mpExp, &
  theta_sat, theta_res, theta_mp, f_impede, &
  scalarSatHydCond, scalarSatHydCondMP, &
  scalardTheta_dPsi, &
  scalarHydCond, scalarDiffuse, iceImpedeFac, &
  dHydCond_dMatric,dHydCond_dTemp, &
  localVolFracLiq, scalarHydCondMP, &
  dIceImpede_dT, dHydCondMacro_dVolLiq, dHydCondMacro_dMatric, &
  dHydCondMicro_dMatric, dHydCondMicro_dTemp, &
  dIceImpede_dLiq, hydCond_noIce, dK_dPsi__noIce, relSatMP)
  USE soil_utils_module,only:volFracLiq           ! compute volumetric fraction of liquid water as a function of matric head
  USE soil_utils_module,only:hydCond_psi          ! compute hydraulic conductivity as a function of matric head
  USE soil_utils_module,only:hydCondMP_liq        ! compute hydraulic conductivity of macropores as a function of volumetric liquid water content
  USE soil_utils_module,only:dHydCond_dPsi        ! compute derivative in hydraulic conductivity w.r.t. matric head (s-1)
  USE soil_utils_module,only:dIceImpede_dTemp     ! compute the derivative in the ice impedance factor w.r.t. temperature (K-1)
#else
  ()
#endif
  ! **** Update operations for diagv_node: compute hydraulic conductivity and derivatives for mixed form of Richards' equation ****
#ifdef _CUDA
  real(rkind),intent(in) :: scalarMatricHeadLiqTrial, scalarVolFracIceTrial
  real(rkind),intent(in) :: dTheta_dTk, dPsiLiq_dTemp
  real(rkind),intent(in) :: vGn_alpha, vGn_n, vGn_m, mpExp
  real(rkind),intent(in) :: theta_sat, theta_res, theta_mp, f_impede
  real(rkind),intent(in) :: scalarSatHydCond, scalarSatHydCondMP
  real(rkind),intent(inout) :: scalardTheta_dPsi
  real(rkind),intent(inout) :: scalarHydCond, scalarDiffuse, iceImpedeFac
  real(rkind),intent(inout) :: dHydCond_dMatric, dHydCond_dTemp
  ! local to diagv_node
  real(rkind),intent(inout) :: localVolFracLiq, scalarHydCondMP
  real(rkind),intent(inout) :: dIceImpede_dT, dHydCondMacro_dVolLiq, dHydCondMacro_dMatric
  real(rkind),intent(inout) :: dHydCondMicro_dMatric, dHydCondMicro_dTemp
  real(rkind),intent(inout) :: dIceImpede_dLiq, hydCond_noIce, dK_dPsi__noIce
  real(rkind),intent(inout) :: relSatMP
#else
  associate(&
   ! input: state and diagnostic variables
   scalarMatricHeadLiqTrial => in_diagv_node % scalarMatricHeadLiqTrial, & ! liquid matric head in each layer (m)
   scalarVolFracIceTrial    => in_diagv_node % scalarVolFracIceTrial   , & ! volumetric fraction of ice in a given layer (-)
   ! input: pre-computed derivatives
   dTheta_dTk    => in_diagv_node % dTheta_dTk   , & ! derivative in volumetric liquid water content w.r.t. temperature (K-1)
   dPsiLiq_dTemp => in_diagv_node % dPsiLiq_dTemp, & ! derivative in liquid water matric potential w.r.t. temperature (m K-1)
   ! input: soil parameters
   vGn_alpha => in_diagv_node % vGn_alpha, & ! van Genuchten "alpha" parameter (m-1)
   vGn_n     => in_diagv_node % vGn_n    , & ! van Genuchten "n" parameter (-)
   vGn_m     => in_diagv_node % vGn_m    , & ! van Genuchten "m" parameter (-)
   mpExp     => in_diagv_node % mpExp    , & ! empirical exponent in macropore flow equation (-)
   theta_sat => in_diagv_node % theta_sat, & ! soil porosity (-)
   theta_res => in_diagv_node % theta_res, & ! soil residual volumetric water content (-)
   theta_mp  => in_diagv_node % theta_mp , & ! volumetric liquid water content when macropore flow begins (-)
   f_impede  => in_diagv_node % f_impede , & ! ice impedence factor (-)
   ! input: saturated hydraulic conductivity ...
   scalarSatHydCond   => in_diagv_node % scalarSatHydCond,  & ! ... at the mid-point of a given layer (m s-1)
   scalarSatHydCondMP => in_diagv_node % scalarSatHydCondMP,& ! ... of macropores at the mid-point of a given layer (m s-1)
   ! output: derivative in the soil water characteristic
   scalardTheta_dPsi => out_diagv_node % scalardTheta_dPsi, & ! derivative in the soil water characteristic
   ! output: transmittance
   scalarHydCond => out_diagv_node % scalarHydCond, & ! hydraulic conductivity at layer mid-points (m s-1)
   scalarDiffuse => out_diagv_node % scalarDiffuse, & ! diffusivity at layer mid-points (m2 s-1)
   iceImpedeFac  => out_diagv_node % iceImpedeFac , & ! ice impedence factor in each layer (-)
   ! output: transmittance derivatives in ...
   dHydCond_dMatric => out_diagv_node % dHydCond_dMatric, & ! ... hydraulic conductivity w.r.t matric head (s-1)
   dHydCond_dTemp   => out_diagv_node % dHydCond_dTemp    & ! ... hydraulic conductivity w.r.t temperature (m s-1 K-1)
  &)
#endif

   ! compute the hydraulic conductivity (m s-1) and diffusivity (m2 s-1) for a given layer
   hydCond_noIce = hydCond_psi(scalarMatricHeadLiqTrial,scalarSatHydCond,vGn_alpha,vGn_n,vGn_m)
   scalarDiffuse = realMissing ! not used, so cause problems
   ! compute the hydraulic conductivity of macropores (m s-1)
   localVolFracLiq = volFracLiq(scalarMatricHeadLiqTrial,vGn_alpha,theta_res,theta_sat,vGn_n,vGn_m)
   scalarHydCondMP = hydCondMP_liq(localVolFracLiq,theta_sat,theta_mp,mpExp,scalarSatHydCondMP,scalarSatHydCond)
   scalarHydCond   = hydCond_noIce*iceImpedeFac + scalarHydCondMP

   ! compute derivative in hydraulic conductivity (m s-1)
   ! compute derivative for macropores
   if (localVolFracLiq > theta_mp) then
     relSatMP              = (localVolFracLiq - theta_mp)/(theta_sat - theta_mp)
     dHydCondMacro_dVolLiq = ((scalarSatHydCondMP - scalarSatHydCond)/(theta_sat - theta_mp))*mpExp*(relSatMP**(mpExp - 1._rkind))
     dHydCondMacro_dMatric = scalardTheta_dPsi*dHydCondMacro_dVolLiq
   else
     dHydCondMacro_dVolLiq = 0._rkind
     dHydCondMacro_dMatric = 0._rkind
   end if
   ! compute derivatives for micropores
   if (scalarVolFracIceTrial > verySmaller) then
     dK_dPsi__noIce        = dHydCond_dPsi(scalarMatricHeadLiqTrial,scalarSatHydCond,vGn_alpha,vGn_n,vGn_m)
     dHydCondMicro_dTemp   = dPsiLiq_dTemp*dK_dPsi__noIce  ! m s-1 K-1
     dHydCondMicro_dMatric = hydCond_noIce*dIceImpede_dLiq*scalardTheta_dPsi + dK_dPsi__noIce*iceImpedeFac
   else
     dHydCondMicro_dTemp   = 0._rkind
     dHydCondMicro_dMatric = dHydCond_dPsi(scalarMatricHeadLiqTrial,scalarSatHydCond,vGn_alpha,vGn_n,vGn_m)
   end if
   ! combine matric derivatives
   dHydCond_dMatric = dHydCondMicro_dMatric + dHydCondMacro_dMatric

   ! compute analytical derivative for change in ice impedance factor w.r.t. temperature
   call dIceImpede_dTemp(scalarVolFracIceTrial, & ! intent(in):  trial value of volumetric ice content (-)
                         dTheta_dTk,            & ! intent(in):  derivative in volumetric liquid water content w.r.t. temperature (K-1)
                         f_impede,              & ! intent(in):  ice impedance parameter (-)
                         dIceImpede_dT          ) ! intent(out): derivative in ice impedance factor w.r.t. temperature (K-1)
   ! compute derivative in hydraulic conductivity w.r.t. temperature
   dHydCond_dTemp = hydCond_noIce*dIceImpede_dT + dHydCondMicro_dTemp*iceImpedeFac
#ifndef _CUDA
  end associate
#endif
 end subroutine update_diagv_node_hydraulic_conductivity_mixed_form


#ifndef _CUDA
 subroutine finalize_diagv_node
  associate(&
   err     => out_diagv_node % err    , & ! error code
   message => out_diagv_node % message  & ! error message
  &)
   ! final error check
   if(err/=0)then; message=trim(message)//'unanticipated error in diagv_node'; return_flag=.true.; return; end if
  end associate
 end subroutine finalize_diagv_node

end subroutine diagv_node
#endif

! ***************************************************************************************************************
! private subroutine surfaceFlux: compute the surface flux and its derivative
! ***************************************************************************************************************
HDATTR subroutine surfaceFlux &
#ifdef _CUDA
(firstSplitOper,bc_upper, surfRun_IE, surfRun_SE,ixInfRateMax,ix_groundwatr,bc_lower,nRoots,nSoil,ixIce,&
  FUSE_Ac_max, FUSE_phi_tens, FUSE_b, FUSE_lambda, FUSE_chi, FUSE_mu, FUSE_n, &
  scalarRainPlusMelt, &
  scalarMatricHeadLiq, mLayerVolFracLiq, mLayerTemp, mLayerMatricHead, mLayerVolFracIce, &
  mLayerDepth, iLayerHeight, &
  upperBoundHead, &
  surfaceSatHydCond, dHydCond_dTemp, iceImpedeFac, &
  vGn_alpha, vGn_n, vGn_m, theta_sat, rootingDepth, &
  zScale_TOPMODEL, wettingFrontSuction, qSurfScale, soilIceScale, soilIceCV, &
  dTheta_dTk, dTheta_dPsi, &
  surfaceHydCond, &
  scalarSurfaceRunoff, scalarSurfaceRunoff_IE, scalarSurfaceRunoff_SE, scalarSurfaceInfiltration, &
  xMaxInfilRate, scalarInfilArea, scalarFrozenArea, scalarSaturatedArea, &
  scalarSoilControl, dq_dHydStateVec, dq_dNrgStateVec,tempVec)
#else
  (io_soilLiqFlux,in_surfaceFlux,io_surfaceFlux,out_surfaceFlux)
#endif
  USE soil_utils_module,only:volFracLiq            ! compute volumetric fraction of liquid water as a function of matric head (-)
  USE soil_utils_module,only:hydCond_psi           ! compute hydraulic conductivity as a function of matric head (m s-1)
  USE soil_utils_module,only:crit_soilT            ! compute critical temperature below which ice exists
  USE soil_utils_module,only:gammp,gammp_complex   ! compute the regularized lower incomplete Gamma function
    ! compute infiltraton at the surface and its derivative w.r.t. mass in the upper soil layer
    implicit none
    ! -----------------------------------------------------------------------------------------------------------------------------
    ! input: model control, variables, derivatives, soil layer depth, boundary conditions, fluxes, and transmittance and soil parameters
        ! input: model control
#ifdef _CUDA
    logical(lgt),intent(in) :: firstSplitOper ! flag indicating if desire to compute infiltration
    integer(i4b),intent(in) :: bc_upper ! index defining the type of boundary conditions
    integer(i4b),intent(in) :: surfRun_IE ! index defining the infiltration excess surface runoff method
    integer(i4b),intent(in) :: surfRun_SE ! index defining the saturation excess surface runoff method
    integer(i4b),intent(in) :: ixInfRateMax ! index defining the maximum infiltration rate method (GreenAmpt, topmodel_GA, noInfiltrationExcess)
    integer(i4b),intent(in) :: bc_lower, ix_groundwatr
    integer(i4b),intent(in) :: nRoots          ! number of layers that contain roots
    integer(i4b),intent(in) :: nSoil           ! number of soil layers
    integer(i4b),intent(in) :: ixIce           ! index of lowest ice layer
    ! integer(i4b),intent(in) :: nSnow,nLayers
   ! input: parameters
   real(rkind),intent(in) :: FUSE_Ac_max, FUSE_phi_tens
   real(rkind),intent(in) :: FUSE_b
   real(rkind),intent(in) :: FUSE_lambda
   real(rkind),intent(in) :: FUSE_chi
   real(rkind),intent(in) :: FUSE_mu
   real(rkind),intent(in) :: FUSE_n
   ! input: rain plus melt
   real(rkind),intent(in) :: scalarRainPlusMelt ! rain plus melt  (m s-1)
   ! input: state and diagnostic variables
   real(rkind),intent(in) :: scalarMatricHeadLiq  ! liquid matric head in the upper-most soil layer (m)
   real(rkind),intent(in) :: mLayerVolFracLiq(:)  ! volumetric liquid water content in each soil layer (-)
   real(rkind),intent(in) :: mLayerTemp(:)          ! temperature (K)
   real(rkind),intent(in) :: mLayerMatricHead(:)    ! matric head in each soil layer (m)
   real(rkind),intent(in) :: mLayerVolFracIce(:)     ! volumetric ice content in each soil layer (-)

   ! input: depth of upper-most soil layer (m)
   real(rkind),intent(in) :: mLayerDepth(:)   ! depth of upper-most soil layer (m)
   real(rkind),intent(in) :: iLayerHeight(0:)      ! height at the interface of each layer for soil layers only (m)

   ! input: diriclet boundary conditions
   real(rkind),intent(in) :: upperBoundHead    ! upper boundary condition for matric head (m)
   ! input: transmittance
   real(rkind),intent(in) :: surfaceSatHydCond  ! saturated hydraulic conductivity at the surface (m s-1)
   real(rkind),intent(in) :: dHydCond_dTemp     ! derivative in hydraulic conductivity w.r.t temperature (m s-1 K-1)
   real(rkind),intent(in) :: iceImpedeFac       ! ice impedence factor in the upper-most soil layer (-)
   ! input: soil parameters
   real(rkind),intent(in) :: vGn_alpha            ! van Genuchten "alpha" parameter (m-1)
   real(rkind),intent(in) :: vGn_n                ! van Genuchten "n" parameter (-)
   real(rkind),intent(in) :: vGn_m                ! van Genuchten "m" parameter (-)
   real(rkind),intent(in) :: theta_sat            ! soil porosity (-)
      real(rkind),intent(in) :: rootingDepth         ! rooting depth (m)
     real(rkind),intent(in) :: zScale_TOPMODEL      ! scaling factor used to describe decrease in hydraulic conductivity with depth (m)
  real(rkind),intent(in) :: wettingFrontSuction  ! Green-Ampt wetting front suction (m)
     real(rkind),intent(in) :: qSurfScale ! scaling factor in the surface runoff parameterization (-)
   real(rkind),intent(in) :: soilIceScale         ! soil ice scaling factor in Gamma distribution used to define frozen area (m)
   real(rkind),intent(in) :: soilIceCV            ! soil ice CV in Gamma distribution used to define frozen area (-)

     ! input: pre-computed derivatives in ...
  real(rkind),intent(in) :: dTheta_dTk(:)          ! ... volumetric liquid water content w.r.t. temperature (K-1)
  real(rkind),intent(in) :: dTheta_dPsi(:)         ! ... the soil water characteristic w.r.t. psi (m-1)

   ! input-output: hydraulic conductivity and diffusivity at the surface
   ! NOTE: intent(inout) because infiltration may only be computed for the first iteration
   real(rkind),intent(inout) :: surfaceHydCond  ! hydraulic conductivity (m s-1)
   ! output: runoff and infiltration
   real(rkind),intent(inout) :: scalarSurfaceRunoff        ! surface runoff (m s-1)
   real(rkind),intent(inout) :: scalarSurfaceRunoff_IE     ! infiltration excess surface runoff (m s-1)
   real(rkind),intent(inout) :: scalarSurfaceRunoff_SE     ! saturation excess surface runoff (m s-1)
   real(rkind),intent(inout) :: scalarSurfaceInfiltration  ! surface infiltration (m s-1)
   ! input-output
   real(rkind),intent(inout) :: xMaxInfilRate, scalarInfilArea, scalarFrozenArea, scalarSaturatedArea
      ! output: derivatives in surface infiltration w.r.t. ...
   real(rkind),intent(inout) :: scalarSoilControl   ! soil control on infiltration for derivative
   real(rkind),intent(inout) :: dq_dHydStateVec(0:)     ! ... hydrology state in above soil snow or canopy and every soil layer (m s-1 or s-1)
   real(rkind),intent(inout) :: dq_dNrgStateVec(0:)     ! ... energy state in above soil snow or canopy and every soil layer  (m s-1 K-1)
   real(rkind),intent(inout) :: tempVec(:,:)
#else
  ! input: use soilLiqFlux object for array dimensions
  type(io_type_soilLiqFlux) ,intent(in)    :: io_soilLiqFlux          ! input-output object for soilLiqFlux
  ! input: model control, variables, derivatives, soil layer depth, boundary conditions, fluxes, and transmittance and soil parameters
  type(in_type_surfaceFlux) ,intent(in)    :: in_surfaceFlux          ! input object for surfaceFlux
  ! input-output: hydraulic conductivity and diffusivity, and infiltration parameters
  type(io_type_surfaceFlux) ,intent(inout) :: io_surfaceFlux          ! input object for surfaceFlux
  ! output: runoff, infiltration, derivatives, and error control
  type(out_type_surfaceFlux),intent(out)   :: out_surfaceFlux         ! output object for surfaceFlux
#endif
    ! -----------------------------------------------------------------------------------------------------------------------------
    ! local variables
  ! local variables
  ! general
#ifndef _CUDA
  integer(i4b)                     :: iLayer                              ! index of soil layer
#endif
  real(rkind)                      :: Tcrit                               ! temperature where all water is unfrozen (K)
  real(rkind)                      :: fPart1,fPart2                       ! different parts of a function
#ifdef _CUDA
  integer(i4b),parameter :: dPart1 = 1
  integer(i4b),parameter :: dPart2 = 2
  integer(i4b),parameter :: dfracCap = 3
  integer(i4b),parameter :: dfInfRaw = 4
#else
  real(rkind)                      :: dPart1(1:in_surfaceFlux % nSoil)    ! derivatives for different parts of a function
  real(rkind)                      :: dPart2(1:in_surfaceFlux % nSoil)    ! derivatives for different parts of a function
  real(rkind)                      :: dfracCap(1:in_surfaceFlux % nSoil)  ! derivatives for different parts of a function
  real(rkind)                      :: dfInfRaw(1:in_surfaceFlux % nSoil)  ! derivatives for different parts of a function
#endif
  real(rkind)                      :: total_soil_depth                    ! total depth of soil (m)
  ! head boundary condition
  real(rkind)                      :: cFlux                               ! capillary flux (m s-1)
  ! simplified Green-Ampt infiltration
  real(rkind)                      :: rootZoneLiq                         ! depth of liquid water in the root zone (m)
  real(rkind)                      :: rootZoneIce                         ! depth of ice in the root zone (m)
  real(rkind)                      :: availCapacity                       ! available storage capacity in the root zone (m)
  real(rkind)                      :: depthWettingFront                   ! depth to the wetting front (m)
  real(rkind)                      :: hydCondWettingFront                 ! hydraulic conductivity at the wetting front (m s-1)
  ! saturated area associated with variable storage capacity
  real(rkind)                      :: fracCap                             ! fraction of pore space filled with liquid water and ice (-)
  real(rkind)                      :: fInfRaw                             ! infiltrating area before imposing solution constraints (-)
  real(rkind),parameter            :: maxFracCap=0.995_rkind              ! maximum fraction capacity -- used to avoid numerical problems associated with an enormous derivative
  real(rkind),parameter            :: scaleFactor=0.000001_rkind          ! scale factor for the smoothing function (-)
  real(rkind),parameter            :: qSurfScaleMax=1000._rkind           ! maximum surface runoff scaling factor (-)
  ! fraction of impermeable area associated with frozen ground
  real(rkind)                      :: alpha                               ! shape parameter in the Gamma distribution
  real(rkind)                      :: xLimg                               ! upper limit of the integral
  ! FUSE
  real(rkind),parameter            :: alpha_LSE=1.e3_rkind                ! smoothness parameter for LSE smoother function
  real(rkind),parameter            :: roundoff_tolerance = 1.e2_rkind * epsilon(1._rkind) ! tolerance for round-off error is near machine epsilon 
  real(rkind)                      :: S1                                  ! total water content in upper soil layer (m)
  real(rkind)                      :: S1_max                              ! Maximum storage in the upper layer (m)
  ! FUSE PRMS variables
#ifndef _CUDA
  real(rkind)                      :: phi_tens                            ! fraction of total storage as tension storage (m)
  real(rkind)                      :: SatArea_max                         ! maximum saturated area (-)
#endif
  real(rkind)                      :: S1_T                                ! tension water content in upper soil layer (m)
  real(rkind)                      :: S1_T_max                            ! maximum tension water content in upper soil layer (m)
  ! FUSE ARNO/VIC variables
  logical(lgt),parameter :: smoother = .true.                             ! control for optional smoothing in base variable
  real(rkind)                      :: base                                ! base used in saturated area formula (-) ARNO/VIC 
#ifndef _CUDA
  real(rkind)                      :: b_arnovic                           ! ARNO/VIC exponent (-) 
#endif
  real(rkind)                      :: S1_star                             ! total water content in upper FUSE layer computed with a smoothed min (m)
  ! FUSE TOPMODEL variables
  real(rkind)                      :: alpha_topmodel                      ! gamma shape
#ifndef _CUDA
  real(rkind)                      :: chi_topmodel                        ! gamma scale
  real(rkind)                      :: lambda                              ! mean for alpha_topmodel
  real(rkind)                      :: mu                                  ! offset for alpha_topmodel
#endif
  real(rkind)                      :: x_crit                              ! critical x (random variable) value
  real(rkind),parameter            :: zeta_upper=1.e3_rkind               ! upper limit of integral (approaches infinity, but ~1000 provides an accurate result) 
  real(rkind)                      :: zeta_crit                           ! critical topographic index value (log space)
  real(rkind)                      :: zeta_crit_n                         ! critical topographic index value (power-transformed)
#ifndef _CUDA
  real(rkind)                      :: n_topmodel                          ! TOPMODEL exponent exponent (must be sufficiently large to avoid divergence of lambda_n -- n>=3.5 or so)
#endif
  complex(rkind)                   :: lambda_n                            ! mean of the power-transformed topographic index
#ifndef _CUDA
  ! derivatives
  real(rkind) :: dVolFracLiq_dWat(1:in_surfaceFlux % nSoil)  ! ... vol fraction of liquid w.r.t. water state variable in soil layers
  real(rkind) :: dVolFracIce_dWat(1:in_surfaceFlux % nSoil)  ! ... vol fraction of ice w.r.t. water state variable in soil layers
  real(rkind) :: dVolFracLiq_dTk(1:in_surfaceFlux % nSoil)   ! ... vol fraction of liquid w.r.t. temperature in soil layers
  real(rkind) :: dVolFracIce_dTk(1:in_surfaceFlux % nSoil)   ! ... vol fraction of ice w.r.t. temperature in soil layers
  real(rkind) :: dRootZoneLiq_dWat(1:in_surfaceFlux % nSoil) ! ... vol fraction of scalar root zone liquid w.r.t. water state variable in root layers
  real(rkind) :: dRootZoneIce_dWat(1:in_surfaceFlux % nSoil) ! ... vol fraction of scalar root zone ice w.r.t. water state variable in root layers
  real(rkind) :: dRootZoneLiq_dTk(1:in_surfaceFlux % nSoil)  ! ... vol fraction of scalar root zone liquid w.r.t. temperature in root layers
  real(rkind) :: dRootZoneIce_dTk(1:in_surfaceFlux % nSoil)  ! ... vol fraction of scalar root zone ice w.r.t. temperature in root layers
  real(rkind) :: dDepthWettingFront_dWat(1:in_surfaceFlux % nSoil) ! ... scalar depth of wetting front w.r.t. water state variable in root layers
  real(rkind) :: dDepthWettingFront_dTk(1:in_surfaceFlux % nSoil)  ! ... scalar depth of wetting front w.r.t. temperature in root layers
  real(rkind) :: dxMaxInfilRate_dWat(1:in_surfaceFlux % nSoil) ! ... scalar max infiltration rate w.r.t. water state variable in root layers
  real(rkind) :: dxMaxInfilRate_dTk(1:in_surfaceFlux % nSoil)  ! ... scalar max infiltration rate w.r.t. temperature in root layers
  real(rkind) :: dInfilArea_dWat(1:in_surfaceFlux % nSoil)  ! ... scalar infiltration rate w.r.t. water state variable in soil layers
  real(rkind) :: dInfilArea_dTk(1:in_surfaceFlux % nSoil)   ! ... scalar infiltration rate w.r.t. temperature in soil layers
  real(rkind) :: dFrozenArea_dWat(1:in_surfaceFlux % nSoil) ! ... scalar frozen area w.r.t. water state variable in soil layers
  real(rkind) :: dFrozenArea_dTk(1:in_surfaceFlux % nSoil)  ! ... scalar frozen area w.r.t. temperature in soil layers
  real(rkind) :: dInfilRate_dWat(1:in_surfaceFlux % nSoil)  ! ... scalar infiltration rate w.r.t. water state variable in soil layers
  real(rkind) :: dInfilRate_dTk(1:in_surfaceFlux % nSoil)   ! ... scalar infiltration rate w.r.t. temperature in soil layers
  ! error control
  logical(lgt) :: return_flag ! logical flag for return statements
#else
  integer(i4b),parameter :: dVolFracLiq_dWat = 5  ! ... vol fraction of liquid w.r.t. water state variable in soil layers
  integer(i4b),parameter :: dVolFracIce_dWat = 6  ! ... vol fraction of ice w.r.t. water state variable in soil layers
  integer(i4b),parameter :: dVolFracLiq_dTk = 7   ! ... vol fraction of liquid w.r.t. temperature in soil layers
  integer(i4b),parameter :: dVolFracIce_dTk = 8   ! ... vol fraction of ice w.r.t. temperature in soil layers
  integer(i4b),parameter :: dRootZoneLiq_dWat = 9 ! ... vol fraction of scalar root zone liquid w.r.t. water state variable in root layers
  integer(i4b),parameter :: dRootZoneIce_dWat = 10 ! ... vol fraction of scalar root zone ice w.r.t. water state variable in root layers
  integer(i4b),parameter :: dRootZoneLiq_dTk = 11  ! ... vol fraction of scalar root zone liquid w.r.t. temperature in root layers
  integer(i4b),parameter :: dRootZoneIce_dTk = 12  ! ... vol fraction of scalar root zone ice w.r.t. temperature in root layers
  integer(i4b),parameter :: dDepthWettingFront_dWat = 13 ! ... scalar depth of wetting front w.r.t. water state variable in root layers
  integer(i4b),parameter :: dDepthWettingFront_dTk = 14  ! ... scalar depth of wetting front w.r.t. temperature in root layers
  integer(i4b),parameter :: dxMaxInfilRate_dWat = 15 ! ... scalar max infiltration rate w.r.t. water state variable in root layers
  integer(i4b),parameter :: dxMaxInfilRate_dTk = 16  ! ... scalar max infiltration rate w.r.t. temperature in root layers
  integer(i4b),parameter :: dInfilArea_dWat = 17  ! ... scalar infiltration rate w.r.t. water state variable in soil layers
  integer(i4b),parameter :: dInfilArea_dTk = 18   ! ... scalar infiltration rate w.r.t. temperature in soil layers
  integer(i4b),parameter :: dFrozenArea_dWat = 19 ! ... scalar frozen area w.r.t. water state variable in soil layers
  integer(i4b),parameter :: dFrozenArea_dTk = 20  ! ... scalar frozen area w.r.t. temperature in soil layers
  integer(i4b),parameter :: dInfilRate_dWat = 21  ! ... scalar infiltration rate w.r.t. water state variable in soil layers
  integer(i4b),parameter :: dInfilRate_dTk = 22   ! ... scalar infiltration rate w.r.t. temperature in soil layers
#endif
  
#ifndef _CUDA

    call initialize_surfaceFlux

  call update_surfaceFlux;   if (return_flag) return

  call finalize_surfaceFlux; if (return_flag) return

contains
#else
    call initialize_surfaceFlux(&
      mLayerDepth, &
      scalarSurfaceRunoff, scalarSurfaceRunoff_IE, scalarSurfaceRunoff_SE, &
      dq_dHydStateVec, dq_dNrgStateVec, &
      total_soil_depth, &
      tempVec(:,dVolFracLiq_dWat), tempVec(:,dVolFracIce_dWat), &
      tempVec(:,dVolFracLiq_dTk), tempVec(:,dVolFracIce_dTk), &
      tempVec(:,dxMaxInfilRate_dWat), tempVec(:,dxMaxInfilRate_dTk), &
      tempVec(:,dInfilArea_dWat), tempVec(:,dInfilArea_dTk), &
      tempVec(:,dFrozenArea_dWat), tempVec(:,dFrozenArea_dTk), &
      tempVec(:,dInfilRate_dWat), tempVec(:,dInfilRate_dTk))
    
    call update_surfaceFlux(firstSplitOper, bc_upper, ixInfRateMax, surfRun_SE, ix_groundwatr, bc_lower, nSoil, nRoots, ixIce, &
 scalarRainPlusMelt, &
 scalarMatricHeadLiq, mLayerDepth, iLayerHeight, &
 mLayerVolFracLiq, mLayerVolFracIce, upperBoundHead, rootingDepth, &
 surfaceSatHydCond, dHydCond_dTemp, iceImpedeFac, &
 vGn_alpha, vGn_n, vGn_m, theta_sat, zScale_TOPMODEL, &
 FUSE_Ac_max, FUSE_phi_tens, FUSE_b, FUSE_lambda, FUSE_chi, FUSE_mu, FUSE_n, &
 mLayerTemp, mLayerMatricHead, &
 dTheta_dTk, dTheta_dPsi, &
 qSurfScale, &
 scalarSurfaceInfiltration, xMaxInfilRate, scalarSaturatedArea, scalarInfilArea, scalarFrozenArea, &
 soilIceScale, soilIceCV, &
 surfaceHydCond, scalarSoilControl, wettingFrontSuction, &
 dq_dHydStateVec, dq_dNrgStateVec, &
 scalarSurfaceRunoff, scalarSurfaceRunoff_IE, scalarSurfaceRunoff_SE, &
 Tcrit,fPart1,fPart2,&
 tempVec(:,dPart1),tempVec(:,dPart2),tempVec(:,dfracCap), tempVec(:,dfInfRaw), &
 total_soil_depth,cFlux, rootZoneLiq, rootZoneIce, &
 availCapacity,depthWettingFront,hydCondWettingFront, &
 fracCap, fInfRaw, &
 maxFracCap, scaleFactor, qSurfScaleMax, &
 alpha, xLimg, &
 alpha_LSE, roundoff_tolerance, &
 S1, S1_max, S1_T, S1_T_max, &
 smoother, base, S1_star, &
 alpha_topmodel, x_crit, &
 zeta_upper, zeta_crit, zeta_crit_n, lambda_n, &
 tempVec(:,dVolFracLiq_dWat), tempVec(:,dVolFracIce_dWat), &
 tempVec(:,dVolFracLiq_dTk), tempVec(:,dVolFracIce_dTk), &
 tempVec(:,dRootZoneLiq_dWat), tempVec(:,dRootZoneIce_dWat), &
 tempVec(:,dRootZoneLiq_dTk), tempVec(:,dRootZoneIce_dTk), &
 tempVec(:,dDepthWettingFront_dWat), tempVec(:,dDepthWettingFront_dTk), &
 tempVec(:,dxMaxInfilRate_dWat), tempVec(:,dxMaxInfilRate_dTk), &
 tempVec(:,dInfilArea_dWat), tempVec(:,dInfilArea_dTk), &
 tempVec(:,dFrozenArea_dWat), tempVec(:,dFrozenArea_dTk), &
 tempVec(:,dInfilRate_dWat), tempVec(:,dInfilRate_dTk))

  end subroutine surfaceFlux
#endif

HDATTR  subroutine initialize_surfaceFlux &
#ifdef _CUDA
  (mLayerDepth, &
  scalarSurfaceRunoff, scalarSurfaceRunoff_IE, scalarSurfaceRunoff_SE, &
  dq_dHydStateVec, dq_dNrgStateVec, &
  total_soil_depth, &
  dVolFracLiq_dWat, dVolFracIce_dWat, &
  dVolFracLiq_dTk, dVolFracIce_dTk, &
  dxMaxInfilRate_dWat, dxMaxInfilRate_dTk, &
  dInfilArea_dWat, dInfilArea_dTk, &
  dFrozenArea_dWat, dFrozenArea_dTk, &
  dInfilRate_dWat, dInfilRate_dTk)
  implicit none
#else
  ()
#endif
  ! **** Initialize operations for surfaceFlux ****
#ifdef _CUDA
  real(rkind),intent(in) :: mLayerDepth(:)
  real(rkind),intent(inout) :: scalarSurfaceRunoff, scalarSurfaceRunoff_IE, scalarSurfaceRunoff_SE
  real(rkind),intent(inout) :: dq_dHydStateVec(:), dq_dNrgStateVec(:)
  ! local to surfaceFlux
  real(rkind),intent(inout) :: total_soil_depth
  real(rkind),intent(inout) :: dVolFracLiq_dWat(:), dVolFracIce_dWat(:)
  real(rkind),intent(inout) :: dVolFracLiq_dTk(:), dVolFracIce_dTk(:)
  real(rkind),intent(inout) :: dxMaxInfilRate_dWat(:), dxMaxInfilRate_dTk(:)
  real(rkind),intent(inout) :: dInfilArea_dWat(:), dInfilArea_dTk(:)
  real(rkind),intent(inout) :: dFrozenArea_dWat(:), dFrozenArea_dTk(:)
  real(rkind),intent(inout) :: dInfilRate_dWat(:), dInfilRate_dTk(:)
#endif

#ifndef _CUDA
  ! allocate output object array components
  out_surfaceFlux % dq_dHydStateVec = io_soilLiqFlux % dq_dHydStateLayerSurfVec
  out_surfaceFlux % dq_dNrgStateVec = io_soilLiqFlux % dq_dNrgStateLayerSurfVec
#endif

#ifndef _CUDA
  ! initialize error control
  return_flag=.false.
  associate(&
   err     => out_surfaceFlux % err    , & ! error code
   message => out_surfaceFlux % message  & ! error message
  &)
   err=0; message="surfaceFlux/"
  end associate
#endif
 
  ! initialize derivatives
#ifndef _CUDA
  associate(&
   ! output: derivatives in surface infiltration w.r.t. ...
   dq_dHydStateVec => out_surfaceFlux % dq_dHydStateVec , & ! ... hydrology state in every soil layer (m s-1 or s-1)
   dq_dNrgStateVec => out_surfaceFlux % dq_dNrgStateVec   & ! ... energy state in every soil layer (m s-1 K-1)
  &)
#endif
   dVolFracLiq_dWat(:)    = 0._rkind
   dVolFracIce_dWat(:)    = 0._rkind
   dVolFracLiq_dTk(:)     = 0._rkind
   dVolFracIce_dTk(:)     = 0._rkind
   dInfilArea_dWat(:)     = 0._rkind
   dInfilArea_dTk(:)      = 0._rkind
   dInfilRate_dWat(:)     = 0._rkind
   dInfilRate_dTk(:)      = 0._rkind
   dxMaxInfilRate_dWat(:) = 0._rkind
   dxMaxInfilRate_dTk(:)  = 0._rkind
   dFrozenArea_dWat(:)    = 0._rkind
   dFrozenArea_dTk(:)     = 0._rkind
   dq_dHydStateVec(:)     = 0._rkind
   dq_dNrgStateVec(:)     = 0._rkind ! energy state variable is temperature (transformed outside soilLiqFlux_module if needed)
#ifndef _CUDA
  end associate
#endif

  ! initialize runoff values
#ifndef _CUDA
  associate(&
   scalarSurfaceRunoff       => out_surfaceFlux % scalarSurfaceRunoff       , & ! surface runoff (m s-1)
   scalarSurfaceRunoff_IE    => out_surfaceFlux % scalarSurfaceRunoff_IE    , & ! infiltration excess surface runoff (m s-1)
   scalarSurfaceRunoff_SE    => out_surfaceFlux % scalarSurfaceRunoff_SE      & ! saturation excess surface runoff (m s-1)
  &)
#endif
   scalarSurfaceRunoff       = 0._rkind 
   scalarSurfaceRunoff_IE    = 0._rkind  
   scalarSurfaceRunoff_SE    = 0._rkind  
#ifndef _CUDA
  end associate
#endif

  ! total soil depth is needed for infiltration area methods, so compute here
#ifndef _CUDA
  associate(&
   mLayerDepth  => in_surfaceFlux % mLayerDepth      & ! depth of soil layers (m) 
  &)
#endif
   total_soil_depth = sum(mLayerDepth)
#ifndef _CUDA
  end associate
#endif

 end subroutine initialize_surfaceFlux


HDATTR  subroutine update_surfaceFlux &
#ifdef _CUDA
 (firstSplitOper, bc_upper, ixInfRateMax, surfRun_SE, ix_groundwatr, bc_lower, nSoil, nRoots, ixIce, &
 scalarRainPlusMelt, &
 scalarMatricHeadLiq, mLayerDepth, iLayerHeight, &
 mLayerVolFracLiq, mLayerVolFracIce, upperBoundHead, rootingDepth, &
 surfaceSatHydCond, dHydCond_dTemp, iceImpedeFac, &
 vGn_alpha, vGn_n, vGn_m, theta_sat, zScale_TOPMODEL, &
 FUSE_Ac_max, FUSE_phi_tens, FUSE_b, FUSE_lambda, FUSE_chi, FUSE_mu, FUSE_n, &
 mLayerTemp, mLayerMatricHead, &
 dTheta_dTk, dTheta_dPsi, &
 qSurfScale, &
 scalarSurfaceInfiltration, xMaxInfilRate, scalarSaturatedArea, scalarInfilArea, scalarFrozenArea, &
 soilIceScale, soilIceCV, &
 surfaceHydCond, scalarSoilControl, wettingFrontSuction, &
 dq_dHydStateVec, dq_dNrgStateVec, &
 scalarSurfaceRunoff, scalarSurfaceRunoff_IE, scalarSurfaceRunoff_SE, &
 Tcrit,fPart1,fPart2,&
 dPart1,dPart2,dfracCap, dfInfRaw, &
 total_soil_depth,cFlux, rootZoneLiq, rootZoneIce, &
 availCapacity,depthWettingFront,hydCondWettingFront, &
 fracCap, fInfRaw, &
 maxFracCap, scaleFactor, qSurfScaleMax, &
 alpha, xLimg, &
 alpha_LSE, roundoff_tolerance, &
 S1, S1_max, S1_T, S1_T_max, &
 smoother, base, S1_star, &
 alpha_topmodel, x_crit, &
 zeta_upper, zeta_crit, zeta_crit_n, lambda_n, &
 dVolFracLiq_dWat, dVolFracIce_dWat, &
 dVolFracLiq_dTk, dVolFracIce_dTk, &
 dRootZoneLiq_dWat, dRootZoneIce_dWat, &
 dRootZoneLiq_dTk, dRootZoneIce_dTk, &
 dDepthWettingFront_dWat, dDepthWettingFront_dTk, &
 dxMaxInfilRate_dWat, dxMaxInfilRate_dTk, &
 dInfilArea_dWat, dInfilArea_dTk, &
 dFrozenArea_dWat, dFrozenArea_dTk, &
 dInfilRate_dWat, dInfilRate_dTk)
#else
  ()
#endif
  ! **** Update operations for surfaceFlux ****
#ifdef _CUDA
  logical(lgt),intent(in) :: firstSplitOper
  integer(i4b),intent(in) :: bc_upper, ixInfRateMax, surfRun_SE, ix_groundwatr, bc_lower
  integer(i4b),intent(in) :: nSoil, nRoots, ixIce
  real(rkind),intent(in) :: scalarRainPlusMelt
  real(rkind),intent(in) :: scalarMatricHeadLiq
  real(rkind),intent(in) :: mLayerDepth(:), iLayerHeight(0:), mLayerVolFracLiq(:), mLayerVolFracIce(:)
  real(rkind),intent(in) :: upperBoundHead, rootingDepth
  real(rkind),intent(in) :: surfaceSatHydCond, dHydCond_dTemp, iceImpedeFac
  real(rkind),intent(in) :: vGn_alpha, vGn_n, vGn_m, theta_sat, zScale_TOPMODEL
  real(rkind),intent(in) :: FUSE_Ac_max, FUSE_phi_tens, FUSE_b, FUSE_lambda, FUSE_chi, FUSE_mu, FUSE_n
  real(rkind),intent(in) :: mLayerTemp(:), mLayerMatricHead(:)
  real(rkind),intent(in) :: dTheta_dTk(:), dTheta_dPsi(:)
  real(rkind),intent(inout) :: qSurfScale
  real(rkind),intent(inout) :: scalarSurfaceInfiltration, xMaxInfilRate, scalarSaturatedArea, scalarInfilArea, scalarFrozenArea
  real(rkind),intent(inout) :: soilIceScale, soilIceCV
  real(rkind),intent(inout) :: surfaceHydCond, scalarSoilControl, wettingFrontSuction
  real(rkind),intent(inout) :: dq_dHydStateVec(:), dq_dNrgStateVec(:)
  real(rkind),intent(inout) :: scalarSurfaceRunoff, scalarSurfaceRunoff_IE, scalarSurfaceRunoff_SE
  ! local to surfaceFlux
  real(rkind),intent(inout) :: Tcrit, fPart1, fPart2
  real(rkind),intent(inout) :: dPart1(:), dPart2(:)
  real(rkind),intent(inout) :: dfracCap(:), dfInfRaw(:)
  real(rkind),intent(inout) :: total_soil_depth
  real(rkind),intent(inout) :: cFlux, rootZoneLiq, rootZoneIce, availCapacity
  real(rkind),intent(inout) :: depthWettingFront,hydCondWettingFront
  real(rkind),intent(inout) :: fracCap, fInfRaw
  real(rkind),intent(in) :: maxFracCap, scaleFactor, qSurfScaleMax
  real(rkind),intent(inout) :: alpha, xLimg
  real(rkind),intent(in) :: alpha_LSE, roundoff_tolerance
  real(rkind),intent(inout) :: S1, S1_max, S1_T, S1_T_max
  logical(lgt),intent(in) :: smoother
  real(rkind),intent(inout) :: base, S1_star
  real(rkind),intent(inout) :: alpha_topmodel,x_crit
  real(rkind),intent(in) :: zeta_upper
  real(rkind),intent(inout) :: zeta_crit, zeta_crit_n
  complex(rkind),intent(inout) :: lambda_n
  real(rkind),intent(inout) :: dVolFracLiq_dWat(:), dVolFracIce_dWat(:)
  real(rkind),intent(inout) :: dVolFracLiq_dTk(:), dVolFracIce_dTk(:)
  real(rkind),intent(inout) :: dRootZoneLiq_dWat(:), dRootZoneIce_dWat(:)
  real(rkind),intent(inout) :: dRootZoneLiq_dTk(:), dRootZoneIce_dTk(:)
  real(rkind),intent(inout) :: dDepthWettingFront_dWat(:), dDepthWettingFront_dTk(:)
  real(rkind),intent(inout) :: dxMaxInfilRate_dWat(:), dxMaxInfilRate_dTk(:)
  real(rkind),intent(inout) :: dInfilArea_dWat(:), dInfilArea_dTk(:)
  real(rkind),intent(inout) :: dFrozenArea_dWat(:), dFrozenArea_dTk(:)
  real(rkind),intent(inout) :: dInfilRate_dWat(:), dInfilRate_dTk(:)
#else
  associate(&
   ! input: model control
   firstSplitOper => in_surfaceFlux % firstSplitOper, & ! flag indicating if desire to compute infiltration
   bc_upper       => in_surfaceFlux % bc_upper,       & ! index defining the type of boundary conditions
   ixInfRateMax   => in_surfaceFlux % ixInfRateMax,   & ! index defining the maximum infiltration rate method
   surfRun_SE     => in_surfaceFlux % surfRun_SE,     & ! index defining the saturation excess surface runoff method
   ! input to compute infiltration
   scalarRainPlusMelt => in_surfaceFlux % scalarRainPlusMelt, & ! rain plus melt  (m s-1)
   ! input output: infiltration
   scalarSurfaceInfiltration => io_surfaceFlux % scalarSurfaceInfiltration, & ! surface infiltration (m s-1)
   xMaxInfilRate             => io_surfaceFlux % xMaxInfilRate,             & ! maximum infiltration rate (m s-1)
   scalarSaturatedArea       => io_surfaceFlux % scalarSaturatedArea,       & ! fraction of area that is saturated (-)
   ! output: runoff 
   scalarSurfaceRunoff       => out_surfaceFlux % scalarSurfaceRunoff,      & ! surface runoff (m s-1)
   scalarSurfaceRunoff_IE    => out_surfaceFlux % scalarSurfaceRunoff_IE,   & ! infiltration excess surface runoff (m s-1)
   scalarSurfaceRunoff_SE    => out_surfaceFlux % scalarSurfaceRunoff_SE,   & ! saturation excess surface runoff (m s-1)
   ! output: error control
   err     => out_surfaceFlux % err    , & ! error code
   message => out_surfaceFlux % message  & ! error message
  &)
#endif
   ! compute the infiltration and its derivative
   if (firstSplitOper .or. updateInfil) then
     select case(bc_upper)
       case(prescribedHead) ! head condition, no frozen area and all area infiltrates
#ifdef _CUDA
         call update_surfaceFlux_prescribedHead(scalarMatricHeadLiq, mLayerDepth, upperBoundHead, &
  surfaceSatHydCond, dHydCond_dTemp, iceImpedeFac, &
  vGn_alpha, vGn_n, vGn_m, &
  surfaceHydCond, scalarSurfaceInfiltration, scalarSoilControl, &
  dq_dHydStateVec, dq_dNrgStateVec, &
  xMaxInfilRate, scalarFrozenArea, scalarInfilArea, scalarSaturatedArea, &
  cFlux)
#else
         call update_surfaceFlux_prescribedHead; if (return_flag) return 
#endif
 
       case(liquidFlux)     ! flux condition
         ! compute volumetric fraction of liquid and ice water in each soil layer and their derivatives
#ifdef _CUDA
         if(updateInfil) call update_volFracLiq_derivatives(ixInfRateMax, surfRun_SE, nRoots, nSoil, &
  mLayerTemp, mLayerMatricHead, &
  dTheta_dTk, dTheta_dPsi, &
  Tcrit, &
  dVolFracLiq_dWat, dVolFracIce_dWat, &
  dVolFracLiq_dTk, dVolFracIce_dTk)
#else
         if(updateInfil) call update_volFracLiq_derivatives; if (return_flag) return
#endif

         ! Get infiltration area not considering frozen area, based on SE method
         select case(surfRun_SE) ! saturation excess surface runoff method, sets infiltration area (not considering frozen) and its derivatives
           case(zero_SE)         ! zero saturation excess surface runoff, all area infiltrates if not frozen
#ifdef _CUDA
            scalarInfilArea = 1._rkind
#else
            io_surfaceFlux % scalarInfilArea = 1._rkind 
#endif
           case(homegrown_SE)    ! homegrown saturation excess surface runoff (original SUMMA method)
#ifdef _CUDA
              call update_surfaceFlux_homegrown_infilArea(nRoots, mLayerVolFracLiq, mLayerVolFracIce, &
                mLayerDepth, iLayerHeight, rootingDepth, &
                theta_sat, &
                qSurfScale, scalarInfilArea, &
                dfracCap, dfInfRaw, &
                rootZoneLiq, rootZoneIce, availCapacity, fracCap, fInfRaw, &
                maxFracCap,scaleFactor,qSurfScaleMax, &
                dVolFracLiq_dWat, dVolFracLiq_dTk, &
                dVolFracIce_dWat, dVolFracIce_dTk, &
                dRootZoneLiq_dWat, dRootZoneIce_dWat, &
                dRootZoneLiq_dTk, dRootZoneIce_dTk, &
                dInfilArea_dWat, dInfilArea_dTk)
#else
              call update_surfaceFlux_homegrown_infilArea;     if (return_flag) return
#endif
           case(FUSEPRMS)        ! FUSE PRMS surface runoff
#ifdef _CUDA
             call update_surfaceFlux_FUSE_PRMS_infilArea(nSoil, mLayerVolFracLiq, mLayerDepth, theta_sat, FUSE_Ac_max, FUSE_phi_tens, &
              scalarInfilArea, &
              alpha_LSE, total_soil_depth, S1, S1_max, S1_T, S1_T_max, &
              dVolFracLiq_dWat, dVolFracLiq_dTk, &
              dInfilArea_dWat, dInfilArea_dTk)
#else
             call update_surfaceFlux_FUSE_PRMS_infilArea;      if (return_flag) return
#endif
           case(FUSEAVIC)        ! FUSE ARNO/VIC surface runoff
#ifdef _CUDA
             call update_surfaceFlux_FUSE_ARNO_VIC_infilArea(nSoil, mLayerVolFracLiq, mLayerDepth, theta_sat, FUSE_b, &
                scalarInfilArea, &
                total_soil_depth, alpha_LSE, roundoff_tolerance, S1, S1_max, smoother, base, S1_star, &
                dVolFracLiq_dWat, dVolFracLiq_dTk, &
                dInfilArea_dWat, dInfilArea_dTk)
#else
             call update_surfaceFlux_FUSE_ARNO_VIC_infilArea;  if (return_flag) return
#endif
           case(FUSETOPM)        ! FUSE TOPMODEL surface runoff
#ifdef _CUDA
             call update_surfaceFlux_FUSE_TOPMODEL_infilArea(nSoil, mLayerVolFracLiq, mLayerDepth, theta_sat, &
                FUSE_lambda, FUSE_chi, FUSE_mu, FUSE_n, &
                scalarInfilArea, &
                roundoff_tolerance, total_soil_depth, S1, S1_max, alpha_topmodel, &
                x_crit, zeta_upper, zeta_crit, zeta_crit_n, lambda_n, &
                dVolFracLiq_dWat, dVolFracLiq_dTk, &
                dInfilArea_dWat, dInfilArea_dTk)
#else
             call update_surfaceFlux_FUSE_TOPMODEL_infilArea;  if (return_flag) return
#endif
#ifndef _CUDA
           case default; err=20; message=trim(message)//'unknown saturation excess surface runoff method'; return_flag=.true.; return
#endif
         end select

         ! Calculate maximum infiltration rate and scalarFrozenArea (and their derivatives if needed)
         select case(ixInfRateMax)       ! maximum infiltration rate method (controls infiltration excess surface runoff)
           case(noInfiltrationExcess)    ! zero infiltration excess surface runoff
#ifdef _CUDA
             call update_surfaceFlux_liquidFlux_noinfratemax(surfRun_SE, nRoots, &
                mLayerVolFracLiq, mLayerVolFracIce, &
                mLayerDepth, iLayerHeight, &
                rootingDepth, &
                soilIceScale, soilIceCV, scalarFrozenArea, &
                xMaxInfilRate, &
                rootZoneLiq, rootZoneIce, &
                alpha, xLimg, &
                dVolFracLiq_dWat, dVolFracLiq_dTk, &
                dVolFracIce_dWat, dVolFracIce_dTk, &
                dRootZoneLiq_dWat, dRootZoneIce_dWat, &
                dRootZoneLiq_dTk, dRootZoneIce_dTk)
#else
             call update_surfaceFlux_liquidFlux_noinfratemax
#endif
           case(GreenAmpt, topmodel_GA)  ! infiltration excess runoff possible
#ifdef _CUDA
             call update_surfaceFlux_liquidFlux_calculate_infratemax(surfRun_SE,ixInfRateMax,nRoots, &
                mLayerVolFracLiq, mLayerVolFracIce, &
                mLayerDepth, iLayerHeight, rootingDepth, &
                theta_sat, zScale_TOPMODEL, &
                soilIceScale, soilIceCV, &
                scalarFrozenArea, surfaceSatHydCond, wettingFrontSuction, &
                xMaxInfilRate, &
                fPart1, fPart2, &
                dPart1, dPart2, &
                total_soil_depth, rootZoneLiq,rootZoneIce, availCapacity,depthWettingFront, hydCondWettingFront, &
                alpha, xLimg, &
                dVolFracLiq_dWat, dVolFracLiq_dTk, &
                dVolFracIce_dWat, dVolFracIce_dTk, &
                dRootZoneLiq_dWat, dRootZoneIce_dWat, &
                dRootZoneLiq_dTk, dRootZoneIce_dTk, &
                dDepthWettingFront_dWat, dDepthWettingFront_dTk, &
                dxMaxInfilRate_dWat, dxMaxInfilRate_dTk)
#else
             call update_surfaceFlux_liquidFlux_calculate_infratemax;  if (return_flag) return
#endif
#ifndef _CUDA
           case default; err=20; message=trim(message)//'unknown infiltration excess surface runoff method'; return_flag=.true.; return
#endif
         end select

         ! Compute total infiltration and derivatives
#ifdef _CUDA
         call update_surfaceFlux_liquidFlux_infiltration(ix_groundwatr, surfRun_SE, bc_lower, nSoil,&
            nRoots, ixIce, mLayerMatricHead, mLayerDepth, &
            scalarRainPlusMelt, &
            xMaxInfilRate, scalarInfilArea, scalarSoilControl, scalarFrozenArea, scalarSaturatedArea, scalarSurfaceInfiltration, &
            surfaceHydCond, &
            dq_dHydStateVec, dq_dNrgStateVec, &
            dxMaxInfilRate_dWat, dxMaxInfilRate_dTk, &
            dInfilArea_dWat, dInfilArea_dTk, &
            dFrozenArea_dWat, dFrozenArea_dTk, &
            dInfilRate_dWat, dInfilRate_dTk)
#else
         call update_surfaceFlux_liquidFlux_infiltration;  if (return_flag) return
#endif
#ifndef _CUDA
       case default; err=20; message=trim(message)//'unknown upper boundary condition for soil hydrology'; return_flag=.true.; return ! end of select of bc_upper
#endif
     end select
   endif

   ! compute surface runoff
   select case(bc_upper)
     case(prescribedHead)
       ! compute surface runoff, which is zero for the prescribed head case
       scalarSurfaceRunoff_IE = 0._rkind ! infiltration excess runoff 
       scalarSurfaceRunoff_SE = 0._rkind ! saturation excess runoff 
       scalarSurfaceRunoff    = 0._rkind ! total surface runoff

     case(liquidFlux)
       ! compute surface runoff (m s-1)
       scalarSurfaceRunoff = scalarRainPlusMelt - scalarSurfaceInfiltration
       scalarSurfaceRunoff_SE = scalarRainPlusMelt * scalarSaturatedArea
       if (scalarRainPlusMelt.gt.xMaxInfilRate) then ! infiltration excess surface runoff occurs
        ! saturation excess surface runoff computed by one of the saturation excess methods, remaining surface runoff is infiltration excess
        scalarSurfaceRunoff_IE = scalarSurfaceRunoff - scalarSurfaceRunoff_SE ! infiltration excess surface runoff     
       else ! infiltration excess runoff does not occur
        scalarSurfaceRunoff_SE = scalarSurfaceRunoff ! saturation excess surface runoff 
        scalarSurfaceRunoff_IE = 0._rkind            ! infiltration excess surface runoff 
       end if         
    end select  
#ifndef _CUDA
  end associate
#endif
 end subroutine update_surfaceFlux


HDATTR subroutine update_volFracLiq_derivatives &
#ifdef _CUDA
  (ixInfRateMax, surfRun_SE, nRoots, nSoil, &
  mLayerTemp, mLayerMatricHead, &
  dTheta_dTk, dTheta_dPsi, &
  Tcrit, &
  dVolFracLiq_dWat, dVolFracIce_dWat, &
  dVolFracLiq_dTk, dVolFracIce_dTk)
  USE soil_utils_module,only:crit_soilT            ! compute critical temperature below which ice exists
#endif
  ! **** Updates the derivatives for volumetric fraction of liquid and ice water in each soil layer ****
#ifdef _CUDA
 integer(i4b),intent(in) :: ixInfRateMax, surfRun_SE, nRoots, nSoil
 real(rkind),intent(in) :: mLayerTemp(:), mLayerMatricHead(:)
 real(rkind),intent(in) :: dTheta_dTk(:), dTheta_dPsi(:)
 ! local to surfaceFlux
 real(rkind),intent(inout) :: Tcrit
 real(rkind),intent(inout) :: dVolFracLiq_dWat(:), dVolFracIce_dWat(:)
 real(rkind),intent(inout) :: dVolFracLiq_dTk(:), dVolFracIce_dTk(:)
 integer(i4b) :: iLayer
#endif
  ! local variables
  integer(i4b)      :: nLayers         ! number of soil layers to process
  logical(lgt)      :: doIce           ! flag indicating whether ice derivatives are needed
#ifndef _CUDA
  associate(&
   ! input: model control
   ixInfRateMax        => in_surfaceFlux % ixInfRateMax       , & ! index defining the maximum infiltration rate method
   surfRun_SE          => in_surfaceFlux % surfRun_SE         , & ! index defining the saturation excess surface runoff method
   nRoots              => in_surfaceFlux % nRoots             , & ! number of layers that contain roots
   nSoil               => in_surfaceFlux % nSoil              , & ! total number of soil layers
   ! input: state and diagnostic variables
   mLayerTemp          => in_surfaceFlux % mLayerTemp         , & ! temperature (K)
   mLayerMatricHead    => in_surfaceFlux % mLayerMatricHead   , & ! matric head in each soil layer (m)
   ! input: pre-computed derivatives in ...
   dTheta_dTk          => in_surfaceFlux % dTheta_dTk         , & ! ... volumetric liquid water content w.r.t. temperature (K-1)
   dTheta_dPsi         => in_surfaceFlux % dTheta_dPsi        , & ! ... liquid water content w.r.t. liquid water matric potential (m-1)
   ! output: error control
   err      => out_surfaceFlux % err    , & ! error code
   message  => out_surfaceFlux % message  & ! error message
  &)
#endif
   ! determine number of layers to process and whether ice derivatives are needed
   if (surfRun_SE ==homegrown_SE) then ! need only root zone derivatives but need ice derivatives
     nLayers = nRoots
     doIce = .true.
   else ! might need entire soil column (FUSE methods), might need ice derivatives (infiltration excess method)
     if (ixInfRateMax == noInfiltrationExcess) then
       if (surfRun_SE ==zero_SE) then ! no derivatives needed
         nLayers = 0
         doIce = .false.
       else ! FUSE methods do not need ice derivatives
         nLayers = nSoil
         doIce = .false.
       end if
     else ! infiltration excess method needs ice derivatives in root zone
       if (surfRun_SE == zero_SE) then ! only need root zone derivatives
         nLayers = nRoots
         doIce = .true.
       else ! FUSE methods need soil column derivatives, will compute unused ice derivatives for layers beyond root zone 
         nLayers = nSoil
         doIce = .true.
       end if
     end if ! (if ixInfRateMax)
   end if ! (if homegrown_SE)

   if (nLayers > 0) then
     do iLayer=1,nLayers
       Tcrit = crit_soilT( mLayerMatricHead(iLayer) )
       if (mLayerTemp(iLayer) < Tcrit) then
         dVolFracLiq_dWat(iLayer) = 0._rkind
         if(doIce) dVolFracIce_dWat(iLayer) = dTheta_dPsi(iLayer)
       else
         dVolFracLiq_dWat(iLayer) = dTheta_dPsi(iLayer)
         if(doIce) dVolFracIce_dWat(iLayer) = 0._rkind
       end if
     end do
     dVolFracLiq_dTk(:) = dTheta_dTk(:) ! already zeroed out if not below critical temperature
     if(doIce) dVolFracIce_dTk(:) = -dVolFracLiq_dTk(:) ! often can and will simplify one of these terms out
   end if
#ifndef _CUDA
  end associate
#endif
 end subroutine update_volFracLiq_derivatives


HDATTR subroutine update_surfaceFlux_FUSE_PRMS_infilArea &
#ifdef _CUDA
  (nSoil, mLayerVolFracLiq, mLayerDepth, theta_sat, SatArea_max, phi_tens, &
  scalarInfilArea, &
  alpha_LSE, total_soil_depth, S1, S1_max, S1_T, S1_T_max, &
  dVolFracLiq_dWat, dVolFracLiq_dTk, &
  dInfilArea_dWat, dInfilArea_dTk)
#else
  ()
#endif
  ! **** Update operations for surfaceFlux: surface runoff from Clark et al. (2008, doi:10.1029/2007WR006735) -- PRMS ****
  use soil_utils_module,only:LogSumExp  ! smooth max/min
  use soil_utils_module,only:SoftArgMax ! smooth arg max/min (for derivatives of LogSumExp)
#ifdef _CUDA
  integer(i4b),intent(in) :: nSoil
  real(rkind),intent(in) :: mLayerVolFracLiq(:), mLayerDepth(:)
  real(rkind),intent(in) :: theta_sat
  real(rkind),intent(in) :: SatArea_max, phi_tens
  real(rkind),intent(inout) :: scalarInfilArea
  ! local to surfaceFlux
  real(rkind),intent(in) :: alpha_LSE
  real(rkind),intent(inout) :: total_soil_depth, S1, S1_max, S1_T, S1_T_max
  real(rkind),intent(inout) :: dVolFracLiq_dWat(:), dVolFracLiq_dTk(:)
  real(rkind),intent(inout) :: dInfilArea_dWat(:), dInfilArea_dTk(:)
  integer(i4b) :: err
#endif
  ! local variables
#ifdef _CUDA
  real(rkind)           :: dS1_dLiq(1:nSoil)        ! derivative of S1 w.r.t. liquid water content
#else
  real(rkind)           :: dS1_dLiq(1:in_surfaceFlux % nSoil)        ! derivative of S1 w.r.t. liquid water content
#endif
  real(rkind)           :: S1_T_derivatives(1:2)                    ! array of derivatives for S1_T
  real(rkind)           :: dS1_T_dS1                                ! derivative of S1_T w.r.t S1
#ifdef _CUDA
  real(rkind)           :: dS1_T_dLiq(1:nSoil)      ! derivative of S1_T w.r.t liquid water content
#else
  real(rkind)           :: dS1_T_dLiq(1:in_surfaceFlux % nSoil)      ! derivative of S1_T w.r.t liquid water content
#endif
#ifndef _CUDA
  associate(&
   nSoil            => in_surfaceFlux % nSoil,            & ! number of soil layers
   mLayerVolFracLiq => in_surfaceFlux % mLayerVolFracLiq, & ! volumetric liquid water content in each soil layer (-)
   mLayerDepth      => in_surfaceFlux % mLayerDepth,      & ! depth of soil layers (m) 
   theta_sat        => in_surfaceFlux % theta_sat,        & ! soil porosity (-)
   scalarInfilArea => io_surfaceFlux % scalarInfilArea, &
   ! output: error control
   err     => out_surfaceFlux % err    , & ! error code
   message => out_surfaceFlux % message  & ! error message
  &)
#endif
   ! validation of parameters
#ifndef _CUDA
   SatArea_max = in_surfaceFlux % FUSE_Ac_max
   phi_tens    = in_surfaceFlux % FUSE_phi_tens
   ! validate input parameters 
   if ((SatArea_max<0._rkind).or.(SatArea_max>1._rkind)) then
    err=10; message=trim(message)//"FUSE PRMS surface runoff error: invalid SatArea_max (max saturated area) value"; return_flag=.true.; return
   end if
   if ((phi_tens<0._rkind).or.(phi_tens>1._rkind)) then
    err=10; message=trim(message)//"FUSE PRMS surface runoff error: invalid phi_tens (tension storage fraction) value"; return_flag=.true.; return
   end if
#endif

  ! compute water content in upper FUSE layer
   S1     = sum( mLayerDepth(:) * mLayerVolFracLiq(:) ) ! total water content in upper FUSE layer (m)
   if (S1 <= 0._rkind) then; scalarInfilArea = 1._rkind; return; end if ! if no water, unsaturated and all area infiltrates
   S1_max = total_soil_depth * theta_sat                ! max water storage for upper FUSE layer (m)

  ! compute tension water content
   S1_T_max = phi_tens * S1_max
   S1_T     = LogSumExp(-alpha_LSE,[S1,S1_T_max],err) ! smooth approximation to S1_T=min(S1,S1_T_max)
#ifndef _CUDA
   if(err/=0)then; err=10; message=trim(message)//"FUSE PRMS surface runoff: error in LogSumExp"; return_flag=.true.; return; end if
   if (S1_T < 0._rkind) then ! check for errors
    err=10; message=trim(message)//"FUSE PRMS surface runoff: S1_T is negative (may need to adjust magnitude of alpha_LSE)"; return_flag=.true.; return
   end if
#endif

   ! define the infiltrating area and derivatives for the non-frozen part of the cell/basin
   scalarInfilArea = 1._rkind - (S1_T/S1_T_max)*SatArea_max
   ! define the derivatives
   if(updateInfil)then
     dS1_dLiq           = mLayerDepth(:)
#ifdef _CUDA
    call SoftArgMax(-alpha_LSE,[S1,S1_T_max], S1_T_derivatives)
#else
     S1_T_derivatives   = SoftArgMax(-alpha_LSE,[S1,S1_T_max])
#endif
     dS1_T_dS1          = S1_T_derivatives(1) 
     dS1_T_dLiq         = dS1_T_dS1 * dS1_dLiq(:)
     dInfilArea_dWat(:) = -(dS1_T_dLiq(:)/S1_T_max)*SatArea_max * dVolFracLiq_dWat(:)     
     dInfilArea_dTk(:)  = -(dS1_T_dLiq(:)/S1_T_max)*SatArea_max * dVolFracLiq_dTk(:)          
   endif ! else derivatives are zero
#ifndef _CUDA
  end associate
#endif

 end subroutine update_surfaceFlux_FUSE_PRMS_infilArea


HDATTR subroutine update_surfaceFlux_FUSE_ARNO_VIC_infilArea &
#ifdef _CUDA
 (nSoil, mLayerVolFracLiq, mLayerDepth, theta_sat, b_arnovic, &
 scalarInfilArea, &
 total_soil_depth, alpha_LSE, roundoff_tolerance, S1, S1_max, smoother, base, S1_star, &
 dVolFracLiq_dWat, dVolFracLiq_dTk, &
 dInfilArea_dWat, dInfilArea_dTk)
#else
  ()
#endif

  ! **** Update operations for surfaceFlux: surface runoff from Clark et al. (2008, doi:10.1029/2007WR006735) -- ARNO/VIC ****
  use soil_utils_module,only:LogSumExp  ! smooth max/min
  use soil_utils_module,only:SoftArgMax ! smooth arg max/min (for derivatives of LogSumExp)
#ifdef _CUDA
  integer(i4b),intent(in) :: nSoil
  real(rkind),intent(in) :: mLayerVolFracLiq(:), mLayerDepth(:)
  real(rkind),intent(in) :: theta_sat, b_arnovic
  real(rkind),intent(inout) :: scalarInfilArea
  ! local to surfaceFlux
  real(rkind),intent(inout) :: total_soil_depth
  real(rkind),intent(in) :: alpha_LSE, roundoff_tolerance
  real(rkind),intent(inout) :: S1, S1_max
  logical(lgt),intent(in) :: smoother
  real(rkind),intent(inout) :: base, S1_star
  real(rkind) :: dVolFracLiq_dWat(:), dVolFracLiq_dTk(:)
  real(rkind) :: dInfilArea_dWat(:), dInfilArea_dTk(:)
  integer(i4b) :: err
#endif
  ! local variables
#ifdef _CUDA
  real(rkind)            :: dS1_dLiq(1:nSoil)      ! derivative of S1 w.r.t. liquid water content
#else
  real(rkind)            :: dS1_dLiq(1:in_surfaceFlux % nSoil)      ! derivative of S1 w.r.t. liquid water content
#endif
  real(rkind)            :: dS1_star_dS1                           ! derivative in S1_star w.r.t S1
  real(rkind)            :: dbase_dS1                              ! derivative of base w.r.t S1
  real(rkind)            :: S1_star_derivatives(1:2)               ! array of derivatives for S1_star from SoftArgMax function

#ifndef _CUDA
  associate(&
   nSoil            => in_surfaceFlux % nSoil,            & ! number of soil layers
   mLayerVolFracLiq => in_surfaceFlux % mLayerVolFracLiq, & ! volumetric liquid water content in each soil layer (-)
   mLayerDepth      => in_surfaceFlux % mLayerDepth,      & ! depth of soil layers (m) 
   theta_sat        => in_surfaceFlux % theta_sat,        & ! soil porosity (-)
   ! output: error control
   err     => out_surfaceFlux % err    , & ! error code
   message => out_surfaceFlux % message  & ! error message
  &)
#endif
   ! validation of input parameters
#ifndef _CUDA
   b_arnovic = in_surfaceFlux % FUSE_b ! interface ARNO/VIC exponent
#endif
   if ((b_arnovic < 0.001_rkind).or.(b_arnovic > 3._rkind)) then
#ifndef _CUDA
    err=10; message=trim(message)//"FUSE ARNO/VIC exponent must be between 0.001 and 3"; return_flag=.true.; return
#endif
   end if
#ifndef _CUDA
   associate(scalarInfilArea => io_surfaceFlux % scalarInfilArea)
#endif

   ! compute water content in FUSE layers
   S1     = sum( mLayerDepth(:) * mLayerVolFracLiq(:) ) ! total water content in FUSE layers (m)
   if (S1 <= 0._rkind) then; scalarInfilArea = 1._rkind; return; end if ! if no water, unsaturated and all area infiltrates
   S1_max = total_soil_depth * theta_sat                ! max water storage for FUSE layers (m)

   ! Original FUSE: SatArea = 1 - (1-S1/S1_max)**b_arnovic
   ! Optional: smoothed to prevent negative bases using a smooth approximation of S1_star = min(S1,S1_max)
   !           (Smoothed SatArea) = 1 - (1-S1_star/S1_max)**b_arnovic 
   if (smoother) then ! with smooth approximation of min(S1,S1_max)
    S1_star = LogSumExp(-alpha_LSE,[S1,S1_max],err) ! smooth approximation of min(S1,S1_max) to prevent negative bases
#ifndef _CUDA
    if(err/=0)then; err=10; message=trim(message)//"FUSE ARNO/VIC surface runoff: error in LogSumExp"; return_flag=.true.; return; end if
#endif
   else               ! no smoothing
    S1_star = S1
   end if
   if (S1_star < 0._rkind) then ! check for errors
#ifndef _CUDA
    err=10; message=trim(message)//&
    &"FUSE ARNO/VIC surface runoff: S1_star is negative (may need to apply smoothing or increase magnitude of alpha_LSE)";return_flag=.true.; return
#endif
   end if

   ! compute base value
   base = 1._rkind - S1_star/S1_max

   ! validate base value and add tolerance for round-off error
   if (base < -roundoff_tolerance) then ! if below zero outside of tolerance
#ifndef _CUDA
    err=10; message=trim(message)//"FUSE ARNO/VIC base value is negative"; return_flag=.true.; return
#endif
   else if (base < 0._rkind) then       ! if below zero within tolerance
    base = 0._rkind
   end if

   ! define the infiltrating area and derivatives for the non-frozen part of the cell/basin
   scalarInfilArea = base**b_arnovic
#ifndef _CUDA
   end associate
#endif
   
   ! define the derivatives
   if(updateInfil)then
   ! compute derivatives needed for infiltration derivative
     dS1_dLiq = mLayerDepth(:)
   if (smoother) then ! with smooth approximation of min(S1,S1_max)
#ifdef _CUDA
     call SoftArgMax(-alpha_LSE,[S1,S1_max],S1_star_derivatives)
#else
       S1_star_derivatives = SoftArgMax(-alpha_LSE,[S1,S1_max])
#endif
       dS1_star_dS1 = S1_star_derivatives(1)
   else               ! no smoothing
       dS1_star_dS1 = 1._rkind  ! S1_star = S1 if no smoothing
   end if
     dbase_dS1 = -1._rkind/S1_max * dS1_star_dS1
     dInfilArea_dWat(:) = b_arnovic*base**(b_arnovic-1._rkind)*dbase_dS1*dS1_dLiq(:) * dVolFracLiq_dWat(:)     
     dInfilArea_dTk(:)  = b_arnovic*base**(b_arnovic-1._rkind)*dbase_dS1*dS1_dLiq(:) * dVolFracLiq_dTk(:) 
    endif ! else derivatives are zero
#ifndef _CUDA
  end associate
#endif

 end subroutine update_surfaceFlux_FUSE_ARNO_VIC_infilArea


 HDATTR subroutine update_surfaceFlux_FUSE_TOPMODEL_infilArea &
#ifdef _CUDA
 (nSoil, mLayerVolFracLiq, mLayerDepth, theta_sat, &
 lambda, chi_topmodel, mu, n_topmodel, &
 scalarInfilArea, &
 roundoff_tolerance, total_soil_depth, S1, S1_max, alpha_topmodel, &
 x_crit, zeta_upper, zeta_crit, zeta_crit_n, lambda_n, &
 dVolFracLiq_dWat, dVolFracLiq_dTk, &
 dInfilArea_dWat, dInfilArea_dTk)
  USE soil_utils_module,only:gammp,gammp_complex   ! compute the regularized lower incomplete Gamma function
implicit none

#else
  ()
#endif
  ! **** Update operations for surfaceFlux: surface runoff from Clark et al. (2008, doi:10.1029/2007WR006735) -- TOPMODEL ****
#ifdef _CUDA
  integer(i4b),intent(in) :: nSoil
  real(rkind),intent(in) :: mLayerVolFracLiq(:), mLayerDepth(:), theta_sat
  real(rkind),intent(in) :: lambda, chi_topmodel, mu, n_topmodel
  real(rkind),intent(inout) :: scalarInfilArea
  ! local to surfaceFlux
  real(rkind),intent(in) :: roundoff_tolerance
  real(rkind),intent(inout) :: total_soil_depth
  real(rkind),intent(inout) :: S1, S1_max, alpha_topmodel
  real(rkind),intent(inout) :: x_crit
  real(rkind),intent(in) :: zeta_upper
  real(rkind),intent(inout) :: zeta_crit, zeta_crit_n
  complex(rkind),intent(inout) :: lambda_n
  real(rkind),intent(inout) :: dVolFracLiq_dWat(:), dVolFracLiq_dTk(:)
  real(rkind),intent(inout) :: dInfilArea_dWat(:), dInfilArea_dTk(:)

#endif
  ! local variables
  complex(rkind)                   :: F1,F2                             ! temporary storage for regularized lower incomplete gamma function values
#ifdef _CUDA
  real(rkind)                      :: dS1_dLiq(1:nSoil) ! derivative in S1 w.r.t liquid water content 
#else
  real(rkind)                      :: dS1_dLiq(1:in_surfaceFlux % nSoil) ! derivative in S1 w.r.t liquid water content 
#endif
  real(rkind)                      :: dzeta_crit_n_dS1                  ! derivative of zeta_crit_n w.r.t S1
  real(rkind)                      :: dzeta_crit_dzeta_crit_n           ! derivative of zeta_crit w.r.t zeta_crit_n
  real(rkind)                      :: dx_crit_dzeta_crit                ! derivative of x_crit w.r.t zeta_crit
  real(rkind)                      :: dx_crit_dS1                       ! derivative of x_crit w.r.t S1
  real(rkind)                      :: dgammp_dx_crit                    ! derivative of gammp function in SatArea w.r.t x_crit

#ifndef _CUDA
  associate(&
   nSoil            => in_surfaceFlux % nSoil,            & ! number of soil layers
   mLayerVolFracLiq => in_surfaceFlux % mLayerVolFracLiq, & ! volumetric liquid water content in each soil layer (-)
   mLayerDepth      => in_surfaceFlux % mLayerDepth,      & ! depth of soil layers (m) 
   theta_sat        => in_surfaceFlux % theta_sat,        & ! soil porosity (-)
   ! output: error control
   err     => out_surfaceFlux % err    , & ! error code
   message => out_surfaceFlux % message  & ! error message
  &)
#endif

   ! interface FUSE input parameters
#ifndef _CUDA
   lambda       = in_surfaceFlux % FUSE_lambda
   chi_topmodel = in_surfaceFlux % FUSE_chi
   mu           = in_surfaceFlux % FUSE_mu
   n_topmodel   = in_surfaceFlux % FUSE_n
#endif

   ! compute water content in lower FUSE layer, here the entire soil column is used
   S1     = sum( mLayerDepth(:) * mLayerVolFracLiq(:) ) ! total water content in lower FUSE layer (m)
#ifndef _CUDA
   associate(scalarInfilArea => io_surfaceFlux % scalarInfilArea)
#endif
   if (S1 <= 0._rkind) then; scalarInfilArea = 1._rkind; return; end if ! if no water, unsaturated and all area infiltrates
#ifndef _CUDA
   end associate
#endif
   S1_max = total_soil_depth * theta_sat                ! max water storage for lower FUSE layer (m)

   ! validate of parameters
#ifndef _CUDA
   if ((lambda < 5._rkind ).or.(lambda > 10._rkind)) then
    err=10; message=trim(message)//"FUSE TOPMODEL lambda value must be between 5 and 10"; return_flag=.true.; return
   end if
   if (lambda <= mu) then
    err=10; message=trim(message)//"FUSE TOPMODEL lambda value must be greater than mu value"; return_flag=.true.; return
   end if
   if ((chi_topmodel < 2._rkind ).or.(chi_topmodel > 5._rkind)) then
    err=10; message=trim(message)//"FUSE TOPMODEL chi_topmodel value must be between 2 and 5"; return_flag=.true.; return
   end if
   if ((mu < 2.5_rkind ).or.(mu > 3.5_rkind)) then
    err=10; message=trim(message)//"FUSE TOPMODEL mu value must be between 2.5 and 3.5"; return_flag=.true.; return
   end if
   if ((n_topmodel < 3.5_rkind).or.(n_topmodel > 10._rkind)) then ! validate TOPMODEL exponent to avoid divergence of lambda_n
    err=10; message=trim(message)//"FUSE TOPMODEL exponent must be between 3.5 and 10"; return_flag=.true.; return
   end if
   ! validate water content values, these should be guaranteed by earlier checks but just in case
   if (S1 < 0._rkind) then; err=10; message=trim(message)//"negative water content value detected in lower FUSE layer"; return_flag=.true.; return; end if
   if (S1 > S1_max) then; err=10; message=trim(message)//"water content in lower FUSE layer exceeds max storage"; return_flag=.true.; return; end if
#endif
#ifndef _CUDA
  associate(scalarInfilArea => io_surfaceFlux % scalarInfilArea)
#endif
  ! check water content in lower FUSE layer 
  if (S1 > 0._rkind) then ! if some water is stored in lower FUSE layer
   ! set FUSE parameters - input parameters are lambda, chi_topmodel, and mu
   alpha_topmodel=(lambda-mu)/chi_topmodel

   ! * compute the mean power-transformed topographic index *
   ! compute regularized lower incomplete Gamma function values
   F1=gammp_complex(alpha_topmodel,(-(mu*n_topmodel - mu*chi_topmodel - (n_topmodel - chi_topmodel)*zeta_upper)/n_topmodel)/chi_topmodel)
   F2=gammp_complex(alpha_topmodel,(-(mu*n_topmodel - mu*chi_topmodel)/n_topmodel)/chi_topmodel)

   ! mean power-transformed topographic index (translated to Fortran from SageMath)
   lambda_n=(cmplx(-mu + zeta_upper,0._rkind,rkind)**alpha_topmodel*(F1 - 1)*exp(mu/n_topmodel)*gamma(alpha_topmodel)/cmplx(-(mu*n_topmodel - mu*chi_topmodel - &
           &(n_topmodel - chi_topmodel)*zeta_upper)/(n_topmodel*chi_topmodel),0._rkind,rkind)**alpha_topmodel - cmplx(-mu,0._rkind,rkind)**alpha_topmodel*(F2 - 1)*exp(mu/n_topmodel)*gamma(alpha_topmodel)/&
           &cmplx(-(mu*n_topmodel - mu*chi_topmodel)/(n_topmodel*chi_topmodel),0._rkind,rkind)**alpha_topmodel)/(cmplx(chi_topmodel,0._rkind,rkind)**alpha_topmodel*gamma(alpha_topmodel))

   ! compute critical zeta value
   ! note: to obtain physical topography values, only the real part of lambda_n is used 
   zeta_crit_n=lambda_n%re*S1_max/S1 ! power-transformed critical topographic index
#ifndef _CUDA
   if (zeta_crit_n <= 0._rkind) then; err=10; message=trim(message)//"FUSE TOPMODEL zeta_crit_n <= 0"; return_flag=.true.; return; end if
#endif

   zeta_crit=n_topmodel*log(zeta_crit_n) ! critical topographic index in log space

   ! transform to x random variable and validate result
   x_crit=zeta_crit-mu
   if (x_crit < -roundoff_tolerance) then ! less than zero outside tolerance
#ifndef _CUDA
     err=10; message=trim(message)//"FUSE TOPMODEL zeta_crit must be greater or equal to mu, try increasing lambda or decreasing mu";return_flag=.true.; return
#endif
   else if (x_crit < 0._rkind) then       ! less than zero but within tolerance
    x_crit = 0._rkind
   end if

   ! define the infiltrating area and derivatives for the non-frozen part of the cell/basin
   scalarInfilArea = gammp(alpha_topmodel,x_crit/chi_topmodel)

  else ! if (S1 == 0) no water is stored in lower FUSE layer (based on asymptotic behaviour of integral in eq. 9c of Clark et al. (2008))
   scalarInfilArea = 1._rkind
  end if
#ifndef _CUDA
  end associate
#endif

   ! define the derivatives
   if(updateInfil)then
     dS1_dLiq = mLayerDepth(:)    
     dzeta_crit_n_dS1 = -lambda_n%re*S1_max/S1**2_i4b  
     dzeta_crit_dzeta_crit_n = ( n_topmodel*zeta_crit_n**(n_topmodel-1._rkind) ) / zeta_crit_n**n_topmodel
     dx_crit_dzeta_crit = 1._rkind
     dx_crit_dS1 = dx_crit_dzeta_crit * dzeta_crit_dzeta_crit_n * dzeta_crit_n_dS1
     dgammp_dx_crit = ( (x_crit/chi_topmodel)**(alpha_topmodel-1._rkind) * exp(-x_crit/chi_topmodel) )/chi_topmodel/gamma(alpha_topmodel)
     dInfilArea_dWat(:) = dgammp_dx_crit * dx_crit_dS1 * dS1_dLiq(:) * dVolFracLiq_dWat(:)     
     dInfilArea_dTk(:)  = dgammp_dx_crit * dx_crit_dS1 * dS1_dLiq(:) * dVolFracLiq_dTk(:)
   endif ! else derivatives are zero
#ifndef _CUDA
  end associate
#endif

 end subroutine update_surfaceFlux_FUSE_TOPMODEL_infilArea


 HDATTR subroutine update_surfaceFlux_prescribedHead &
#ifdef _CUDA
  (scalarMatricHeadLiq, mLayerDepth, upperBoundHead, &
  surfaceSatHydCond, dHydCond_dTemp, iceImpedeFac, &
  vGn_alpha, vGn_n, vGn_m, &
  surfaceHydCond, scalarSurfaceInfiltration, scalarSoilControl, &
  dq_dHydStateVec, dq_dNrgStateVec, &
  xMaxInfilRate, scalarFrozenArea, scalarInfilArea, scalarSaturatedArea, &
  cFlux)
  USE soil_utils_module,only:hydCond_psi           ! compute hydraulic conductivity as a function of matric head (m s-1)
#else
  ()
#endif
  ! **** Update operations for surfaceFlux: prescribed pressure head condition ****
#ifdef _CUDA
  real(rkind),intent(in) :: scalarMatricHeadLiq
  real(rkind),intent(in) :: mLayerDepth(:)
  real(rkind),intent(in) :: upperBoundHead
  real(rkind),intent(in) :: surfaceSatHydCond, dHydCond_dTemp, iceImpedeFac
  real(rkind),intent(in) :: vGn_alpha, vGn_n, vGn_m
  real(rkind),intent(inout) :: surfaceHydCond, scalarSurfaceInfiltration
  real(rkind),intent(inout) :: scalarSoilControl
  real(rkind),intent(inout) :: dq_dHydStateVec(:), dq_dNrgStateVec(:)
  real(rkind),intent(inout) :: xMaxInfilRate, scalarFrozenArea, scalarInfilArea, scalarSaturatedArea
  ! local to surfaceFlux
  real(rkind),intent(inout) :: cFlux
#else
  associate(&
   ! input: state and diagnostic variables
   scalarMatricHeadLiq => in_surfaceFlux % scalarMatricHeadLiq , & ! liquid matric head in the upper-most soil layer (m)
   ! input: depth of each soil layer (m)
   mLayerDepth  => in_surfaceFlux % mLayerDepth  , & ! depth of each soil layer (m)
   ! input: diriclet boundary conditions
   upperBoundHead   => in_surfaceFlux % upperBoundHead  , & ! upper boundary condition for matric head (m)
   ! input: transmittance
   surfaceSatHydCond => in_surfaceFlux % surfaceSatHydCond , & ! saturated hydraulic conductivity at the surface (m s-1)
   dHydCond_dTemp    => in_surfaceFlux % dHydCond_dTemp    , & ! derivative in hydraulic conductivity w.r.t temperature (m s-1 K-1)
   iceImpedeFac      => in_surfaceFlux % iceImpedeFac      , & ! ice impedence factor in the upper-most soil layer (-)
   ! input: soil parameters
   vGn_alpha           => in_surfaceFlux % vGn_alpha           , & ! van Genuchten "alpha" parameter (m-1)
   vGn_n               => in_surfaceFlux % vGn_n               , & ! van Genuchten "n" parameter (-)
   vGn_m               => in_surfaceFlux % vGn_m               , & ! van Genuchten "m" parameter (-)
   ! input-output: hydraulic conductivity at the surface
   ! NOTE: intent(inout) because infiltration may only be computed for the first iteration
   surfaceHydCond => io_surfaceFlux % surfaceHydCond , & ! hydraulic conductivity (m s-1)
   ! output: infiltration
   scalarSurfaceInfiltration => io_surfaceFlux % scalarSurfaceInfiltration  , & ! surface infiltration (m s-1)
   ! output: derivatives in surface infiltration w.r.t. ...
   scalarSoilControl  => io_surfaceFlux % scalarSoilControl    , & ! soil control on infiltration for derivative
   dq_dHydStateVec    => out_surfaceFlux % dq_dHydStateVec     , & ! ... hydrology state in every soil layer (m s-1 or s-1)
   dq_dNrgStateVec    => out_surfaceFlux % dq_dNrgStateVec     , & ! ... energy state in every soil layer (m s-1 K-1)
   ! output: error control
   err     => out_surfaceFlux % err    , & ! error code
   message => out_surfaceFlux % message  & ! error message
  &)
#endif
   ! compute transmission and the capillary flux
   surfaceHydCond = hydCond_psi(upperBoundHead,surfaceSatHydCond,vGn_alpha,vGn_n,vGn_m) * iceImpedeFac
   cflux = -surfaceHydCond*(scalarMatricHeadLiq - upperBoundHead) / (mLayerDepth(1)*0.5_rkind)

   ! compute the total flux
   scalarSurfaceInfiltration = cflux + surfaceHydCond
   scalarSoilControl = 0._rkind 

   ! compute the derivatives at the surface, only has a non-zero value for the upper-most soil layer
   if(updateInfil)then
     dq_dHydStateVec(1) = -surfaceHydCond/(mLayerDepth(1)/2._rkind)
     ! note: energy state variable is temperature (transformed outside soilLiqFlux_module if needed)
     dq_dNrgStateVec(1) = -(dHydCond_dTemp/2._rkind)*(scalarMatricHeadLiq - upperBoundHead)/(mLayerDepth(1)*0.5_rkind) + dHydCond_dTemp/2._rkind
   end if

   ! * additional assignment statements for surfaceFlux input-output object based on presribed head values *
   ! the infiltration is always constrained by the prescribed head so the maximum infiltration rate is set to missing
#ifndef _CUDA
   associate(xMaxInfilRate => io_surfaceFlux % xMaxInfilRate, &
    scalarFrozenArea => io_surfaceFlux % scalarFrozenArea, &
    scalarInfilArea => io_surfaceFlux % scalarInfilArea, &
    scalarSaturatedArea => io_surfaceFlux % scalarSaturatedArea &
   )
#endif

   xMaxInfilRate    = realMissing ! maximum infiltration rate (m s-1)
   ! no soil ice assumed for prescribed head condition
   scalarFrozenArea = 0._rkind      ! fraction of area that is considered impermeable due to soil ice (-)
   ! all area is available for infiltration, and to complement this saturated area (i.e., part where saturation excess runoff occurs) is set to zero
   scalarInfilArea     = 1._rkind ! fraction of area where water can infiltrate, may be frozen (-)
   scalarSaturatedArea = 0._rkind ! fraction of area that is considered saturated (-)

#ifndef _CUDA
end associate
  end associate
#endif
 end subroutine update_surfaceFlux_prescribedHead


HDATTR subroutine update_surfaceFlux_homegrown_infilArea &
#ifdef _CUDA
  (nRoots, mLayerVolFracLiq, mLayerVolFracIce, &
  mLayerDepth, iLayerHeight, rootingDepth, &
  theta_sat, &
  qSurfScale, scalarInfilArea, &
  dfracCap, dfInfRaw, &
  rootZoneLiq, rootZoneIce, availCapacity, fracCap, fInfRaw, &
  maxFracCap,scaleFactor,qSurfScaleMax, &
 dVolFracLiq_dWat, dVolFracLiq_dTk, &
 dVolFracIce_dWat, dVolFracIce_dTk, &
 dRootZoneLiq_dWat, dRootZoneIce_dWat, &
 dRootZoneLiq_dTk, dRootZoneIce_dTk, &
 dInfilArea_dWat, dInfilArea_dTk)
#else
  ()
#endif
  ! **** Update operations for surfaceFlux: homegrown saturation excess runoff condition ****
#ifdef _CUDA
  integer(i4b),intent(in) :: nRoots
  real(rkind),intent(in) :: mLayerVolFracLiq(:), mLayerVolFracIce(:)
  real(rkind),intent(in) :: mLayerDepth(:), iLayerHeight(0:), rootingDepth
  real(rkind),intent(in) :: theta_sat
  real(rkind),intent(inout) :: qSurfScale, scalarInfilArea
  ! local to surfaceFlux
  real(rkind),intent(inout) :: dfracCap(:), dfInfRaw(:)
  real(rkind),intent(inout) :: rootZoneLiq, rootZoneIce, availCapacity, fracCap, fInfRaw
  real(rkind),intent(in) :: maxFracCap,scaleFactor, qSurfScaleMax
  real(rkind),intent(inout) :: dVolFracLiq_dWat(:), dVolFracLiq_dTk(:)
  real(rkind),intent(inout) :: dVolFracIce_dWat(:), dVolFracIce_dTk(:)
  real(rkind),intent(inout) :: dRootZoneLiq_dWat(:), dRootZoneIce_dWat(:)
  real(rkind),intent(inout) :: dRootZoneLiq_dTk(:), dRootZoneIce_dTk(:)
  real(rkind),intent(inout) :: dInfilArea_dWat(:), dInfilArea_dTk(:)
#endif
#ifdef _CUDA
  call update_surfaceFlux_liquidFlux_computation_root_layers(nRoots,mLayerVolFracLiq,mLayerVolFracIce, &
        mLayerDepth, iLayerHeight, rootingDepth, &
        rootZoneLiq, rootZoneIce, &
        dVolFracLiq_dWat, dVolFracLiq_dTk, &
        dVolFracIce_dWat,dVolFracIce_dTk, &
        dRootZoneLiq_dWat, dRootZoneIce_dWat, &
        dRootZoneLiq_dTk, dRootZoneIce_dTk) 
#else
  call update_surfaceFlux_liquidFlux_computation_root_layers 
#endif
#ifdef _CUDA
  call update_surfaceFlux_liquidFlux_computation_available_capacity(theta_sat, rootingDepth, rootZoneIce, &
      availCapacity, rootZoneLiq)
#else
  call update_surfaceFlux_liquidFlux_computation_available_capacity; if (return_flag) return 
#endif
#ifdef _CUDA
  call update_surfaceFlux_liquidFlux_computation_homegrown(qSurfScale, scalarInfilArea, &
  fracCap, fInfRaw, qSurfScaleMax, maxFracCap, scaleFactor, updateInfil, &
  dfracCap, dfInfRaw, &
  rootZoneLiq, availCapacity, &
  dRootZoneLiq_dWat, dRootZoneIce_dWat, &
  dRootZoneLiq_dTk, dRootZoneIce_dTk, &
  dInfilArea_dWat, dInfilArea_dTk)  ! this calculates infiltration area ignoring if frozen or not, depends on available capacity (depends on ice and root zone)
#else
  call update_surfaceFlux_liquidFlux_computation_homegrown  ! this calculates infiltration area ignoring if frozen or not, depends on available capacity (depends on ice and root zone)
#endif
 end subroutine update_surfaceFlux_homegrown_infilArea


HDATTR subroutine update_surfaceFlux_liquidFlux_noinfratemax &
#ifdef _CUDA
 (surfRun_SE, nRoots, &
 mLayerVolFracLiq, mLayerVolFracIce, &
 mLayerDepth, iLayerHeight, &
 rootingDepth, &
 soilIceScale, soilIceCV, scalarFrozenArea, &
 xMaxInfilRate, &
 rootZoneLiq, rootZoneIce, &
 alpha, xLimg, &
 dVolFracLiq_dWat, dVolFracLiq_dTk, &
 dVolFracIce_dWat, dVolFracIce_dTk, &
 dRootZoneLiq_dWat, dRootZoneIce_dWat, &
 dRootZoneLiq_dTk, dRootZoneIce_dTk)
 implicit none
#else
  ()
#endif
  ! **** Update operations for surfaceFlux: no infiltration excess****
#ifdef _CUDA
  integer(i4b),intent(in) :: surfRun_SE, nRoots
  real(rkind),intent(in) :: mLayerVolFracLiq(:), mLayerVolFracIce(:)
  real(rkind),intent(in) :: mLayerDepth(:), iLayerHeight(0:)
  real(rkind),intent(in) :: rootingDepth
  real(rkind),intent(inout) :: soilIceScale, soilIceCV, scalarFrozenArea
  real(rkind),intent(inout) :: xMaxInfilRate
  real(rkind),intent(inout) :: rootZoneLiq, rootZoneIce
  real(rkind),intent(inout) :: alpha, xLimg
  real(rkind),intent(inout) :: dVolFracLiq_dWat(:), dVolFracLiq_dTk(:)
  real(rkind),intent(inout) :: dVolFracIce_dWat(:), dVolFracIce_dTk(:)
  real(rkind),intent(inout) :: dRootZoneLiq_dWat(:), dRootZoneIce_dWat(:)
  real(rkind),intent(inout) :: dRootZoneLiq_dTk(:), dRootZoneIce_dTk(:)

#else
  associate(&
   ! input: model control
   surfRun_SE => in_surfaceFlux % surfRun_SE         & ! index defining the saturation excess surface runoff method
  &)
#endif
#ifdef _CUDA
    xMaxInfilRate = veryBig
#else
   io_surfaceFlux % xMaxInfilRate = veryBig ! set to a very large number so rainPlusMelt never exceeds this
#endif
   if (surfRun_SE /= homegrown_SE) then  ! frozen area (depends on ice and root zone)
#ifdef _CUDA
    call update_surfaceFlux_liquidFlux_computation_root_layers(nRoots,mLayerVolFracLiq,mLayerVolFracIce, &
        mLayerDepth, iLayerHeight, rootingDepth, &
        rootZoneLiq, rootZoneIce, &
        dVolFracLiq_dWat, dVolFracLiq_dTk, &
        dVolFracIce_dWat,dVolFracIce_dTk, &
        dRootZoneLiq_dWat, dRootZoneIce_dWat, &
        dRootZoneLiq_dTk, dRootZoneIce_dTk)
#else
    call update_surfaceFlux_liquidFlux_computation_root_layers
#endif
   end if
#ifndef _CUDA
  end associate
#endif
  ! -- main computations - these always need to run
#ifdef _CUDA
  call update_surfaceFlux_liquidFlux_computation_frozen_area(soilIceScale, soilIceCV, scalarFrozenArea, &
  rootZoneIce, alpha, xLimg)
#else
  call update_surfaceFlux_liquidFlux_computation_frozen_area
#endif
 end subroutine update_surfaceFlux_liquidFlux_noinfratemax


HDATTR subroutine update_surfaceFlux_liquidFlux_calculate_infratemax &
#ifdef _CUDA
  (surfRun_SE,ixInfRateMax,nRoots, &
  mLayerVolFracLiq, mLayerVolFracIce, &
  mLayerDepth, iLayerHeight, rootingDepth, &
  theta_sat, zScale_TOPMODEL, &
  soilIceScale, soilIceCV, &
  scalarFrozenArea, surfaceSatHydCond, wettingFrontSuction, &
  xMaxInfilRate, &
  fPart1, fPart2, &
  dPart1, dPart2, &
  total_soil_depth, rootZoneLiq,rootZoneIce, availCapacity,depthWettingFront, hydCondWettingFront, &
  alpha, xLimg, &
  dVolFracLiq_dWat, dVolFracLiq_dTk, &
  dVolFracIce_dWat, dVolFracIce_dTk, &
  dRootZoneLiq_dWat, dRootZoneIce_dWat, &
  dRootZoneLiq_dTk, dRootZoneIce_dTk, &
  dDepthWettingFront_dWat, dDepthWettingFront_dTk, &
  dxMaxInfilRate_dWat, dxMaxInfilRate_dTk)
#else
  ()
#endif
implicit none
  ! **** Update operations for surfaceFlux: infiltration excess possible - calculate max infiltration rate ****
#ifdef _CUDA
  integer(i4b),intent(in) :: surfRun_SE,ixInfRateMax,nRoots
  real(rkind),intent(in) :: mLayerVolFracLiq(:), mLayerVolFracIce(:)
  real(rkind),intent(in) :: mLayerDepth(:), iLayerHeight(0:)
  real(rkind),intent(in) :: rootingDepth, theta_sat, zScale_TOPMODEL
  real(rkind),intent(inout) :: soilIceScale, soilIceCV
  real(rkind),intent(in) :: surfaceSatHydCond
  real(rkind),intent(inout) :: scalarFrozenArea, wettingFrontSuction
  real(rkind),intent(inout) :: xMaxInfilRate
  ! local to surfaceFlux
  real(rkind),intent(inout) :: fPart1, fPart2
  real(rkind),intent(inout) :: dPart1(:), dPart2(:)
  real(rkind),intent(inout) :: total_soil_depth, rootZoneLiq,rootZoneIce,availCapacity,depthWettingFront, hydCondWettingFront
  real(rkind),intent(inout) :: alpha, xLimg
  real(rkind),intent(inout) :: dVolFracLiq_dWat(:), dVolFracLiq_dTk(:)
  real(rkind),intent(inout) :: dVolFracIce_dWat(:), dVolFracIce_dTk(:)
  real(rkind),intent(inout) :: dRootZoneLiq_dWat(:), dRootZoneIce_dWat(:)
  real(rkind),intent(inout) :: dRootZoneLiq_dTk(:), dRootZoneIce_dTk(:)
  real(rkind),intent(inout) :: dDepthWettingFront_dWat(:), dDepthWettingFront_dTk(:)
  real(rkind),intent(inout) :: dxMaxInfilRate_dWat(:), dxMaxInfilRate_dTk(:)
#else
  associate(&
   ! input: model control
   surfRun_SE => in_surfaceFlux % surfRun_SE         & ! index defining the saturation excess surface runoff method
  &)
#endif
   if (surfRun_SE /= homegrown_SE) then  ! infiltration rate max depends on available capacity (depends on ice and root zone) and frozen area (depends on ice and root zone)
#ifdef _CUDA
      call update_surfaceFlux_liquidFlux_computation_root_layers(nRoots,mLayerVolFracLiq,mLayerVolFracIce, &
        mLayerDepth, iLayerHeight, rootingDepth, &
        rootZoneLiq, rootZoneIce, &
        dVolFracLiq_dWat, dVolFracLiq_dTk, &
        dVolFracIce_dWat,dVolFracIce_dTk, &
        dRootZoneLiq_dWat, dRootZoneIce_dWat, &
        dRootZoneLiq_dTk, dRootZoneIce_dTk)
#else
     call update_surfaceFlux_liquidFlux_computation_root_layers 
#endif
#ifdef _CUDA
     call update_surfaceFlux_liquidFlux_computation_available_capacity(theta_sat, rootingDepth, rootZoneIce, &
      availCapacity, rootZoneLiq)
#else
     call update_surfaceFlux_liquidFlux_computation_available_capacity; if (return_flag) return
#endif
   end if
#ifndef _CUDA
  end associate
#endif
  ! -- main computations - these always need to run
#ifndef _CUDA
  call update_surfaceFlux_liquidFlux_computation_frozen_area
#else
  call update_surfaceFlux_liquidFlux_computation_frozen_area(soilIceScale, soilIceCV, scalarFrozenArea, &
  rootZoneIce, alpha, xLimg)
#endif
#ifndef _CUDA
  call update_surfaceFlux_liquidFlux_computation_max_infiltration_rate
#else
  call update_surfaceFlux_liquidFlux_computation_max_infiltration_rate(ixInfRateMax, &
  surfaceSatHydCond, &
  zScale_TOPMODEL, rootingDepth, wettingFrontSuction, xMaxInfilRate, &
  fPart1, fPart2, &
  dPart1, dPart2, &
  total_soil_depth, rootZoneLiq,availCapacity,depthWettingFront, hydCondWettingFront, &
  dRootZoneLiq_dWat, dRootZoneIce_dWat, &
  dRootZoneLiq_dTk, dRootZoneIce_dTk, &
  dDepthWettingFront_dWat, dDepthWettingFront_dTk, &
  dxMaxInfilRate_dWat, dxMaxInfilRate_dTk)
#endif
 end subroutine update_surfaceFlux_liquidFlux_calculate_infratemax


HDATTR subroutine update_surfaceFlux_liquidFlux_computation_root_layers &
#ifdef _CUDA
 (nRoots,mLayerVolFracLiq,mLayerVolFracIce, &
 mLayerDepth, iLayerHeight, rootingDepth, &
 rootZoneLiq, rootZoneIce, &
 dVolFracLiq_dWat, dVolFracLiq_dTk, &
 dVolFracIce_dWat,dVolFracIce_dTk, &
 dRootZoneLiq_dWat, dRootZoneIce_dWat, &
 dRootZoneLiq_dTk, dRootZoneIce_dTk)
 implicit none
#else
  ()
#endif
  ! **** Update operations for surfaceFlux: root layer water computation ****
#ifdef _CUDA
  integer(i4b),intent(in) :: nRoots
  real(rkind),intent(in) :: mLayerVolFracLiq(:),mLayerVolFracIce(:)
  real(rkind),intent(in) :: mLayerDepth(:), iLayerHeight(0:), rootingDepth
  ! local to surfaceFlux
  real(rkind),intent(inout) :: rootZoneLiq, rootZoneIce
  real(rkind),intent(inout) :: dVolFracLiq_dWat(:), dVolFracLiq_dTk(:)
  real(rkind),intent(inout) :: dVolFracIce_dWat(:), dVolFracIce_dTk(:)
  real(rkind),intent(inout) :: dRootZoneLiq_dWat(:), dRootZoneIce_dWat(:)
  real(rkind),intent(inout) :: dRootZoneLiq_dTk(:), dRootZoneIce_dTk(:)
  ! local
  integer(i4b) :: iLayer
#else
  associate(&
   ! input: model control
   nRoots              => in_surfaceFlux % nRoots            , & ! number of soil layers with roots (-)
   ! input: state and diagnostic variables
   mLayerVolFracLiq    => in_surfaceFlux % mLayerVolFracLiq  , & ! volumetric liquid water content in each soil layer (-)
   mLayerVolFracIce    => in_surfaceFlux % mLayerVolFracIce  , & ! volumetric ice content in each soil layer (-)
   ! input: depth of soil layers (m)
   mLayerDepth         => in_surfaceFlux % mLayerDepth      , & ! depth of each soil layer (m)
   iLayerHeight        => in_surfaceFlux % iLayerHeight     , & ! height at the interface of each layer for soil layers only (m)
   rootingDepth        => in_surfaceFlux % rootingDepth       & ! rooting depth (m)
  &)
#endif
   ! define the storage in the root zone (m) and derivatives, first initialize
   rootZoneLiq = 0._rkind
   rootZoneIce = 0._rkind
   dRootZoneLiq_dWat(:) = 0._rkind
   dRootZoneIce_dWat(:) = 0._rkind
   dRootZoneLiq_dTk(:)  = 0._rkind
   dRootZoneIce_dTk(:)  = 0._rkind
 
   ! process layers where the roots extend to the bottom of the layer
   if (nRoots > 1) then
     do iLayer=1,nRoots-1
       rootZoneLiq = rootZoneLiq + mLayerVolFracLiq(iLayer)*mLayerDepth(iLayer)
       rootZoneIce = rootZoneIce + mLayerVolFracIce(iLayer)*mLayerDepth(iLayer)
       if(updateInfil)then
         dRootZoneLiq_dWat(iLayer) = dVolFracLiq_dWat(iLayer)*mLayerDepth(iLayer)
         dRootZoneIce_dWat(iLayer) = dVolFracIce_dWat(iLayer)*mLayerDepth(iLayer)
         dRootZoneLiq_dTk(iLayer)  = dVolFracLiq_dTk(iLayer) *mLayerDepth(iLayer)
         dRootZoneIce_dTk(iLayer)  = dVolFracIce_dTk(iLayer) *mLayerDepth(iLayer)
       end if
     end do
   end if
   ! process layers where the roots end in the current layer
   rootZoneLiq = rootZoneLiq + mLayerVolFracLiq(nRoots)*min(mLayerDepth(nRoots),rootingDepth - iLayerHeight(nRoots-1))
   rootZoneIce = rootZoneIce + mLayerVolFracIce(nRoots)*min(mLayerDepth(nRoots),rootingDepth - iLayerHeight(nRoots-1))
   if(updateInfil)then
     dRootZoneLiq_dWat(nRoots) = dVolFracLiq_dWat(nRoots)*min(mLayerDepth(nRoots),rootingDepth - iLayerHeight(nRoots-1))
     dRootZoneIce_dWat(nRoots) = dVolFracIce_dWat(nRoots)*min(mLayerDepth(nRoots),rootingDepth - iLayerHeight(nRoots-1))
     dRootZoneLiq_dTk(nRoots)  = dVolFracLiq_dTk(nRoots)* min(mLayerDepth(nRoots),rootingDepth - iLayerHeight(nRoots-1))
     dRootZoneIce_dTk(nRoots)  = dVolFracIce_dTk(nRoots)* min(mLayerDepth(nRoots),rootingDepth - iLayerHeight(nRoots-1))
   endif
#ifndef _CUDA
  end associate
#endif
 end subroutine update_surfaceFlux_liquidFlux_computation_root_layers 


HDATTR subroutine update_surfaceFlux_liquidFlux_computation_available_capacity &
#ifdef _CUDA
  (theta_sat, rootingDepth, rootZoneIce, &
  availCapacity, rootZoneLiq)
#else
  ()
#endif
  ! **** Update operations for surfaceFlux: compute and check available capacity to hold water ****
#ifdef _CUDA
  real(rkind),intent(in) :: theta_sat, rootingDepth, rootZoneIce
  real(rkind),intent(inout) :: availCapacity, rootZoneLiq
#else
  associate(&
   ! input: soil parameters
   theta_sat    => in_surfaceFlux % theta_sat    , & ! soil porosity (-)
   rootingDepth => in_surfaceFlux % rootingDepth , & ! rooting depth (m)
   ! output: error control
   err     => out_surfaceFlux % err    , & ! error code
   message => out_surfaceFlux % message  & ! error message
  &)
#endif
   availCapacity = theta_sat*rootingDepth - rootZoneIce
   if (rootZoneLiq > availCapacity+verySmaller) then
#ifndef _CUDA
     err=20; message=trim(message)//'liquid water in the root zone exceeds capacity'; return_flag=.true.; return
#endif
   end if

#ifndef _CUDA
  end associate
#endif
 end subroutine update_surfaceFlux_liquidFlux_computation_available_capacity 


HDATTR subroutine update_surfaceFlux_liquidFlux_computation_max_infiltration_rate &
#ifdef _CUDA
  (ixInfRateMax, &
  surfaceSatHydCond, &
  zScale_TOPMODEL, rootingDepth, wettingFrontSuction, xMaxInfilRate, &
  fPart1, fPart2, &
  dPart1, dPart2, &
  total_soil_depth, rootZoneLiq,availCapacity,depthWettingFront, hydCondWettingFront, &
  dRootZoneLiq_dWat, dRootZoneIce_dWat, &
  dRootZoneLiq_dTk, dRootZoneIce_dTk, &
  dDepthWettingFront_dWat, dDepthWettingFront_dTk, &
  dxMaxInfilRate_dWat, dxMaxInfilRate_dTk)
  implicit none
#else
  ()
#endif
  ! **** Update operations for surfaceFlux: max infiltration rate and derivatives ****
#ifdef _CUDA
  integer(i4b),intent(in) :: ixInfRateMax
  real(rkind),intent(in) :: surfaceSatHydCond, zScale_TOPMODEL, rootingDepth, wettingFrontSuction
  real(rkind),intent(inout) :: xMaxInfilRate
  ! local to surfaceFlux
  real(rkind),intent(inout) :: fPart1, fPart2
  real(rkind),intent(inout) :: dPart1(:), dPart2(:)
  real(rkind),intent(inout) :: total_soil_depth
  real(rkind),intent(inout) :: rootZoneLiq,availCapacity,depthWettingFront,hydCondWettingFront
  real(rkind),intent(inout) :: dRootZoneLiq_dWat(:), dRootZoneIce_dWat(:)
  real(rkind),intent(inout) :: dRootZoneLiq_dTk(:), dRootZoneIce_dTk(:)
  real(rkind),intent(inout) :: dDepthWettingFront_dWat(:), dDepthWettingFront_dTk(:)
  real(rkind),intent(inout) :: dxMaxInfilRate_dWat(:), dxMaxInfilRate_dTk(:)
#else
  associate(&
   ! input: model control
   ixInfRateMax => in_surfaceFlux % ixInfRateMax , & ! index defining the maximum infiltration rate method (GreenAmpt, topmodel_GA, noInfiltrationExcess)
   ! input: transmittance
   surfaceSatHydCond => in_surfaceFlux % surfaceSatHydCond , & ! saturated hydraulic conductivity at the surface (m s-1)
   ! input: soil parameters
   zScale_TOPMODEL     => in_surfaceFlux % zScale_TOPMODEL     , & ! scaling factor used to describe decrease in hydraulic conductivity with depth (m)
   rootingDepth        => in_surfaceFlux % rootingDepth        , & ! rooting depth (m)
   wettingFrontSuction => in_surfaceFlux % wettingFrontSuction , & ! Green-Ampt wetting front suction (m)
   mLayerDepth         => in_surfaceFlux % mLayerDepth         , & ! depth of each soil layer (m)
   ! input-output: surface runoff and infiltration flux (m s-1)
   xMaxInfilRate    => io_surfaceFlux % xMaxInfilRate  & ! maximum infiltration rate (m s-1)
  &)
#endif
   ! define the depth to the wetting front (m) and derivatives
   depthWettingFront = (rootZoneLiq/availCapacity)*min(rootingDepth,total_soil_depth)
   if(updateInfil)then
     dDepthWettingFront_dWat(:)=( dRootZoneLiq_dWat(:)*min(rootingDepth,total_soil_depth) + dRootZoneIce_dWat(:)*depthWettingFront )/availCapacity
     dDepthWettingFront_dTk(:) =( dRootZoneLiq_dTk(:) *min(rootingDepth,total_soil_depth) + dRootZoneIce_dTk(:)*depthWettingFront  )/availCapacity
   end if

   ! process hydraulic conductivity-controlled infiltration rate
   select case(ixInfRateMax)  ! maximum infiltration rate parameterization (noInfExcess set in update_surfaceFlux)
    case(topmodel_GA)
     ! define the hydraulic conductivity at depth=depthWettingFront (m s-1)
     hydCondWettingFront = surfaceSatHydCond * ( (1._rkind - depthWettingFront/total_soil_depth)**(zScale_TOPMODEL - 1._rkind) )
     ! define the maximum infiltration rate (m s-1)
     xMaxInfilRate = hydCondWettingFront*( (wettingFrontSuction + depthWettingFront)/depthWettingFront )  ! maximum infiltration rate (m s-1)
     ! define the derivatives
     if(updateInfil)then
       fPart1    = hydCondWettingFront
       fPart2    = (wettingFrontSuction + depthWettingFront)/depthWettingFront
       dPart1(:) = surfaceSatHydCond*(zScale_TOPMODEL - 1._rkind) * ( (1._rkind - depthWettingFront/total_soil_depth)**(zScale_TOPMODEL - 2._rkind) ) * (-dDepthWettingFront_dWat(:))/total_soil_depth
       dPart2(:) = -dDepthWettingFront_dWat(:)*wettingFrontSuction / (depthWettingFront**2_i4b)
       dxMaxInfilRate_dWat(:) = fPart1*dPart2(:) + fPart2*dPart1(:)
       dPart1(:) = surfaceSatHydCond*(zScale_TOPMODEL - 1._rkind) * ( (1._rkind - depthWettingFront/total_soil_depth)**(zScale_TOPMODEL - 2._rkind) ) * (-dDepthWettingFront_dTk(:))/total_soil_depth
       dPart2(:) = -dDepthWettingFront_dTk(:)*wettingFrontSuction / (depthWettingFront**2_i4b)
       dxMaxInfilRate_dTk(:)  = fPart1*dPart2(:) + fPart2*dPart1(:)
     endif
    case(GreenAmpt)
      ! define the hydraulic conductivity at depth=depthWettingFront (m s-1)
      hydCondWettingFront = surfaceSatHydCond ! Green-Ampt assumes homogeneous soil, therefore the whole soil column has the same hydraulic conductivity
      ! define the maximum infiltration rate (m s-1)
      xMaxInfilRate = hydCondWettingFront * (1._rkind + (1._rkind - depthWettingFront/total_soil_depth) * wettingFrontSuction/depthWettingFront) ! Ks * (1 + (Md) * S/F)
      ! define the derivatives
      if(updateInfil)then
        dxMaxInfilRate_dWat(:) = -hydCondWettingFront*wettingFrontSuction*dDepthWettingFront_dWat(:)/depthWettingFront**2_i4b
        dxMaxInfilRate_dTk(:)  = -hydCondWettingFront*wettingFrontSuction*dDepthWettingFront_dTk(:)/depthWettingFront**2_i4b
      endif
   end select
#ifndef _CUDA
  end associate
#endif
 end subroutine update_surfaceFlux_liquidFlux_computation_max_infiltration_rate


HDATTR subroutine update_surfaceFlux_liquidFlux_computation_homegrown &
#ifdef _CUDA
  (qSurfScale, scalarInfilArea, &
  fracCap, fInfRaw, qSurfScaleMax, maxFracCap, scaleFactor, updateInfil, &
  dfracCap, dfInfRaw, &
  rootZoneLiq, availCapacity, &
  dRootZoneLiq_dWat, dRootZoneIce_dWat, &
  dRootZoneLiq_dTk, dRootZoneIce_dTk, &
  dInfilArea_dWat, dInfilArea_dTk)
  implicit none
#else
  ()
#endif
  ! **** Update operations for surfaceFlux: infiltrating area (ignoring frozen area) for homegrown saturation excess condition ****
#ifdef _CUDA
  real(rkind),intent(in) :: qSurfScale
  real(rkind),intent(inout) :: scalarInfilArea
  ! local to surfaceFlux
  real(rkind),intent(inout) :: fracCap, fInfRaw
  real(rkind),intent(in) :: qSurfScaleMax, maxFracCap, scaleFactor
  logical(lgt),intent(in) :: updateInfil
  real(rkind),intent(inout) :: dfracCap(:), dfInfRaw(:)
  real(rkind),intent(inout) :: rootZoneLiq, availCapacity
  real(rkind),intent(inout) :: dRootZoneLiq_dWat(:), dRootZoneIce_dWat(:)
  real(rkind),intent(inout) :: dRootZoneLiq_dTk(:)
  real(rkind),intent(inout) :: dRootZoneIce_dTk(:)
  real(rkind),intent(inout) :: dInfilArea_dWat(:), dInfilArea_dTk(:)
#else
  associate(&
   ! input: model control
   mLayerVolFracLiq => in_surfaceFlux % mLayerVolFracLiq    , & ! volumetric liquid water content in each soil layer (-)
   mLayerDepth      => in_surfaceFlux % mLayerDepth         , & ! depth of each soil layer (m)
   ! input: soil parameters
   theta_sat        => in_surfaceFlux % theta_sat           , & ! soil porosity (-)
   qSurfScale       => in_surfaceFlux % qSurfScale          , & ! scaling factor in the surface runoff parameterization (-)
   ! input-output: surface runoff and infiltration flux (m s-1)
   scalarInfilArea  => io_surfaceFlux % scalarInfilArea        & ! fraction of area where water can infiltrate, may be frozen (-)
  &)
#endif
   ! define the infiltrating area and derivatives for the ignoring if frozen or not
   if (qSurfScale < qSurfScaleMax) then
     fracCap         = rootZoneLiq/(maxFracCap*availCapacity)                              ! fraction of available root zone filled with water
     fInfRaw         = 1._rkind - exp(-qSurfScale*(1._rkind - fracCap))                          ! infiltrating area -- allowed to violate solution constraints
     scalarInfilArea = min(0.5_rkind*(fInfRaw + sqrt(fInfRaw**2_i4b + scaleFactor)), 1._rkind)   ! infiltrating area -- constrained
     ! define the derivatives
     if(updateInfil)then
       if (0.5_rkind*(fInfRaw + sqrt(fInfRaw**2_i4b + scaleFactor))< 1._rkind) then
         dfracCap(:) = ( dRootZoneLiq_dWat(:)/maxFracCap + dRootZoneIce_dWat(:)*fracCap )/availCapacity
         dfInfRaw(:) = -qSurfScale*dfracCap(:) * exp(-qSurfScale*(1._rkind - fracCap))
         dInfilArea_dWat(:) = 0.5_rkind*dfInfRaw(:) * (1._rkind + fInfRaw/sqrt(fInfRaw**2_i4b + scaleFactor))
         dfracCap(:) = ( dRootZoneLiq_dTk(:)/maxFracCap + dRootZoneIce_dTk(:)*fracCap )/availCapacity
         dfInfRaw(:) = -qSurfScale*dfracCap(:) * exp(-qSurfScale*(1._rkind - fracCap))
         dInfilArea_dTk(:)  = 0.5_rkind*dfInfRaw(:) * (1._rkind + fInfRaw/sqrt(fInfRaw**2_i4b + scaleFactor))
       endif ! else derivatives are zero
     endif
   else
     scalarInfilArea = 1._rkind ! derivatives are zero
   end if
#ifndef _CUDA
  end associate
#endif
 end subroutine update_surfaceFlux_liquidFlux_computation_homegrown


HDATTR subroutine update_surfaceFlux_liquidFlux_computation_frozen_area &
#ifdef _CUDA
  (soilIceScale, soilIceCV, scalarFrozenArea, &
  rootZoneIce, alpha, xLimg)
  implicit none
#else
  ()
#endif
  ! **** Update operations for surfaceFlux: get impermeable area due to soil freezing ****
#ifdef _CUDA
  real(rkind),intent(in) :: soilIceScale, soilIceCV
  real(rkind),intent(inout) :: scalarFrozenArea
  ! local to surfaceFlux
  real(rkind),intent(inout) :: rootZoneIce, alpha, xLimg
#else
  associate(&
   ! input: soil parameters
   soilIceScale        => in_surfaceFlux % soilIceScale       , & ! soil ice scaling factor in Gamma distribution used to define frozen area (m)
   soilIceCV           => in_surfaceFlux % soilIceCV          , & ! soil ice CV in Gamma distribution used to define frozen area (-)
   ! output: frozen area
   scalarFrozenArea    => io_surfaceFlux % scalarFrozenArea     & ! fraction of area that is considered impermeable due to soil ice (-)
  &)
#endif
   ! define the impermeable area and derivatives due to frozen ground
   if (rootZoneIce > tiny(rootZoneIce)) then  ! (avoid divide by zero)
      alpha = 1._rkind/(soilIceCV**2_i4b)     ! shape parameter in the Gamma distribution
      xLimg = alpha*soilIceScale/rootZoneIce  ! upper limit of the integral
     !if we use this, we will have a derivative of scalarFrozenArea w.r.t. water and temperature in each layer (through mLayerVolFracIce)
     ! Should fix to deal with frozen area in the root zone, calculations may be expensive
     !scalarFrozenArea = 1._rkind - gammp(alpha,xLimg)      ! fraction of frozen area
     !if(updateInfil)then
     !  dFrozenArea_dWat(:) = -dgammp_dx(alpha,xLimg)*(-alpha*soilIceScale/rootZoneIce**2_i4b)*dRootZoneIce_dWat(:)
     !  dFrozenArea_dTk(:)  = -dgammp_dx(alpha,xLimg)*(-alpha*soilIceScale/rootZoneIce**2_i4b)*dRootZoneIce_dTk(:)
     !end if
     scalarFrozenArea = 0._rkind
   else
     scalarFrozenArea = 0._rkind
   end if
#ifndef _CUDA
  end associate
#endif
 end subroutine update_surfaceFlux_liquidFlux_computation_frozen_area


HDATTR subroutine update_surfaceFlux_liquidFlux_infiltration &
#ifdef _CUDA
  (ix_groundwatr, surfRun_SE, bc_lower, nSoil,&
 nRoots, ixIce, mLayerMatricHead, mLayerDepth, &
 scalarRainPlusMelt, &
 xMaxInfilRate, scalarInfilArea, scalarSoilControl, scalarFrozenArea, scalarSaturatedArea, scalarSurfaceInfiltration, &
 surfaceHydCond, &
 dq_dHydStateVec, dq_dNrgStateVec, &
 dxMaxInfilRate_dWat, dxMaxInfilRate_dTk, &
 dInfilArea_dWat, dInfilArea_dTk, &
 dFrozenArea_dWat, dFrozenArea_dTk, &
 dInfilRate_dWat, dInfilRate_dTk)
 implicit none
#else
  ()
#endif
  ! **** Update operations for surfaceFlux: final infiltration calculations ****
#ifdef _CUDA
  ! input: model control and state
  integer(i4b),intent(in) :: ix_groundwatr
  integer(i4b),intent(in) :: surfRun_SE ! index defining the saturation excess surface runoff method
  integer(i4b),intent(in) :: bc_lower
  integer(i4b),intent(in) :: nSoil
  integer(i4b),intent(in) :: nRoots
  integer(i4b),intent(in) :: ixIce
  real(rkind),intent(in) :: mLayerMatricHead(:)
  real(rkind),intent(in) :: mLayerDepth(:)
  ! input: flux at the upper boundary
  real(rkind),intent(in) :: scalarRainPlusMelt ! rain plus melt, used as input to the soil zone before computing surface runoff (m s-1)
   ! input-output: surface runoff and infiltration flux (m s-1)
   real(rkind),intent(inout) :: xMaxInfilRate      ! maximum infiltration rate (m s-1)
   real(rkind),intent(inout) :: scalarSoilControl  ! soil control on infiltration for derivative
   real(rkind),intent(inout) :: scalarFrozenArea   ! fraction of area that is considered impermeable due to soil ice (-)
   real(rkind),intent(inout) :: scalarInfilArea    ! fraction of unfrozen area where water can infiltrate (-)
   real(rkind),intent(inout) :: scalarSaturatedArea
   real(rkind),intent(inout) :: scalarSurfaceInfiltration
      ! input-output: hydraulic conductivity and diffusivity at the surface
   ! NOTE: intent(inout) because infiltration may only be computed for the first iteration
   real(rkind),intent(inout) :: surfaceHydCond ! hydraulic conductivity (m s-1)
   ! output: derivatives in surface infiltration w.r.t. ...
   real(rkind),intent(inout) :: dq_dHydStateVec(:), dq_dNrgStateVec(:)
   ! inout: local to surfaceFlux
   real(rkind),intent(inout) :: dxMaxInfilRate_dWat(:)
   real(rkind),intent(inout) :: dxMaxInfilRate_dTk(:)
   real(rkind),intent(inout) :: dInfilArea_dWat(:)
   real(rkind),intent(inout) :: dInfilArea_dTk(:)
   real(rkind),intent(inout) :: dFrozenArea_dTk(:)
   real(rkind),intent(inout) :: dFrozenArea_dWat(:)
   real(rkind),intent(inout) :: dInfilRate_dWat(:)
   real(rkind),intent(inout) :: dInfilRate_dTk(:)
#endif
  ! local variables
  real(rkind) :: scalarInfilArea_unfrozen ! infiltration area that is not frozen
  real(rkind) :: rootZoneDepth            ! depth of active root-zone layers used in saturation limiter (m)
  real(rkind) :: compHeadRootZone         ! mean positive pressure head over active layers (m)
  real(rkind) :: compLimiter              ! smooth limiter that closes infiltration area under strong compression (-)
  real(rkind) :: compLimiter_prev         ! pre-limiter infiltration area used for chain rule (-)
  real(rkind) :: compArg                  ! argument of logistic compression limiter (-)
  real(rkind) :: dCompLimiter_dHead       ! derivative of compression limiter w.r.t. mean positive head (m-1)
  real(rkind),parameter :: compHeadCutoff=1._rkind   ! positive head where compression closure begins (m)
  real(rkind),parameter :: compHeadWidth =0.02_rkind ! smoothing width for compression closure (m)
  real(rkind),parameter :: headSmooth =1.e-4_rkind   ! smoothing for max(psi,0) approximation (m)
#ifdef _CUDA
  real(rkind) :: posHead(1:nSoil)   ! smooth positive part of matric head (m)
  real(rkind) :: dPosHead_dPsi(1:nSoil) ! derivative of smooth positive head w.r.t. matric head (-)
  real(rkind) :: dCompHead_dWat(1:nSoil) ! derivative of mean positive head w.r.t. hyd state (m)
#else
  real(rkind) :: posHead(1:in_surfaceFlux % nSoil)   ! smooth positive part of matric head (m)
  real(rkind) :: dPosHead_dPsi(1:in_surfaceFlux % nSoil) ! derivative of smooth positive head w.r.t. matric head (-)
  real(rkind) :: dCompHead_dWat(1:in_surfaceFlux % nSoil) ! derivative of mean positive head w.r.t. hyd state (m)
#endif
  integer(i4b) :: ixTop, ixBot             ! top and bottom layer indices for the active root zone

  ! compute infiltration
#ifndef _CUDA
  associate(&
   ! input: model control and state
   ix_groundwatr     => in_surfaceFlux % ix_groundwatr,         & ! index defining the groundwater parameterization
   surfRun_SE        => in_surfaceFlux % surfRun_SE,            & ! index defining the saturation excess surface runoff method
   bc_lower          => in_surfaceFlux % bc_lower,              & ! index defining the lower boundary condition
   nSoil             => in_surfaceFlux % nSoil,                 & ! number of soil layers
   nRoots            => in_surfaceFlux % nRoots,                & ! number of layers that contain roots or take infiltration (-)
   ixIce             => in_surfaceFlux % ixIce,                 & ! index of lowest ice layer
   mLayerMatricHead  => in_surfaceFlux % mLayerMatricHead,      & ! matric head in each soil layer (m)
   mLayerVolFracLiq  => in_surfaceFlux % mLayerVolFracLiq,      & ! volumetric liquid water content in each soil layer (-)
   mLayerDepth       => in_surfaceFlux % mLayerDepth,           & ! depth of each soil layer (m)
   ! input: soil parameters
   theta_sat         => in_surfaceFlux % theta_sat,             & ! soil porosity (-)
   ! input: flux at the upper boundary
   scalarRainPlusMelt   => in_surfaceFlux % scalarRainPlusMelt, & ! rain plus melt, used as input to the soil zone before computing surface runoff (m s-1)
   ! input-output: surface runoff and infiltration flux (m s-1)
   xMaxInfilRate       => io_surfaceFlux % xMaxInfilRate,       & ! maximum infiltration rate (m s-1)
   scalarSoilControl   => io_surfaceFlux % scalarSoilControl,   & ! soil control on infiltration for derivative
   scalarFrozenArea    => io_surfaceFlux % scalarFrozenArea,    & ! fraction of area that is considered impermeable due to soil ice (-)
   scalarInfilArea     => io_surfaceFlux % scalarInfilArea,     & ! fraction of area where water can infiltrate, may be frozen (-)
   scalarSaturatedArea => io_surfaceFlux % scalarSaturatedArea, & ! saturated area fraction (-)
   scalarSurfaceInfiltration => io_surfaceFlux % scalarSurfaceInfiltration, & ! surface infiltration (m s-1)
   ! output: derivatives in surface infiltration w.r.t. ...
   dq_dHydStateVec => out_surfaceFlux % dq_dHydStateVec, & ! ... hydrology state in every soil layer (m s-1 or s-1)
   dq_dNrgStateVec => out_surfaceFlux % dq_dNrgStateVec, & ! ... energy state in every soil layer (m s-1 K-1)
   ! output: error control
   err     => out_surfaceFlux % err,    & ! error code
   message => out_surfaceFlux % message & ! error message
  &)
#endif

  ! check infiltration area and define saturated area
#ifndef _CUDA
   if (scalarInfilArea < 0._rkind) then; err=20; message=trim(message)//'infiltration area less than zero'; return_flag=.true.; return; end if
#endif

   ! Saturation-area limiters
   if(surfRun_SE==homegrown_SE)then ! infiltration area based on all layers
     ixTop = ixIce + 1
     ixBot = nRoots
   else ! if not homegrown_SE, infiltration area based on all layers
     ixTop = 1
     ixBot = nSoil
   end if

  ! Close infiltration under saturation for blocked lower boundaries
  rootZoneDepth = sum(mLayerDepth(ixTop:ixBot))
  if (ixTop <= ixBot .and. bc_lower/=freeDrainage) then
    ! drives infiltration area to zero once positive pressure becomes large
    posHead(:) = 0._rkind
    dPosHead_dPsi(:) = 0._rkind
    posHead(ixTop:ixBot) = 0.5_rkind*(mLayerMatricHead(ixTop:ixBot) + sqrt(mLayerMatricHead(ixTop:ixBot)**2_i4b + headSmooth**2_i4b)) ! smooth positive part of matric head (m)
    dPosHead_dPsi(ixTop:ixBot) = 0.5_rkind*(1._rkind + mLayerMatricHead(ixTop:ixBot)/sqrt(mLayerMatricHead(ixTop:ixBot)**2_i4b + headSmooth**2_i4b))

    ! compute derivatives of mean positive head w.r.t. water state variables
    dCompHead_dWat(:) = 0._rkind
    compHeadRootZone = sum(posHead(ixTop:ixBot)*mLayerDepth(ixTop:ixBot))/rootZoneDepth
    compArg = (compHeadRootZone - compHeadCutoff)/compHeadWidth
    compLimiter = 1._rkind/(1._rkind + exp(2._rkind*compArg))
    dCompLimiter_dHead = -(2._rkind/compHeadWidth)*compLimiter*(1._rkind - compLimiter)
    dCompHead_dWat(ixTop:ixBot) = (mLayerDepth(ixTop:ixBot)/rootZoneDepth) * dPosHead_dPsi(ixTop:ixBot)

    ! apply compression limiter to infiltration area and compute derivatives
    compLimiter_prev = scalarInfilArea
    scalarInfilArea = scalarInfilArea*compLimiter
    if(updateInfil)then
      dInfilArea_dWat(:) = dInfilArea_dWat(:)*compLimiter + compLimiter_prev*dCompLimiter_dHead*dCompHead_dWat(:)
      dInfilArea_dTk(:)  = dInfilArea_dTk(:)*compLimiter
    end if
   end if
   scalarSaturatedArea = 1._rkind - scalarInfilArea

   ! unfrozen infiltration area and infiltration (m s-1)
   scalarInfilArea_unfrozen=(1._rkind - scalarFrozenArea)*scalarInfilArea
   scalarSoilControl = 0._rkind
   scalarSurfaceInfiltration = scalarInfilArea_unfrozen * min(scalarRainPlusMelt,xMaxInfilRate)

   ! Compute total runoff derivatives, do w.r.t. infiltration only, scalarRainPlusMelt accounted for in computJacob* module
   if(updateInfil)then
     if (xMaxInfilRate > scalarRainPlusMelt) then
       scalarSoilControl = scalarInfilArea_unfrozen  ! derivative dependent on scalarRainPlusMelt (needed to compute scalarRainPlusMelt derivative inside computJacob*)
     elseif (xMaxInfilRate < scalarRainPlusMelt) then !dInfilRate_d dependent on layers not at surface
       dInfilRate_dWat(:) = dxMaxInfilRate_dWat(:)
       dInfilRate_dTk(:)  = dxMaxInfilRate_dTk(:)
     end if
     ! Do not need to break into IE and SE components since they are never used separately in the Jacobian assembly
     dq_dHydStateVec(:) = (1._rkind - scalarFrozenArea)&
                         * ( dInfilArea_dWat(:)*min(scalarRainPlusMelt,xMaxInfilRate) + scalarInfilArea*dInfilRate_dWat(:) )&
                         + (-dFrozenArea_dWat(:))*scalarInfilArea*min(scalarRainPlusMelt,xMaxInfilRate)
     ! energy state variable is temperature (transformed outside soilLiqFlux_module if needed)
     dq_dNrgStateVec(:) = (1._rkind - scalarFrozenArea)&
                         * ( dInfilArea_dTk(:) *min(scalarRainPlusMelt,xMaxInfilRate) + scalarInfilArea*dInfilRate_dTk(:)  )&
                         + (-dFrozenArea_dTk(:)) *scalarInfilArea*min(scalarRainPlusMelt,xMaxInfilRate)
   end if
#ifndef _CUDA
  end associate

  ! set surface hydraulic conductivity to missing (not used for flux condition)
  associate(&
   ! input-output: hydraulic conductivity at the surface
   ! NOTE: intent(inout) because infiltration may only be computed for the first iteration
   surfaceHydCond => io_surfaceFlux % surfaceHydCond   & ! hydraulic conductivity (m s-1)
  &)
#endif
   surfaceHydCond = realMissing
#ifndef _CUDA
  end associate
#endif

 end subroutine update_surfaceFlux_liquidFlux_infiltration

#ifndef _CUDA
 subroutine finalize_surfaceFlux
  ! **** Finalize operations for surfaceFlux ****
  ! final error check
  associate(&
   err     => out_surfaceFlux % err    , & ! error code
   message => out_surfaceFlux % message  & ! error message
  &)
   if(err/=0)then; message=trim(message)//'unanticipated error in surfaceFlux subroutine'; return_flag=.true.; return; end if
  end associate
 end subroutine finalize_surfaceFlux

end subroutine surfaceFlux
#endif

  ! ***************************************************************************************************************
  ! private subroutine iLayerFlux: compute the fluxes and derivatives at layer interfaces
  ! ***************************************************************************************************************
HDATTR subroutine iLayerFlux&
#ifdef _CUDA
  (nodeMatricHeadLiqTrial, &
  nodeHeight, &
  dPsiLiq_dTemp, dHydCond_dTemp, &
  nodeHydCondTrial, &
  dHydCond_dMatric, &
  iLayerHydCond, &
  iLayerLiqFluxSoil, &
  dq_dHydStateAbove, dq_dHydStateBelow, &
  dq_dNrgStateAbove, dq_dNrgStateBelow)
#else
  (in_iLayerFlux,out_iLayerFlux)
#endif
  ! ---------------------------------------------------------------------------------------------------------------------------
#ifdef _CUDA
  real(rkind),intent(in) :: nodeMatricHeadLiqTrial(:)
  real(rkind),intent(in) :: nodeHeight(:)
  real(rkind),intent(in) :: dPsiLiq_dTemp(:), dHydCond_dTemp(:)
  real(rkind),intent(in) :: nodeHydCondTrial(:)
  real(rkind),intent(in) :: dHydCond_dMatric(:)
  real(rkind),intent(inout) :: iLayerHydCond
  real(rkind),intent(inout) :: iLayerLiqFluxSoil
  real(rkind),intent(inout) :: dq_dHydStateAbove, dq_dHydStateBelow
  real(rkind),intent(inout) :: dq_dNrgStateAbove, dq_dNrgStateBelow
#else
  ! input: model control, state variables, coordinate variables, temperature derivatives, transmittance variables
  type(in_type_iLayerFlux),intent(in)   :: in_iLayerFlux   ! class object for input data
  ! output: transmittance variables and vertical flux at layer interface, derivatives, and error control
  type(out_type_iLayerFlux),intent(out) :: out_iLayerFlux  ! class object for output data
#endif
  ! ---------------------------------------------------------------------------------------------------------------------------
  ! local variables (named variables to provide index of 2-element vectors)
  integer(i4b),parameter           :: ixUpper=1            ! index of upper node in the 2-element vectors
  integer(i4b),parameter           :: ixLower=2            ! index of lower node in the 2-element vectors
  logical(lgt),parameter           :: useGeometric=.false. ! switch between the arithmetic and geometric mean
  ! local variables (Darcy flux)
  real(rkind)                      :: dPsi                 ! spatial difference in matric head (m)
  real(rkind)                      :: dz                   ! spatial difference in layer mid-points (m)
  real(rkind)                      :: cflux                ! capillary flux (m s-1)
  ! error control
  logical(lgt)                     :: return_flag          ! flag for return statements
  ! ---------------------------------------------------------------------------------------------------------------------------
#ifndef _CUDA
  call initialize_iLayerFlux
#endif

#ifdef _CUDA
  call update_iLayerFlux(nodeMatricHeadLiqTrial, &
    nodeHeight, &
    dPsiLiq_dTemp, dHydCond_dTemp, &
    nodeHydCondTrial, &
    dHydCond_dMatric, &
    iLayerHydCond, &
    iLayerLiqFluxSoil, &
    dq_dHydStateAbove, dq_dHydStateBelow, &
    dq_dNrgStateAbove, dq_dNrgStateBelow, &
    useGeometric, &
    ixLower, ixUpper, &
    dPsi, dz, cflux)
#else
  call update_iLayerFlux;   if (return_flag) return

  call finalize_iLayerFlux; if (return_flag) return
#endif

#ifndef _CUDA
contains

 subroutine initialize_iLayerFlux
  ! **** Initialize operations for iLayerFlux ****
  return_flag=.false. ! initialize return flag
  associate(&
   err     => out_iLayerFlux % err    , & ! error code
   message => out_iLayerFlux % message  & ! error message
  &)
   ! initialize error control
   err=0; message="iLayerFlux/" ! initialize error control
  end associate
 end subroutine initialize_iLayerFlux
#else
  end subroutine iLayerFlux
#endif

HDATTR subroutine update_iLayerFlux &
#ifdef _CUDA
  (nodeMatricHeadLiqTrial, &
  nodeHeight, &
  dPsiLiq_dTemp, dHydCond_dTemp, &
  nodeHydCondTrial, &
  dHydCond_dMatric, &
  iLayerHydCond, &
  iLayerLiqFluxSoil, &
  dq_dHydStateAbove, dq_dHydStateBelow, &
  dq_dNrgStateAbove, dq_dNrgStateBelow, &
  useGeometric, &
  ixLower, ixUpper, &
  dPsi, dz, cflux)
#else
  ()
#endif
  ! **** Update operations for iLayerFlux ****
#ifdef _CUDA
   ! input: state variables
   real(rkind),intent(in) :: nodeMatricHeadLiqTrial(:)  ! liquid matric head at the soil nodes (m)
   ! input: model coordinate variables
   real(rkind),intent(in) :: nodeHeight(:)  ! height at the mid-point of the lower layer (m)
      ! input: temperature derivatives
   real(rkind),intent(in) :: dPsiLiq_dTemp(:)     ! derivative in liquid water matric potential w.r.t. temperature (m K-1)
   real(rkind),intent(in) :: dHydCond_dTemp(:)    ! derivative in hydraulic conductivity w.r.t temperature (m s-1 K-1)
   ! input: transmittance
   real(rkind),intent(in) :: nodeHydCondTrial(:)  ! hydraulic conductivity at layer mid-points (m s-1)
   ! input: transmittance derivatives
   real(rkind),intent(in) :: dHydCond_dMatric(:) ! derivative in hydraulic conductivity w.r.t matric head (m s-1)
   ! output: tranmsmittance at the layer interface (scalars)
   real(rkind),intent(inout) :: iLayerHydCond  ! hydraulic conductivity at the interface between layers (m s-1)
   ! output: vertical flux at the layer interface (scalars)
   real(rkind),intent(inout) :: iLayerLiqFluxSoil  ! vertical flux of liquid water at the layer interface (m s-1)
   ! output: derivatives in fluxes w.r.t. ...  
   real(rkind),intent(inout) :: dq_dHydStateAbove ! ... matric head or volumetric liquid water in the layer above (m s-1 or s-1)
   real(rkind),intent(inout) :: dq_dHydStateBelow ! ... matric head or volumetric liquid water in the layer below (m s-1 or s-1)
   ! output: derivatives in fluxes w.r.t. energy state variables -- now just temperature -- in the layer above and layer below (m s-1 K-1)
   real(rkind),intent(inout) :: dq_dNrgStateAbove ! derivatives in the flux w.r.t. temperature in the layer above (m s-1 K-1)
   real(rkind),intent(inout) :: dq_dNrgStateBelow ! derivatives in the flux w.r.t. temperature in the layer below (m s-1 K-1)
   ! inout: local to iLayerFlux
   logical(lgt),intent(in) :: useGeometric
   integer(i4b),intent(in) :: ixLower, ixUpper
   real(rkind),intent(inout)                      :: dPsi                 ! spatial difference in matric head (m)
   real(rkind),intent(inout)                      :: dz                   ! spatial difference in layer mid-points (m)
   real(rkind),intent(inout)                      :: cflux                ! capillary flux (m s-1)
#endif
  ! ** compute the fluxes
#ifdef _CUDA
  call update_iLayerFlux_fluxes(nodeMatricHeadLiqTrial, &
  nodeHeight, &
  nodeHydCondTrial, &
  iLayerHydCond, &
  iLayerLiqFluxSoil, &
  useGeometric, &
  ixLower, ixUpper, &
  dPsi, dz, cflux)
#else
  call update_iLayerFlux_fluxes; if (return_flag) return
#endif

  ! ** compute the derivatives
#ifdef _CUDA
  call update_iLayerFlux_derivatives(dPsiLiq_dTemp, dHydCond_dTemp, &
  nodeHydCondTrial, &
  dHydCond_dMatric, &
  iLayerHydCond, &
  dq_dHydStateAbove, dq_dHydStateBelow, &
  dq_dNrgStateAbove, dq_dNrgStateBelow, &
  useGeometric, &
  ixLower, ixUpper, &
  dPsi, dz)
#else
  call update_iLayerFlux_derivatives; if (return_flag) return
#endif

 end subroutine update_iLayerFlux


 HDATTR subroutine update_iLayerFlux_fluxes &
#ifdef _CUDA
  (nodeMatricHeadLiqTrial, &
  nodeHeight, &
  nodeHydCondTrial, &
  iLayerHydCond, &
  iLayerLiqFluxSoil, &
  useGeometric, &
  ixLower, ixUpper, &
  dPsi, dz, cflux)
#else
  ()
#endif
  ! **** Update operations for iLayerFlux: compute fluxes ****
#ifdef _CUDA
   ! input: state variables
   real(rkind),intent(in) :: nodeMatricHeadLiqTrial(:)  ! liquid matric head at the soil nodes (m)
   ! input: model coordinate variables
   real(rkind),intent(in) :: nodeHeight(:)  ! height at the mid-point of the lower layer (m)
   ! input: transmittance
   real(rkind),intent(in) :: nodeHydCondTrial(:)  ! hydraulic conductivity at layer mid-points (m s-1)
   ! output: tranmsmittance at the layer interface (scalars)
   real(rkind),intent(inout) :: iLayerHydCond  ! hydraulic conductivity at the interface between layers (m s-1)
   ! output: vertical flux at the layer interface (scalars)
   real(rkind),intent(inout) :: iLayerLiqFluxSoil  ! vertical flux of liquid water at the layer interface (m s-1)
   ! inout: local to iLayerFlux
   logical(lgt),intent(in) :: useGeometric
   integer(i4b),intent(in) :: ixLower, ixUpper
   real(rkind),intent(inout)                      :: dPsi                 ! spatial difference in matric head (m)
  !  real(rkind),intent(inout)                      :: dLiq                 ! spatial difference in volumetric liquid water (-)
   real(rkind),intent(inout)                      :: dz                   ! spatial difference in layer mid-points (m)
   real(rkind),intent(inout)                      :: cflux                ! capillary flux (m s-1)
#else
  associate(&
   ! input: state variables
   nodeMatricHeadLiqTrial => in_iLayerFlux % nodeMatricHeadLiqTrial, & ! liquid matric head at the soil nodes (m)
   ! input: model coordinate variables
   nodeHeight => in_iLayerFlux % nodeHeight, & ! height at the mid-point of the lower layer (m)
   ! input: transmittance
   nodeHydCondTrial => in_iLayerFlux % nodeHydCondTrial, & ! hydraulic conductivity at layer mid-points (m s-1)
   ! output: tranmsmittance at the layer interface (scalars)
   iLayerHydCond => out_iLayerFlux % iLayerHydCond, & ! hydraulic conductivity at the interface between layers (m s-1)
   ! output: vertical flux at the layer interface (scalars)
   iLayerLiqFluxSoil => out_iLayerFlux % iLayerLiqFluxSoil, & ! vertical flux of liquid water at the layer interface (m s-1)
   ! output: error control
   err     => out_iLayerFlux % err    , & ! error code
   message => out_iLayerFlux % message  & ! error message
  &)
#endif
   ! compute the vertical flux of liquid water
   ! compute the hydraulic conductivity at the interface
   if (useGeometric) then
     iLayerHydCond   = sqrt(nodeHydCondTrial(ixLower)   * nodeHydCondTrial(ixUpper))
   else
     iLayerHydCond   = (nodeHydCondTrial(ixLower)   + nodeHydCondTrial(ixUpper))*0.5_rkind
   end if
   
   dz = nodeHeight(ixLower) - nodeHeight(ixUpper)
   dPsi          = nodeMatricHeadLiqTrial(ixLower) - nodeMatricHeadLiqTrial(ixUpper)
   cflux         = -iLayerHydCond * dPsi/dz
   ! compute the total flux (add gravity flux, positive downwards)
   iLayerLiqFluxSoil = cflux + iLayerHydCond

#ifndef _CUDA
  end associate
#endif
 end subroutine update_iLayerFlux_fluxes

 HDATTR subroutine update_iLayerFlux_derivatives &
#ifdef _CUDA
  (dPsiLiq_dTemp, dHydCond_dTemp, &
  nodeHydCondTrial, &
  dHydCond_dMatric, &
  iLayerHydCond, &
  dq_dHydStateAbove, dq_dHydStateBelow, &
  dq_dNrgStateAbove, dq_dNrgStateBelow, &
  useGeometric, &
  ixLower, ixUpper, &
  dPsi, dz)
#else
  ()
#endif
  ! **** Update operations for iLayerFlux: compute derivatives ****
#ifdef _CUDA
   ! input: temperature derivatives
   real(rkind),intent(in) :: dPsiLiq_dTemp(:)     ! derivative in liquid water matric potential w.r.t. temperature (m K-1)
   real(rkind),intent(in) :: dHydCond_dTemp(:)    ! derivative in hydraulic conductivity w.r.t temperature (m s-1 K-1)
   ! input: transmittance
   real(rkind),intent(in) :: nodeHydCondTrial(:)  ! hydraulic conductivity at layer mid-points (m s-1)
   ! input: transmittance derivatives
   real(rkind),intent(in) :: dHydCond_dMatric(:) ! derivative in hydraulic conductivity w.r.t matric head (m s-1)
   ! output: tranmsmittance at the layer interface (scalars)
   real(rkind),intent(inout) :: iLayerHydCond ! hydraulic conductivity at the interface between layers (m s-1)
   ! output: derivatives in fluxes w.r.t. ...  
   real(rkind),intent(inout) :: dq_dHydStateAbove ! ... matric head or volumetric liquid water in the layer above (m s-1 or s-1)
   real(rkind),intent(inout) :: dq_dHydStateBelow ! ... matric head or volumetric liquid water in the layer below (m s-1 or s-1)
   ! output: derivatives in fluxes w.r.t. energy state variables -- now just temperature -- in the layer above and layer below (m s-1 K-1)
   real(rkind),intent(inout) :: dq_dNrgStateAbove ! derivatives in the flux w.r.t. temperature in the layer above (m s-1 K-1)
   real(rkind),intent(inout) :: dq_dNrgStateBelow ! derivatives in the flux w.r.t. temperature in the layer below (m s-1 K-1)
   ! inout: local to iLayerFlux
   logical(lgt),intent(in) :: useGeometric
   integer(i4b),intent(in) :: ixLower, ixUpper
   real(rkind),intent(inout)                      :: dPsi                 ! spatial difference in matric head (m)
   real(rkind),intent(inout)                      :: dz                   ! spatial difference in layer mid-points (m)

#endif
  ! * local variables (derivative in Darcy's flux) *
  ! deriviatives at the layer interface
  real(rkind) :: dHydCondIface_dMatricAbove  ! hydraulic conductivity w.r.t. matric head in layer above
  real(rkind) :: dHydCondIface_dMatricBelow  ! hydraulic conductivity w.r.t. matric head in layer below
#ifndef _CUDA
  associate(&
   ! input: temperature derivatives
   dPsiLiq_dTemp   => in_iLayerFlux % dPsiLiq_dTemp , & ! derivative in liquid water matric potential w.r.t. temperature (m K-1)
   dHydCond_dTemp  => in_iLayerFlux % dHydCond_dTemp, & ! derivative in hydraulic conductivity w.r.t temperature (m s-1 K-1)
   ! input: transmittance
   nodeHydCondTrial => in_iLayerFlux % nodeHydCondTrial, & ! hydraulic conductivity at layer mid-points (m s-1)
   ! input: transmittance derivatives
   dHydCond_dMatric => in_iLayerFlux % dHydCond_dMatric, & ! derivative in hydraulic conductivity w.r.t matric head (m s-1)
   ! output: tranmsmittance at the layer interface (scalars)
   iLayerHydCond => out_iLayerFlux % iLayerHydCond, & ! hydraulic conductivity at the interface between layers (m s-1)
   ! output: derivatives in fluxes w.r.t. ...  
   dq_dHydStateAbove => out_iLayerFlux % dq_dHydStateAbove, & ! ... matric head or volumetric liquid water in the layer above (m s-1 or s-1)
   dq_dHydStateBelow => out_iLayerFlux % dq_dHydStateBelow, & ! ... matric head or volumetric liquid water in the layer below (m s-1 or s-1)
   ! output: derivatives in fluxes w.r.t. energy state variables -- now just temperature -- in the layer above and layer below (m s-1 K-1)
   dq_dNrgStateAbove => out_iLayerFlux % dq_dNrgStateAbove, & ! derivatives in the flux w.r.t. temperature in the layer above (m s-1 K-1)
   dq_dNrgStateBelow => out_iLayerFlux % dq_dNrgStateBelow, & ! derivatives in the flux w.r.t. temperature in the layer below (m s-1 K-1)
   ! output: error control
   err     => out_iLayerFlux % err    , & ! error code
   message => out_iLayerFlux % message  & ! error message
  &)
#endif
   ! derivatives in hydraulic conductivity
   if (useGeometric) then
     dHydCondIface_dMatricAbove = dHydCond_dMatric(ixUpper)*nodeHydCondTrial(ixLower) * 0.5_rkind/max(iLayerHydCond,verySmaller)
     dHydCondIface_dMatricBelow = dHydCond_dMatric(ixLower)*nodeHydCondTrial(ixUpper) * 0.5_rkind/max(iLayerHydCond,verySmaller)
   else
     dHydCondIface_dMatricAbove = dHydCond_dMatric(ixUpper)/2._rkind
     dHydCondIface_dMatricBelow = dHydCond_dMatric(ixLower)/2._rkind
   end if
   dq_dHydStateAbove = -dHydCondIface_dMatricAbove*dPsi/dz + iLayerHydCond/dz + dHydCondIface_dMatricAbove
   dq_dHydStateBelow = -dHydCondIface_dMatricBelow*dPsi/dz - iLayerHydCond/dz + dHydCondIface_dMatricBelow
   dq_dNrgStateAbove = -(dHydCond_dTemp(ixUpper)/2._rkind)*dPsi/dz + iLayerHydCond*dPsiLiq_dTemp(ixUpper)/dz + dHydCond_dTemp(ixUpper)/2._rkind
   dq_dNrgStateBelow = -(dHydCond_dTemp(ixLower)/2._rkind)*dPsi/dz - iLayerHydCond*dPsiLiq_dTemp(ixLower)/dz + dHydCond_dTemp(ixLower)/2._rkind
#ifndef _CUDA
  end associate
#endif
 end subroutine update_iLayerFlux_derivatives

#ifndef _CUDA
 subroutine finalize_iLayerFlux
  ! **** Finalize operations for iLayerFlux ****
  associate(&
   err     => out_iLayerFlux % err    , & ! error code
   message => out_iLayerFlux % message  & ! error message
  &)
   ! final error check
   if(err/=0)then; message=trim(message)//'unanticipated error in iLayerFlux'; return_flag=.true.; return; end if
  end associate
 end subroutine finalize_iLayerFlux
 
end subroutine iLayerFlux
#endif

! ***************************************************************************************************************
! private subroutine qDrainFlux: compute the drainage flux from the bottom of the soil profile and its derivative
! ***************************************************************************************************************
HDATTR subroutine qDrainFlux(&
#ifdef _CUDA
nGRU,nSoil,bc_lower,iLayerHydCond, &
  iceImpedeFac,dHydCond_dTemp,dHydCond_dMatric,mLayerMatricHeadLiqTrial,nSnow,&
  kAnisotropic,vGn_alpha,vGn_n,vGn_m,zScale_TOPMODEL,lowerBoundHead,&
  mLayerHydCond,iLayerLiqFluxSoil,iLayerSatHydCond,&
  mLayerHeight,mLayerDepth,&
  dq_dHydStateAbove,dq_dNrgStateAbove,dPsiLiq_dTemp)
  use initialize_device,only:get_iGRU
#else
  in_qDrainFlux,out_qDrainFlux)
#endif
  USE soil_utils_module,only:hydCond_psi ! compute hydraulic conductivity as a function of matric head (m s-1)
  ! compute infiltraton at the surface and its derivative w.r.t. mass in the upper soil layer
  implicit none
  ! -----------------------------------------------------------------------------------------------------------------------------
  ! input: model control, variables, boundary conditions, transmittance variables, and soil parameters
  ! output: hydraulic conductivity and diffusivity, drainage fluxes and derivatives, and error control
#ifdef _CUDA
  integer(i4b) :: nSoil,nGRU
  integer(i4b) :: bc_lower
  integer(i4b) :: nSnow(:)
  real(rkind) :: iLayerHydCond(0:,:)
  real(rkind) :: iceImpedeFac(:,:), dHydCond_dTemp(:,:),dHydCond_dMatric(:,:)
  real(rkind) :: mLayerMatricHeadLiqTrial(:,:)
  real(rkind) :: kAnisotropic(:),vGn_alpha(:,:),vGn_n(:,:),vGn_m(:,:),zScale_TOPMODEL(:),lowerBoundHead(:)
  real(rkind) :: mLayerHydCond(:,:),iLayerLiqFluxSoil(0:,:),iLayerSatHydCond(0:,:)
  real(rkind) :: mLayerHeight(0:,:),mLayerDepth(:,:)
  real(rkind) :: dq_dHydStateAbove(0:,:),dq_dNrgStateAbove(0:,:),dPsiLiq_dTemp(:,:)
#else
  ! input: model control, variables, boundary conditions, transmittance variables, and soil parameters
  type(in_type_qDrainFlux) ,intent(in)  :: in_qDrainFlux      ! object for qDrainFlux input data
  ! output: hydraulic conductivity and diffusivity, drainage fluxes and derivatives, and error control
  type(out_type_qDrainFlux),intent(out) :: out_qDrainFlux     ! object for qDrainFlux output data
  ! -----------------------------------------------------------------------------------------------------------------------------
  ! local variables
  real(rkind)                      :: zWater                  ! effective water table depth (m)
  real(rkind)                      :: nodePsi                 ! matric head in the lowest unsaturated node (m)
  real(rkind)                      :: cflux                   ! capillary flux (m s-1)
#endif
  ! error control
  logical(lgt)                     :: return_flag             ! flag for return statements
  ! -----------------------------------------------------------------------------------------------------------------------------
#ifdef _CUDA
  integer(i4b) :: iGRU
  iGRU = get_iGRU()

  if (iGRU .gt. nGRU) return
#endif

#ifndef _CUDA
   call initialize_qDrainFlux
#else
  return_flag=.false. ! initialize return flag
#endif

#ifdef _CUDA
   call update_qDrainFlux(bc_lower,mLayerMatricHeadLiqTrial(nSoil,iGRU),mLayerDepth(nSnow(iGRU)+nSoil,iGRU),lowerBoundHead(iGRU),&
  iLayerSatHydCond(nSoil,iGRU),iceImpedeFac(nSoil,iGRU),dHydCond_dTemp(nSoil,iGRU),&
  vGn_alpha(nSoil,iGRU),vGn_n(nSoil,iGRU),vGn_m(nSoil,iGRU),&
  iLayerHydCond(nSoil,iGRU),iLayerLiqFluxSoil(nSoil,iGRU),dq_dHydStateAbove(nSoil,iGRU),dq_dNrgStateAbove(nSoil,iGRU),mLayerHeight(nSnow(iGRU)+nSoil,iGRU),&
  dPsiLiq_dTemp(nSoil,iGRU),iLayerSatHydCond(0,iGRU),&
  kAnisotropic(iGRU),zScale_TOPMODEL(iGRU),&
  mLayerHydCond(nSoil,iGRU),dHydCond_dMatric(nSoil,iGRU));   if (return_flag) return
#else
   call update_qDrainFlux;   if (return_flag) return
#endif

#ifndef _CUDA
  call finalize_qDrainFlux; if (return_flag) return
#endif

#ifdef _CUDA
end subroutine qDrainFlux
#endif
#ifndef _CUDA
contains

 subroutine initialize_qDrainFlux
  ! ** Initialize operations for qDrainFlux **
  return_flag=.false. ! initialize return flag
  associate(&
   ! output: error control
   err     => out_qDrainFlux % err    , & ! error code
   message => out_qDrainFlux % message  & ! error message
  &)
   ! initialize error control
   err=0; message="qDrainFlux/"
  end associate
 end subroutine initialize_qDrainFlux
#endif

HDATTR subroutine update_qDrainFlux &
#ifdef _CUDA
  (bc_lower,nodeMatricHeadLiq,nodeDepth,lowerBoundHead,&
  bottomSatHydCond,iceImpedeFac,dHydCond_dTemp,&
  vGn_alpha,vGn_n,vGn_m,&
  bottomHydCond,scalarDrainage,dq_dHydStateUnsat,dq_dNrgStateUnsat,nodeHeight,&
  node_dPsiLiq_dTemp,surfaceSatHydCond,&
  kAnisotropic,zScale_TOPMODEL,&
  nodeHydCond,dHydCond_dMatric)
#else
  ()
#endif
  ! ** Update operations for qDrainFlux **
#ifdef _CUDA
  ! input: model control
  integer(i4b),intent(in) :: bc_lower
   ! input: state and diagnostic variables
   real(rkind),intent(in) :: nodeMatricHeadLiq 
   ! input: model coordinate variables
   real(rkind),intent(in) :: nodeDepth
   real(rkind),intent(in) :: nodeHeight                ! height of the lowest unsaturated soil node (m)
   ! input: diriclet boundary conditions
   real(rkind),intent(in) :: lowerBoundHead  
   ! input: transmittance
   real(rkind),intent(in) :: bottomSatHydCond  
  real(rkind),intent(in) :: surfaceSatHydCond  ! saturated hydraulic conductivity at the surface (m s-1)
   real(rkind),intent(in) :: iceImpedeFac      
   ! input: transmittance derivatives
   real(rkind),intent(in) ::  dHydCond_dTemp
   ! input: derivative in soil water characteristic
  real(rkind),intent(in) :: node_dPsiLiq_dTemp    ! derivative in liquid water matric potential w.r.t. temperature (m K-1)
   ! input: soil parameters
   real(rkind),intent(in) :: vGn_alpha
   real(rkind),intent(in) :: vGn_n
   real(rkind),intent(in) :: vGn_m
  real(rkind),intent(in) :: kAnisotropic           ! anisotropy factor for lateral hydraulic conductivity (-)
  real(rkind),intent(in) :: zScale_TOPMODEL        ! scale factor for TOPMODEL-ish baseflow parameterization (m)
   ! output: hydraulic conductivity at the bottom of the unsaturated zone
   real(rkind),intent(inout) :: bottomHydCond
   ! output: drainage flux from the bottom of the soil profile
   real(rkind),intent(inout) :: scalarDrainage
   ! output: derivatives in drainage flux w.r.t. ...
   real(rkind),intent(inout) :: dq_dHydStateUnsat
   real(rkind),intent(inout) :: dq_dNrgStateUnsat
    ! real(rkind)                      :: zWater                  ! effective water table depth (m)
  ! real(rkind)                      :: nodePsi                 ! matric head in the lowest unsaturated node (m)
  real(rkind),intent(inout) :: nodeHydCond,dHydCond_dMatric

#else
  associate(&
   ! input: model control
   bc_lower      => in_qDrainFlux % bc_lower, & ! index defining the type of boundary conditions
   ! output: error control
   err     => out_qDrainFlux % err    , &       ! error code
   message => out_qDrainFlux % message  &       ! error message
  &)
#endif

   ! determine lower boundary condition
   select case(bc_lower)
     case(prescribedHead) ! specified matric head value
#ifdef _CUDA
       call update_qDrainFlux_prescribedHead(nodeMatricHeadLiq,nodeDepth,lowerBoundHead,&
        bottomSatHydCond,iceImpedeFac,dHydCond_dTemp,&
        vGn_alpha,vGn_n,vGn_m,&
        bottomHydCond,scalarDrainage,dq_dHydStateUnsat,dq_dNrgStateUnsat)
#else
       call update_qDrainFlux_prescribedHead; if (return_flag) return
#endif
     case(funcBottomHead) ! specified matric head function
#ifdef _CUDA
       call update_qDrainFlux_funcBottomHead(&
         nodeMatricHeadLiq,nodeHeight,node_dPsiLiq_dTemp,surfaceSatHydCond,&
         kAnisotropic,zScale_TOPMODEL,&
         scalarDrainage,dq_dHydStateUnsat,dq_dNrgStateUnsat)
#else
       call update_qDrainFlux_funcBottomHead; if (return_flag) return
#endif
     case(freeDrainage)   ! free drainage 
#ifdef _CUDA
       call update_qDrainFlux_freeDrainage(nodeHydCond,dHydCond_dMatric,dHydCond_dTemp,&
        kAnisotropic,scalarDrainage,dq_dHydStateUnsat,dq_dNrgStateUnsat)
#else
       call update_qDrainFlux_freeDrainage;   if (return_flag) return
#endif
     case(zeroFlux)       ! zero flux
#ifdef _CUDA
       call update_qDrainFlux_zeroFlux(scalarDrainage,dq_dHydStateUnsat,dq_dNrgStateUnsat)
#else
       call update_qDrainFlux_zeroFlux;       if (return_flag) return
#endif
#ifndef _CUDA
     case default; err=20; message=trim(message)//'unknown lower boundary condition for soil hydrology'; return_flag=.true.; return
#endif
   end select 

#ifndef _CUDA
  end associate
#endif
 end subroutine update_qDrainFlux

HDATTR subroutine update_qDrainFlux_prescribedHead &
#ifdef _CUDA
  (nodeMatricHeadLiq, nodeDepth,lowerBoundHead,bottomSatHydCond,iceImpedeFac,&
  dHydCond_dTemp,vGn_alpha,vGn_n,vGn_m,&
  bottomHydCond,scalarDrainage,dq_dHydStateUnsat,dq_dNrgStateUnsat)
#else
  ()
#endif
  ! ** Update operations for qDrainFlux: prescribed pressure head value at bottom boundary **
#ifdef _CUDA
  USE soil_utils_module,only:hydCond_psi          ! compute hydraulic conductivity as a function of matric head

   ! input: state and diagnostic variables
   real(rkind),intent(in) :: nodeMatricHeadLiq 
   ! input: model coordinate variables
   real(rkind),intent(in) :: nodeDepth
   ! input: diriclet boundary conditions
   real(rkind),intent(in) :: lowerBoundHead  
   ! input: transmittance
   real(rkind),intent(in) :: bottomSatHydCond  
   real(rkind),intent(in) :: iceImpedeFac      
   ! input: transmittance derivatives
   real(rkind),intent(in) ::  dHydCond_dTemp
   ! input: soil parameters
   real(rkind),intent(in) :: vGn_alpha
   real(rkind),intent(in) :: vGn_n
   real(rkind),intent(in) :: vGn_m
   ! output: hydraulic conductivity at the bottom of the unsaturated zone
   real(rkind),intent(inout) :: bottomHydCond
   ! output: drainage flux from the bottom of the soil profile
   real(rkind),intent(inout) :: scalarDrainage
   ! output: derivatives in drainage flux w.r.t. ...
   real(rkind),intent(inout) :: dq_dHydStateUnsat
   real(rkind),intent(inout) :: dq_dNrgStateUnsat
  real(rkind)                      :: cflux                   ! capillary flux (m s-1)
#else
  associate(&
   ! input: state and diagnostic variables
   nodeMatricHeadLiq => in_qDrainFlux % nodeMatricHeadLiq, &  ! liquid matric head in the lowest unsaturated node (m)
   ! input: model coordinate variables
   nodeDepth  => in_qDrainFlux % nodeDepth , &                ! depth of the lowest unsaturated soil layer (m)
   ! input: diriclet boundary conditions
   lowerBoundHead  => in_qDrainFlux % lowerBoundHead , &      ! lower boundary condition for matric head (m)
   ! input: transmittance
   bottomSatHydCond  => in_qDrainFlux % bottomSatHydCond , &  ! saturated hydraulic conductivity at the bottom of the unsaturated zone (m s-1)
   iceImpedeFac      => in_qDrainFlux % iceImpedeFac     , &  ! ice impedence factor in the upper-most soil layer (-)
   ! input: transmittance derivatives
   dHydCond_dTemp   => in_qDrainFlux % dHydCond_dTemp  , &    ! derivative in hydraulic conductivity w.r.t temperature (m s-1 K-1)
   ! input: soil parameters
   vGn_alpha       => in_qDrainFlux % vGn_alpha      , &      ! van Genuchten "alpha" parameter (m-1)
   vGn_n           => in_qDrainFlux % vGn_n          , &      ! van Genuchten "n" parameter (-)
   vGn_m           => in_qDrainFlux % vGn_m          , &      ! van Genuchten "m" parameter (-)
   ! output: hydraulic conductivity at the bottom of the unsaturated zone
   bottomHydCond => out_qDrainFlux % bottomHydCond, &         ! hydraulic conductivity at the bottom of the unsaturated zone (m s-1)
   ! output: drainage flux from the bottom of the soil profile
   scalarDrainage => out_qDrainFlux % scalarDrainage, &       ! drainage flux from the bottom of the soil profile (m s-1)
   ! output: derivatives in drainage flux w.r.t. ...
   dq_dHydStateUnsat => out_qDrainFlux % dq_dHydStateUnsat, & ! ... state variable in lowest unsaturated node (m s-1 or s-1)
   dq_dNrgStateUnsat => out_qDrainFlux % dq_dNrgStateUnsat, & ! ... energy state variable in lowest unsaturated node (m s-1 K-1)
   ! output: error control
   err     => out_qDrainFlux % err    , &                     ! error code
   message => out_qDrainFlux % message  &                     ! error message
  &)
#endif
   ! compute flux
   bottomHydCond = hydCond_psi(lowerBoundHead,bottomSatHydCond,vGn_alpha,vGn_n,vGn_m) * iceImpedeFac
   cflux = -bottomHydCond*(lowerBoundHead  - nodeMatricHeadLiq) / (nodeDepth*0.5_rkind)
   scalarDrainage = cflux + bottomHydCond

   dq_dHydStateUnsat = bottomHydCond/(nodeDepth/2._rkind)
   ! energy derivatives
   dq_dNrgStateUnsat = -(dHydCond_dTemp/2._rkind)*(lowerBoundHead  - nodeMatricHeadLiq)/(nodeDepth*0.5_rkind)&
                     & + dHydCond_dTemp/2._rkind
#ifndef _CUDA 
  end associate
#endif
 end subroutine update_qDrainFlux_prescribedHead

HDATTR subroutine update_qDrainFlux_funcBottomHead &
#ifdef _CUDA
  (nodeMatricHeadLiq,nodeHeight,node_dPsiLiq_dTemp,surfaceSatHydCond,&
  kAnisotropic,zScale_TOPMODEL,&
  scalarDrainage,dq_dHydStateUnsat,dq_dNrgStateUnsat)
#else
  ()
#endif
  ! ** Update operations for qDrainFlux: prescribed pressure head function at bottom boundary **
#ifdef _CUDA
   ! input: state and diagnostic variables
  real(rkind),intent(in) :: nodeMatricHeadLiq   ! liquid matric head in the lowest unsaturated node (m)
   ! input: model coordinate variables
  real(rkind),intent(in) :: nodeHeight                ! height of the lowest unsaturated soil node (m)
   ! input: derivative in soil water characteristic
  real(rkind),intent(in) :: node_dPsiLiq_dTemp    ! derivative in liquid water matric potential w.r.t. temperature (m K-1)
   ! input: transmittance
  real(rkind),intent(in) :: surfaceSatHydCond  ! saturated hydraulic conductivity at the surface (m s-1)
  real(rkind),intent(in) :: kAnisotropic           ! anisotropy factor for lateral hydraulic conductivity (-)
  real(rkind),intent(in) :: zScale_TOPMODEL        ! scale factor for TOPMODEL-ish baseflow parameterization (m)
   ! output: drainage flux from the bottom of the soil profile
  real(rkind),intent(inout) :: scalarDrainage       ! drainage flux from the bottom of the soil profile (m s-1)
   ! output: derivatives in drainage flux w.r.t. ...
  real(rkind),intent(inout) :: dq_dHydStateUnsat  ! ... state variable in lowest unsaturated node (m s-1 or s-1)
  real(rkind),intent(inout) :: dq_dNrgStateUnsat  ! ... energy state variable in lowest unsaturated node (m s-1 K-1)
  real(rkind) :: zWater
#else
  associate(&
   ! input: state and diagnostic variables
   nodeMatricHeadLiq => in_qDrainFlux % nodeMatricHeadLiq, &  ! liquid matric head in the lowest unsaturated node (m)
   ! input: model coordinate variables
   nodeHeight => in_qDrainFlux % nodeHeight, &                ! height of the lowest unsaturated soil node (m)
   ! input: derivative in soil water characteristic
   node_dPsiLiq_dTemp  => in_qDrainFlux % node_dPsiLiq_dTemp , &  ! derivative in liquid water matric potential w.r.t. temperature (m K-1)
   ! input: transmittance
   surfaceSatHydCond => in_qDrainFlux % surfaceSatHydCond, &  ! saturated hydraulic conductivity at the surface (m s-1)
   ! input: soil parameters
   kAnisotropic    => in_qDrainFlux % kAnisotropic   , &      ! anisotropy factor for lateral hydraulic conductivity (-)
   zScale_TOPMODEL => in_qDrainFlux % zScale_TOPMODEL, &      ! scale factor for TOPMODEL-ish baseflow parameterization (m)
   ! output: drainage flux from the bottom of the soil profile
   scalarDrainage => out_qDrainFlux % scalarDrainage, &       ! drainage flux from the bottom of the soil profile (m s-1)
   ! output: derivatives in drainage flux w.r.t. ...
   dq_dHydStateUnsat => out_qDrainFlux % dq_dHydStateUnsat, & ! ... state variable in lowest unsaturated node (m s-1 or s-1)
   dq_dNrgStateUnsat => out_qDrainFlux % dq_dNrgStateUnsat, & ! ... energy state variable in lowest unsaturated node (m s-1 K-1)
   ! output: error control
   err     => out_qDrainFlux % err    , &                     ! error code
   message => out_qDrainFlux % message  &                     ! error message
  &)
#endif
   zWater = nodeHeight - nodeMatricHeadLiq
   scalarDrainage = kAnisotropic*surfaceSatHydCond * exp(-zWater/zScale_TOPMODEL)

   dq_dHydStateUnsat = kAnisotropic*surfaceSatHydCond * exp(-zWater/zScale_TOPMODEL)/zScale_TOPMODEL
   ! energy derivatives
   dq_dNrgStateUnsat = kAnisotropic*surfaceSatHydCond * exp(-zWater/zScale_TOPMODEL)*node_dPsiLiq_dTemp/zScale_TOPMODEL
#ifndef _CUDA
  end associate
#endif
 end subroutine update_qDrainFlux_funcBottomHead


HDATTR subroutine update_qDrainFlux_freeDrainage &
#ifdef _CUDA
  (nodeHydCond, dHydCond_dMatric, dHydCond_dTemp, &
  kAnisotropic, scalarDrainage, dq_dHydStateUnsat, dq_dNrgStateUnsat)
#else
  ()
#endif
  ! ** Update operations for qDrainFlux: free drainage at bottom boundary **
#ifdef _CUDA
   ! input: transmittance
  real(rkind),intent(in) :: nodeHydCond    ! hydraulic conductivity at the node itself (m s-1)
   ! input: transmittance derivatives
  real(rkind),intent(in) :: dHydCond_dMatric     ! derivative in hydraulic conductivity w.r.t. matric head (s-1)
  real(rkind),intent(in) :: dHydCond_dTemp       ! derivative in hydraulic conductivity w.r.t temperature (m s-1 K-1)
   ! input: soil parameters
  real(rkind),intent(in) :: kAnisotropic           ! anisotropy factor for lateral hydraulic conductivity (-)
   ! output: drainage flux from the bottom of the soil profile
  real(rkind),intent(inout) :: scalarDrainage        ! drainage flux from the bottom of the soil profile (m s-1)
   ! output: derivatives in drainage flux w.r.t. ...
  real(rkind),intent(inout) :: dq_dHydStateUnsat  ! ... state variable in lowest unsaturated node (m s-1 or s-1)
  real(rkind),intent(inout) :: dq_dNrgStateUnsat  ! ... energy state variable in lowest unsaturated node (m s-1 K-1)
#else
  associate(&
   ! input: transmittance
   nodeHydCond       => in_qDrainFlux % nodeHydCond    , &    ! hydraulic conductivity at the node itself (m s-1)
   ! input: transmittance derivatives
   dHydCond_dMatric => in_qDrainFlux % dHydCond_dMatric, &    ! derivative in hydraulic conductivity w.r.t. matric head (s-1)
   dHydCond_dTemp   => in_qDrainFlux % dHydCond_dTemp  , &    ! derivative in hydraulic conductivity w.r.t temperature (m s-1 K-1)
   ! input: soil parameters
   kAnisotropic    => in_qDrainFlux % kAnisotropic  , &       ! anisotropy factor for lateral hydraulic conductivity (-)
   ! output: drainage flux from the bottom of the soil profile
   scalarDrainage => out_qDrainFlux % scalarDrainage, &       ! drainage flux from the bottom of the soil profile (m s-1)
   ! output: derivatives in drainage flux w.r.t. ...
   dq_dHydStateUnsat => out_qDrainFlux % dq_dHydStateUnsat, & ! ... state variable in lowest unsaturated node (m s-1 or s-1)
   dq_dNrgStateUnsat => out_qDrainFlux % dq_dNrgStateUnsat, & ! ... energy state variable in lowest unsaturated node (m s-1 K-1)
   ! output: error control
   err     => out_qDrainFlux % err    , &                     ! error code
   message => out_qDrainFlux % message  &                     ! error message
  &)
#endif  
   scalarDrainage = nodeHydCond*kAnisotropic ! compute flux

   dq_dHydStateUnsat = dHydCond_dMatric*kAnisotropic
   ! energy derivatives
   dq_dNrgStateUnsat = dHydCond_dTemp*kAnisotropic
#ifndef _CUDA
  end associate
#endif
 end subroutine update_qDrainFlux_freeDrainage

 HDATTR subroutine update_qDrainFlux_zeroFlux &
#ifdef _CUDA
 (scalarDrainage,dq_dHydStateUnsat,dq_dNrgStateUnsat)
#else
  ()
#endif
  ! ** Update operations for qDrainFlux: zero flux condition at bottom boundary **
#ifdef _CUDA
  real(rkind),intent(inout) :: scalarDrainage,dq_dHydStateUnsat,dq_dNrgStateUnsat
#else
  associate(&
   ! output: drainage flux from the bottom of the soil profile
   scalarDrainage => out_qDrainFlux % scalarDrainage, &       ! drainage flux from the bottom of the soil profile (m s-1)
   ! output: derivatives in drainage flux w.r.t. ...
   dq_dHydStateUnsat => out_qDrainFlux % dq_dHydStateUnsat, & ! ... state variable in lowest unsaturated node (m s-1 or s-1)
   dq_dNrgStateUnsat => out_qDrainFlux % dq_dNrgStateUnsat  & ! ... energy state variable in lowest unsaturated node (m s-1 K-1)
  &)
#endif

   scalarDrainage = 0._rkind
   dq_dHydStateUnsat = 0._rkind
   dq_dNrgStateUnsat = 0._rkind
#ifndef _CUDA
  end associate
#endif
 end subroutine update_qDrainFlux_zeroFlux

#ifndef _CUDA
 subroutine finalize_qDrainFlux
  ! ** Finalize operations for qDrainFlux **
  associate(&
   ! output: error control
   err     => out_qDrainFlux % err    , & ! error code
   message => out_qDrainFlux % message  & ! error message
  &)
   ! final error check
   if(err/=0)then; message=trim(message)//'unanticipated error in qDrainFlux'; return_flag=.true.; return; end if
  end associate
 end subroutine finalize_qDrainFlux

end subroutine qDrainFlux
#endif
end module soilLiqFlx_module
