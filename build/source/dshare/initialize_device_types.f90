module initialize_device
  use data_types
  use device_data_types
  USE var_lookup,only:iLookFLUX        ! lookup indices for flux data
  USE var_lookup,only:iLookDERIV       ! lookup indices for derivative data
  USE var_lookup,only:iLookFORCE       ! lookup indices for forcing data 
  USE var_lookup,only:iLookDIAG        ! lookup indices for diagnostic variable data
  USE var_lookup,only:iLookPROG,iLookPARAM, iLookINDEX, iLookBVAR, iLookBPAR, iLookTYPE, iLookATTR
  ! USE globalData,only: nSpecBands                 ! number of spectral bands

  implicit none
  private
  integer(i4b),parameter :: nSpecBands = 2
  public::get_iGRU
  public::allocate_device_flux2state
  public::deallocate_device_flux_data,deallocate_device_data
  public::allocate_device_flux_prev,allocate_device_data,allocate_device_flux_count
  public::update_flux_sum
  public::allocate_device_diag_temp,deallocate_device_diag_data
  public::allocate_device_prog_temp,deallocate_device_prog_data
  public::allocate_device_flux_mask
  public::allocate_device_decisions
  public::allocate_veg_parameters,allocate_veg_table,allocate_device_indx_data,allocate_device_attr_data
  public::deallocate_device_forc_data,allocate_device_forc_data
public::deallocate_device_indx_data,allocate_device_indx_temp
public::get_device_param_data
public::get_device_attr_data,set_device_attr_data
public::set_device_param_data_scalar
public::set_device_param_data
public::get_device_type_data
public::allocate_device_bvar_data,allocate_device_prog_data,allocate_device_prog_data_snow,allocate_device_diag_data
public::deallocate_device_prog_data
public::deallocate_device_bvar_data,get_device_bvar_data
public::deallocate_device_diag_data
public::deallocate_device_flux_data,allocate_device_flux_data
public::deallocate_device_decisions
public::allocate_device_forc_data
public::get_device_flux_data,get_device_diag_data,get_device_prog_data
public::allocate_device_indx_data_snow,allocate_device_diag_data_snow
public::get_device_forc_data,get_device_indx_data
public::allocate_device_stat


  contains

  subroutine set_device_param_data_scalar(mparStruct, iGRU, ixParam, parVector)
    implicit none
    type(var_dlength_device) :: mparStruct
    integer(i4b) :: iGRU, ixParam
    real(rkind) :: parVector

    mparStruct%var(ixParam)%dat(:,iGRU) = parVector
  end subroutine

    subroutine get_device_param_data(mparStruct, iVar, iGRU, parVector)
    implicit none
    type(var_dlength_device) :: mparStruct
    integer(i4b) :: iGRU, iVar
    real(rkind),allocatable :: parVector(:)

    if (allocated(parVector)) deallocate(parVector)
    parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! select case(iVar)
    ! case(iLookPARAM%upperBoundHead); allocate(parVector(1)); parVector = 
    ! case(iLookPARAM%lowerBoundHead); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%upperBoundTheta); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%lowerBoundTheta); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%upperBoundTemp); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%lowerBoundTemp); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%tempCritRain); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%tempRangeTimestep); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%frozenPrecipMultip); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%snowfrz_scale); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%fixedThermalCond_snow); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%albedoMax); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%albedoMinWinter); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%albedoMinSpring); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%albedoMaxVisible); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%albedoMinVisible); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%albedoMaxNearIR); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%albedoMinNearIR); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%albedoDecayRate); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%albedoSootLoad); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%albedoRefresh); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%directScale); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%Frad_direct); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%Frad_vis); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%newSnowDenMin); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%newSnowDenMult); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%newSnowDenScal); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%constSnowDen); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%newSnowDenAdd); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%newSnowDenMultTemp); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%newSnowDenMultWind); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%newSnowDenMultAnd); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%newSnowDenBase); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%densScalGrowth); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%tempScalGrowth); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%grainGrowthRate); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%densScalOvrbdn); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%tempScalOvrbdn); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%baseViscosity); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%Fcapil); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%k_snow); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%mw_exp); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%z0Snow); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%z0Soil); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%z0Canopy); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%zpdFraction); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%critRichNumber); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%Louis79_bparam); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%Louis79_cStar); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%Mahrt87_eScale); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%leafExchangeCoeff); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%windReductionParam); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%Kc25); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%Ko25); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%Kc_qFac); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%Ko_qFac); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%kc_Ha); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%ko_Ha); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%vcmax25_canopyTop); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%vcmax_qFac); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%vcmax_Ha); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%vcmax_Hd); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%vcmax_Sv); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%vcmax_Kn); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%jmax25_scale); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%jmax_Ha); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%jmax_Hd); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%jmax_Sv); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%fractionJ); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%quantamYield); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%vpScaleFactor); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%cond2photo_slope); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%minStomatalConductance); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%winterSAI); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%summerLAI); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%rootScaleFactor1); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%rootScaleFactor2); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%rootingDepth); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%rootDistExp); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%plantWiltPsi); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%soilStressParam); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%critSoilWilting); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%critSoilTranspire); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%critAquiferTranspire); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%minStomatalResistance); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%leafDimension); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%heightCanopyTop); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%heightCanopyBottom); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%specificHeatVeg); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%maxMassVegetation); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%throughfallScaleRain); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%refInterceptCapSnow); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%refInterceptCapRain); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%snowUnloadingCoeff); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%canopyDrainageCoeff); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%ratioDrip2Unloading); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%canopyWettingFactor); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%canopyWettingExp); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%minTempUnloading); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%rateTempUnloading); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%minWindUnloading); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%rateWindUnloading); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%soil_dens_intr); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%thCond_soil); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%frac_sand); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%frac_silt); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%frac_clay); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%theta_sat); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%theta_res); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%vGn_alpha); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%vGn_n); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%k_soil); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%k_macropore); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%fieldCapacity); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%wettingFrontSuction); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%theta_mp); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%mpExp); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%kAnisotropic); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%zScale_TOPMODEL); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%compactedDepth); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%aquiferBaseflowRate); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%aquiferScaleFactor); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%aquiferBaseflowExp); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%qSurfScale); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%specificStorage); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%f_impede); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%soilIceScale); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%soilIceCV); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%minwind); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%minstep); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%maxstep); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%be_steps); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%relTolTempCas); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%absTolTempCas); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%relTolTempVeg); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%absTolTempVeg); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%relTolWatVeg); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%absTolWatVeg); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%relTolTempSoilSnow); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%absTolTempSoilSnow); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%relTolWatSnow); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%absTolWatSnow); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%relTolMatric); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%absTolMatric); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%relTolAquifr); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%absTolAquifr); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%idaMaxOrder); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%idaMaxInternalSteps); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%idaInitStepSize); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%idaMinStepSize); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%idaMaxErrTestFail); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%zmin); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%zmax); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%zminLayer1); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%zminLayer2); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%zminLayer3); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%zminLayer4); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%zminLayer5); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%zmaxLayer1_lower); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%zmaxLayer2_lower); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%zmaxLayer3_lower); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%zmaxLayer4_lower); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%zmaxLayer1_upper); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%zmaxLayer2_upper); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%zmaxLayer3_upper); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%zmaxLayer4_upper); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%FUSE_Ac_max); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%FUSE_phi_tens); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%FUSE_b); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%FUSE_lambda); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%FUSE_chi); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%FUSE_mu); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! case(iLookPARAM%FUSE_n); allocate(parVector(1)); parVector = mparStruct%var(iVar)%dat(:,iGRU)
    ! end select
    if (.not.allocated(parVector)) then
      allocate(parVector(1)); parVector = -9999_rkind
    end if
  end subroutine

  subroutine get_device_flux_data(fluxStruct, iVar, iGRU, parVector)
    implicit none
    type(var_dlength_index_device) :: fluxStruct
    integer(i4b) :: iGRU, iVar
    real(rkind),allocatable :: parVector(:)


    if (allocated(parVector)) deallocate(parVector)
    parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    return
    ! select case(iVar)
    ! ! net energy and mass fluxes for the vegetation domain
    ! case(iLookFLUX%scalarCanairNetNrgFlux); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarCanopyNetNrgFlux); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarGroundNetNrgFlux); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarCanopyNetLiqFlux); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! ! forcing
    ! case(iLookFLUX%scalarRainfall); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarSnowfall); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! ! shortwave radiation
    ! case(iLookFLUX%spectralIncomingDirect); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! case(iLookFLUX%spectralIncomingDiffuse); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! case(iLookFLUX%scalarCanopySunlitPAR); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarCanopyShadedPAR); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%spectralBelowCanopyDirect); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! case(iLookFLUX%spectralBelowCanopyDiffuse); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! case(iLookFLUX%scalarBelowCanopySolar); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarCanopyAbsorbedSolar); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarGroundAbsorbedSolar); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! ! longwave radiation
    ! case(iLookFLUX%scalarLWRadCanopy); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarLWRadGround); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarLWRadUbound2Canopy); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarLWRadUbound2Ground); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarLWRadUbound2Ubound); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarLWRadCanopy2Ubound); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarLWRadCanopy2Ground); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarLWRadCanopy2Canopy); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarLWRadGround2Ubound); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarLWRadGround2Canopy); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarLWNetCanopy); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarLWNetGround); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarLWNetUbound); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! ! turbulent heat transfer
    ! case(iLookFLUX%scalarEddyDiffusCanopyTop); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarFrictionVelocity); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarWindspdCanopyTop); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarWindspdCanopyBottom); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarGroundResistance); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarCanopyResistance); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarLeafResistance); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarSoilResistance); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarSenHeatTotal); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarSenHeatCanopy); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarSenHeatGround); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarLatHeatTotal); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarLatHeatCanopyEvap); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarLatHeatCanopyTrans); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarLatHeatGround); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarCanopyAdvectiveHeatFlux); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarGroundAdvectiveHeatFlux); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarCanopySublimation); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarSnowSublimation); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! ! liquid water fluxes associated with evapotranspiration
    ! case(iLookFLUX%scalarStomResistSunlit); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarStomResistShaded); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarPhotosynthesisSunlit); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarPhotosynthesisShaded); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarCanopyTranspiration); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarCanopyEvaporation); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarGroundEvaporation); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%mLayerTranspire); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! ! liquid and solid water fluxes through the canopy
    ! case(iLookFLUX%scalarThroughfallSnow); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarThroughfallRain); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarCanopySnowUnloading); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarCanopyLiqDrainage); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarCanopyMeltFreeze); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! ! energy fluxes and for the snow and soil domains
    ! case(iLookFLUX%iLayerConductiveFlux); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! case(iLookFLUX%iLayerAdvectiveFlux); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! case(iLookFLUX%iLayerNrgFlux); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! case(iLookFLUX%mLayerNrgFlux); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! ! liquid water fluxes for the snow domain
    ! case(iLookFLUX%scalarSnowDrainage); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%iLayerLiqFluxSnow); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! case(iLookFLUX%mLayerLiqFluxSnow); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! ! liquid water fluxes for the soil domain
    ! case(iLookFLUX%scalarRainPlusMelt); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarMaxInfilRate); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarInfiltration); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarExfiltration); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarSurfaceRunoff); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarSurfaceRunoff_IE); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarSurfaceRunoff_SE); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%mLayerSatHydCondMP); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! case(iLookFLUX%mLayerSatHydCond); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! case(iLookFLUX%iLayerSatHydCond); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! case(iLookFLUX%mLayerHydCond); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! case(iLookFLUX%iLayerLiqFluxSoil); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! case(iLookFLUX%mLayerLiqFluxSoil); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! case(iLookFLUX%mLayerBaseflow); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! case(iLookFLUX%mLayerColumnInflow); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! case(iLookFLUX%mLayerColumnOutflow); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! case(iLookFLUX%scalarSoilBaseflow); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarSoilDrainage); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarAquiferRecharge); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarAquiferTranspire); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarAquiferBaseflow); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! ! derived variables
    ! case(iLookFLUX%scalarTotalET); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart:fluxStruct%var(iVar)%ixEnd,iGRU)
    ! case(iLookFLUX%scalarTotalRunoff); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)
    ! case(iLookFLUX%scalarNetRadiation); allocate(parVector(1)); parVector = fluxStruct%dat(fluxStruct%var(iVar)%ixStart,iGRU)

    ! end select
    if (.not.allocated(parVector)) then
      allocate(parVector(1)); parVector = -9999_rkind
    end if
  end subroutine

  subroutine get_device_forc_data(forcStruct,iVar,iGRU,parVector)
    implicit none
    type(var_d_device) :: forcStruct
    integer(i4b) :: iGRU, iVar
    real(rkind),allocatable :: parVector(:)
    if (allocated(parVector)) deallocate(parVector)
    allocate(parVector(1))
    parVector = forcStruct%var(iVar)%dat(iGRU)
    if (.not.allocated(parVector)) then
      allocate(parVector(1)); parVector = -9999_rkind
    end if

  end subroutine
  subroutine get_device_indx_data(indxStruct,iVar,iGRU,parVector)
    implicit none
    type(var_ilength_device) :: indxStruct
    integer(i4b) :: iGRU, iVar
    integer(i4b),allocatable :: parVector(:)
    if (allocated(parVector)) deallocate(parVector)
    parVector = indxStruct%var(iVar)%dat(:,iGRU)
    if (.not.allocated(parVector)) then
      allocate(parVector(1)); parVector = -9999
    end if

  end subroutine

  subroutine get_device_diag_data(diagStruct, iVar, iGRU, parVector)
    implicit none
    type(var_dlength_device) :: diagStruct
    integer(i4b) :: iGRU, iVar
    real(rkind),allocatable :: parVector(:)


    if (allocated(parVector)) deallocate(parVector)
    parVector = diagStruct%var(iVar)%dat(:,iGRU)
  !   select case(iVar)
  !   ! local properties
  !   case(iLookDIAG%scalarCanopyDepth); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarCanopyDepth)%dat(1,iGRU)
  !   case(iLookDIAG%scalarBulkVolHeatCapVeg); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarBulkVolHeatCapVeg)%dat(1,iGRU)
  !   case(iLookDIAG%scalarCanopyCm); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarCanopyCm)%dat(1,iGRU)
  !   case(iLookDIAG%scalarCanopyEmissivity); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarCanopyEmissivity)%dat(1,iGRU)
  !   case(iLookDIAG%scalarRootZoneTemp); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarRootZoneTemp)%dat(1,iGRU)
  !   case(iLookDIAG%scalarLAI); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarLAI)%dat(1,iGRU)
  !   case(iLookDIAG%scalarSAI); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarSAI)%dat(1,iGRU)
  !   case(iLookDIAG%scalarExposedLAI); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarExposedLAI)%dat(1,iGRU)
  !   case(iLookDIAG%scalarExposedSAI); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarExposedSAI)%dat(1,iGRU)
  !   case(iLookDIAG%scalarAdjMeasHeight); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarAdjMeasHeight)%dat(1,iGRU)
  !   case(iLookDIAG%scalarCanopyIceMax); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarCanopyIceMax)%dat(1,iGRU)
  !   case(iLookDIAG%scalarCanopyLiqMax); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarCanopyLiqMax)%dat(1,iGRU)
  !   case(iLookDIAG%scalarGrowingSeasonIndex); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarGrowingSeasonIndex)%dat(1,iGRU)
  !   case(iLookDIAG%scalarVolHtCap_air); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarVolHtCap_air)%dat(1,iGRU)
  !   case(iLookDIAG%scalarVolHtCap_ice); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarVolHtCap_ice)%dat(1,iGRU)
  !   case(iLookDIAG%scalarVolHtCap_soil); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarVolHtCap_soil)%dat(1,iGRU)
  !   case(iLookDIAG%scalarVolHtCap_water); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarVolHtCap_water)%dat(1,iGRU)
  !   case(iLookDIAG%mLayerVolHtCapBulk); parVector = diagStruct%var(iLookDIAG%mLayerVolHtCapBulk)%dat(:,iGRU)
  !   case(iLookDIAG%mLayerCm); parVector = diagStruct%var(iLookDIAG%mLayerCm)%dat(:,iGRU)
  !   ! case(iLookDIAG%scalarLambda_drysoil); allocate(parVector(1)); parVector = diagStruct%scalarLambda_drysoil(iGRU)
  !   ! case(iLookDIAG%scalarLambda_wetsoil); allocate(parVector(1)); parVector = diagStruct%scalarLambda_wetsoil(iGRU)
  !   case(iLookDIAG%mLayerThermalC); parVector = diagStruct%var(iLookDIAG%mLayerThermalC)%dat(:,iGRU)
  !   case(iLookDIAG%iLayerThermalC); parVector = diagStruct%var(iLookDIAG%iLayerThermalC)%dat(:,iGRU)
  !   ! enthalpy
  !   case(iLookDIAG%scalarCanopyEnthTemp); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarCanopyEnthTemp)%dat(1,iGRU)
  !   case(iLookDIAG%mLayerEnthTemp); parVector = diagStruct%var(iLookDIAG%mLayerEnthTemp)%dat(:,iGRU)
  !   case(iLookDIAG%scalarTotalSoilEnthalpy); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarTotalSoilEnthalpy)%dat(1,iGRU)
  !   case(iLookDIAG%scalarTotalSnowEnthalpy); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarTotalSnowEnthalpy)%dat(1,iGRU)
  !   ! forcing
  !   case(iLookDIAG%scalarVPair); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarVPair)%dat(1,iGRU)
  !   case(iLookDIAG%scalarVP_CanopyAir); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarVP_CanopyAir)%dat(1,iGRU)
  !   case(iLookDIAG%scalarTwetbulb); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarTwetbulb)%dat(1,iGRU)
  !   case(iLookDIAG%scalarSnowfallTemp); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarSnowfallTemp)%dat(1,iGRU)
  !   case(iLookDIAG%scalarNewSnowDensity); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarNewSnowDensity)%dat(1,iGRU)
  !   case(iLookDIAG%scalarO2air); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarO2air)%dat(1,iGRU)
  !   case(iLookDIAG%scalarCO2air); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarCO2air)%dat(1,iGRU)
  !   case(iLookDIAG%windspd_x); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%windspd_x)%dat(1,iGRU)
  !   case(iLookDIAG%windspd_y); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%windspd_y)%dat(1,iGRU)
  !   ! shortwave radiation
  !   case(iLookDIAG%scalarCosZenith); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarCosZenith)%dat(1,iGRU)
  !   case(iLookDIAG%scalarFractionDirect); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarFractionDirect)%dat(1,iGRU)
  !   case(iLookDIAG%scalarCanopySunlitFraction); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarCanopySunlitFraction)%dat(1,iGRU)
  !   case(iLookDIAG%scalarCanopySunlitLAI); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarCanopySunlitLAI)%dat(1,iGRU)
  !   case(iLookDIAG%scalarCanopyShadedLAI); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarCanopyShadedLAI)%dat(1,iGRU)
  !   case(iLookDIAG%spectralAlbGndDirect); parVector = diagStruct%var(iLookDIAG%spectralAlbGndDirect)%dat(:,iGRU)
  !   case(iLookDIAG%spectralAlbGndDiffuse); parVector = diagStruct%var(iLookDIAG%spectralAlbGndDiffuse)%dat(:,iGRU)
  !   case(iLookDIAG%scalarGroundAlbedo); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarGroundAlbedo)%dat(1,iGRU)
  !   ! turbulent heat transfer
  !   case(iLookDIAG%scalarLatHeatSubVapCanopy); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarLatHeatSubVapCanopy)%dat(1,iGRU)
  !   case(iLookDIAG%scalarLatHeatSubVapGround); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarLatHeatSubVapGround)%dat(1,iGRU)
  !   case(iLookDIAG%scalarSatVP_CanopyTemp); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarSatVP_CanopyTemp)%dat(1,iGRU)
  !   case(iLookDIAG%scalarSatVP_GroundTemp); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarSatVP_GroundTemp)%dat(1,iGRU)
  !   case(iLookDIAG%scalarZ0Canopy); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarZ0Canopy)%dat(1,iGRU)
  !   case(iLookDIAG%scalarWindReductionFactor); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarWindReductionFactor)%dat(1,iGRU)
  !   case(iLookDIAG%scalarZeroPlaneDisplacement); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarZeroPlaneDisplacement)%dat(1,iGRU)
  !   case(iLookDIAG%scalarRiBulkCanopy); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarRiBulkCanopy)%dat(1,iGRU)
  !   case(iLookDIAG%scalarRiBulkGround); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarRiBulkGround)%dat(1,iGRU)
  !   case(iLookDIAG%scalarCanopyStabilityCorrection); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarCanopyStabilityCorrection)%dat(1,iGRU)
  !   case(iLookDIAG%scalarGroundStabilityCorrection); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarGroundStabilityCorrection)%dat(1,iGRU)
  ! ! evapotranspiration
  !   case(iLookDIAG%scalarIntercellularCO2Sunlit); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarIntercellularCO2Sunlit)%dat(1,iGRU)
  !   case(iLookDIAG%scalarIntercellularCO2Shaded); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarIntercellularCO2Shaded)%dat(1,iGRU)
  !   case(iLookDIAG%scalarTranspireLim); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarTranspireLim)%dat(1,iGRU)
  !   case(iLookDIAG%scalarTranspireLimAqfr); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarTranspireLimAqfr)%dat(1,iGRU)
  !   case(iLookDIAG%scalarFoliageNitrogenFactor); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarFoliageNitrogenFactor)%dat(1,iGRU)
  !   case(iLookDIAG%scalarSoilRelHumidity); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarSoilRelHumidity)%dat(1,iGRU)
  !   case(iLookDIAG%mLayerTranspireLim); parVector = diagStruct%var(iLookDIAG%mLayerTranspireLim)%dat(:,iGRU)
  !   case(iLookDIAG%mLayerRootDensity); parVector = diagStruct%var(iLookDIAG%mLayerRootDensity)%dat(:,iGRU)
  !   case(iLookDIAG%scalarAquiferRootFrac); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarAquiferRootFrac)%dat(1,iGRU)
  ! ! canopy hydrology
  !   case(iLookDIAG%scalarFracLiqVeg); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarFracLiqVeg)%dat(1,iGRU)
  !   case(iLookDIAG%scalarCanopyWetFraction); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarCanopyWetFraction)%dat(1,iGRU)
  ! ! snow hydrology
  !   case(iLookDIAG%scalarSnowAge); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarSnowAge)%dat(1,iGRU)
  !   case(iLookDIAG%scalarGroundSnowFraction); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarGroundSnowFraction)%dat(1,iGRU)
  !   case(iLookDIAG%spectralSnowAlbedoDirect); parVector = diagStruct%var(iLookDIAG%spectralSnowAlbedoDirect)%dat(:,iGRU)
  !   case(iLookDIAG%mLayerFracLiqSnow); parVector = diagStruct%var(iLookDIAG%mLayerFracLiqSnow)%dat(:,iGRU)
  !   case(iLookDIAG%mLayerThetaResid); parVector = diagStruct%var(iLookDIAG%mLayerThetaResid)%dat(:,iGRU)
  !   case(iLookDIAG%mLayerPoreSpace); parVector = diagStruct%var(iLookDIAG%mLayerPoreSpace)%dat(:,iGRU)
  !   case(iLookDIAG%mLayerMeltFreeze); parVector = diagStruct%var(iLookDIAG%mLayerMeltFreeze)%dat(:,iGRU)
  ! ! soil hydrology
  !   case(iLookDIAG%scalarInfilArea); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarInfilArea)%dat(1,iGRU)
  !   case(iLookDIAG%scalarFrozenArea); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarFrozenArea)%dat(1,iGRU)
  !   case(iLookDIAG%scalarSoilControl); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarSoilControl)%dat(1,iGRU)
  !   case(iLookDIAG%mLayerVolFracAir); parVector = diagStruct%var(iLookDIAG%mLayerVolFracAir)%dat(:,iGRU)
  !   case(iLookDIAG%mLayerTcrit); parVector = diagStruct%var(iLookDIAG%mLayerTcrit)%dat(:,iGRU)
  !   case(iLookDIAG%mLayerCompress); parVector = diagStruct%var(iLookDIAG%mLayerCompress)%dat(:,iGRU)
  !   case(iLookDIAG%scalarSoilCompress); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarSoilCompress)%dat(1,iGRU)
  !   case(iLookDIAG%mLayerMatricHeadLiq); parVector = diagStruct%var(iLookDIAG%mLayerMatricHeadLiq)%dat(:,iGRU)
  !   case(iLookDIAG%scalarTotalSoilLiq); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarTotalSoilLiq)%dat(1,iGRU)
  !   case(iLookDIAG%scalarTotalSoilIce); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarTotalSoilIce)%dat(1,iGRU)
  !   case(iLookDIAG%scalarTotalSoilWat); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarTotalSoilWat)%dat(1,iGRU)
  ! ! variable shortcuts
  !   case(iLookDIAG%scalarVGn_m); parVector = diagStruct%var(iLookDIAG%scalarVGn_m)%dat(:,iGRU)
  !   case(iLookDIAG%scalarKappa); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarKappa)%dat(1,iGRU)
  !   case(iLookDIAG%scalarVolLatHt_fus); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%scalarVolLatHt_fus)%dat(1,iGRU)
  ! ! timing information
  !   case(iLookDIAG%numFluxCalls); allocate(parVector(1)); parVector = diagStruct%var(iVar)%dat(1,iGRU)
  !   case(iLookDIAG%wallClockTime); allocate(parVector(1)); parVector = diagStruct%var(iVar)%dat(1,iGRU)
  !   case(iLookDIAG%meanStepSize); allocate(parVector(1)); parVector = diagStruct%var(iVar)%dat(1,iGRU)
  ! ! balances
  !   case(iLookDIAG%balanceCasNrg); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%balanceCasNrg)%dat(1,iGRU)
  !   case(iLookDIAG%balanceVegNrg); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%balanceVegNrg)%dat(1,iGRU)
  !   case(iLookDIAG%balanceLayerNrg); parVector = diagStruct%var(iLookDIAG%balanceLayerNrg)%dat(:,iGRU)
  !   case(iLookDIAG%balanceSnowNrg); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%balanceSnowNrg)%dat(1,iGRU)
  !   case(iLookDIAG%balanceSoilNrg); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%balanceSoilNrg)%dat(1,iGRU)
  !   case(iLookDIAG%balanceVegMass); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%balanceVegMass)%dat(1,iGRU)
  !   case(iLookDIAG%balanceLayerMass); parVector = diagStruct%var(iLookDIAG%balanceLayerMass)%dat(:,iGRU)
  !   case(iLookDIAG%balanceSnowMass); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%balanceSnowMass)%dat(1,iGRU)
  !   case(iLookDIAG%balanceSoilMass); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%balanceSoilMass)%dat(1,iGRU)
  !   case(iLookDIAG%balanceAqMass); allocate(parVector(1)); parVector = diagStruct%var(iLookDIAG%balanceAqMass)%dat(1,iGRU)
  ! ! sundials integrator stats
  !   case(iLookDIAG%numSteps); allocate(parVector(1)); parVector = diagStruct%var(iVar)%dat(1,iGRU)
  !   case(iLookDIAG%numResEvals); allocate(parVector(1)); parVector = diagStruct%var(iVar)%dat(1,iGRU)
  !   case(iLookDIAG%numLinSolvSetups); allocate(parVector(1)); parVector = diagStruct%var(iVar)%dat(1,iGRU)
  !   case(iLookDIAG%numErrTestFails); allocate(parVector(1)); parVector = diagStruct%var(iVar)%dat(1,iGRU)
  !   case(iLookDIAG%kLast); allocate(parVector(1)); parVector = diagStruct%var(iVar)%dat(1,iGRU)
  !   case(iLookDIAG%kCur); allocate(parVector(1)); parVector = diagStruct%var(iVar)%dat(1,iGRU)
  !   case(iLookDIAG%hInitUsed); allocate(parVector(1)); parVector = diagStruct%var(iVar)%dat(1,iGRU)
  !   case(iLookDIAG%hLast); allocate(parVector(1)); parVector = diagStruct%var(iVar)%dat(1,iGRU)
  !   case(iLookDIAG%hCur); allocate(parVector(1)); parVector = diagStruct%var(iVar)%dat(1,iGRU)
  !   case(iLookDIAG%tCur); allocate(parVector(1)); parVector = diagStruct%var(iVar)%dat(1,iGRU)

  !   end select
    if (.not.allocated(parVector)) then
      allocate(parVector(1)); parVector = -9999_rkind
    end if
  end subroutine

    subroutine get_device_prog_data(progStruct, iVar, iGRU, parVector)
    implicit none
    type(var_dlength_device) :: progStruct
    integer(i4b) :: iGRU, iVar
    real(rkind),allocatable :: parVector(:)

    if (allocated(parVector)) deallocate(parVector)
    parVector = progStruct%var(iVar)%dat(:,iGRU)
  end subroutine



    subroutine get_device_bvar_data(bvarStruct, iVar, iGRU, parVector)
    implicit none
    type(var_dlength_device) :: bvarStruct
    integer(i4b) :: iGRU, iVar
    real(rkind),allocatable :: parVector(:)

    if (allocated(parVector)) deallocate(parVector)
    parVector = bvarStruct%var(iVar)%dat(:,iGRU)
    ! select case(iVar)
    ! case(iLookBVAR%basin__totalArea); allocate(parVector(1)); parVector = bvarStruct%var(iLookBVAR%basin__totalArea)%dat(1,iGRU)
    ! case(iLookBVAR%basin__SurfaceRunoff); allocate(parVector(1)); parVector = bvarStruct%var(iLookBVAR%basin__SurfaceRunoff)%dat(1,iGRU)
    ! case(iLookBVAR%basin__ColumnOutflow); allocate(parVector(1)); parVector = bvarStruct%var(iLookBVAR%basin__ColumnOutflow)%dat(1,iGRU)
    ! case(iLookBVAR%basin__AquiferStorage); allocate(parVector(1)); parVector = bvarStruct%var(iLookBVAR%basin__AquiferStorage)%dat(1,iGRU)
    ! case(iLookBVAR%basin__AquiferRecharge); allocate(parVector(1)); parVector = bvarStruct%var(iLookBVAR%basin__AquiferRecharge)%dat(1,iGRU)
    ! case(iLookBVAR%basin__AquiferBaseflow); allocate(parVector(1)); parVector = bvarStruct%var(iLookBVAR%basin__AquiferBaseflow)%dat(1,iGRU)
    ! case(iLookBVAR%basin__AquiferTranspire); allocate(parVector(1)); parVector = bvarStruct%var(iLookBVAR%basin__AquiferTranspire)%dat(1,iGRU)
    ! case(iLookBVAR%basin__TotalRunoff); allocate(parVector(1)); parVector = bvarStruct%var(iLookBVAR%basin__TotalRunoff)%dat(1,iGRU)
    ! case(iLookBVAR%basin__SoilDrainage); allocate(parVector(1)); parVector = bvarStruct%var(iLookBVAR%basin__SoilDrainage)%dat(1,iGRU)
    ! case(iLookBVAR%routingRunoffFuture); parVector = bvarStruct%var(iLookBVAR%routingRunoffFuture)%dat(:,iGRU)
    ! case(iLookBVAR%routingFractionFuture); parVector = bvarStruct%var(iLookBVAR%routingFractionFuture)%dat(:,iGRU)
    ! case(iLookBVAR%averageInstantRunoff); allocate(parVector(1)); parVector = bvarStruct%var(iLookBVAR%averageInstantRunoff)%dat(1,iGRU)
    ! case(iLookBVAR%averageRoutedRunoff); allocate(parVector(1)); parVector = bvarStruct%var(iLookBVAR%averageRoutedRunoff)%dat(1,iGRU)
    ! end select
    if (.not.allocated(parVector)) then
      allocate(parVector(1)); parVector = -9999_rkind
    end if
  end subroutine

  subroutine set_device_param_data(mparStruct, iGRU, ixParam, parVector)
    implicit none
    type(var_dlength_device) :: mparStruct
    integer(i4b) :: iGRU, ixParam
    real(rkind) :: parVector(:)

    mparStruct%var(ixParam)%dat(:,iGRU) = parVector
    select case(ixParam)
    ! case(iLookPARAM%soil_dens_intr); mparStruct%soil_dens_intr_(:,iGRU) = parVector
    ! case(iLookPARAM%thCond_soil); mparStruct%thCond_soil_(:,iGRU) = parVector
    ! case(iLookPARAM%frac_sand); mparStruct%frac_sand_(:,iGRU) = parVector
    ! case(iLookPARAM%frac_silt); mparStruct%frac_silt_(:,iGRU) = parVector
    ! case(iLookPARAM%frac_clay); mparStruct%frac_clay_(:,iGRU) = parVector
    ! case(iLookPARAM%theta_sat); mparStruct%theta_sat_(:,iGRU) = parVector
    ! case(iLookPARAM%theta_res); mparStruct%theta_res_(:,iGRU) = parVector
    ! case(iLookPARAM%vGn_alpha); mparStruct%vGn_alpha_(:,iGRU) = parVector
    ! case(iLookPARAM%vGn_n); mparStruct%vGn_n_(:,iGRU) = parVector
    ! case(iLookPARAM%k_soil); mparStruct%k_soil_(:,iGRU) = parVector
    ! case(iLookPARAM%k_macropore); mparStruct%k_macropore_(:,iGRU) = parVector
    end select
  end subroutine


  subroutine allocate_device_indx_data_snow(meta,indx_data_device, nSoil,nGRU)
    use globalData,only:maxSnowLayers,integerMissing
    USE var_lookup,only:iLookVarType           ! look up structure for variable typed
    USE get_ixName_module,only:get_varTypeName       ! to access type strings for error messages
    use globalData,only:nTimeDelay
    USE var_lookup,only:maxvarFreq             ! allocation dimension (output frequency)

    implicit none
    type(var_ilength_device), intent(inout) :: indx_data_device
    integer(i4b), intent(in) :: nSoil,nGRU
      
    integer(i4b) :: nSnow, nLayers,nState,maxSize
        type(var_info) :: meta(:)
        integer(i4b) :: iVar, err

    nSnow = maxSnowLayers+1
    nLayers = nSoil + maxSnowLayers+1
    nState = 4+2*nLayers
  
    do iVar=1,size(indx_data_device%var)
      select case(meta(iVar)%vartype)
        case(iLookVarType%midSnow); deallocate(indx_data_device%var(iVar)%dat); allocate(indx_data_device%var(iVar)%dat(nSnow,nGRU),stat=err)
        ! case(iLookVarType%midSoil); allocate(indx_data_device%var(iVar)%dat(nSoil,nGRU),stat=err)
        case(iLookVarType%midToto); deallocate(indx_data_device%var(iVar)%dat); allocate(indx_data_device%var(iVar)%dat(nLayers,nGRU),stat=err)
        case(iLookVarType%ifcSnow); deallocate(indx_data_device%var(iVar)%dat); allocate(indx_data_device%var(iVar)%dat(0:nSnow,nGRU),stat=err)
        ! case(iLookVarType%ifcSoil); allocate(indx_data_device%var(iVar)%dat(0:nSoil,nGRU),stat=err)
        case(iLookVarType%ifcToto); deallocate(indx_data_device%var(iVar)%dat); allocate(indx_data_device%var(iVar)%dat(0:nLayers,nGRU),stat=err)
        ! case(iLookVarType%routing); allocate(indx_data_device%var(iVar)%dat(nTimeDelay,nGRU),stat=err)
        ! case(iLookVarType%outstat); allocate(indx_data_device%var(iVar)%dat(maxvarFreq*2,nGRU),stat=err)
        case(iLookVarType%unknown); deallocate(indx_data_device%var(iVar)%dat); allocate(indx_data_device%var(iVar)%dat(nState,nGRU),stat=err)  ! unknown=special (and valid) case that is resized later (initialize with one-length vector)
        case default; cycle
      end select
      indx_data_device%var(iVar)%dat = integerMissing
    end do


  end subroutine allocate_device_indx_data_snow

    subroutine allocate_device_indx_data(meta,indx_data_device, nSoil,nGRU)
    use globalData,only:maxSnowLayers,integerMissing
        USE var_lookup,only:iLookVarType           ! look up structure for variable typed
    USE get_ixName_module,only:get_varTypeName       ! to access type strings for error messages
    use globalData,only:nTimeDelay
    USE var_lookup,only:maxvarFreq             ! allocation dimension (output frequency)

    implicit none
    type(var_ilength_device), intent(inout) :: indx_data_device
    integer(i4b), intent(in) :: nSoil,nGRU
    type(var_info) :: meta(:)
    integer(i4b) :: err, iVar

    allocate(indx_data_device%var(size(meta)))
    do iVar=1,size(indx_data_device%var)
      select case(meta(iVar)%vartype)
        case(iLookVarType%scalarv); allocate(indx_data_device%var(iVar)%dat(1,nGRU),stat=err)
        case(iLookVarType%wLength); allocate(indx_data_device%var(iVar)%dat(nSpecBands,nGRU),stat=err)
        case(iLookVarType%midSnow); allocate(indx_data_device%var(iVar)%dat(1,nGRU),stat=err)
        case(iLookVarType%midSoil); allocate(indx_data_device%var(iVar)%dat(nSoil,nGRU),stat=err)
        case(iLookVarType%midToto); allocate(indx_data_device%var(iVar)%dat(1,nGRU),stat=err)
        case(iLookVarType%ifcSnow); allocate(indx_data_device%var(iVar)%dat(0:1,nGRU),stat=err)
        case(iLookVarType%ifcSoil); allocate(indx_data_device%var(iVar)%dat(0:nSoil,nGRU),stat=err)
        case(iLookVarType%ifcToto); allocate(indx_data_device%var(iVar)%dat(0:1,nGRU),stat=err)
        ! case(iLookVarType%routing); allocate(indx_data_device%var(iVar)%dat(nTimeDelay,nGRU),stat=err)
        ! case(iLookVarType%outstat); allocate(indx_data_device%var(iVar)%dat(maxvarFreq*2,nGRU),stat=err)
        case(iLookVarType%unknown); allocate(indx_data_device%var(iVar)%dat(1,nGRU),stat=err)  ! unknown=special (and valid) case that is resized later (initialize with one-length vector)
        case default; err=40; 
        print*, "unknownVariableType[name='"//trim(meta(iVar)%varname)//"'; type='"//trim(get_varTypeName(meta(iVar)%vartype))//"']"
      end select
      if (.not. allocated(indx_data_device%var(iVar)%dat)) allocate(indx_data_device%var(iVar)%dat(1,1))
    end do
    do iVar=1,size(indx_data_device%var)
      indx_data_device%var(iVar)%dat = integerMissing
    end do
  
  end subroutine allocate_device_indx_data



  subroutine allocate_device_indx_temp(meta,indx_data_device, indx_data,nSoil,nGRU)
    use globalData,only:maxSnowLayers
        USE var_lookup,only:iLookVarType           ! look up structure for variable typed
    USE get_ixName_module,only:get_varTypeName       ! to access type strings for error messages
    use globalData,only:nTimeDelay
    USE var_lookup,only:maxvarFreq             ! allocation dimension (output frequency)

    implicit none
    type(var_ilength_device), intent(inout) :: indx_data_device
    type(var_ilength_device) :: indx_data
    type(var_info) :: meta(:)
    integer(i4b), intent(in) :: nSoil,nGRU
    integer(i4b) :: iGRU
    integer(i4b) :: err, iVar
      
    integer(i4b) :: nSnow, nLayers,nState
    nSnow = maxSnowLayers+1
    nLayers = nSoil + maxSnowLayers+1
    nState = 4+2*nLayers
    allocate(indx_data_device%var(size(meta)))
    do iVar=1,size(indx_data_device%var)
      select case(meta(iVar)%vartype)
        case(iLookVarType%scalarv); allocate(indx_data_device%var(iVar)%dat(1,nGRU),stat=err)
        case(iLookVarType%wLength); allocate(indx_data_device%var(iVar)%dat(nSpecBands,nGRU),stat=err)
        case(iLookVarType%midSnow); allocate(indx_data_device%var(iVar)%dat(nSnow,nGRU),stat=err)
        case(iLookVarType%midSoil); allocate(indx_data_device%var(iVar)%dat(nSoil,nGRU),stat=err)
        case(iLookVarType%midToto); allocate(indx_data_device%var(iVar)%dat(nLayers,nGRU),stat=err)
        case(iLookVarType%ifcSnow); allocate(indx_data_device%var(iVar)%dat(0:nSnow,nGRU),stat=err)
        case(iLookVarType%ifcSoil); allocate(indx_data_device%var(iVar)%dat(0:nSoil,nGRU),stat=err)
        case(iLookVarType%ifcToto); allocate(indx_data_device%var(iVar)%dat(0:nLayers,nGRU),stat=err)
        ! case(iLookVarType%routing); allocate(indx_data_device%var(iVar)%dat(nTimeDelay,nGRU),stat=err)
        ! case(iLookVarType%outstat); allocate(indx_data_device%var(iVar)%dat(maxvarFreq*2,nGRU),stat=err)
        case(iLookVarType%unknown); allocate(indx_data_device%var(iVar)%dat(nState,nGRU),stat=err)  ! unknown=special (and valid) case that is resized later (initialize with one-length vector)
        case default; err=40; 
        print*, "unknownVariableType[name='"//trim(meta(iVar)%varname)//"'; type='"//trim(get_varTypeName(meta(iVar)%vartype))//"']"
      end select
      if (.not. allocated(indx_data_device%var(iVar)%dat)) allocate(indx_data_device%var(iVar)%dat(1,1))
    end do
  end subroutine allocate_device_indx_temp

      
  subroutine deallocate_device_indx_data(indx_data_device)
    type(var_ilength_device), intent(inout) :: indx_data_device
    integer(i4b) :: iVar
    do iVar=1,size(indx_data_device%var)
      deallocate(indx_data_device%var(iVar)%dat)
    end do
    deallocate(indx_data_device%var)
      
  end subroutine deallocate_device_indx_data
      

  subroutine allocate_device_prog_data(prog_data_device, nGRU, nSoil)
    use globalData,only:realMissing,prog_meta
    USE var_lookup,only:iLookVarType           ! look up structure for variable typed
    USE get_ixName_module,only:get_varTypeName       ! to access type strings for error messages
    implicit none
    type(var_dlength_device), intent(inout) :: prog_data_device
    integer(i4b),intent(in) :: nGRU,nSoil
    integer(i4b) :: iVar,err

    allocate(prog_data_device%var(size(prog_meta)))
    do iVar=1,size(prog_data_device%var)
      select case(prog_meta(iVar)%vartype)
        case(iLookVarType%scalarv); allocate(prog_data_device%var(iVar)%dat(1,nGRU),stat=err)
        case(iLookVarType%wLength); allocate(prog_data_device%var(iVar)%dat(nSpecBands,nGRU),stat=err)
        case(iLookVarType%midSnow); allocate(prog_data_device%var(iVar)%dat(1,nGRU),stat=err)
        case(iLookVarType%midSoil); allocate(prog_data_device%var(iVar)%dat(nSoil,nGRU),stat=err)
        case(iLookVarType%midToto); allocate(prog_data_device%var(iVar)%dat(1,nGRU),stat=err)
        case(iLookVarType%ifcSnow); allocate(prog_data_device%var(iVar)%dat(0:1,nGRU),stat=err)
        case(iLookVarType%ifcSoil); allocate(prog_data_device%var(iVar)%dat(0:nSoil,nGRU),stat=err)
        case(iLookVarType%ifcToto); allocate(prog_data_device%var(iVar)%dat(0:1,nGRU),stat=err)
        ! case(iLookVarType%routing); allocate(prog_data_device%var(iVar)%dat(nTimeDelay,nGRU),stat=err)
        ! case(iLookVarType%outstat); allocate(prog_data_device%var(iVar)%dat(maxvarFreq*2,nGRU),stat=err)
        case(iLookVarType%unknown); allocate(prog_data_device%var(iVar)%dat(1,nGRU),stat=err)  ! unknown=special (and valid) case that is resized later (initialize with one-length vector)
        case default; err=40; 
        print*, "unknownVariableType[name='"//trim(prog_meta(iVar)%varname)//"'; type='"//trim(get_varTypeName(prog_meta(iVar)%vartype))//"']"
      end select
      if (.not. allocated(prog_data_device%var(iVar)%dat)) allocate(prog_data_device%var(iVar)%dat(1,1))
    end do
    do iVar=1,size(prog_data_device%var)
      prog_data_device%var(iVar)%dat = realMissing
    end do

    do iVar=1,size(prog_meta)
      if (.not. allocated(prog_data_device%var(iVar)%dat)) allocate(prog_data_device%var(iVar)%dat(1,1))
    end do

  end subroutine allocate_device_prog_data  

    subroutine allocate_device_prog_data_snow(prog_data_device, nGRU, nSoil)
    USE globalData,only:maxSnowLayers                           ! maximum number of snow layers
    USE globalData,only:realMissing            ! missing real number
        USE var_lookup,only:iLookVarType           ! look up structure for variable typed
    USE get_ixName_module,only:get_varTypeName       ! to access type strings for error messages
    use globalData,only:prog_meta

    implicit none
    type(var_dlength_device), intent(inout) :: prog_data_device
    integer(i4b),intent(in) :: nGRU,nSoil

    integer(i4b) :: nLayers, err,iVar
    nLayers = nSoil + maxSnowLayers+1
        do iVar=1,size(prog_data_device%var)
      select case(prog_meta(iVar)%vartype)
        case(iLookVarType%midSnow); deallocate(prog_data_device%var(iVar)%dat); allocate(prog_data_device%var(iVar)%dat(maxSnowLayers,nGRU),stat=err)
        case(iLookVarType%midToto); deallocate(prog_data_device%var(iVar)%dat); allocate(prog_data_device%var(iVar)%dat(nLayers,nGRU),stat=err)
        case(iLookVarType%ifcSnow); deallocate(prog_data_device%var(iVar)%dat); allocate(prog_data_device%var(iVar)%dat(0:maxSnowLayers,nGRU),stat=err)
        case(iLookVarType%ifcToto); deallocate(prog_data_device%var(iVar)%dat); allocate(prog_data_device%var(iVar)%dat(0:nLayers,nGRU),stat=err)
        case default; cycle;
      end select
      if (.not. allocated(prog_data_device%var(iVar)%dat)) allocate(prog_data_device%var(iVar)%dat(1,1))
      prog_data_device%var(iVar)%dat = realMissing
    end do
    do iVar=1,size(prog_data_device%var)
      prog_data_device%var(iVar)%dat = realMissing
    end do

  end subroutine allocate_device_prog_data_snow  


  subroutine allocate_device_prog_temp(prog_data_device, nGRU, nSoil)
    USE globalData,only:maxSnowLayers                           ! maximum number of snow layers
    use globalData,only:prog_meta

    implicit none
    type(var_dlength_device), intent(inout) :: prog_data_device
    integer(i4b),intent(in) :: nGRU,nSoil

    integer(i4b) :: nLayers, iVar
    nLayers = nSoil + maxSnowLayers+1
    call allocate_device_prog_data(prog_data_device,nGRU,nSoil)
    call allocate_device_prog_data_snow(prog_data_device,nGRU,nSoil)

  end subroutine allocate_device_prog_temp  

  subroutine deallocate_device_prog_data(prog_data_device)
    implicit none
    type(var_dlength_device), intent(inout) :: prog_data_device
    ! integer(i4b),intent(in) :: nGRU,nLayers,nSoil
    integer(i4b) :: iVar
    do iVar=1,size(prog_data_device%var)
      if (allocated(prog_data_device%var(iVar)%dat)) deallocate(prog_data_device%var(iVar)%dat)
    end do
    deallocate(prog_data_device%var)
  
  end subroutine deallocate_device_prog_data
      

  subroutine allocate_device_flux_data(flux_data_device,nSoil,nGRU)
    USE globalData,only:maxSnowLayers                           ! maximum number of snow layers
    use globalData,only:realMissing
    use globalData,only:flux_meta
    USE var_lookup,only:iLookVarType           ! look up structure for variable typed
    USE get_ixName_module,only:get_varTypeName       ! to access type strings for error messages

    type(var_dlength_index_device), intent(inout) :: flux_data_device
    integer(i4b),intent(in) :: nSoil,nGRU

    integer(i4b) :: numScalarFluxData,numFLuxData
    integer(i4b) :: iGRU, iLayer
    integer(i4b) :: iVar, err

    integer(i4b) :: nSnow, nLayers
    nSnow = maxSnowLayers+1
    nLayers = nSoil + nSnow
allocate(flux_data_device%var(size(flux_meta)))

          numScalarFluxData = 0
    do iVar=1,size(flux_meta)
   select case(flux_meta(iVar)%vartype)
    case(iLookVarType%scalarv); 
      numScalarFluxData = numScalarFluxData + 1
      flux_data_device%var(iVar)%ixStart = numScalarFluxData
      flux_data_device%var(iVar)%ixEnd = numScalarFluxData
   end select
  end do

flux_data_device%numScalarData = numScalarFluxData

    numFluxData = numScalarFluxData

        do iVar=1,size(flux_meta)
   select case(flux_meta(iVar)%vartype)
    case(iLookVarType%scalarv); 
    case(iLookVarType%wLength); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nSpecBands
      numFluxData = numFluxData + nSpecBands
    case(iLookVarType%midSnow); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nSnow
      numFluxData = numFluxData + nSnow
    case(iLookVarType%midSoil); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nSoil
      numFluxData = numFluxData + nSoil
    case(iLookVarType%midToto); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nLayers
      numFluxData = numFluxData + nLayers

    case(iLookVarType%ifcSnow); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nSnow + 1
      numFluxData = numFluxData + nSnow + 1
    case(iLookVarType%ifcSoil); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nSoil + 1
      numFluxData = numFluxData + nSoil + 1
    case(iLookVarType%ifcToto); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nLayers + 1
      numFluxData = numFluxData + nLayers + 1
    ! case(iLookVarType%routing); allocate(bvar_data_device%var(iVar)%dat(nTimeDelay,nGRU),stat=err)
!     case(iLookVarType%outstat); allocate(bvar_data_device%var(iVar)%dat(maxvarFreq*2,nGRU),stat=err)
!     case(iLookVarType%unknown); allocate(bvar_data_device%var(iVar)%dat(1,nGRU),stat=err)  ! unknown=special (and valid) case that is resized later (initialize with one-length vector)
    case default; err=40; 
      print*, "unknownVariableType[name='"//trim(flux_meta(iVar)%varname)//"'; type='"//trim(get_varTypeName(flux_meta(iVar)%vartype))//"']"
   end select
  end do



  flux_data_device%numData = numFluxData
    allocate(flux_data_device%dat(flux_data_device%numData,nGRU))
        flux_data_device%dat = realMissing
  end subroutine allocate_device_flux_data

  subroutine allocate_device_flux_Mask(flux_data_device,nSoil,nGRU)
    USE globalData,only:maxSnowLayers                           ! maximum number of snow layers
    use globalData,only:flux_meta
    USE var_lookup,only:iLookVarType           ! look up structure for variable typed
    USE get_ixName_module,only:get_varTypeName       ! to access type strings for error messages

    type(var_flagVec_index_device), intent(inout) :: flux_data_device
    integer(i4b),intent(in) :: nSoil,nGRU
    integer(i4b) :: nSnow, nLayers

    integer(i4b) :: iGRU, iLayer, iVar
    integer(i4b) :: err, numScalarFluxData, numFluxData
    nSnow = maxSnowLayers+1
    nLayers = nSoil + nSnow
allocate(flux_data_device%var(size(flux_meta)))

          numScalarFluxData = 0
    do iVar=1,size(flux_meta)
   select case(flux_meta(iVar)%vartype)
    case(iLookVarType%scalarv); 
      numScalarFluxData = numScalarFluxData + 1
      flux_data_device%var(iVar)%ixStart = numScalarFluxData
      flux_data_device%var(iVar)%ixEnd = numScalarFluxData
   end select
  end do

flux_data_device%numScalarData = numScalarFluxData

    numFluxData = numScalarFluxData

        do iVar=1,size(flux_meta)
   select case(flux_meta(iVar)%vartype)
    case(iLookVarType%scalarv); 
    case(iLookVarType%wLength); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nSpecBands
      numFluxData = numFluxData + nSpecBands
    case(iLookVarType%midSnow); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nSnow
      numFluxData = numFluxData + nSnow
    case(iLookVarType%midSoil); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nSoil
      numFluxData = numFluxData + nSoil
    case(iLookVarType%midToto); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nLayers
      numFluxData = numFluxData + nLayers

    case(iLookVarType%ifcSnow); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nSnow + 1
      numFluxData = numFluxData + nSnow + 1
    case(iLookVarType%ifcSoil); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nSoil + 1
      numFluxData = numFluxData + nSoil + 1
    case(iLookVarType%ifcToto); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nLayers + 1
      numFluxData = numFluxData + nLayers + 1
    ! case(iLookVarType%routing); allocate(bvar_data_device%var(iVar)%dat(nTimeDelay,nGRU),stat=err)
!     case(iLookVarType%outstat); allocate(bvar_data_device%var(iVar)%dat(maxvarFreq*2,nGRU),stat=err)
!     case(iLookVarType%unknown); allocate(bvar_data_device%var(iVar)%dat(1,nGRU),stat=err)  ! unknown=special (and valid) case that is resized later (initialize with one-length vector)
    case default; err=40; 
      print*, "unknownVariableType[name='"//trim(flux_meta(iVar)%varname)//"'; type='"//trim(get_varTypeName(flux_meta(iVar)%vartype))//"']"
   end select
  end do


  flux_data_device%numData = numFluxData
    allocate(flux_data_device%dat(flux_data_device%numData,nGRU))

  end subroutine allocate_device_flux_Mask

    subroutine allocate_device_flux_Count(flux_data_device,nSoil,nGRU)
    USE globalData,only:maxSnowLayers                           ! maximum number of snow layers
    use globalData,only:flux_meta
    USE var_lookup,only:iLookVarType           ! look up structure for variable typed
    USE get_ixName_module,only:get_varTypeName       ! to access type strings for error messages

    type(var_ilength_index_device), intent(inout) :: flux_data_device
    integer(i4b),intent(in) :: nSoil,nGRU

    integer(i4b) :: iGRU, iLayer
    integer(i4b) :: nSnow, nLayers
    integer(i4b) :: iVar, err, numFluxData,numScalarFluxData
    nSnow = maxSnowLayers+1
    nLayers = nSnow + nSoil
allocate(flux_data_device%var(size(flux_meta)))

          numScalarFluxData = 0
    do iVar=1,size(flux_meta)
   select case(flux_meta(iVar)%vartype)
    case(iLookVarType%scalarv); 
      numScalarFluxData = numScalarFluxData + 1
      flux_data_device%var(iVar)%ixStart = numScalarFluxData
      flux_data_device%var(iVar)%ixEnd = numScalarFluxData
   end select
  end do

flux_data_device%numScalarData = numScalarFluxData

    numFluxData = numScalarFluxData

        do iVar=1,size(flux_meta)
   select case(flux_meta(iVar)%vartype)
    case(iLookVarType%scalarv); 
    case(iLookVarType%wLength); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nSpecBands
      numFluxData = numFluxData + nSpecBands
    case(iLookVarType%midSnow); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nSnow
      numFluxData = numFluxData + nSnow
    case(iLookVarType%midSoil); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nSoil
      numFluxData = numFluxData + nSoil
    case(iLookVarType%midToto); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nLayers
      numFluxData = numFluxData + nLayers

    case(iLookVarType%ifcSnow); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nSnow + 1
      numFluxData = numFluxData + nSnow + 1
    case(iLookVarType%ifcSoil); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nSoil + 1
      numFluxData = numFluxData + nSoil + 1
    case(iLookVarType%ifcToto); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nLayers + 1
      numFluxData = numFluxData + nLayers + 1
    ! case(iLookVarType%routing); allocate(bvar_data_device%var(iVar)%dat(nTimeDelay,nGRU),stat=err)
!     case(iLookVarType%outstat); allocate(bvar_data_device%var(iVar)%dat(maxvarFreq*2,nGRU),stat=err)
!     case(iLookVarType%unknown); allocate(bvar_data_device%var(iVar)%dat(1,nGRU),stat=err)  ! unknown=special (and valid) case that is resized later (initialize with one-length vector)
    case default; err=40; 
      print*, "unknownVariableType[name='"//trim(flux_meta(iVar)%varname)//"'; type='"//trim(get_varTypeName(flux_meta(iVar)%vartype))//"']"
   end select
  end do


  flux_data_device%numData = numFluxData
      allocate(flux_data_device%dat(flux_data_device%numData,nGRU))

  end subroutine allocate_device_flux_Count

    subroutine allocate_device_flux2state(flux_data_device, flux_data,nSoil)
    USE globalData,only:maxSnowLayers                           ! maximum number of snow layers
    use globalData,only:flux_meta
    USE var_lookup,only:iLookVarType           ! look up structure for variable typed
    USE get_ixName_module,only:get_varTypeName       ! to access type strings for error messages

    type(var_stateVec_index_device), intent(inout) :: flux_data_device
    type(flux2state), intent(in) :: flux_data(:)
    integer(i4b),intent(in) :: nSoil

    integer(i4b) :: iVar
    integer(i4b) :: nSnow, nLayers
    integer(i4b) :: err, numFluxData, numScalarFluxData
    nSnow = maxSnowLayers+1
    nLayers = nSnow + nSoil
allocate(flux_data_device%var(size(flux_meta)))

          numScalarFluxData = 0
    do iVar=1,size(flux_meta)
   select case(flux_meta(iVar)%vartype)
    case(iLookVarType%scalarv); 
      numScalarFluxData = numScalarFluxData + 1
      flux_data_device%var(iVar)%ixStart = numScalarFluxData
      flux_data_device%var(iVar)%ixEnd = numScalarFluxData
   end select
  end do

flux_data_device%numScalarData = numScalarFluxData

    numFluxData = numScalarFluxData

        do iVar=1,size(flux_meta)
   select case(flux_meta(iVar)%vartype)
    case(iLookVarType%scalarv); 
    case(iLookVarType%wLength); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nSpecBands
      numFluxData = numFluxData + nSpecBands
    case(iLookVarType%midSnow); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nSnow
      numFluxData = numFluxData + nSnow
    case(iLookVarType%midSoil); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nSoil
      numFluxData = numFluxData + nSoil
    case(iLookVarType%midToto); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nLayers
      numFluxData = numFluxData + nLayers

    case(iLookVarType%ifcSnow); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nSnow + 1
      numFluxData = numFluxData + nSnow + 1
    case(iLookVarType%ifcSoil); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nSoil + 1
      numFluxData = numFluxData + nSoil + 1
    case(iLookVarType%ifcToto); 
      flux_data_device%var(iVar)%ixStart = numFluxData + 1
      flux_data_device%var(iVar)%ixEnd = numFluxData + nLayers + 1
      numFluxData = numFluxData + nLayers + 1
    ! case(iLookVarType%routing); allocate(bvar_data_device%var(iVar)%dat(nTimeDelay,nGRU),stat=err)
!     case(iLookVarType%outstat); allocate(bvar_data_device%var(iVar)%dat(maxvarFreq*2,nGRU),stat=err)
!     case(iLookVarType%unknown); allocate(bvar_data_device%var(iVar)%dat(1,nGRU),stat=err)  ! unknown=special (and valid) case that is resized later (initialize with one-length vector)
    case default; err=40; 
      print*, "unknownVariableType[name='"//trim(flux_meta(iVar)%varname)//"'; type='"//trim(get_varTypeName(flux_meta(iVar)%vartype))//"']"
   end select
  end do



  flux_data_device%numData = numFluxData

    allocate(flux_data_device%state1(flux_data_device%numData))
    allocate(flux_data_device%state2(flux_data_device%numData))

    do iVar=1,size(flux_meta)
      flux_data_device%state1(flux_data_device%var(iVar)%ixStart:flux_data_device%var(iVar)%ixEnd) = flux_data(iVar)%state1
      flux_data_device%state2(flux_data_device%var(iVar)%ixStart:flux_data_device%var(iVar)%ixEnd) = flux_data(iVar)%state2
    end do

  end subroutine allocate_device_flux2state


  subroutine allocate_device_flux_prev(flux_data_device,nSoil,nGRU)
    USE globalData,only:maxSnowLayers                           ! maximum number of snow layers
    use globalData,only:flux_meta
    USE var_lookup,only:iLookVarType           ! look up structure for variable typed
    USE get_ixName_module,only:get_varTypeName       ! to access type strings for error messages

    type(var_dlength_index_device), intent(inout) :: flux_data_device
    integer(i4b),intent(in) :: nSoil,nGRU

    integer(i4b) :: iGRU, iLayer,numScalarFluxData
    integer(i4b) :: nSnow
    integer(i4b) :: nLayers
    integer(i4b) :: iVar, err, numFluxData
    nSnow = maxSnowLayers+1
    nLayers = maxSnowLayers+1 + nSoil
    call allocate_device_flux_data(flux_data_device,nSoil,nGRU)
    flux_data_device%dat = 0._rkind

  end subroutine allocate_device_flux_prev

  subroutine deallocate_device_flux_data(flux_data_device)
    type(var_dlength_index_device), intent(inout) :: flux_data_device
    deallocate(flux_data_device%dat)

  end subroutine deallocate_device_flux_data
    
  subroutine allocate_device_data(meta,data,nGRU,nSoil,nLayers,nSnow)
    USE var_lookup,only:iLookVarType           ! look up structure for variable typed
    USE get_ixName_module,only:get_varTypeName       ! to access type strings for error messages
    use globalData,only:realMissing
    use globalData,only:nTimeDelay
    USE var_lookup,only:maxvarFreq             ! allocation dimension (output frequency)

    implicit none
    type(var_dlength_device), intent(inout) :: data
    type(var_info) :: meta(:)
    integer(i4b),intent(in) :: nGRU,nSoil,nLayers,nSnow
      
    integer(i4b) :: iGRU, iVar, err
    allocate(data%var(size(meta)))
    do iVar=1,size(meta)
      select case(meta(iVar)%vartype)
        case(iLookVarType%scalarv); allocate(data%var(iVar)%dat(1,nGRU),stat=err)
        case(iLookVarType%wLength); allocate(data%var(iVar)%dat(nSpecBands,nGRU),stat=err)
        case(iLookVarType%midSnow); allocate(data%var(iVar)%dat(nSnow,nGRU),stat=err)
        case(iLookVarType%midSoil); allocate(data%var(iVar)%dat(nSoil,nGRU),stat=err)
        case(iLookVarType%midToto); allocate(data%var(iVar)%dat(nLayers,nGRU),stat=err)
        case(iLookVarType%ifcSnow); allocate(data%var(iVar)%dat(0:nSnow,nGRU),stat=err)
        case(iLookVarType%ifcSoil); allocate(data%var(iVar)%dat(0:nSoil,nGRU),stat=err)
        case(iLookVarType%ifcToto); allocate(data%var(iVar)%dat(0:nLayers,nGRU),stat=err)
        case(iLookVarType%routing); allocate(data%var(iVar)%dat(nTimeDelay,nGRU),stat=err)
        case(iLookVarType%outstat); allocate(data%var(iVar)%dat(maxvarFreq*2,nGRU),stat=err)
        case(iLookVarType%unknown); allocate(data%var(iVar)%dat(1,nGRU),stat=err)  ! unknown=special (and valid) case that is resized later (initialize with one-length vector)
        case default; err=40; 
        print*, "unknownVariableType[name='"//trim(meta(iVar)%varname)//"'; type='"//trim(get_varTypeName(meta(iVar)%vartype))//"']"
      end select
      if (.not. allocated(data%var(iVar)%dat)) allocate(data%var(iVar)%dat(1,1))
    end do
    do iVar=1,size(data%var)
      data%var(iVar)%dat = realMissing
    end do

  end subroutine allocate_device_data
   
  subroutine deallocate_device_data(data)
    type(var_dlength_device), intent(inout) :: data
    integer(i4b) :: iVar
    do iVar=1,size(data%var)
      deallocate(data%var(iVar)%dat)
    end do
    deallocate(data%var)

  end subroutine deallocate_device_data

  subroutine allocate_device_diag_data_snow(diag_data_device, nGRU, nSoil)
    use globalData,only:maxSnowLayers,realMissing
        USE var_lookup,only:iLookVarType           ! look up structure for variable typed
    USE get_ixName_module,only:get_varTypeName       ! to access type strings for error messages
          use globalData,only:diag_meta

    implicit none
    type(var_dlength_device), intent(inout) :: diag_data_device
    integer(i4b),intent(in) :: nGRU,nSoil

    integer(i4b) :: nLayers, nSnow
    integer(i4b) :: iGRU, iVar
    integer(i4b) :: err

    nLayers = nSoil + maxSnowLayers+1
    nSnow = maxSnowLayers+1

    do iVar=1,size(diag_data_device%var)
      select case(diag_meta(iVar)%vartype)
        case(iLookVarType%midSnow); deallocate(diag_data_device%var(iVar)%dat); allocate(diag_data_device%var(iVar)%dat(nSnow,nGRU),stat=err)
        case(iLookVarType%midToto); deallocate(diag_data_device%var(iVar)%dat); allocate(diag_data_device%var(iVar)%dat(nLayers,nGRU),stat=err)
        case(iLookVarType%ifcSnow); deallocate(diag_data_device%var(iVar)%dat); allocate(diag_data_device%var(iVar)%dat(0:nSnow,nGRU),stat=err)
        case(iLookVarType%ifcToto); deallocate(diag_data_device%var(iVar)%dat); allocate(diag_data_device%var(iVar)%dat(0:nLayers,nGRU),stat=err)
        case default; cycle
      end select
      if (.not. allocated(diag_data_device%var(iVar)%dat)) allocate(diag_data_device%var(iVar)%dat(1,1))
      diag_data_device%var(iVar)%dat = realMissing
    end do


    ! allocate(diag_data_device%mLayerEnthTemp(nLayers,nGRU))
    ! allocate(diag_data_device%mLayerFracLiqSnow(nSnow,nGRU))
    ! allocate(diag_data_device%mLayerThetaResid(nSnow,nGRU))
    ! allocate(diag_data_device%mLayerPoreSpace(nSnow,nGRU))
    ! allocate(diag_data_device%mLayerMeltFreeze(nLayers,nGRU))
    ! allocate(diag_data_device%mLayerVolFracAir(nLayers,nGRU))
    ! allocate(diag_data_device%balanceLayerNrg(nLayers,nGRU))
    ! allocate(diag_data_device%balanceLayerMass(nLayers,nGRU))

  !     diag_data_device%mLayerEnthTemp = realMissing
  ! diag_data_device%mLayerFracLiqSnow = realMissing
  ! diag_data_device%mLayerThetaResid = realMissing
  ! diag_data_device%mLayerPoreSpace = realMissing
  ! diag_data_device%mLayerMeltFreeze = realMissing

    ! diag_data_device%mLayerVolFracAir = realMissing
    !   diag_data_device%balanceLayerNrg = realMissing
    !   diag_data_device%balanceLayerMass = realMissing

  end subroutine allocate_device_diag_data_snow


    subroutine allocate_device_diag_data(diag_data_device, nGRU, nSoil)
      use globalData,only:realMissing
          use globalData,only:diag_meta
    USE var_lookup,only:iLookVarType           ! look up structure for variable typed
    USE get_ixName_module,only:get_varTypeName       ! to access type strings for error messages

    implicit none
    type(var_dlength_device), intent(inout) :: diag_data_device
    integer(i4b),intent(in) :: nGRU,nSoil
    integer(i4b) :: iVar, err


    allocate(diag_data_device%var(size(diag_meta)))
    do iVar=1,size(diag_data_device%var)
      select case(diag_meta(iVar)%vartype)
        case(iLookVarType%scalarv); allocate(diag_data_device%var(iVar)%dat(1,nGRU),stat=err)
        case(iLookVarType%wLength); allocate(diag_data_device%var(iVar)%dat(nSpecBands,nGRU),stat=err)
        case(iLookVarType%midSnow); allocate(diag_data_device%var(iVar)%dat(1,nGRU),stat=err)
        case(iLookVarType%midSoil); allocate(diag_data_device%var(iVar)%dat(nSoil,nGRU),stat=err)
        case(iLookVarType%midToto); allocate(diag_data_device%var(iVar)%dat(1,nGRU),stat=err)
        case(iLookVarType%ifcSnow); allocate(diag_data_device%var(iVar)%dat(0:1,nGRU),stat=err)
        case(iLookVarType%ifcSoil); allocate(diag_data_device%var(iVar)%dat(0:nSoil,nGRU),stat=err)
        case(iLookVarType%ifcToto); allocate(diag_data_device%var(iVar)%dat(0:1,nGRU),stat=err)
        ! case(iLookVarType%routing); allocate(diag_data_device%var(iVar)%dat(nTimeDelay,nGRU),stat=err)
        ! case(iLookVarType%outstat); allocate(diag_data_device%var(iVar)%dat(maxvarFreq*2,nGRU),stat=err)
        case(iLookVarType%unknown); allocate(diag_data_device%var(iVar)%dat(1,nGRU),stat=err)  ! unknown=special (and valid) case that is resized later (initialize with one-length vector)
        case default; err=40; 
        print*, "unknownVariableType[name='"//trim(diag_meta(iVar)%varname)//"'; type='"//trim(get_varTypeName(diag_meta(iVar)%vartype))//"']"
      end select
      if (.not. allocated(diag_data_device%var(iVar)%dat)) allocate(diag_data_device%var(iVar)%dat(1,1))
    end do
    do iVar=1,size(diag_data_device%var)
      diag_data_device%var(iVar)%dat = realMissing
    end do

    ! diag_data_device%numFluxCalls = realMissing
    ! diag_data_device%wallClockTime = realMissing
    ! diag_data_device%meanStepSize = realMissing

    ! diag_data_device%numSteps = realMissing
    ! diag_data_device%numResEvals = realMissing
    ! diag_data_device%numLinSolvSetups = realMissing
    ! diag_data_device%numErrTestFails = realMissing
    ! diag_data_device%kLast = realMissing
    ! diag_data_device%kCur = realMissing
    ! diag_data_device%hInitUsed = realMissing
    ! diag_data_device%hLast = realMissing
    ! diag_data_device%hCur = realMissing
    ! diag_data_device%tCur = realMissing

  end subroutine allocate_device_diag_data


      subroutine allocate_device_diag_temp(diag_data_device, nGRU, nSoil)
    use globalData,only:maxSnowLayers
    implicit none
    type(var_dlength_device), intent(inout) :: diag_data_device
    integer(i4b),intent(in) :: nGRU,nSoil

    integer(i4b) :: nLayers, nSnow
    integer(i4b) :: iVar

    nLayers = nSoil + maxSnowLayers+1
    nSnow = maxSnowLayers+1
    call allocate_device_diag_data(diag_data_device, nGRU, nSoil)
    call allocate_device_diag_data_snow(diag_data_device, nGRU, nSoil)



  end subroutine allocate_device_diag_temp
  subroutine deallocate_device_diag_data(diag_data_device)
    type(var_dlength_device), intent(inout) :: diag_data_device
    integer(i4b) :: iVar
    do iVar=1,size(diag_data_device%var)
      deallocate(diag_data_device%var(iVar)%dat)
    end do
    deallocate(diag_data_device%var)
    ! deallocate(diag_data_device%scalarExposedLAI)
    ! deallocate(diag_data_device%scalarExposedSAI)
    ! deallocate(diag_data_device%scalarAdjMeasHeight)
    ! deallocate(diag_data_device%scalarCanopyIceMax)
    ! deallocate(diag_data_device%scalarCanopyLiqMax)
    ! deallocate(diag_data_device%scalarGrowingSeasonIndex)
    ! deallocate(diag_data_device%scalarVolHtCap_air)
    ! deallocate(diag_data_device%scalarVolHtCap_ice)
    ! deallocate(diag_data_device%scalarVolHtCap_soil)
    ! deallocate(diag_data_device%scalarVolHtCap_water)
    ! deallocate(diag_data_device%scalarLambda_drysoil)
    ! deallocate(diag_data_device%scalarLambda_wetsoil)
    ! deallocate(diag_data_device%scalarCanopyEnthTemp)
    ! deallocate(diag_data_device%mLayerEnthTemp)
    ! deallocate(diag_data_device%scalarTotalSoilEnthalpy)
    ! deallocate(diag_data_device%scalarTotalSnowEnthalpy)
    ! deallocate(diag_data_device%scalarVPair)
    ! deallocate(diag_data_device%scalarVP_CanopyAir)
    ! deallocate(diag_data_device%scalarTwetbulb)
    ! deallocate(diag_data_device%scalarSnowfallTemp)
    ! deallocate(diag_data_device%scalarNewSnowDensity)
    ! deallocate(diag_data_device%scalarO2air)
    ! deallocate(diag_data_device%scalarCO2air)
    ! deallocate(diag_data_device%windspd_x)
    ! deallocate(diag_data_device%windspd_y)
    ! deallocate(diag_data_device%scalarCosZenith)
    ! deallocate(diag_data_device%scalarFractionDirect)
    ! deallocate(diag_data_device%scalarCanopySunlitFraction)
    ! deallocate(diag_data_device%scalarCanopySunlitLAI)
    ! deallocate(diag_data_device%scalarCanopyShadedLAI)
    ! deallocate(diag_data_device%spectralAlbGndDirect)
    ! deallocate(diag_data_device%spectralAlbGndDiffuse)
    ! deallocate(diag_data_device%scalarGroundAlbedo)
    ! deallocate(diag_data_device%scalarLatHeatSubVapCanopy)
    ! deallocate(diag_data_device%scalarLatHeatSubVapGround)
    ! deallocate(diag_data_device%scalarSatVP_CanopyTemp)
    ! deallocate(diag_data_device%scalarSatVP_GroundTemp)
    ! deallocate(diag_data_device%scalarZ0Canopy)
    ! deallocate(diag_data_device%scalarWindReductionFactor)
    ! deallocate(diag_data_device%scalarZeroPlaneDisplacement)
    ! deallocate(diag_data_device%scalarRiBulkCanopy)
    ! deallocate(diag_data_device%scalarRiBulkGround)
    ! deallocate(diag_data_device%scalarCanopyStabilityCorrection)
    ! deallocate(diag_data_device%scalarGroundStabilityCorrection)
    ! deallocate(diag_data_device%scalarIntercellularCO2Sunlit)
    ! deallocate(diag_data_device%scalarIntercellularCO2Shaded)
    ! deallocate(diag_data_device%scalarTranspireLim)
    ! deallocate(diag_data_device%scalarTranspireLimAqfr)
    ! deallocate(diag_data_device%scalarFoliageNitrogenFactor)
    ! deallocate(diag_data_device%scalarSoilRelHumidity)
    ! deallocate(diag_data_device%mLayerTranspireLim)
    ! deallocate(diag_data_device%mLayerRootDensity)
    ! deallocate(diag_data_device%scalarAquiferRootFrac)
    ! deallocate(diag_data_device%scalarFracLiqVeg)
    ! deallocate(diag_data_device%scalarCanopyWetFraction)
    ! deallocate(diag_data_device%scalarSnowAge)
    ! deallocate(diag_data_device%scalarGroundSnowFraction)
    ! deallocate(diag_data_device%spectralSnowAlbedoDirect)
    ! deallocate(diag_data_device%mLayerFracLiqSnow)
    ! deallocate(diag_data_device%mLayerThetaResid)
    ! deallocate(diag_data_device%mLayerPoreSpace)
    ! deallocate(diag_data_device%mLayerMeltFreeze)
    ! deallocate(diag_data_device%scalarInfilArea)
    ! deallocate(diag_data_device%scalarFrozenArea)
    ! deallocate(diag_data_device%scalarSoilControl)
    ! deallocate(diag_data_device%mLayerVolFracAir)
    ! deallocate(diag_data_device%mLayerTcrit)
    ! deallocate(diag_data_device%mLayerCompress)
    ! deallocate(diag_data_device%scalarSoilCompress)
    ! deallocate(diag_data_device%mLayerMatricHeadLiq)
    ! deallocate(diag_data_device%scalarTotalSoilLiq)
    ! deallocate(diag_data_device%scalarTotalSoilIce)
    ! deallocate(diag_data_device%scalarTotalSoilWat)

    ! deallocate(diag_data_device%scalarVGn_m)
    ! deallocate(diag_data_device%scalarKappa)
    ! deallocate(diag_data_device%scalarVolLatHt_fus)

    ! deallocate(diag_data_device%balanceCasNrg)
    ! deallocate(diag_data_device%balanceVegNrg)
    ! deallocate(diag_data_device%balanceLayerNrg)
    ! deallocate(diag_data_device%balanceSnowNrg)
    ! deallocate(diag_data_device%balanceSoilNrg)
    ! deallocate(diag_data_device%balanceVegMass)
    ! deallocate(diag_data_device%balanceLayerMass)
    ! deallocate(diag_data_device%balanceSnowMass)
    ! deallocate(diag_data_device%balanceSoilMass)
    ! deallocate(diag_data_device%balanceAqMass)
       
  end subroutine deallocate_device_diag_data

  subroutine allocate_device_bvar_data(bvar_data_device,nGRU)
    use globalData,only:nTimeDelay
    USE globalData,only:bvar_meta                     ! metadata structures
    USE var_lookup,only:iLookVarType           ! look up structure for variable typed
    USE get_ixName_module,only:get_varTypeName       ! to access type strings for error messages

    implicit none
    type(var_dlength_device),intent(inout) :: bvar_data_device
    integer(i4b),intent(in) :: nGRU
    integer(i4b) :: iGRU,iVar
    integer(i4b) :: err
    integer(i4b) :: nLayers,nSnow,nSoil,maxVarFreq,nSpecBand

!     allocate(bvar_data_device%basin__AquiferStorage(nGRU))
!     allocate(bvar_data_device%basin__SurfaceRunoff(nGRU))
! allocate(bvar_data_device%basin__ColumnOutflow(nGRU))
! allocate(bvar_data_device%basin__AquiferRecharge(nGRU))
! allocate(bvar_data_device%basin__AquiferBaseflow(nGRU))
! allocate(bvar_data_device%basin__AquiferTranspire(nGRU))
! allocate(bvar_data_device%basin__TotalRunoff(nGRU))
! allocate(bvar_data_device%basin__SoilDrainage(nGRU))
! allocate(bvar_data_device%basin__totalArea(nGRU))
! allocate(bvar_data_device%routingRunoffFuture(nTimeDelay,nGRU))
! allocate(bvar_data_device%routingFractionFuture(nTimeDelay,nGRU))
! allocate(bvar_data_device%averageInstantRunoff(nGRU))
! allocate(bvar_data_device%averageRoutedRunoff(nGRU))

allocate(bvar_data_device%var(size(bvar_meta)))
do iVar=1,size(bvar_meta)
   select case(bvar_meta(iVar)%vartype)
    case(iLookVarType%scalarv); allocate(bvar_data_device%var(iVar)%dat(1,nGRU),stat=err)
!     case(iLookVarType%wLength); allocate(bvar_data_device%var(iVar)%dat(nSpecBand,nGRU),stat=err)
!     case(iLookVarType%midSnow); allocate(bvar_data_device%var(iVar)%dat(nSnow,nGRU),stat=err)
!     case(iLookVarType%midSoil); allocate(bvar_data_device%var(iVar)%dat(nSoil,nGRU),stat=err)
!     case(iLookVarType%midToto); allocate(bvar_data_device%var(iVar)%dat(nLayers,nGRU),stat=err)
!     case(iLookVarType%ifcSnow); allocate(bvar_data_device%var(iVar)%dat(0:nSnow,nGRU),stat=err)
!     case(iLookVarType%ifcSoil); allocate(bvar_data_device%var(iVar)%dat(0:nSoil,nGRU),stat=err)
!     case(iLookVarType%ifcToto); allocate(bvar_data_device%var(iVar)%dat(0:nLayers,nGRU),stat=err)
    case(iLookVarType%routing); allocate(bvar_data_device%var(iVar)%dat(nTimeDelay,nGRU),stat=err)
!     case(iLookVarType%outstat); allocate(bvar_data_device%var(iVar)%dat(maxvarFreq*2,nGRU),stat=err)
!     case(iLookVarType%unknown); allocate(bvar_data_device%var(iVar)%dat(1,nGRU),stat=err)  ! unknown=special (and valid) case that is resized later (initialize with one-length vector)
    case default; err=40; 
      print*, "unknownVariableType[name='"//trim(bvar_meta(iVar)%varname)//"'; type='"//trim(get_varTypeName(bvar_meta(iVar)%vartype))//"']"
   end select
  end do

! allocate(bvar_data_device%var(iLookBVAR%basin__AquiferStorage)%dat(1,nGRU))
! allocate(bvar_data_device%var(iLookBVAR%basin__SurfaceRunoff)%dat(1,nGRU))
! allocate(bvar_data_device%var(iLookBVAR%basin__ColumnOutflow)%dat(1,nGRU))
! allocate(bvar_data_device%var(iLookBVAR%basin__AquiferRecharge)%dat(1,nGRU))
! allocate(bvar_data_device%var(iLookBVAR%basin__AquiferBaseflow)%dat(1,nGRU))
! allocate(bvar_data_device%var(iLookBVAR%basin__AquiferTranspire)%dat(1,nGRU))
! allocate(bvar_data_device%var(iLookBVAR%basin__TotalRunoff)%dat(1,nGRU))
! allocate(bvar_data_device%var(iLookBVAR%basin__SoilDrainage)%dat(1,nGRU))
! allocate(bvar_data_device%var(iLookBVAR%basin__totalArea)%dat(1,nGRU))
! allocate(bvar_data_device%var(iLookBVAR%routingRunoffFuture)%dat(nTimeDelay,nGRU))
! allocate(bvar_data_device%var(iLookBVAR%routingFractionFuture)%dat(nTimeDelay,nGRU))
! allocate(bvar_data_device%var(iLookBVAR%averageInstantRunoff)%dat(1,nGRU))
! allocate(bvar_data_device%var(iLookBVAR%averageRoutedRunoff)%dat(1,nGRU))
do iVar=1,size(bvar_meta)
  if (.not.allocated(bvar_data_device%var(iVar)%dat)) allocate(bvar_data_device%var(iVar)%dat(1,1))
end do

  end subroutine allocate_device_bvar_data

  subroutine deallocate_device_bvar_data(bvar_data_device)
    type(var_dlength_device),intent(inout) :: bvar_data_device
    integer(i4b) :: iVar
        
    do iVar=1,size(bvar_data_device%var)
      deallocate(bvar_data_device%var(iVar)%dat)
    end do
    deallocate(bvar_data_device%var)
  end subroutine deallocate_device_bvar_data

  subroutine allocate_device_forc_data(forc_data_device,nGRU)
    use globalData,only:realMissing
    use globalData,only:forc_meta
    implicit none
    type(var_d_device),intent(inout) :: forc_data_device
    integer(i4b) :: nGRU
    integer(i4b) :: iVar

    allocate(forc_data_device%var(size(forc_meta)))
    do iVar=1,size(forc_meta)
      allocate(forc_data_device%var(iVar)%dat(nGRU))
      forc_data_device%var(iVar)%dat = realMissing
    end do

  end subroutine allocate_device_forc_data
          

  subroutine deallocate_device_forc_data(forc_data_device)
    type(var_d_device),intent(inout) :: forc_data_device
    integer(i4b) :: iVar

    do iVar=1,size(forc_data_device%var)
      deallocate(forc_data_device%var(iVar)%dat)
    end do
    deallocate(forc_data_device%var)
  end subroutine deallocate_device_forc_data
    
  subroutine allocate_device_decisions(device_decisions)
    USE globalData,only:model_decisions ! model decision structure
    USE var_lookup,only:iLookDECISIONS  ! named variables for elements of the decision structure
    use globalData,only:urbanVegCategory
    use globalData,only:data_step
    use globalData,only:refJulDay
    use summaFileManager,only:NC_TIME_ZONE
    implicit none

    type(decisions_device) :: device_decisions
    device_decisions%true = .true.
    device_decisions%false = .false.
    device_decisions%one = 1
        
    device_decisions%soilCatTbl = model_decisions(iLookDECISIONS%soilCatTbl)%iDecision
    device_decisions%vegeParTbl = model_decisions(iLookDECISIONS%vegeParTbl)%iDecision
    device_decisions%soilStress = model_decisions(iLookDECISIONS%soilStress)%iDecision
    device_decisions%stomResist = model_decisions(iLookDECISIONS%stomResist)%iDecision
    device_decisions%bbTempFunc = model_decisions(iLookDECISIONS%bbTempFunc)%iDecision
    device_decisions%bbHumdFunc = model_decisions(iLookDECISIONS%bbHumdFunc)%iDecision
    device_decisions%bbElecFunc = model_decisions(iLookDECISIONS%bbElecFunc)%iDecision
    device_decisions%bbCO2point = model_decisions(iLookDECISIONS%bbCO2point)%iDecision
    device_decisions%bbNumerics = model_decisions(iLookDECISIONS%bbNumerics)%iDecision
    device_decisions%bbAssimFnc = model_decisions(iLookDECISIONS%bbAssimFnc)%iDecision
    device_decisions%bbCanIntg8 = model_decisions(iLookDECISIONS%bbCanIntg8)%iDecision
    device_decisions%num_method = model_decisions(iLookDECISIONS%num_method)%iDecision
    device_decisions%fDerivMeth = model_decisions(iLookDECISIONS%fDerivMeth)%iDecision
    device_decisions%LAI_method = model_decisions(iLookDECISIONS%LAI_method)%iDecision
    device_decisions%cIntercept = model_decisions(iLookDECISIONS%cIntercept)%iDecision
    device_decisions%f_Richards = model_decisions(iLookDECISIONS%f_Richards)%iDecision
    device_decisions%groundwatr = model_decisions(iLookDECISIONS%groundwatr)%iDecision
    device_decisions%hc_profile = model_decisions(iLookDECISIONS%hc_profile)%iDecision
    device_decisions%bcUpprTdyn = model_decisions(iLookDECISIONS%bcUpprTdyn)%iDecision
    device_decisions%bcLowrTdyn = model_decisions(iLookDECISIONS%bcLowrTdyn)%iDecision
    device_decisions%bcUpprSoiH = model_decisions(iLookDECISIONS%bcUpprSoiH)%iDecision
    device_decisions%bcLowrSoiH = model_decisions(iLookDECISIONS%bcLowrSoiH)%iDecision
    device_decisions%veg_traits = model_decisions(iLookDECISIONS%veg_traits)%iDecision
    device_decisions%rootProfil = model_decisions(iLookDECISIONS%rootProfil)%iDecision
    device_decisions%canopyEmis = model_decisions(iLookDECISIONS%canopyEmis)%iDecision
    device_decisions%snowIncept = model_decisions(iLookDECISIONS%snowIncept)%iDecision
    device_decisions%snowUnload = model_decisions(iLookDECISIONS%snowUnload)%iDecision
    device_decisions%windPrfile = model_decisions(iLookDECISIONS%windPrfile)%iDecision
    device_decisions%astability = model_decisions(iLookDECISIONS%astability)%iDecision
    device_decisions%canopySrad = model_decisions(iLookDECISIONS%canopySrad)%iDecision
    device_decisions%alb_method = model_decisions(iLookDECISIONS%alb_method)%iDecision
    device_decisions%snowLayers = model_decisions(iLookDECISIONS%snowLayers)%iDecision
    device_decisions%compaction = model_decisions(iLookDECISIONS%compaction)%iDecision
    device_decisions%thCondSnow = model_decisions(iLookDECISIONS%thCondSnow)%iDecision
    device_decisions%thCondSoil = model_decisions(iLookDECISIONS%thCondSoil)%iDecision
    device_decisions%spatial_gw = model_decisions(iLookDECISIONS%spatial_gw)%iDecision
    device_decisions%subRouting = model_decisions(iLookDECISIONS%subRouting)%iDecision
    device_decisions%snowDenNew = model_decisions(iLookDECISIONS%snowDenNew)%iDecision
    device_decisions%nrgConserv = model_decisions(iLookDECISIONS%nrgConserv)%iDecision
    device_decisions%aquiferIni = model_decisions(iLookDECISIONS%aquiferIni)%iDecision
    device_decisions%infRateMax = model_decisions(iLookDECISIONS%infRateMax)%iDecision
    device_decisions%surfRun_IE = model_decisions(iLookDECISIONS%surfRun_IE)%iDecision
    device_decisions%surfRun_SE = model_decisions(iLookDECISIONS%surfRun_SE)%iDecision
    device_decisions%urbanVegCategory = urbanVegCategory

    device_decisions%data_step = data_step
    device_decisions%refJulDay = refJulDay
    device_decisions%NC_TIME_ZONE = NC_TIME_ZONE
  end subroutine

  subroutine deallocate_device_decisions(device_decisions)
    type(decisions_device) :: device_decisions
    deallocate(device_decisions%bcUpprTdyn)
    deallocate(device_decisions%bcLowrTdyn)
    deallocate(device_decisions%cIntercept)
    deallocate(device_decisions%veg_traits)
    deallocate(device_decisions%canopyEmis)
    deallocate(device_decisions%windPrfile)
    deallocate(device_decisions%astability)
    deallocate(device_decisions%soilStress)
    deallocate(device_decisions%groundwatr)
    deallocate(device_decisions%stomResist)
    deallocate(device_decisions%spatial_gw)
    deallocate(device_decisions%bbTempFunc)
    deallocate(device_decisions%bbHumdFunc)
    deallocate(device_decisions%bbElecFunc)
    deallocate(device_decisions%bbCO2point)
    deallocate(device_decisions%bbNumerics)
    deallocate(device_decisions%bbAssimFnc)
    deallocate(device_decisions%bbCanIntg8)
    deallocate(device_decisions%f_Richards)
    deallocate(device_decisions%true)
    deallocate(device_decisions%one)
    deallocate(device_decisions%false)
    deallocate(device_decisions%bcUpprSoiH)
    deallocate(device_decisions%nrgConserv)
    deallocate(device_decisions%thCondSnow)
    deallocate(device_decisions%thCondSoil)

  end subroutine

  subroutine get_device_type_data(type_data, iVar, iGRU,output)
    type(var_i_device) :: type_data
    integer(i4b),intent(in) :: iVar, iGRU
    integer(i4b),allocatable,intent(inout) :: output(:)
    if (allocated(output)) deallocate(output)
    allocate(output(1))
    output = type_data%var(iVar)%dat(iGRU)
    ! select case (iVar)
    ! case(iLookTYPE%vegTypeIndex); output = type_data%var(iVar)%dat(iGRU)
    ! case(iLookTYPE%soilTypeIndex); output = type_data%var(iVar)%dat(iGRU)
    ! case(iLookTYPE%slopeTypeIndex); output = type_data%var(iVar)%dat(iGRU)
    ! case(iLookTYPE%downHRUindex); output = type_data%var(iVar)%dat(iGRU)
    ! end select
  end subroutine

subroutine allocate_veg_table(veg_param_tables)
  use module_sf_noahlsm
  type(veg_param_tables) :: veg_param_tables

  veg_param_tables%rgltbl = rgltbl
  veg_param_tables%rstbl = rstbl
  veg_param_tables%hstbl = hstbl
  veg_param_tables%TOPT_DATA = TOPT_DATA
  veg_param_tables%RSMAX_DATA = RSMAX_DATA
end subroutine

  subroutine allocate_veg_parameters(veg_param,nGRU)
    use NOAHMP_VEG_PARAMETERS
    use noahmp_globals
    use NOAHMP_RAD_PARAMETERS,only:MBAND,msc
    implicit none
    type(veg_parameters) :: veg_param
    integer(i4b) :: nGRU
    integer(i4b) :: iGRU

    veg_param%bp = bp
    veg_param%mp = mp
    veg_param%c3psn = c3psn
    veg_param%avcmx = avcmx
    veg_param%vcmx25 = vcmx25
    veg_param%ako = ako
    veg_param%ko25 = ko25
    veg_param%akc = akc
    veg_param%kc25 = kc25
    veg_param%qe25 = qe25
    veg_param%folnmx = folnmx
    allocate(veg_param%rgl_d(nGRU))
    allocate(veg_param%rsmin_d(nGRU))
    allocate(veg_param%rsmax_d(nGRU))
    allocate(veg_param%topt_d(nGRU))
    allocate(veg_param%hs_d(nGRU))
    veg_param%rhol = rhol
    veg_param%rhos = rhos
    veg_param%taul = taul
    veg_param%taus = taus
    veg_param%opt_alb = opt_alb
    veg_param%omegas = (/0.8, 0.4/)
    veg_param%opt_rad = opt_rad
    veg_param%tfrz = tfrz
    veg_param%betais = 0.5
    veg_param%betads = 0.5
    veg_param%xl = xl
    allocate(veg_param%hvt_(size(hvt),nGRU))
    allocate(veg_param%hvb_(size(hvb),nGRU))

    do iGRU=1,nGRU
      veg_param%hvt_(:,iGRU) = hvt
      veg_param%hvb_(:,iGRU) = hvb
    end do
    veg_param%rc = rc
    veg_param%swemx = swemx
    allocate(veg_param%albsat(msc,mband))
    veg_param%albsat(:,1)=(/0.15,0.11,0.10,0.09,0.08,0.07,0.06,0.05/)
    veg_param%albsat(:,2)=(/0.30,0.22,0.20,0.18,0.16,0.14,0.12,0.10/)
    allocate(veg_param%albdry(msc,mband))
    veg_param%albdry(:,1) = (/0.27,0.22,0.20,0.18,0.16,0.14,0.12,0.10/)
    veg_param%albdry(:,2) = (/0.54,0.44,0.40,0.36,0.32,0.28,0.24,0.20/)
    veg_param%alblak=(/0.60, 0.40/)
    veg_param%isbarren = isbarren
    veg_param%ISSNOW = ISSNOW
    veg_param%ISWATER = ISWATER
    allocate(veg_param%saim_(size(saim,1),size(saim,2),nGRU))
    allocate(veg_param%laim_(size(laim,1),size(laim,2),nGRU))

    do iGRU=1,nGRU
    veg_param%saim_(:,:,iGRU) = saim
    veg_param%laim_(:,:,iGRU) = laim
    end do
    veg_param%dveg = dveg
    veg_param%tmin = tmin

  end subroutine
  subroutine allocate_device_attr_data(meta,attr_data_device,attr_data,nGRU)
    type(var_d_device) :: attr_data_device
    type(gru_hru_double) :: attr_data
    type(var_info) :: meta(:)
    integer(i4b) :: nGRU,iGRU,iVar
    allocate(attr_data_device%var(size(meta)))
    do iVar=1,size(attr_data_device%var)
      allocate(attr_data_device%var(iVar)%dat(nGRU))
    end do
    do iGRU=1,nGRU
      attr_data_device%var(iLookATTR%latitude)%dat(iGRU) = attr_data%gru(iGRU)%hru(1)%var(iLookATTR%latitude)
      attr_data_device%var(iLookATTR%longitude)%dat(iGRU) = attr_data%gru(iGRU)%hru(1)%var(iLookATTR%longitude)
      attr_data_device%var(iLookATTR%elevation)%dat(iGRU) = attr_data%gru(iGRU)%hru(1)%var(iLookATTR%elevation)
      attr_data_device%var(iLookATTR%tan_slope)%dat(iGRU) = attr_data%gru(iGRU)%hru(1)%var(iLookATTR%tan_slope)
      attr_data_device%var(iLookATTR%contourLength)%dat(iGRU) = attr_data%gru(iGRU)%hru(1)%var(iLookATTR%contourLength)
      attr_data_device%var(iLookATTR%HRUarea)%dat(iGRU) = attr_data%gru(iGRU)%hru(1)%var(iLookATTR%HRUarea)
      attr_data_device%var(iLookATTR%mHeight)%dat(iGRU) = attr_data%gru(iGRU)%hru(1)%var(iLookATTR%mHeight)
      attr_data_device%var(iLookATTR%aspect)%dat(iGRU) = attr_data%gru(iGRU)%hru(1)%var(iLookATTR%aspect)
    end do
  end subroutine

  subroutine get_device_attr_data(attrStruct, iVar, iGRU, parVector)
    implicit none
    type(var_d_device) :: attrStruct
    integer(i4b) :: iGRU, iVar
    real(rkind),allocatable :: parVector(:)

    if (allocated(parVector)) deallocate(parVector)
    allocate(parVector(1))
    parVector = -9999_rkind
    select case(iVar)
      case(iLookATTR%latitude); parVector = attrStruct%var(iVar)%dat(iGRU)
      case(iLookATTR%longitude); parVector = attrStruct%var(iVar)%dat(iGRU)
      case(iLookATTR%elevation); parVector = attrStruct%var(iVar)%dat(iGRU)
      case(iLookATTR%tan_slope); parVector = attrStruct%var(iVar)%dat(iGRU)
      case(iLookATTR%contourLength); parVector = attrStruct%var(iVar)%dat(iGRU)
      case(iLookATTR%HRUarea); parVector = attrStruct%var(iVar)%dat(iGRU)
      case(iLookATTR%mHeight); parVector = attrStruct%var(iVar)%dat(iGRU)
      case(iLookATTR%aspect); parVector = attrStruct%var(iVar)%dat(iGRU)
    end select
    if (.not.allocated(parVector)) then
      allocate(parVector(1)); parVector = -9999_rkind
    end if
  end subroutine

  subroutine set_device_attr_data(attrStruct, iVar, iGRU, parVector)
    implicit none
    type(var_d_device) :: attrStruct
    integer(i4b) :: iGRU, iVar
    real(rkind) :: parVector

    select case(iVar)
      case(iLookATTR%latitude); attrStruct%var(iVar)%dat(iGRU) = parVector
      case(iLookATTR%longitude); attrStruct%var(iVar)%dat(iGRU) = parVector
      case(iLookATTR%elevation); attrStruct%var(iVar)%dat(iGRU) = parVector
      case(iLookATTR%tan_slope); attrStruct%var(iVar)%dat(iGRU) = parVector
      case(iLookATTR%contourLength); attrStruct%var(iVar)%dat(iGRU) = parVector
      case(iLookATTR%HRUarea); attrStruct%var(iVar)%dat(iGRU) = parVector
      case(iLookATTR%mHeight); attrStruct%var(iVar)%dat(iGRU) = parVector
      case(iLookATTR%aspect); attrStruct%var(iVar)%dat(iGRU) = parVector
    end select
  end subroutine


  subroutine update_flux_sum(flux_sum, flux_data, flux_prev, weight,&
    nGRU)
    real(rkind) :: weight
    type(var_dlength_index_device) :: flux_sum, flux_data, flux_prev
    integer(i4b),intent(in) :: nGRU

    integer(i4b) :: numFluxData, iGRU, ix
    numFluxData = flux_data%numData
    associate(flux_sum_ => flux_sum%dat, flux_data_ => flux_data%dat, flux_prev_ => flux_prev%dat)
      !$cuf kernel do(2) <<<*,*>>>
    do iGRU=1,nGRU
      do ix=1,numFluxData
        flux_sum_(ix,iGRU) = flux_sum_(ix,iGRU) + (flux_data_(ix,iGRU) + flux_prev_(ix,iGRU)) * weight
      end do
    end do
    end associate
    

  end subroutine

  attributes(host,device) function get_iGRU()
    integer(i4b) :: get_iGRU
    get_iGRU = (blockidx%x-1) * blockdim%x + threadidx%x
  end function


subroutine allocate_device_stat(meta,fluxStat,nGRU)
    USE var_lookup,only:maxvarFreq             ! allocation dimension (output frequency)
    implicit none
    type(var_dlength_device_stat) :: fluxStat
    type(var_info) :: meta(:)
    integer(i4b) :: nGRU, iVar
    allocate(fluxStat%var(size(meta)))

do iVar = 1,size(meta)
    fluxStat%var(iVar)%statIndex = meta(iVar)%statIndex
    allocate(fluxStat%var(iVar)%dat(2*maxVarFreq,nGRU))
end do

  do iVar=1,size(fluxStat%var)
    if (.not.allocated(fluxStat%var(iVar)%dat)) allocate(fluxStat%var(iVar)%dat(1,1))
    if (.not.allocated(fluxStat%var(iVar)%statIndex)) allocate(fluxStat%var(iVar)%statIndex(1))
  end do

end subroutine

end module initialize_device      