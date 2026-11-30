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

module ssdNrgFlux_module

! data types
use nr_type

! data types
USE data_types,only:var_d               ! x%var(:)     [rkind]
USE data_types,only:var_dlength         ! x%var(:)%dat [rkind]
USE data_types,only:var_ilength         ! x%var(:)%dat [i4b]
USE data_types,only:in_type_snowSoilNrgFlux  ! intent(in) arguments for ssdNrgFlux
USE data_types,only:io_type_snowSoilNrgFlux  ! intent(inout) arguments for ssdNrgFlux
USE data_types,only:out_type_snowSoilNrgFlux ! intent(out) arguments for ssdNrgFlux

! physical constants
USE multiconst,only:&
                    iden_water,  &  ! intrinsic density of water    (kg m-3)
                    Cp_water        ! specific heat of liquid water (J kg-1 K-1)

! missing values
USE globalData,only:integerMissing  ! missing integer
USE globalData,only:realMissing     ! missing real number

! named variables for snow and soil
USE globalData,only:iname_snow      ! named variables for snow
USE globalData,only:iname_soil      ! named variables for soil

! named variables
USE var_lookup,only:iLookPROG       ! named variables for structure elements
USE var_lookup,only:iLookDIAG       ! named variables for structure elements
USE var_lookup,only:iLookFLUX       ! named variables for structure elements
USE var_lookup,only:iLookPARAM      ! named variables for structure elements
USE var_lookup,only:iLookINDEX      ! named variables for structure elements
USE var_lookup,only:iLookDERIV
! model decisions
USE globalData,only:model_decisions ! model decision structure
USE var_lookup,only:iLookDECISIONS  ! named variables for elements of the decision structure

! provide access to look-up values for model decisions
USE mDecisions_module,only:      &
 ! look-up values for method used to compute derivative
 numerical,                      &  ! numerical solution
 analytical,                     &  ! analytical solution
 ! look-up values for choice of boundary conditions for thermodynamics
 prescribedTemp,                 &  ! prescribed temperature
 energyFlux,                     &  ! energy flux
 zeroFlux                           ! zero flux
! -------------------------------------------------------------------------------------------------
implicit none
private
public :: ssdNrgFlux
! global parameters
real(rkind),parameter            :: dx=1.e-10_rkind         ! finite difference increment (K)
contains
! **********************************************************************************************************
! public subroutine ssdNrgFlux: compute energy fluxes and derivatives at layer interfaces
! **********************************************************************************************************
subroutine ssdNrgFlux(&
                      ! input: model control, fluxes, trial variables, and  derivatives
  nGRU, &
                      ! in_ssdNrgFlux,                      & ! intent(in):     model control, fluxes, trial variables, and  derivatives
  mLayerTempTrial, &
  decisions, &
                      ! input-output: data structures and derivatives
                      mpar_data,                          & ! intent(in):    model parameters
                      indx_data,                          & ! intent(in):    model indices
                      prog_data,                          & ! intent(in):    model prognostic variables for a local HRU
                      diag_data,                          & ! intent(in):    model diagnostic variables for a local HRU
                      flux_data,                          & ! intent(inout): model fluxes for a local HRU
                      deriv_data, &
                      ! output: fluxes and derivatives at all layer interfaces and error control
                      out_ssdNrgFlux)                       ! intent(out):   derivatives and error control
  ! -------------------------------------------------------------------------------------------------------------------------------------------------
  use cudafor
  use device_data_types
  use globalData,only:maxSnowLayers
  implicit none
  ! input: model control, fluxes, trial variables, and  derivatives
  integer(i4b) :: nGRU
  ! type(in_type_ssdNrgFlux),intent(in)     :: in_ssdNrgFlux          ! input ssdNrgFlux arguments
  type(decisions_device) :: decisions
  real(rkind),device :: mLayerTempTrial(:,:)
  ! input-output: data structures
  type(var_dlength_device),intent(in)            :: mpar_data              ! model parameters
  type(var_ilength_device),intent(in)            :: indx_data              ! state vector geometry
  type(var_dlength_device),intent(in)            :: prog_data              ! prognostic variables for a local HRU
  type(var_dlength_device),intent(in)            :: diag_data              ! diagnostic variables for a local HRU
  type(var_dlength_index_device),intent(inout)         :: flux_data              ! model fluxes for a local HRU
  type(var_dlength_device),intent(inout) :: deriv_data
  ! input-output: derivatives
  ! output: fluxes and derivatives at all layer interfaces
  type(out_type_snowSoilNrgFlux),intent(inout) :: out_ssdNrgFlux         ! output ssdNrgFlux arguments
  ! ------------------------------------------------------------------------------------------------------------------------------------------------------
  ! local variables
  !character(LEN=256)                  :: cmessage                   ! error message of downwind routine
  ! integer(i4b)                        :: nLayers                    ! number of model layers
  integer(i4b)                        :: iLayer                     ! index of model layers
  integer(i4b)                        :: ixLayerDesired(1)          ! layer desired (scalar solution)
  integer(i4b)                        :: ixTop                      ! top layer in subroutine call
  integer(i4b)                        :: ixBot                      ! bottom layer in subroutine call
  real(rkind)                         :: qFlux                      ! liquid flux at layer interfaces (m s-1)
  real(rkind)                         :: dz                         ! height difference (m)
      type(dim3) :: blocks,threads
    threads = dim3(128,1,1)
  blocks = dim3(nGRU/128+1,1,1)

  ! ------------------------------------------------------------------------------------------------------------------------------------------------------
  ! allocate intent(out) data structure components
  ! nLayers=indx_data%var(iLookINDEX%nLayers)%dat(1)
  ! allocate(&
  !   out_ssdNrgFlux % iLayerNrgFlux(0:nLayers),                          & ! energy flux at the layer interfaces (W m-2)
  !   out_ssdNrgFlux % dNrgFlux_dTempAbove(0:nLayers),                    & ! derivatives in the flux w.r.t. temperature in the layer above (J m-2 s-1 K-1)
  !   out_ssdNrgFlux % dNrgFlux_dTempBelow(0:nLayers),                    & ! derivatives in the flux w.r.t. temperature in the layer below (J m-2 s-1 K-1)
  !   out_ssdNrgFlux % dNrgFlux_dWatAbove(0:nLayers),                     & ! derivatives in the flux w.r.t. water state in the layer above (J m-2 s-1 K-1)
  !   out_ssdNrgFlux % dNrgFlux_dWatBelow(0:nLayers))                       ! derivatives in the flux w.r.t. water state in the layer below (J m-2 s-1 K-1)
  ! make association of local variables with information in the data structures
  associate(&
    ! input: model control
    nSoil => indx_data%var(iLookINDEX%nSoil)%dat(1,:), &
    ! input: fluxes and derivatives at the upper boundary
    groundNetFlux              => flux_data%var(iLookFLUX%ScalarGroundNetNrgFlux)%ixStart,     & ! intent(in):    net energy flux for the ground surface (W m-2)
    dGroundNetFlux_dGroundTemp => deriv_data%var(iLookDERIV%dGroundNetFlux_dGroundTemp)%dat(1,:), & ! intent(inout): derivative in net ground flux w.r.t. ground temperature (W m-2 K-1)
    ! input: liquid water fluxes
    iLayerLiqFluxSnow_start          => flux_data%var(iLookFLUX%iLayerLiqFluxSnow)%ixstart,          & ! intent(in):    liquid flux at the interface of each snow layer (m s-1)
    iLayerLiqFluxSnow_end => flux_data%var(iLookFLUX%ILayerLiqFluxSnow)%ixend, &
    iLayerLiqFluxSoil_start          => flux_data%var(iLookFLUX%iLayerLiqFluxSoil)%ixstart,          & ! intent(in):    liquid flux at the interface of each soil layer (m s-1)
    iLayerLiqFluxSoil_end => flux_data%var(iLookFLUX%iLayerLiqFluxSoil)%ixend, &
    ! input: trial model state variables
    ! mLayerTempTrial            => in_ssdNrgFlux % mLayerTempTrial,            & ! intent(in):     temperature in each layer at the current iteration (m)
    ! input: derivatives
    dThermalC_dWatAbove        => deriv_data%var(iLookDERIV%dThermalC_dWatAbove)%dat,  & ! intent(in): derivative in the thermal conductivity w.r.t. water state in the layer above
    dThermalC_dWatBelow        => deriv_data%var(iLookDERIV%dThermalC_dWatBelow)%dat,  & ! intent(in): derivative in the thermal conductivity w.r.t. water state in the layer above
    dThermalC_dTempAbove       => deriv_data%var(iLookDERIV%dThermalC_dTempAbove)%dat, & ! intent(in): derivative in the thermal conductivity w.r.t. energy state in the layer above
    dThermalC_dTempBelow       => deriv_data%var(iLookDERIV%dThermalC_dTempBelow)%dat, & ! intent(in): derivative in the thermal conductivity w.r.t. energy state in the layer above
    ! input: boundary conditions
    ix_bcUpprTdyn           => decisions%bcUpprTdyn, & ! intent(in):  method used to calculate the upper boundary condition for thermodynamics
    ix_bcLowrTdyn           => decisions%bcLowrTdyn, & ! intent(in):  method used to calculate the lower boundary condition for thermodynamics
    ! input: coordinate variables
    nLayers => indx_data%var(iLookINDEX%nLayers)%dat(1,:), &
    nSnow                   => indx_data%var(iLookINDEX%nSnow)%dat(1,:),               & ! intent(in):  number of snow layers
    layerType               => indx_data%var(iLookINDEX%layerType)%dat,              & ! intent(in):  layer type (iname_soil or iname_snow)
    mLayerDepth             => prog_data%var(iLookPROG%mLayerDepth)%dat,             & ! intent(in):  depth of each layer (m)
    mLayerHeight            => prog_data%var(iLookPROG%mLayerHeight)%dat,            & ! intent(in):  height at the mid-point of each layer (m)
    ! input: thermal properties
    upperBoundTemp          => mpar_data%var(iLookPARAM%upperBoundTemp)%dat(1,:),      & ! intent(in):  temperature of the upper boundary (K)
    lowerBoundTemp          => mpar_data%var(iLookPARAM%lowerBoundTemp)%dat(1,:),      & ! intent(in):  temperature of the lower boundary (K)
    iLayerThermalC          => diag_data%var(iLookDIAG%iLayerThermalC)%dat,          & ! intent(in):  thermal conductivity at the interface of each layer (W m-1 K-1)
     ! output: diagnostic fluxes
    iLayerConductiveFlux_start => flux_data%var(iLookFLUX%iLayerConductiveFlux)%ixstart,       & ! intent(out): conductive energy flux at layer interfaces at end of time step (W m-2)
    iLayerConductiveFlux_end => flux_data%var(iLookFLUX%iLayerConductiveFlux)%ixend, &
    iLayerAdvectiveFlux_start  => flux_data%var(iLookFLUX%iLayerAdvectiveFlux)%ixstart,        & ! intent(out): advective energy flux at layer interfaces at end of time step (W m-2)
    iLayerAdvectiveFlux_end => flux_data%var(iLookFLUX%iLayerAdvectiveFlux)%ixend, &
    ! output: fluxes and derivatives at all layer interfaces
    iLayerNrgFlux_start        => flux_data%var(iLookFLUX%iLayerNrgFlux)%ixstart,          & ! intent(out): energy flux at the layer interfaces (W m-2)
    iLayerNrgFlux_end => flux_data%var(iLookFLUX%ILayerNrgFlux)%ixend, &
    dFlux_dTempAbove     => deriv_data%var(iLookDERIV%dNrgFlux_dTempAbove)%dat,    & ! intent(out): derivatives in the flux w.r.t. temperature in the layer above (J m-2 s-1 K-1)
    dFlux_dTempBelow     => deriv_data%var(iLookDERIV%dNrgFlux_dTempBelow)%dat,    & ! intent(out): derivatives in the flux w.r.t. temperature in the layer below (J m-2 s-1 K-1)
    dFlux_dWatAbove      => deriv_data%var(iLookDERIV%dNrgFlux_dWatAbove)%dat,     & ! intent(out): derivatives in the flux w.r.t. water state in the layer above (J m-2 s-1 K-1)
    dFlux_dWatBelow      => deriv_data%var(iLookDERIV%dNrgFlux_dWatBelow)%dat,     & ! intent(out): derivatives in the flux w.r.t. water state in the layer below (J m-2 s-1 K-1)
    ! output: error control
    err                  => out_ssdNrgFlux % err,                    & ! intent(out): error code
    message              => out_ssdNrgFlux % cmessage                & ! intent(out): error message
    )  ! end association of local variables with information in the data structures
    ! ------------------------------------------------------------------------------------------------------------------------------------------------------
    ! initialize error control
    err=0; message='ssdNrgFlux/'

    call ssdNrgFlux_kernel<<<blocks,threads>>>(nGRU,maxSnowLayers,nSoil,flux_data%dat,groundNetFlux,dGroundNetFlux_dGroundTemp,&
  iLayerLiqFluxSnow_start,iLayerLiqFluxSnow_end,iLayerLiqFluxSoil_start,iLayerLiqFluxSoil_end,&
  mLayerTempTrial,&
  dThermalC_dWatAbove,dThermalC_dWatBelow,dThermalC_dTempAbove,dThermalC_dTempBelow,&
  ix_bcUpprTdyn,ix_bcLowrTdyn,&
  nSnow,nLayers,layerType,mLayerDepth,mLayerHeight,&
  upperBoundTemp,lowerBoundTemp,iLayerThermalC,&
  iLayerConductiveFlux_start,iLayerConductiveFlux_end,iLayerAdvectiveFlux_start,iLayerAdvectiveFlux_end,&
  iLayerNrgFlux_start,iLayerNrgFlux_end,dFlux_dTempAbove,dFlux_dTempBelow,dFlux_dWatAbove,dFlux_dWatBelow)

  end associate ! end association of local variables with information in the data structures

end subroutine ssdNrgFlux

attributes(global) subroutine ssdNrgFlux_kernel(nGRU,maxSnowLayers,nSoil_,flux_data,groundNetFlux,dGroundNetFlux_dGroundTemp,&
  iLayerLiqFluxSnow_start,iLayerLiqFluxSnow_end,iLayerLiqFluxSoil_start,iLayerLiqFluxSoil_end,&
  mLayerTempTrial,&
  dThermalC_dWatAbove,dThermalC_dWatBelow,dThermalC_dTempAbove,dThermalC_dTempBelow,&
  ix_bcUpprTdyn,ix_bcLowrTdyn,&
  nSnow,nLayers,layerType,mLayerDepth,mLayerHeight,&
  upperBoundTemp,lowerBoundTemp,iLayerThermalC,&
  iLayerConductiveFlux_start,iLayerConductiveFlux_end,iLayerAdvectiveFlux_start,iLayerAdvectiveFlux_end,&
  iLayerNrgFlux_start,iLayerNrgFlux_end,dFlux_dTempAbove,dFlux_dTempBelow,dFlux_dWatAbove,dFlux_dWatBelow)
  use initialize_device,only:get_iGRU
implicit none
  integer(i4b),value :: nGRU,maxSnowLayers
  integer(i4b) :: nSoil_(:)
    ! input: fluxes and derivatives at the upper boundary
  real(rkind),intent(inout) :: flux_data(:,:)
    integer(i4b),intent(in),value :: groundNetFlux               ! intent(in):    net energy flux for the ground surface (W m-2)
    real(rkind),intent(inout) :: dGroundNetFlux_dGroundTemp(:)  ! intent(inout): derivative in net ground flux w.r.t. ground temperature (W m-2 K-1)
    ! input: liquid water fluxes
    integer(i4b),intent(in),value :: iLayerLiqFluxSnow_start,iLayerLiqFluxSnow_end           ! intent(in):    liquid flux at the interface of each snow layer (m s-1)
    integer(i4b),intent(in),value :: iLayerLiqFluxSoil_start,iLayerLiqFluxSoil_end           ! intent(in):    liquid flux at the interface of each soil layer (m s-1)
    ! input: trial model state variables
    real(rkind),intent(in) :: mLayerTempTrial(:,:)             ! intent(in):     temperature in each layer at the current iteration (m)
    ! input: derivatives
    real(rkind),intent(in) :: dThermalC_dWatAbove(0:,:)         ! intent(in): derivative in the thermal conductivity w.r.t. water state in the layer above
    real(rkind),intent(in) :: dThermalC_dWatBelow(0:,:)         ! intent(in): derivative in the thermal conductivity w.r.t. water state in the layer above
    real(rkind),intent(in) :: dThermalC_dTempAbove(0:,:)        ! intent(in): derivative in the thermal conductivity w.r.t. energy state in the layer above
    real(rkind),intent(in) :: dThermalC_dTempBelow(0:,:)        ! intent(in): derivative in the thermal conductivity w.r.t. energy state in the layer above
    ! input: boundary conditions
    integer(i4b),intent(in) :: ix_bcUpprTdyn            ! intent(in):  method used to calculate the upper boundary condition for thermodynamics
    integer(i4b),intent(in) :: ix_bcLowrTdyn            ! intent(in):  method used to calculate the lower boundary condition for thermodynamics
    ! input: coordinate variables
    integer(i4b),intent(in) :: nSnow(:) ! intent(in):  number of snow layers
    integer(i4b) :: nLayers(:)
    integer(i4b),intent(in) :: layerType(:,:)                ! intent(in):  layer type (iname_soil or iname_snow)
    real(rkind),intent(in) :: mLayerDepth(:,:)              ! intent(in):  depth of each layer (m)
    real(rkind),intent(in) :: mLayerHeight(0:,:)             ! intent(in):  height at the mid-point of each layer (m)
    ! input: thermal properties
    real(rkind),intent(in) :: upperBoundTemp(:)           ! intent(in):  temperature of the upper boundary (K)
    real(rkind),intent(in) :: lowerBoundTemp(:)           ! intent(in):  temperature of the lower boundary (K)
    real(rkind),intent(in) :: iLayerThermalC(0:,:)           ! intent(in):  thermal conductivity at the interface of each layer (W m-1 K-1)
     ! output: diagnostic fluxes
    integer(i4b),intent(in),value :: iLayerConductiveFlux_start,iLayerConductiveFlux_end  ! intent(out): conductive energy flux at layer interfaces at end of time step (W m-2)
    integer(i4b),intent(in),value :: iLayerAdvectiveFlux_start,iLayerAdvectiveFlux_end   ! intent(out): advective energy flux at layer interfaces at end of time step (W m-2)
    ! output: fluxes and derivatives at all layer interfaces
    integer(i4b),intent(in),value :: iLayerNrgFlux_start,iLayerNrgFlux_end         ! intent(out): energy flux at the layer interfaces (W m-2)
    real(rkind),intent(inout) :: dFlux_dTempAbove(0:,:)      ! intent(out): derivatives in the flux w.r.t. temperature in the layer above (J m-2 s-1 K-1)
    real(rkind),intent(inout) :: dFlux_dTempBelow(0:,:)      ! intent(out): derivatives in the flux w.r.t. temperature in the layer below (J m-2 s-1 K-1)
    real(rkind),intent(inout) :: dFlux_dWatAbove(0:,:)       ! intent(out): derivatives in the flux w.r.t. water state in the layer above (J m-2 s-1 K-1)
    real(rkind),intent(inout) :: dFlux_dWatBelow(0:,:)       ! intent(out): derivatives in the flux w.r.t. water state in the layer below (J m-2 s-1 K-1)

    integer(i4b) :: iGRU
  iGRU = get_iGRU()

  if (iGRU .gt. nGRU) return

  call ssdNrgFlux_device(flux_data,groundNetFlux,dGroundNetFlux_dGroundTemp,&
  iLayerLiqFluxSnow_start,iLayerLiqFluxSoil_start,&
  mLayerTempTrial,&
  dThermalC_dWatAbove,dThermalC_dWatBelow,dThermalC_dTempAbove,dThermalC_dTempBelow,&
  ix_bcUpprTdyn,ix_bcLowrTdyn,&
  nSnow,nLayers,layerType,mLayerDepth,mLayerHeight,&
  upperBoundTemp,lowerBoundTemp,iLayerThermalC,&
  iLayerConductiveFlux_start,iLayerAdvectiveFlux_start,&
  iLayerNrgFlux_start,dFlux_dTempAbove,dFlux_dTempBelow,dFlux_dWatAbove,dFlux_dWatBelow)
end subroutine

attributes(device) subroutine ssdNrgFlux_device(flux_data,groundNetFlux_,dGroundNetFlux_dGroundTemp_,&
  iLayerLiqFluxSnow_,iLayerLiqFluxSoil_,&
  mLayerTempTrial_,&
  dThermalC_dWatAbove_,dThermalC_dWatBelow_,dThermalC_dTempAbove_,dThermalC_dTempBelow_,&
  ix_bcUpprTdyn,ix_bcLowrTdyn,&
  nSnow_,nLayers_,layerType_,mLayerDepth_,mLayerHeight_,&
  upperBoundTemp_,lowerBoundTemp_,iLayerThermalC_,&
  iLayerConductiveFlux_,iLayerAdvectiveFlux_,&
  iLayerNrgFlux_,dFlux_dTempAbove_,dFlux_dTempBelow_,dFlux_dWatAbove_,dFlux_dWatBelow_)
  use initialize_device,only:get_iGRU
    ! input: fluxes and derivatives at the upper boundary
    real(rkind),intent(inout) :: flux_data(:,:)
    integer(i4b),intent(in) :: groundNetFlux_               ! intent(in):    net energy flux for the ground surface (W m-2)
    real(rkind),intent(inout) :: dGroundNetFlux_dGroundTemp_(:)  ! intent(inout): derivative in net ground flux w.r.t. ground temperature (W m-2 K-1)
    ! input: liquid water fluxes
    integer(i4b),intent(in) :: iLayerLiqFluxSnow_           ! intent(in):    liquid flux at the interface of each snow layer (m s-1)
    integer(i4b),intent(in) :: iLayerLiqFluxSoil_           ! intent(in):    liquid flux at the interface of each soil layer (m s-1)
    ! input: trial model state variables
    real(rkind),intent(in) :: mLayerTempTrial_(:,:)             ! intent(in):     temperature in each layer at the current iteration (m)
    ! input: derivatives
    real(rkind),intent(in) :: dThermalC_dWatAbove_(0:,:)         ! intent(in): derivative in the thermal conductivity w.r.t. water state in the layer above
    real(rkind),intent(in) :: dThermalC_dWatBelow_(0:,:)         ! intent(in): derivative in the thermal conductivity w.r.t. water state in the layer above
    real(rkind),intent(in) :: dThermalC_dTempAbove_(0:,:)        ! intent(in): derivative in the thermal conductivity w.r.t. energy state in the layer above
    real(rkind),intent(in) :: dThermalC_dTempBelow_(0:,:)        ! intent(in): derivative in the thermal conductivity w.r.t. energy state in the layer above
    ! input: boundary conditions
    integer(i4b),intent(in) :: ix_bcUpprTdyn            ! intent(in):  method used to calculate the upper boundary condition for thermodynamics
    integer(i4b),intent(in) :: ix_bcLowrTdyn            ! intent(in):  method used to calculate the lower boundary condition for thermodynamics
    ! input: coordinate variables
    integer(i4b),intent(in) :: nSnow_(:) ! intent(in):  number of snow layers
    integer(i4b) :: nLayers_(:)
    integer(i4b),intent(in) :: layerType_(:,:)                ! intent(in):  layer type (iname_soil or iname_snow)
    real(rkind),intent(in) :: mLayerDepth_(:,:)              ! intent(in):  depth of each layer (m)
    real(rkind),intent(in) :: mLayerHeight_(0:,:)             ! intent(in):  height at the mid-point of each layer (m)
    ! input: thermal properties
    real(rkind),intent(in) :: upperBoundTemp_(:)           ! intent(in):  temperature of the upper boundary (K)
    real(rkind),intent(in) :: lowerBoundTemp_(:)           ! intent(in):  temperature of the lower boundary (K)
    real(rkind),intent(in) :: iLayerThermalC_(0:,:)           ! intent(in):  thermal conductivity at the interface of each layer (W m-1 K-1)
     ! output: diagnostic fluxes
    integer(i4b),intent(inout) :: iLayerConductiveFlux_  ! intent(out): conductive energy flux at layer interfaces at end of time step (W m-2)
    integer(i4b),intent(inout) :: iLayerAdvectiveFlux_   ! intent(out): advective energy flux at layer interfaces at end of time step (W m-2)
    ! output: fluxes and derivatives at all layer interfaces
    integer(i4b),intent(inout) :: iLayerNrgFlux_         ! intent(out): energy flux at the layer interfaces (W m-2)
    real(rkind),intent(inout) :: dFlux_dTempAbove_(0:,:)      ! intent(out): derivatives in the flux w.r.t. temperature in the layer above (J m-2 s-1 K-1)
    real(rkind),intent(inout) :: dFlux_dTempBelow_(0:,:)      ! intent(out): derivatives in the flux w.r.t. temperature in the layer below (J m-2 s-1 K-1)
    real(rkind),intent(inout) :: dFlux_dWatAbove_(0:,:)       ! intent(out): derivatives in the flux w.r.t. water state in the layer above (J m-2 s-1 K-1)
    real(rkind),intent(inout) :: dFlux_dWatBelow_(0:,:)       ! intent(out): derivatives in the flux w.r.t. water state in the layer below (J m-2 s-1 K-1)
    real(rkind)                         :: qFlux                      ! liquid flux at layer interfaces (m s-1)
    real(rkind)                         :: dz                         ! height difference (m)
    integer(i4b) :: iLayer,iGRU
    iGRU = get_iGRU()


      ! set conductive and advective fluxes to missing in the upper boundary
    flux_data(iLayerConductiveFlux_,iGRU) = realMissing
    flux_data(iLayerAdvectiveFlux_,iGRU)  = realMissing  !included in the ground heat flux

    ! -------------------------------------------------------------------------------------------------------------------------
    ! ***** compute the conductive fluxes at layer interfaces *****
    ! -------------------------------------------------------------------------------------------------------------------------
    do iLayer=1,nLayers_(iGRU)
      if (iLayer==nLayers_(iGRU)) then ! lower boundary fluxes -- positive downwards
      ! flux depends on the type of lower boundary condition
        select case(ix_bcLowrTdyn) ! identify the lower boundary condition for thermodynamics
          case(prescribedTemp); flux_data(iLayerConductiveFlux_+iLayer,iGRU) = -iLayerThermalC_(iLayer,iGRU)*(lowerBoundTemp_(iGRU) - mLayerTempTrial_(iLayer,iGRU))/(mLayerDepth_(iLayer,iGRU)*0.5_rkind)
          case(zeroFlux);       flux_data(iLayerConductiveFlux_+iLayer,iGRU) = 0._rkind
        end select  ! identifying the lower boundary condition for thermodynamics
      else ! domain boundary fluxes -- positive downwards
        flux_data(iLayerConductiveFlux_+iLayer,iGRU)  = -iLayerThermalC_(iLayer,iGRU)*(mLayerTempTrial_(iLayer+1,iGRU) - mLayerTempTrial_(iLayer,iGRU)) / &
                                        (mLayerHeight_(iLayer+1,iGRU) - mLayerHeight_(iLayer,iGRU))
      end if ! the type of layer
    end do  ! end looping through layers

    ! -------------------------------------------------------------------------------------------------------------------------
    ! ***** compute the advective fluxes at layer interfaces *****
    ! -------------------------------------------------------------------------------------------------------------------------
    do iLayer=1,nLayers_(iGRU)
      select case(layerType_(iLayer,iGRU)) ! get the liquid flux at layer interfaces
        case(iname_snow); qFlux = flux_data(iLayerLiqFluxSnow_+iLayer,iGRU)
        case(iname_soil); qFlux = flux_data(iLayerLiqFluxSoil_+iLayer-nSnow_(iGRU),iGRU)
        ! case default; err=20; message=trim(message)//'unable to identify layer type'; return
      end select
      if (iLayer==nLayers_(iGRU)) then ! compute fluxes at the lower boundary -- positive downwards
        flux_data(iLayerAdvectiveFlux_+iLayer,iGRU) = -Cp_water*iden_water*qFlux*(lowerBoundTemp_(iGRU) - mLayerTempTrial_(iLayer,iGRU))
      else ! compute fluxes within the domain -- positive downwards
        flux_data(iLayerAdvectiveFlux_+iLayer,iGRU) = -Cp_water*iden_water*qFlux*(mLayerTempTrial_(iLayer+1,iGRU) - mLayerTempTrial_(iLayer,iGRU))
      end if
    end do  ! end looping through layers

    ! -------------------------------------------------------------------------------------------------------------------------
    ! ***** compute the total fluxes at layer interfaces *****
    ! -------------------------------------------------------------------------------------------------------------------------
    ! NOTE: ignore advective fluxes for now
    flux_data(iLayerNrgFlux_,iGRU)           = flux_data(groundNetFlux_,iGRU) ! from vegNrgFlux module
    do iLayer=1,nLayers_(iGRU)
      flux_data(iLayerNrgFlux_+iLayer,iGRU) = flux_data(iLayerConductiveFlux_+iLayer,iGRU)
    end do

    ! -------------------------------------------------------------------------------------------------------------------
    ! ***** compute the derivative in fluxes at layer interfaces w.r.t state in the layer above and the layer below *****
    ! -------------------------------------------------------------------------------------------------------------------

    ! initialize un-used elements
    ! ***** the upper boundary
    dFlux_dTempAbove_(0,iGRU) = 0._rkind ! this will be in canopy
    dFlux_dWatAbove_(0,iGRU) = 0._rkind ! this will be in canopy

    ! ***** the lower boundary
    dFlux_dTempBelow_(nLayers_(iGRU),iGRU) = -huge(lowerBoundTemp_(iGRU))  ! don't expect this to be used, so deliberately set to a ridiculous value to cause problems
    dFlux_dWatBelow_(nLayers_(iGRU),iGRU) = -huge(lowerBoundTemp_(iGRU))  ! don't expect this to be used, so deliberately set to a ridiculous value to cause problems

    ! ***** the upper boundary, always do
    select case(ix_bcUpprTdyn)

      ! * prescribed temperature at the upper boundary
      case(prescribedTemp)
        dz = mLayerHeight_(1,iGRU)*0.5_rkind
        dFlux_dWatBelow_(0,iGRU)  = -dThermalC_dWatBelow_(0,iGRU) * ( mLayerTempTrial_(1,iGRU) - upperBoundTemp_(iGRU) )/dz
        dFlux_dTempBelow_(0,iGRU) = -dThermalC_dTempBelow_(0,iGRU) * ( mLayerTempTrial_(1,iGRU) - upperBoundTemp_(iGRU) )/dz - iLayerThermalC_(0,iGRU)/dz

      ! * zero flux at the upper boundary
      case(zeroFlux)
        dFlux_dWatBelow_(0,iGRU) = 0._rkind
        dFlux_dTempBelow_(0,iGRU) = 0._rkind

      ! * compute flux inside vegetation energy flux routine, use here
      case(energyFlux)
        dFlux_dWatBelow_(0,iGRU) = 0._rkind
        dFlux_dTempBelow_(0,iGRU) = dGroundNetFlux_dGroundTemp_(iGRU)

      ! case default; err=20; message=trim(message)//'unable to identify upper boundary condition for thermodynamics'; return

    end select  ! end identifying the upper boundary condition for thermodynamics
    dGroundNetFlux_dGroundTemp_(iGRU) = dFlux_dTempBelow_(0,iGRU) ! may need this in vegNrgFlux

    ! loop through INTERFACES...
    do iLayer=1,nLayers_(iGRU)
      ! ***** the lower boundary
      if (iLayer==nLayers_(iGRU)) then  ! if lower boundary
        ! identify the lower boundary condition
        select case(ix_bcLowrTdyn) ! prescribed temperature at the lower boundary
          case(prescribedTemp)
            dz = mLayerDepth_(iLayer,iGRU)*0.5_rkind
            dFlux_dWatAbove_(iLayer,iGRU)  = -dThermalC_dWatAbove_(iLayer,iGRU) * ( lowerBoundTemp_(iGRU) - mLayerTempTrial_(iLayer,iGRU) )/dz
            dFlux_dTempAbove_(iLayer,iGRU) = -dThermalC_dTempAbove_(iLayer,iGRU) * ( lowerBoundTemp_(iGRU) - mLayerTempTrial_(iLayer,iGRU) )/dz + iLayerThermalC_(iLayer,iGRU)/dz
          case(zeroFlux)  ! zero flux at the lower boundary
            dFlux_dWatAbove_(iLayer,iGRU) = 0._rkind
            dFlux_dTempAbove_(iLayer,iGRU) = 0._rkind
          ! case default; err=20; message=trim(message)//'unable to identify lower boundary condition for thermodynamics'; return
        end select  ! end identifying the lower boundary condition for thermodynamics
      ! ***** internal layers
      else
        dz = (mLayerHeight_(iLayer+1,iGRU) - mLayerHeight_(iLayer,iGRU))
        dFlux_dWatAbove_(iLayer,iGRU)  = -dThermalC_dWatAbove_(iLayer,iGRU) * ( mLayerTempTrial_(iLayer+1,iGRU) - mLayerTempTrial_(iLayer,iGRU) )/dz
        dFlux_dWatBelow_(iLayer,iGRU)  = -dThermalC_dWatBelow_(iLayer,iGRU) * ( mLayerTempTrial_(iLayer+1,iGRU) - mLayerTempTrial_(iLayer,iGRU) )/dz
        dFlux_dTempAbove_(iLayer,iGRU) = -dThermalC_dTempAbove_(iLayer,iGRU) * ( mLayerTempTrial_(iLayer+1,iGRU) - mLayerTempTrial_(iLayer,iGRU) )/dz + iLayerThermalC_(iLayer,iGRU)/dz
        dFlux_dTempBelow_(iLayer,iGRU) = -dThermalC_dTempBelow_(iLayer,iGRU) * ( mLayerTempTrial_(iLayer+1,iGRU) - mLayerTempTrial_(iLayer,iGRU) )/dz - iLayerThermalC_(iLayer,iGRU)/dz
      end if  ! type of layer (upper, internal, or lower)
    end do  ! end looping through layers
  end subroutine


end module ssdNrgFlux_module

