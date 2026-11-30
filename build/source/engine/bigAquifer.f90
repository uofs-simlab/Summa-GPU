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

module bigAquifer_module
! -----------------------------------------------------------------------------------------------------------
! homegrown solver data types
USE nr_type

! access missing values
USE globalData,only:integerMissing  ! missing integer
USE globalData,only:realMissing     ! missing real number

! physical constants
USE multiconst,only:&
                    LH_vap,  &      ! latent heat of vaporization   (J kg-1)
                    iden_water      ! intrinsic density of water    (kg m-3)
! -----------------------------------------------------------------------------------------------------------
implicit none
private
public :: bigAquifer
#ifdef _CUDA
#define HDATTR attributes(host,device)
#else
#define HDATTR
#endif

contains
! ***************************************************************************************************************
! public subroutine bigAquifer: compute aquifer water fluxes and their derivatives
! ***************************************************************************************************************
subroutine bigAquifer(&
                      ! input: state variables, fluxes, and pre-computed derivatives
#ifdef _CUDA
                      nGRU, &
                      scalarAquiferStorageTrial,&
#else
                      in_bigAquifer,                & ! intent(in):    state variables, fluxes, and pre-computed derivatives
#endif
                      ! input: diagnostic variables and parameters
                      mpar_data,                    & ! intent(in):    model parameter structure
                      diag_data,                    & ! intent(in):    diagnostic variable structure
#ifdef _CUDA
                      indx_data,flux_data,deriv_data,&
#endif
#ifndef _CUDA
                      ! input-output: derivatives in transpiration w.r.t. canopy state variables
                      io_bigAquifer,                & ! intent(inout): derivatives in transpiration w.r.t. canopy state variables
#endif
                      ! output: fluxes and error control
                      out_bigAquifer)                 ! intent(out):   fluxes and error control
  ! named variables
  USE var_lookup,only:iLookDIAG                     ! named variables for structure elements
  USE var_lookup,only:iLookPARAM                    ! named variables for structure elements
  ! data types
  USE data_types,only:var_dlength                   ! x%var(:)%dat [rkind]
#ifndef _CUDA
  USE data_types,only:in_type_bigAquifer            ! derived typ for intent(in) arguments
  USE data_types,only:io_type_bigAquifer            ! derived typ for intent(inout) arguments
#endif
  USE data_types,only:out_type_bigAquifer           ! derived typ for intent(out) arguments
#ifdef _CUDA
  use device_data_types
  use var_lookup,only:iLookDERIV,iLookFLUX,iLookINDEX
  use cudafor
#endif
  ! -------------------------------------------------------------------------------------------------------------------------------------------------
  implicit none
#ifdef _CUDA
  integer(i4b),intent(in) :: nGRU
  ! input: state variables, fluxes, and pre-computed derivatives
  real(rkind),intent(in),device :: scalarAquiferStorageTrial(:)
#else
  type(in_type_bigAquifer),intent(in)    :: in_bigAquifer                ! state variables, fluxes, and pre-computed derivatives
#endif
  ! input: diagnostic variables and parameters
#ifdef _CUDA
  type(var_dlength_device),intent(in)           :: mpar_data                    ! model parameters
  type(var_dlength_device),intent(in)           :: diag_data                    ! diagnostic variables for a local HRU
  type(var_ilength_device),intent(in) :: indx_data
  type(var_dlength_index_device),intent(inout) :: flux_data
  type(var_dlength_device),intent(inout) :: deriv_data
#else
  type(var_dlength),intent(in)           :: mpar_data                    ! model parameters
  type(var_dlength),intent(in)           :: diag_data                    ! diagnostic variables for a local HRU
#endif
  ! input-output: derivatives in transpiration w.r.t. canopy state variables
#ifndef _CUDA
  type(io_type_bigAquifer),intent(inout) :: io_bigAquifer                ! derivatives in transpiration w.r.t. canopy state variables
#endif
  ! output: fluxes and error control
  type(out_type_bigAquifer),intent(out)  :: out_bigAquifer               ! fluxes and error control
#ifdef _CUDA
    type(dim3) :: blocks,threads
    threads = dim3(128,1,1)
  blocks = dim3(nGRU/128+1,1,1)
#endif
  ! -------------------------------------------------------------------------------------------------------------------------------------------------
  ! make association between local variables and the information in the data structures
  associate(&
#ifdef _CUDA
    ixAqWat => indx_data%var(iLookINDEX%ixAqWat)%dat(1,:), &
#endif
    ! input: state variables, fluxes, and parameters
#ifdef _CUDA
    scalarCanopyTranspiration => flux_data %var(iLookFLUX% ScalarCanopyTranspiration)%ixStart,   & ! intent(in): [dp] canopy transpiration (kg m-2 s-1)
    scalarSoilDrainage        => flux_data %var(iLookFLUX% ScalarSoilDrainage)%ixStart,          & ! intent(in): [dp] soil drainage (m s-1)
#else
    scalarAquiferStorageTrial => in_bigAquifer % scalarAquiferStorageTrial,   & ! intent(in): [dp] trial value of aquifer storage (m)
    scalarCanopyTranspiration => in_bigAquifer % scalarCanopyTranspiration,   & ! intent(in): [dp] canopy transpiration (kg m-2 s-1)
    scalarSoilDrainage        => in_bigAquifer % scalarSoilDrainage,          & ! intent(in): [dp] soil drainage (m s-1)
#endif
    ! input: pre-computed derivatves
#ifdef _CUDA
    dCanopyTrans_dCanWat  => deriv_data%var(iLookDERIV % dCanopyTrans_dCanWat)%dat(1,:),    & ! intent(in): [dp] derivative in canopy transpiration w.r.t. canopy total water content (s-1)
    dCanopyTrans_dTCanair => deriv_data%var(iLookDERIV % dCanopyTrans_dTCanair)%dat(1,:),   & ! intent(in): [dp] derivative in canopy transpiration w.r.t. canopy air temperature (kg m-2 s-1 K-1)
    dCanopyTrans_dTCanopy => deriv_data%var(iLookDERIV % dCanopyTrans_dTCanopy)%dat(1,:),   & ! intent(in): [dp] derivative in canopy transpiration w.r.t. canopy temperature (kg m-2 s-1 K-1)
    dCanopyTrans_dTGround => deriv_data%var(iLookDERIV % dCanopyTrans_dTGround)%dat(1,:),   & ! intent(in): [dp] derivative in canopy transpiration w.r.t. ground temperature (kg m-2 s-1 K-1)
#else
    dCanopyTrans_dCanWat  => in_bigAquifer % dCanopyTrans_dCanWat,    & ! intent(in): [dp] derivative in canopy transpiration w.r.t. canopy total water content (s-1)
    dCanopyTrans_dTCanair => in_bigAquifer % dCanopyTrans_dTCanair,   & ! intent(in): [dp] derivative in canopy transpiration w.r.t. canopy air temperature (kg m-2 s-1 K-1)
    dCanopyTrans_dTCanopy => in_bigAquifer % dCanopyTrans_dTCanopy,   & ! intent(in): [dp] derivative in canopy transpiration w.r.t. canopy temperature (kg m-2 s-1 K-1)
    dCanopyTrans_dTGround => in_bigAquifer % dCanopyTrans_dTGround,   & ! intent(in): [dp] derivative in canopy transpiration w.r.t. ground temperature (kg m-2 s-1 K-1)
#endif
    ! input: model diagnostic variables: contribution of the aquifer to transpiration
#ifdef _CUDA
    scalarTranspireLim     => diag_data%var(iLookDIAG%scalarTranspireLim)%dat(1,:),     & ! intent(in): [dp] weighted average of the transpiration limiting factor (-)
    scalarAquiferRootFrac  => diag_data%var(iLookDIAG%scalarAquiferRootFrac)%dat(1,:),  & ! intent(in): [dp] fraction of roots below the lowest soil layer (-)
    scalarTranspireLimAqfr => diag_data%var(iLookDIAG%scalarTranspireLimAqfr)%dat(1,:), & ! intent(in): [dp] transpiration limiting factor for the aquifer (-)
#else
    scalarTranspireLim     => diag_data%var(iLookDIAG%scalarTranspireLim)%dat(1),     & ! intent(in): [dp] weighted average of the transpiration limiting factor (-)
    scalarAquiferRootFrac  => diag_data%var(iLookDIAG%scalarAquiferRootFrac)%dat(1),  & ! intent(in): [dp] fraction of roots below the lowest soil layer (-)
    scalarTranspireLimAqfr => diag_data%var(iLookDIAG%scalarTranspireLimAqfr)%dat(1), & ! intent(in): [dp] transpiration limiting factor for the aquifer (-)
#endif
    ! input: model parameters: baseflow flux
#ifdef _CUDA
    aquiferBaseflowRate    => mpar_data%var(iLookPARAM%aquiferBaseflowRate)%dat(1,:),   & ! intent(in): [dp] tbaseflow rate when aquiferStorage = aquiferScaleFactor (m s-1)
    aquiferScaleFactor     => mpar_data%var(iLookPARAM%aquiferScaleFactor)%dat(1,:),    & ! intent(in): [dp] scaling factor for aquifer storage in the big bucket (m)
    aquiferBaseflowExp     => mpar_data%var(iLookPARAM%aquiferBaseflowExp)%dat(1,:),    & ! intent(in): [dp] baseflow exponent (-)
#else
    aquiferBaseflowRate    => mpar_data%var(iLookPARAM%aquiferBaseflowRate)%dat(1),   & ! intent(in): [dp] tbaseflow rate when aquiferStorage = aquiferScaleFactor (m s-1)
    aquiferScaleFactor     => mpar_data%var(iLookPARAM%aquiferScaleFactor)%dat(1),    & ! intent(in): [dp] scaling factor for aquifer storage in the big bucket (m)
    aquiferBaseflowExp     => mpar_data%var(iLookPARAM%aquiferBaseflowExp)%dat(1),    & ! intent(in): [dp] baseflow exponent (-)
#endif
    ! input-output: derivatives in transpiration w.r.t. canopy state variables
#ifdef _CUDA
    dAquiferTrans_dTCanair => deriv_data%var(iLookDERIV % dAquiferTrans_dTCanair)%dat(1,:), & ! intent(inout): derivatives in the aquifer transpiration flux w.r.t. canopy air temperature
    dAquiferTrans_dTCanopy => deriv_data%var(iLookDERIV % dAquiferTrans_dTCanopy)%dat(1,:), & ! intent(inout): derivatives in the aquifer transpiration flux w.r.t. canopy temperature
    dAquiferTrans_dTGround => deriv_data%var(iLookDERIV % dAquiferTrans_dTGround)%dat(1,:), & ! intent(inout): derivatives in the aquifer transpiration flux w.r.t. ground temperature
    dAquiferTrans_dCanWat  => deriv_data%var(iLookDERIV % dAquiferTrans_dCanWat)%dat(1,:),  & ! intent(inout): derivatives in the aquifer transpiration flux w.r.t. canopy total water
#else
    dAquiferTrans_dTCanair => io_bigAquifer % dAquiferTrans_dTCanair, & ! intent(inout): derivatives in the aquifer transpiration flux w.r.t. canopy air temperature
    dAquiferTrans_dTCanopy => io_bigAquifer % dAquiferTrans_dTCanopy, & ! intent(inout): derivatives in the aquifer transpiration flux w.r.t. canopy temperature
    dAquiferTrans_dTGround => io_bigAquifer % dAquiferTrans_dTGround, & ! intent(inout): derivatives in the aquifer transpiration flux w.r.t. ground temperature
    dAquiferTrans_dCanWat  => io_bigAquifer % dAquiferTrans_dCanWat,  & ! intent(inout): derivatives in the aquifer transpiration flux w.r.t. canopy total water
#endif
    ! output: fluxes
#ifdef _CUDA
    scalarAquiferTranspire => flux_data%var(iLookFLUX % ScalarAquiferTranspire)%ixStart,& ! intent(out): transpiration loss from the aquifer (m s-1)
    scalarAquiferRecharge  => flux_data%var(iLookFLUX % ScalarAquiferRecharge)%ixStart, & ! intent(out): recharge to the aquifer (m s-1)
    scalarAquiferBaseflow  => flux_data%var(iLookFLUX % ScalarAquiferBaseflow)%ixStart, & ! intent(out): total baseflow from the aquifer (m s-1)
    dBaseflow_dAquifer     => deriv_data%var(iLookDERIV % dBaseflow_dAquifer)%dat(1,:),    & ! intent(out): change in baseflow flux w.r.t. aquifer storage (s-1)
#else
    scalarAquiferTranspire => out_bigAquifer % scalarAquiferTranspire,& ! intent(out): transpiration loss from the aquifer (m s-1)
    scalarAquiferRecharge  => out_bigAquifer % scalarAquiferRecharge, & ! intent(out): recharge to the aquifer (m s-1)
    scalarAquiferBaseflow  => out_bigAquifer % scalarAquiferBaseflow, & ! intent(out): total baseflow from the aquifer (m s-1)
    dBaseflow_dAquifer     => out_bigAquifer % dBaseflow_dAquifer,    & ! intent(out): change in baseflow flux w.r.t. aquifer storage (s-1)
#endif
    ! output: error control
    err                    => out_bigAquifer % err,                   & ! intent(out): error code
    message                => out_bigAquifer % cmessage               & ! intent(out): error message
    )  ! end associating local variables with the information in the data structures
    err=0; message='bigAquifer/' ! initialize error control

#ifdef _CUDA
    call bigAquifer_kernel<<<blocks,threads>>>(nGRU,flux_data%numData,ixAqWat,flux_data%dat,scalarAquiferStorageTrial,scalarCanopyTranspiration,scalarSoilDrainage,&
  dCanopyTrans_dCanWat,dCanopyTrans_dTCanair,dCanopyTrans_dTCanopy,dCanopyTrans_dTGround,&
  scalarTranspireLim,scalarAquiferRootFrac,scalarTranspireLimAqfr,&
  aquiferBaseflowRate,aquiferScaleFactor,aquiferBaseflowExp,&
  dAquiferTrans_dTCanair,dAquiferTrans_dTCanopy,dAquiferTrans_dTGround,dAquiferTrans_dCanWat,&
  scalarAquiferTranspire,scalarAquiferRecharge,scalarAquiferBaseflow,dBaseflow_dAquifer)
#else
    call bigAquifer_core(&
  scalarAquiferStorageTrial, &
  scalarCanopyTranspiration, &
  scalarSoilDrainage, &
  dCanopyTrans_dCanWat, &
  dCanopyTrans_dTCanair, &
  dCanopyTrans_dTCanopy, &
  dCanopyTrans_dTGround, &
  scalarTranspireLim, &
  scalarAquiferRootFrac, &
  scalarTranspireLimAqfr, &
  aquiferBaseflowRate, &
  aquiferScaleFactor, &
  aquiferBaseflowExp, &
  dAquiferTrans_dTCanair, &
  dAquiferTrans_dTCanopy, &
  dAquiferTrans_dTGround, &
  dAquiferTrans_dCanWat, &
  scalarAquiferTranspire, &
  scalarAquiferRecharge, &
  scalarAquiferBaseflow, &
  dBaseflow_dAquifer)
#endif

  end associate ! end association to data in structure

end subroutine bigAquifer

#ifdef _CUDA
attributes(global) subroutine bigAquifer_kernel(nGRU,numFluxData,ixAqWat,flux_data,scalarAquiferStorageTrial,scalarCanopyTranspiration,scalarSoilDrainage,&
  dCanopyTrans_dCanWat,dCanopyTrans_dTCanair,dCanopyTrans_dTCanopy,dCanopyTrans_dTGround,&
  scalarTranspireLim,scalarAquiferRootFrac,scalarTranspireLimAqfr,&
  aquiferBaseflowRate,aquiferScaleFactor,aquiferBaseflowExp,&
  dAquiferTrans_dTCanair,dAquiferTrans_dTCanopy,dAquiferTrans_dTGround,dAquiferTrans_dCanWat,&
  scalarAquiferTranspire,scalarAquiferRecharge,scalarAquiferBaseflow,dBaseflow_dAquifer)
  use initialize_device,only:get_iGRU
  integer(i4b),value :: nGRU,numFluxData
  integer(i4b) :: ixAqWat(nGRU)
  real(rkind),intent(inout) :: flux_data(numFluxData,nGRU)
    ! input: state variables, fluxes, and parameters
    real(rkind),intent(in) :: scalarAquiferStorageTrial(nGRU)  ! intent(in): [dp] trial value of aquifer storage (m)
    integer(i4b),intent(in),value :: scalarCanopyTranspiration  ! intent(in): [dp] canopy transpiration (kg m-2 s-1)
    integer(i4b),intent(in),value :: scalarSoilDrainage         ! intent(in): [dp] soil drainage (m s-1)
    ! input: pre-computed derivatves
    real(rkind),intent(in) :: dCanopyTrans_dCanWat(nGRU)   ! intent(in): [dp] derivative in canopy transpiration w.r.t. canopy total water content (s-1)
    real(rkind),intent(in) :: dCanopyTrans_dTCanair(nGRU)  ! intent(in): [dp] derivative in canopy transpiration w.r.t. canopy air temperature (kg m-2 s-1 K-1)
    real(rkind),intent(in) :: dCanopyTrans_dTCanopy(nGRU)  ! intent(in): [dp] derivative in canopy transpiration w.r.t. canopy temperature (kg m-2 s-1 K-1)
    real(rkind),intent(in) :: dCanopyTrans_dTGround(nGRU)  ! intent(in): [dp] derivative in canopy transpiration w.r.t. ground temperature (kg m-2 s-1 K-1)
    ! input: model diagnostic variables: contribution of the aquifer to transpiration
    real(rkind),intent(in) :: scalarTranspireLim(nGRU)      ! intent(in): [dp] weighted average of the transpiration limiting factor (-)
    real(rkind),intent(in) :: scalarAquiferRootFrac(nGRU)   ! intent(in): [dp] fraction of roots below the lowest soil layer (-)
    real(rkind),intent(in) :: scalarTranspireLimAqfr(nGRU)  ! intent(in): [dp] transpiration limiting factor for the aquifer (-)
    ! input: model parameters: baseflow flux
    real(rkind),intent(in) :: aquiferBaseflowRate(nGRU)     ! intent(in): [dp] tbaseflow rate when aquiferStorage = aquiferScaleFactor (m s-1)
    real(rkind),intent(in) :: aquiferScaleFactor(nGRU)      ! intent(in): [dp] scaling factor for aquifer storage in the big bucket (m)
    real(rkind),intent(in) :: aquiferBaseflowExp(nGRU)      ! intent(in): [dp] baseflow exponent (-)
    ! input-output: derivatives in transpiration w.r.t. canopy state variables
    real(rkind),intent(inout) :: dAquiferTrans_dTCanair(nGRU)  ! intent(inout): derivatives in the aquifer transpiration flux w.r.t. canopy air temperature
    real(rkind),intent(inout) :: dAquiferTrans_dTCanopy(nGRU)  ! intent(inout): derivatives in the aquifer transpiration flux w.r.t. canopy temperature
    real(rkind),intent(inout) :: dAquiferTrans_dTGround(nGRU)  ! intent(inout): derivatives in the aquifer transpiration flux w.r.t. ground temperature
    real(rkind),intent(inout) :: dAquiferTrans_dCanWat(nGRU)   ! intent(inout): derivatives in the aquifer transpiration flux w.r.t. canopy total water
    ! output: fluxes
    integer(i4b),intent(in),value :: scalarAquiferTranspire  ! intent(out): transpiration loss from the aquifer (m s-1)
    integer(i4b),intent(in),value :: scalarAquiferRecharge   ! intent(out): recharge to the aquifer (m s-1)
    integer(i4b),intent(in),value :: scalarAquiferBaseflow   ! intent(out): total baseflow from the aquifer (m s-1)
    real(rkind),intent(inout) :: dBaseflow_dAquifer(nGRU)      ! intent(out): change in baseflow flux w.r.t. aquifer storage (s-1)

  integer(i4b) :: iGRU
  iGRU = get_iGRU()

  if (iGRU .gt. nGRU) return

  if (ixAqWat(iGRU)/=integerMissing) call bigAquifer_core(&
  scalarAquiferStorageTrial(iGRU), &
  flux_data(scalarCanopyTranspiration,iGRU), &
  flux_data(scalarSoilDrainage,iGRU), &
  dCanopyTrans_dCanWat(iGRU), &
  dCanopyTrans_dTCanair(iGRU), &
  dCanopyTrans_dTCanopy(iGRU), &
  dCanopyTrans_dTGround(iGRU), &
  scalarTranspireLim(iGRU), &
  scalarAquiferRootFrac(iGRU), &
  scalarTranspireLimAqfr(iGRU), &
  aquiferBaseflowRate(iGRU), &
  aquiferScaleFactor(iGRU), &
  aquiferBaseflowExp(iGRU), &
  dAquiferTrans_dTCanair(iGRU), &
  dAquiferTrans_dTCanopy(iGRU), &
  dAquiferTrans_dTGround(iGRU), &
  dAquiferTrans_dCanWat(iGRU), &
  flux_data(scalarAquiferTranspire,iGRU), &
  flux_data(scalarAquiferRecharge,iGRU), &
  flux_data(scalarAquiferBaseflow,iGRU), &
  dBaseflow_dAquifer(iGRU))

end subroutine
#endif

HDATTR subroutine bigAquifer_core(&
  scalarAquiferStorageTrial, &
  scalarCanopyTranspiration, &
  scalarSoilDrainage, &
  dCanopyTrans_dCanWat, &
  dCanopyTrans_dTCanair, &
  dCanopyTrans_dTCanopy, &
  dCanopyTrans_dTGround, &
  scalarTranspireLim, &
  scalarAquiferRootFrac, &
  scalarTranspireLimAqfr, &
  aquiferBaseflowRate, &
  aquiferScaleFactor, &
  aquiferBaseflowExp, &
  dAquiferTrans_dTCanair, &
  dAquiferTrans_dTCanopy, &
  dAquiferTrans_dTGround, &
  dAquiferTrans_dCanWat, &
  scalarAquiferTranspire, &
  scalarAquiferRecharge, &
  scalarAquiferBaseflow, &
  dBaseflow_dAquifer)
  real(rkind),intent(in) :: scalarAquiferStorageTrial
  real(rkind),intent(in) :: scalarCanopyTranspiration
  real(rkind),intent(in) :: scalarSoilDrainage
  real(rkind),intent(in) :: dCanopyTrans_dCanWat
  real(rkind),intent(in) :: dCanopyTrans_dTCanair
  real(rkind),intent(in) :: dCanopyTrans_dTCanopy
  real(rkind),intent(in) :: dCanopyTrans_dTGround
  real(rkind),intent(in) :: scalarTranspireLim
  real(rkind),intent(in) :: scalarAquiferRootFrac
  real(rkind),intent(in) :: scalarTranspireLimAqfr
  real(rkind),intent(in) :: aquiferBaseflowRate
  real(rkind),intent(in) :: aquiferScaleFactor
  real(rkind),intent(in) :: aquiferBaseflowExp
  real(rkind),intent(inout) :: dAquiferTrans_dTCanair
  real(rkind),intent(inout) :: dAquiferTrans_dTCanopy
  real(rkind),intent(inout) :: dAquiferTrans_dTGround
  real(rkind),intent(inout) :: dAquiferTrans_dCanWat
  real(rkind),intent(inout) :: scalarAquiferTranspire
  real(rkind),intent(inout) :: scalarAquiferRecharge
  real(rkind),intent(inout) :: scalarAquiferBaseflow
  real(rkind),intent(inout) :: dBaseflow_dAquifer
  ! -----------------------------------------------------------------------------------------------------------------------------------------------------
  ! local variables
  real(rkind)                            :: aquiferTranspireFrac         ! fraction of total transpiration that comes from the aquifer (-)
  real(rkind)                            :: xTemp                        ! temporary variable (-)

    ! compute aquifer transpiration (m s-1)
    aquiferTranspireFrac   = scalarAquiferRootFrac*scalarTranspireLimAqfr/scalarTranspireLim   ! fraction of total transpiration that comes from the aquifer (-)
    scalarAquiferTranspire = aquiferTranspireFrac*scalarCanopyTranspiration/iden_water         ! aquifer transpiration (kg m-2 s-1 --> m s-1)
    ! derivatives in transpiration w.r.t. canopy state variables
    dAquiferTrans_dCanWat  = aquiferTranspireFrac*dCanopyTrans_dCanWat /iden_water
    dAquiferTrans_dTCanair = aquiferTranspireFrac*dCanopyTrans_dTCanair/iden_water
    dAquiferTrans_dTCanopy = aquiferTranspireFrac*dCanopyTrans_dTCanopy/iden_water
    dAquiferTrans_dTGround = aquiferTranspireFrac*dCanopyTrans_dTGround/iden_water

    ! compute aquifer recharge (transfer variables -- included for generality for basin-wide aquifer)
    scalarAquiferRecharge = scalarSoilDrainage ! m s-1

    ! compute the aquifer baseflow (m s-1)
    xTemp                 = scalarAquiferStorageTrial/aquiferScaleFactor
    if (xTemp<0._rkind) xTemp = 0._rkind ! otherwise will give NaN in next line
    scalarAquiferBaseflow = aquiferBaseflowRate*(xTemp**aquiferBaseflowExp)

    ! compute the derivative in the net aquifer flux
    dBaseflow_dAquifer    = -(aquiferBaseflowExp*aquiferBaseflowRate*(xTemp**(aquiferBaseflowExp - 1._rkind)))/aquiferScaleFactor
end subroutine

end module bigAquifer_module
