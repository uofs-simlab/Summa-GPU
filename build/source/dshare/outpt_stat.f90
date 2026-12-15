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

! used to manage output statistics of the model and forcing variables
module output_stats
use nr_type, realMissing=>nr_realMissing
use nr_type, integerMissing=>nr_integerMissing
implicit none
private
public :: calcStats
public :: calc_stats_kernel_var,calcStats_d,calcStats_index_d,calcStats_flux_d
contains

 ! ******************************************************************************************************
 ! public subroutine calcStats is called at every model timestep to update/store output statistics
 ! from model variables
 ! ******************************************************************************************************
 subroutine calcStats(stat,dat,meta,resetStats,finalizeStats,statCounter,err,message)
 use nr_type
 USE data_types,only:extended_info,dlength,ilength  ! metadata structure type
 USE var_lookup,only:iLookVarType                   ! named variables for variable types
 USE var_lookup,only:iLookSTAT                      ! named variables for output statistics types
 implicit none

 ! input variables
 type(dlength) ,intent(inout)   :: stat(:)          ! statistics
 class(*)      ,intent(in)      :: dat(:)           ! data
 type(extended_info),intent(in) :: meta(:)          ! metadata
 logical(lgt)  ,intent(in)      :: resetStats(:)    ! vector of flags to reset statistics
 logical(lgt)  ,intent(in)      :: finalizeStats(:) ! vector of flags to reset statistics
 integer(i4b)  ,intent(in)      :: statCounter(:)   ! number of time steps in each output frequency

 ! output variables
 integer(i4b)  ,intent(out)     :: err              ! error code
 character(*)  ,intent(out)     :: message          ! error message

 ! internals
 character(256)                 :: cmessage         ! error message
 integer(i4b)                   :: iVar             ! index for varaiable loop
 integer(i4b)                   :: pVar             ! index into parent structure
 real(rkind)                       :: tdata            ! dummy for pulling info from dat structure

 ! initialize error control
 err=0; message='calcStats/'

 ! loop through variables
 do iVar = 1,size(meta)

  ! don't do anything if var is not requested
  if (.not.meta(iVar)%varDesire) cycle

  ! only treat stats of scalars - all others handled separately
  if (meta(iVar)%varType==iLookVarType%outstat) then

   ! index in parent structure
   pVar = meta(iVar)%ixParent

   ! extract data from the structures
   select type (dat)
    type is (real(rkind));  tdata = dat(pVar)
    class is (dlength) ; tdata = dat(pVar)%dat(1)
    class is (ilength) ; tdata = real(dat(pVar)%dat(1), kind(rkind))
    class default;err=20;message=trim(message)//'dat type not found';return
   end select

   ! calculate statistics
   if (trim(meta(iVar)%varName)=='time') then
    stat(iVar)%dat(iLookSTAT%inst) = tdata
   else
    call calc_stats(meta(iVar),stat(iVar),tdata,resetStats,finalizeStats,statCounter,err,cmessage)
   end if
   if(err/=0)then; message=trim(message)//trim(cmessage);return; end if

  end if  ! if calculating statistics
 end do  ! looping through variables

 return
 end subroutine calcStats

!  subroutine calc_stats_bvar_iVar(iVar,pVar,nGRU,data_step,stat,dat,resetStats,finalizeStats,statCounter)
!     use device_data_types
!     use var_lookup,only:iLookBVAR
!   integer(i4b) :: iVar,pVar
!   integer(i4b) :: nGRU
!   real(rkind) :: data_step
!   type(var_dlength_device_stat) :: stat
!   type(bvar_data_device) :: dat
!   logical(lgt),device :: resetStats(:), finalizeStats(:)
!   integer(i4b),device :: statCounter(:)
!    type(dim3) :: blocks,threads

!     threads = dim3(128,1,1)
!   blocks = dim3(nGRU/128+1,1,1)

!   select case(iVar)
!     case(iLookBVAR%basin__totalArea); call calc_stats_kernel_var2<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
!     case(iLookBVAR%basin__SurfaceRunoff); call calc_stats_kernel_var2<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
!     case(iLookBVAR%basin__ColumnOutflow); call calc_stats_kernel_var2<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
!     case(iLookBVAR%basin__AquiferStorage); call calc_stats_kernel_var2<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
!     case(iLookBVAR%basin__AquiferRecharge); call calc_stats_kernel_var2<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
!     case(iLookBVAR%basin__AquiferBaseflow); call calc_stats_kernel_var2<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
!     case(iLookBVAR%basin__AquiferTranspire); call calc_stats_kernel_var2<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
!     case(iLookBVAR%basin__TotalRunoff); call calc_stats_kernel_var2<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
!     case(iLookBVAR%basin__SoilDrainage); call calc_stats_kernel_var2<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
!     case(iLookBVAR%averageInstantRunoff); call calc_stats_kernel_var2<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
!     case(iLookBVAR%averageRoutedRunoff); call calc_stats_kernel_var2<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
!     end select
!   end subroutine

 subroutine calc_stats_forc_iVar(iVar,pVar,nGRU,data_step,stat,dat,resetStats,finalizeStats,statCounter)
    use device_data_types
    use var_lookup,only:iLookFORCE
  integer(i4b) :: iVar,pVar
  integer(i4b) :: nGRU
  real(rkind) :: data_step
  type(var_dlength_device_stat) :: stat
  type(var_d_device) :: dat
  logical(lgt),device :: resetStats(:), finalizeStats(:)
  integer(i4b),device :: statCounter(:)
   type(dim3) :: blocks,threads

    threads = dim3(128,1,1)
  blocks = dim3(nGRU/128+1,1,1)
call calc_stats_kernel_var<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
  select case(iVar)
  ! case(iLookFORCE%time); call calc_stats_kernel_var<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
  ! case(iLookFORCE%pptrate); call calc_stats_kernel_var<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
  ! case(iLookFORCE%airtemp); call calc_stats_kernel_var<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
  ! case(iLookFORCE%spechum); call calc_stats_kernel_var<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
  ! case(iLookFORCE%windspd); call calc_stats_kernel_var<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
  ! case(iLookFORCE%SWRadAtm); call calc_stats_kernel_var<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
  ! case(iLookFORCE%LWRadAtm); call calc_stats_kernel_var<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
  ! case(iLookFORCE%airpres); call calc_stats_kernel_var<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
    end select
  end subroutine


 subroutine calc_stats_prog_iVar(iVar,pVar,nGRU,data_step,stat,dat,resetStats,finalizeStats,statCounter)
    use device_data_types
    use var_lookup,only:iLookPROG
  integer(i4b) :: iVar,pVar
  integer(i4b) :: nGRU
  real(rkind) :: data_step
  type(var_dlength_device_stat) :: stat
  type(var_dlength_device) :: dat
  logical(lgt),device :: resetStats(:), finalizeStats(:)
  integer(i4b),device :: statCounter(:)
   type(dim3) :: blocks,threads

    threads = dim3(128,1,1)
  blocks = dim3(nGRU/128+1,1,1)
call calc_stats_kernel_var2<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
  end subroutine

 subroutine calc_stats_diag_iVar(iVar,pVar,nGRU,data_step,stat,dat,resetStats,finalizeStats,statCounter)
    use device_data_types
    use var_lookup,only:iLookDIAG
    implicit none
  integer(i4b) :: iVar,pVar
  integer(i4b) :: nGRU
  real(rkind) :: data_step
  type(var_dlength_device_stat) :: stat
  type(var_dlength_device) :: dat
  logical(lgt),device :: resetStats(:), finalizeStats(:)
  integer(i4b),device :: statCounter(:)
   type(dim3) :: blocks,threads
   integer(i4b) :: err

  threads = dim3(128,1,1)
  blocks = dim3(nGRU/128+1,1,1)

  call calc_stats_kernel_var2<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
  end subroutine

 subroutine calc_stats_indx_iVar(iVar,pVar,nGRU,data_step,stat,dat,resetStats,finalizeStats,statCounter)
    use device_data_types
    use var_lookup,only:iLookINDEX
  integer(i4b) :: iVar,pVar
  integer(i4b) :: nGRU
  real(rkind) :: data_step
  type(var_dlength_device_stat) :: stat
  type(var_ilength_device) :: dat
  logical(lgt),device :: resetStats(:), finalizeStats(:)
  integer(i4b),device :: statCounter(:)
   type(dim3) :: blocks,threads

    threads = dim3(128,1,1)
  blocks = dim3(nGRU/128+1,1,1)
call calc_stats_kernel_var_i2<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%dat,resetStats,finalizeStats,statCounter)
  end subroutine


 subroutine calc_stats_flux_iVar(iVar,pVar,nGRU,data_step,stat,dat,resetStats,finalizeStats,statCounter)
    use device_data_types
    use var_lookup,only:iLookFLUX
    implicit none
  integer(i4b) :: iVar,pVar
  integer(i4b) :: nGRU
  real(rkind) :: data_step
  type(var_dlength_device_stat) :: stat
  type(var_dlength_index_device) :: dat
  logical(lgt),device :: resetStats(:), finalizeStats(:)
  integer(i4b),device :: statCounter(:)
   type(dim3) :: blocks,threads

    threads = dim3(128,1,1)
  blocks = dim3(nGRU/128+1,1,1)
  call calc_stats_kernel_var_flux<<<blocks,threads>>>(nGRU,data_step,stat%var(pVar)%statIndex,stat%var(pVar)%dat,dat%var(iVar)%ixStart,dat%dat,resetStats,finalizeStats,statCounter)
end subroutine


 subroutine calcStats_d(nGRU,stat,dat,meta,resetStats,finalizeStats,statCounter,err,message)
 use nr_type
 USE data_types,only:extended_info,dlength,ilength  ! metadata structure type
 USE var_lookup,only:iLookVarType                   ! named variables for variable types
 USE var_lookup,only:iLookSTAT                      ! named variables for output statistics types
     use device_data_types
 USE globalData,only:data_step        ! forcing timestep

 implicit none

 ! input variables
 integer(i4b),intent(in) :: nGRU
 type(var_dlength_device_stat) ,intent(inout)   :: stat          ! statistics
 class(*)      ,intent(in)      :: dat           ! data
 type(extended_info),intent(in) :: meta(:)          ! metadata
 logical(lgt)  ,intent(in),device      :: resetStats(:)    ! vector of flags to reset statistics
 logical(lgt)  ,intent(in),device      :: finalizeStats(:) ! vector of flags to reset statistics
 integer(i4b)  ,intent(in),device      :: statCounter(:)   ! number of time steps in each output frequency

 ! output variables
 integer(i4b)  ,intent(out)     :: err              ! error code
 character(*)  ,intent(out)     :: message          ! error message

 ! internals
 character(256)                 :: cmessage         ! error message
 integer(i4b)                   :: iVar             ! index for varaiable loop
 integer(i4b)                   :: pVar             ! index into parent structure
 real(rkind)                       :: tdata            ! dummy for pulling info from dat structure

 ! initialize error control
 err=0; message='calcStats/'

 ! loop through variables
 do iVar = 1,size(meta)

  ! don't do anything if var is not requested
  if (.not.meta(iVar)%varDesire) cycle

  ! only treat stats of scalars - all others handled separately
  if (meta(iVar)%varType==iLookVarType%outstat) then

   ! index in parent structure
   pVar = meta(iVar)%ixParent
   
   ! extract data from the structures
      ! calculate statistics

   select type (dat)
    ! class is (bvar_data_device);
    !   select type(stat)
    !    class is (var_dlength_device_stat); call calc_stats_bvar_iVar(pVar,iVar,nGRU,data_step,stat,dat,resetStats,finalizeStats,statCounter)
    !    class default; err=20;message=trim(message)//'mismatch of dat and stat types[bvar_data_device]';return
    !   end select
    class is (var_dlength_device);
      ! select type(stat)
      !  class is (var_dlength_device_stat); 
       call calc_stats_prog_iVar(pVar,iVar,nGRU,data_step,stat,dat,resetStats,finalizeStats,statCounter)
      !  class default; err=20;message=trim(message)//'mismatch of dat and stat types[prog_data_device]';return
      ! end select
    ! class is (var_dlength_device);
    !   select type(stat)
    !    class is (var_dlength_device_stat); call calc_stats_diag_iVar(pVar,iVar,nGRU,data_step,stat,dat,resetStats,finalizeStats,statCounter)
    !    class default; err=20;message=trim(message)//'mismatch of dat and stat types[diag_data_device]';return
    !   end select
    class is (var_d_device);
      ! select type(stat)
      !  class is (var_dlength_device_stat); 
       call calc_stats_forc_iVar(pVar,iVar,nGRU,data_step,stat,dat,resetStats,finalizeStats,statCounter)
      !  class default; err=20;message=trim(message)//'mismatch of dat and stat types[forc_data_device]';return
      ! end select
    class is (var_dlength_index_device);
      ! select type(stat)
      !  class is (var_dlength_device_stat); 
       call calc_stats_flux_iVar(pVar,iVar,nGRU,data_step,stat,dat,resetStats,finalizeStats,statCounter)
      !  class default; err=20;message=trim(message)//'mismatch of dat and stat types[flux_data_device]';return
      ! end select
    class is (var_ilength_device);
      ! select type(stat)
      !  class is (var_dlength_device_stat); 
       call calc_stats_indx_iVar(pVar,iVar,nGRU,data_step,stat,dat,resetStats,finalizeStats,statCounter)
      !  class default; err=20;message=trim(message)//'mismatch of dat and stat types[indx_data_device]';return
      ! end select

    class default;err=20;message=trim(message)//'dat type not found';return
   end select

   err = cudaDeviceSynchronize()

  end if  ! if calculating statistics
 end do  ! looping through variables

 return
 end subroutine calcStats_d

 subroutine calcStats_flux_d(nGRU,stat,dat,meta,resetStats,finalizeStats,statCounter,err,message)
 use nr_type
 USE data_types,only:extended_info,dlength,ilength  ! metadata structure type
 USE var_lookup,only:iLookVarType                   ! named variables for variable types
 USE var_lookup,only:iLookSTAT                      ! named variables for output statistics types
     use device_data_types
 USE globalData,only:data_step        ! forcing timestep

 implicit none

 ! input variables
 integer(i4b),intent(in) :: nGRU
 type(var_dlength_device_stat) ,intent(inout)   :: stat          ! statistics
 type(var_dlength_index_device)      ,intent(in)      :: dat           ! data
 type(extended_info),intent(in) :: meta(:)          ! metadata
 logical(lgt)  ,intent(in),device      :: resetStats(:)    ! vector of flags to reset statistics
 logical(lgt)  ,intent(in),device      :: finalizeStats(:) ! vector of flags to reset statistics
 integer(i4b)  ,intent(in),device      :: statCounter(:)   ! number of time steps in each output frequency

 ! output variables
 integer(i4b)  ,intent(out)     :: err              ! error code
 character(*)  ,intent(out)     :: message          ! error message

 ! internals
 character(256)                 :: cmessage         ! error message
 integer(i4b)                   :: iVar             ! index for varaiable loop
 integer(i4b)                   :: pVar             ! index into parent structure
 real(rkind)                       :: tdata            ! dummy for pulling info from dat structure

 ! initialize error control
 err=0; message='calcStats/'

 ! loop through variables
 do iVar = 1,size(meta)

  ! don't do anything if var is not requested
  if (.not.meta(iVar)%varDesire) cycle

  ! only treat stats of scalars - all others handled separately
  if (meta(iVar)%varType==iLookVarType%outstat) then

   ! index in parent structure
   pVar = meta(iVar)%ixParent
      ! print*, trim(meta(iVar)%varName)

   ! extract data from the structures
      ! calculate statistics

       call calc_stats_flux_iVar(pVar,iVar,nGRU,data_step,stat,dat,resetStats,finalizeStats,statCounter)

   err = cudaDeviceSynchronize()

  end if  ! if calculating statistics
 end do  ! looping through variables

 return
 end subroutine calcStats_flux_d


 subroutine calcStats_index_d(nGRU,stat,dat,meta,resetStats,finalizeStats,statCounter,err,message)
 use nr_type
 USE data_types,only:extended_info,dlength,ilength  ! metadata structure type
 USE var_lookup,only:iLookVarType                   ! named variables for variable types
 USE var_lookup,only:iLookSTAT                      ! named variables for output statistics types
     use device_data_types
 USE globalData,only:data_step        ! forcing timestep

 implicit none

 ! input variables
 integer(i4b),intent(in) :: nGRU
 type(var_dlength_device_stat) ,intent(inout)   :: stat          ! statistics
 type(var_ilength_device)      ,intent(in)      :: dat           ! data
 type(extended_info),intent(in) :: meta(:)          ! metadata
 logical(lgt)  ,intent(in),device      :: resetStats(:)    ! vector of flags to reset statistics
 logical(lgt)  ,intent(in),device      :: finalizeStats(:) ! vector of flags to reset statistics
 integer(i4b)  ,intent(in),device      :: statCounter(:)   ! number of time steps in each output frequency

 ! output variables
 integer(i4b)  ,intent(out)     :: err              ! error code
 character(*)  ,intent(out)     :: message          ! error message

 ! internals
 character(256)                 :: cmessage         ! error message
 integer(i4b)                   :: iVar             ! index for varaiable loop
 integer(i4b)                   :: pVar             ! index into parent structure
 real(rkind)                       :: tdata            ! dummy for pulling info from dat structure

 ! initialize error control
 err=0; message='calcStats/'

 ! loop through variables
 do iVar = 1,size(meta)

  ! don't do anything if var is not requested
  if (.not.meta(iVar)%varDesire) cycle

  ! only treat stats of scalars - all others handled separately
  if (meta(iVar)%varType==iLookVarType%outstat) then

   ! index in parent structure
   pVar = meta(iVar)%ixParent
  !  print*, trim(meta(iVar)%varName)
   
   ! extract data from the structures
      ! calculate statistics

   call calc_stats_indx_iVar(pVar,iVar,nGRU,data_step,stat,dat,resetStats,finalizeStats,statCounter)

   err = cudaDeviceSynchronize()

  end if  ! if calculating statistics
 end do  ! looping through variables

 return
 end subroutine calcStats_index_d

 ! ***********************************************************************************
 ! Private subroutine calc_stats is a generic function to deal with any variable type.
 ! Called from compile_stats
 ! ***********************************************************************************
 subroutine calc_stats(meta,stat,tdata,resetStats,finalizeStats,statCounter,err,message)
 use nr_type
 ! data structures
 USE data_types,only:var_info,ilength,dlength ! type dec for meta data structures
 USE var_lookup,only:maxVarFreq       ! # of output frequencies
 ! global variables
 USE globalData,only:data_step        ! forcing timestep
 ! structures of named variables
 USE var_lookup,only:iLookVarType     ! named variables for variable types
 USE var_lookup,only:iLookFREQ        ! named variables for output frequency
 USE var_lookup,only:iLookSTAT        ! named variables for output statistics
 USE var_lookup,only:iLookTIME        ! named variables for time information
 implicit none
 ! input variables
 class(var_info),intent(in)         :: meta              ! meta data structure
 class(*)       ,intent(inout)      :: stat              ! statistics structure
 real(rkind)       ,intent(in)         :: tdata             ! data value
 logical(lgt)   ,intent(in)         :: resetStats(:)     ! vector of flags to reset statistics
 logical(lgt)   ,intent(in)         :: finalizeStats(:)  ! vector of flags to reset statistics
 integer(i4b)   ,intent(in)         :: statCounter(:)   ! number of time steps in each output frequency
 ! output variables
 integer(i4b)   ,intent(out)        :: err               ! error code
 character(*)   ,intent(out)        :: message           ! error message
 ! internals
 real(rkind),dimension(maxvarFreq*2)   :: tstat             ! temporary stats vector
 integer(i4b)                       :: iFreq             ! index of output frequency
 ! initialize error control
 err=0; message='calc_stats/'

 ! extract variable from the data structure
 select type (stat)
  class is (ilength); tstat = real(stat%dat)
  class is (dlength); tstat = stat%dat
  class default;err=20;message=trim(message)//'stat type not found';return
 end select

 ! ---------------------------------------------
 ! reset statistics at new frequency period
 ! ---------------------------------------------
 do iFreq=1,maxVarFreq                              ! loop through output statistics
  if(resetStats(iFreq))then                         ! flag to reset statistics
   if(meta%statIndex(iFreq)==integerMissing) cycle  ! don't bother if output frequency is not desired for a given variable
   if(meta%varType/=iLookVarType%outstat) cycle     ! only calculate stats for scalars
   select case(meta%statIndex(iFreq))               ! act depending on the statistic
    ! -------------------------------------------------------------------------------------
    case (iLookSTAT%totl)                           ! * summation over period                  
     tstat(iFreq) = 0._rkind                           !     - resets stat at beginning of period
    case (iLookSTAT%mean)                           ! * mean over period                       
     tstat(iFreq) = 0._rkind                           !     - resets stat at beginning of period
    case (iLookSTAT%vari)                           ! * variance over period                   
     tstat(iFreq) = 0._rkind                           !     - resets E[X^2] term in var calc    
     tstat(maxVarFreq+iFreq) = 0._rkind                !     - resets E[X]^2 term                 
    case (iLookSTAT%mini)                           ! * minimum over period                    
     tstat(iFreq) = huge(tstat(iFreq))              !     - resets stat at beginning of period 
    case (iLookSTAT%maxi)                           ! * maximum over period                    
     tstat(iFreq) = -huge(tstat(iFreq))             !     - resets stat at beginning of period 
    case (iLookSTAT%inst)                           ! * instantaneous -- no need to reset
    case default
     message=trim(message)//'unable to identify type of statistic [reset]'
     err=20; return
    ! -------------------------------------------------------------------------------------
   end select
  end if
 end do ! looping through output frequencies

 ! ---------------------------------------------
 ! Calculate each statistic that is requested by user
 ! ---------------------------------------------
 do iFreq=1,maxVarFreq                                ! loop through output statistics
  if(meta%statIndex(iFreq)==integerMissing) cycle     ! don't bother if output frequency is not desired for a given variab;e
  if(meta%varType/=iLookVarType%outstat) cycle        ! only calculate stats for scalars
  select case(meta%statIndex(iFreq))                  ! act depending on the statistic
   ! -------------------------------------------------------------------------------------
   case (iLookSTAT%inst)                              ! * instantaneous value 
    tstat(iFreq) = tdata                              !     - data at a given time
   case (iLookSTAT%totl)                              ! * summation over period                    
    tstat(iFreq) = tstat(iFreq) + tdata*data_step     !     - increment data 
   case (iLookSTAT%mean)                              ! * mean over period                       
    tstat(iFreq) = tstat(iFreq) + tdata               !     -  increment data
   case (iLookSTAT%vari)                              ! * variance over period                   
    tstat(iFreq) = tstat(iFreq) + tdata**2                     ! - E[X^2] term in var calc    
    tstat(maxVarFreq+iFreq) = tstat(maxVarFreq+iFreq) + tdata  ! - E[X]^2 term                 
   case (iLookSTAT%mini)                              ! * minimum over period                    
    if (tdata<tstat(iFreq)) tstat(iFreq) = tdata      !     - check value 
   case (iLookSTAT%maxi)                              ! * maximum over period                    
    if (tdata>tstat(iFreq)) tstat(iFreq) = tdata      !     - check value 
   case default
    message=trim(message)//'unable to identify type of statistic [calculating stats]'
    err=20; return
   ! -------------------------------------------------------------------------------------
  end select
 end do ! looping through output frequencies

 ! ---------------------------------------------
 ! finalize statistics at end of frequency period
 ! ---------------------------------------------
 do iFreq=1,maxVarFreq                                ! loop through output statistics
  if(finalizeStats(iFreq))then
   if(meta%statIndex(iFreq)==integerMissing) cycle     ! don't bother if output frequency is not desired for a given variable
   if(meta%varType/=iLookVarType%outstat) cycle        ! only calculate stats for scalars
   select case(meta%statIndex(iFreq))                  ! act depending on the statistic
    ! -------------------------------------------------------------------------------------
    case (iLookSTAT%mean)                              ! * mean over period
     tstat(iFreq) = tstat(iFreq)/statCounter(iFreq)    !     - normalize sum into mean
    case (iLookSTAT%vari)                              ! * variance over period
     tstat(maxVarFreq+iFreq) = tstat(maxVarFreq+1)/statCounter(iFreq)            ! E[X] term
     tstat(iFreq) = tstat(iFreq)/statCounter(iFreq) - tstat(maxVarFreq+iFreq)**2 ! full variance
    case default ! do nothing -- don't need finalization for most stats
    ! -------------------------------------------------------------------------------------
   end select
  end if
 end do ! looping through output frequencies

 ! pack back into struc
 select type (stat)
  class is (ilength); stat%dat = int(tstat)
  class is (dlength); stat%dat = tstat
  class default;err=20;message=trim(message)//'stat type not found';return
 end select

 end subroutine calc_stats

 attributes(global) subroutine calc_stats_kernel_var(nGRU,&
 data_step, &
 statIndex,&
 stat,&
 var, &
resetStats,finalizeStats,statCounter)
! use initialize_device,only:get_iGRU
    integer(i4b),intent(in),value :: nGRU
    real(rkind),intent(in),value :: data_step
    integer(i4b) :: statIndex(:)
    real(rkind) :: stat(:,:)
    real(rkind) :: var(:)
     logical(lgt)   ,intent(in)         :: resetStats(:)     ! vector of flags to reset statistics
 logical(lgt)   ,intent(in)         :: finalizeStats(:)  ! vector of flags to reset statistics
 integer(i4b)   ,intent(in)         :: statCounter(:)   ! number of time steps in each output frequency
 integer(i4b) :: iGRU, err
 iGRU = (blockidx%x-1) * blockdim%x + threadidx%x
 if (iGRU .gt. nGRU) return
    call calc_stats_d_real(data_step,statIndex,stat(:,iGRU),var(iGRU),resetStats,finalizeStats,statCounter,err)

end subroutine

 attributes(global) subroutine calc_stats_kernel_var_i(nGRU,&
 data_step, &
 statIndex,&
 stat,&
 var, &
resetStats,finalizeStats,statCounter)
! use initialize_device,only:get_iGRU
    integer(i4b),intent(in),value :: nGRU
    real(rkind),intent(in),value :: data_step
    integer(i4b) :: statIndex(:)
    real(rkind) :: stat(:,:)
    integer(i4b) :: var(:)
     logical(lgt)   ,intent(in)         :: resetStats(:)     ! vector of flags to reset statistics
 logical(lgt)   ,intent(in)         :: finalizeStats(:)  ! vector of flags to reset statistics
 integer(i4b)   ,intent(in)         :: statCounter(:)   ! number of time steps in each output frequency
 integer(i4b) :: iGRU, err
 iGRU = (blockidx%x-1) * blockdim%x + threadidx%x
 if (iGRU .gt. nGRU) return
    call calc_stats_d_i4b(data_step,statIndex,stat(:,iGRU),var(iGRU),resetStats,finalizeStats,statCounter,err)

end subroutine

 attributes(global) subroutine calc_stats_kernel_var_i2(nGRU,&
 data_step, &
 statIndex,&
 stat,&
 var, &
resetStats,finalizeStats,statCounter)
! use initialize_device,only:get_iGRU
    integer(i4b),intent(in),value :: nGRU
    real(rkind),intent(in),value :: data_step
    integer(i4b) :: statIndex(:)
    real(rkind) :: stat(:,:)
    integer(i4b) :: var(:,:)
     logical(lgt)   ,intent(in)         :: resetStats(:)     ! vector of flags to reset statistics
 logical(lgt)   ,intent(in)         :: finalizeStats(:)  ! vector of flags to reset statistics
 integer(i4b)   ,intent(in)         :: statCounter(:)   ! number of time steps in each output frequency
 integer(i4b) :: iGRU, err
 iGRU = (blockidx%x-1) * blockdim%x + threadidx%x
 if (iGRU .gt. nGRU) return
    call calc_stats_d_i4b(data_step,statIndex,stat(:,iGRU),var(1,iGRU),resetStats,finalizeStats,statCounter,err)

end subroutine


 attributes(global) subroutine calc_stats_kernel_var_i_host(nGRU,&
 data_step, &
 statIndex,&
 stat,&
 var, &
resetStats,finalizeStats,statCounter)
! use initialize_device,only:get_iGRU
    integer(i4b),intent(in),value :: nGRU
    real(rkind),intent(in),value :: data_step
    integer(i4b) :: statIndex(:)
    real(rkind) :: stat(:,:)
    integer(i4b),value :: var
     logical(lgt)   ,intent(in)         :: resetStats(:)     ! vector of flags to reset statistics
 logical(lgt)   ,intent(in)         :: finalizeStats(:)  ! vector of flags to reset statistics
 integer(i4b)   ,intent(in)         :: statCounter(:)   ! number of time steps in each output frequency
 integer(i4b) :: iGRU, err
 iGRU = (blockidx%x-1) * blockdim%x + threadidx%x
 if (iGRU .gt. nGRU) return
    call calc_stats_d_i4b(data_step,statIndex,stat(:,iGRU),var,resetStats,finalizeStats,statCounter,err)

end subroutine

attributes(global) subroutine calc_stats_kernel_var_flux(nGRU,&
 data_step, &
 statIndex,&
 stat,&
 var, dat, &
resetStats,finalizeStats,statCounter)
! use initialize_device,only:get_iGRU
    integer(i4b),intent(in),value :: nGRU
    real(rkind),intent(in),value :: data_step
    integer(i4b) :: statIndex(:)
    real(rkind) :: stat(:,:)
    integer(i4b),value :: var
    real(rkind) :: dat(:,:)
     logical(lgt)   ,intent(in)         :: resetStats(:)     ! vector of flags to reset statistics
 logical(lgt)   ,intent(in)         :: finalizeStats(:)  ! vector of flags to reset statistics
 integer(i4b)   ,intent(in)         :: statCounter(:)   ! number of time steps in each output frequency
 integer(i4b) :: iGRU, err
 iGRU = (blockidx%x-1) * blockdim%x + threadidx%x
 if (iGRU .gt. nGRU) return
    call calc_stats_d_real(data_step,statIndex,stat(:,iGRU),dat(var,iGRU),resetStats,finalizeStats,statCounter,err)

end subroutine


 attributes(global) subroutine calc_stats_kernel_var2(nGRU,&
 data_step, &
 statIndex,&
 stat,&
 var, &
resetStats,finalizeStats,statCounter)
! use initialize_device,only:get_iGRU
    integer(i4b),intent(in),value :: nGRU
    real(rkind),intent(in),value :: data_step
    integer(i4b) :: statIndex(:)
    real(rkind) :: stat(:,:)
    real(rkind) :: var(:,:)
     logical(lgt)   ,intent(in)         :: resetStats(:)     ! vector of flags to reset statistics
 logical(lgt)   ,intent(in)         :: finalizeStats(:)  ! vector of flags to reset statistics
 integer(i4b)   ,intent(in)         :: statCounter(:)   ! number of time steps in each output frequency
 integer(i4b) :: iGRU, err
 iGRU = (blockidx%x-1) * blockdim%x + threadidx%x
 if (iGRU .gt. nGRU) return
    call calc_stats_d_real(data_step,statIndex,stat(:,iGRU),var(1,iGRU),resetStats,finalizeStats,statCounter,err)

end subroutine


 attributes(global) subroutine calc_stats_kernel_var_host(nGRU,&
 data_step, &
 statIndex,&
 stat,&
 var, &
resetStats,finalizeStats,statCounter)
! use initialize_device,only:get_iGRU
    integer(i4b),intent(in),value :: nGRU
    real(rkind),intent(in),value :: data_step
    integer(i4b) :: statIndex(:)
    real(rkind) :: stat(:,:)
    real(rkind),value :: var
     logical(lgt)   ,intent(in)         :: resetStats(:)     ! vector of flags to reset statistics
 logical(lgt)   ,intent(in)         :: finalizeStats(:)  ! vector of flags to reset statistics
 integer(i4b)   ,intent(in)         :: statCounter(:)   ! number of time steps in each output frequency
 integer(i4b) :: iGRU, err
 iGRU = (blockidx%x-1) * blockdim%x + threadidx%x
 if (iGRU .gt. nGRU) return
    call calc_stats_d_real(data_step,statIndex,stat(:,iGRU),var,resetStats,finalizeStats,statCounter,err)

end subroutine


! attributes(global) subroutine calc_stats_kernel_flux(&!nGRU,data_step,data, &
! statIndex_scalarStomResistSunlit,stat_scalarStomResistSunlit,ixscalarStomResistSunlit, &
! statIndex_scalarStomResistShaded,stat_scalarStomResistShaded,ixscalarStomResistShaded, &
! statIndex_scalarPhotosynthesisSunlit,stat_scalarPhotosynthesisSunlit,ixscalarPhotosynthesisSunlit, &
! statIndex_scalarPhotosynthesisShaded,stat_scalarPhotosynthesisShaded,ixscalarPhotosynthesisShaded, &
! statIndex_scalarCanopyTranspiration,stat_scalarCanopyTranspiration,ixscalarCanopyTranspiration, &
! statIndex_scalarCanopyEvaporation,stat_scalarCanopyEvaporation,ixscalarCanopyEvaporation, &
! statIndex_scalarGroundEvaporation,stat_scalarGroundEvaporation,ixscalarGroundEvaporation, &
! statIndex_scalarThroughfallSnow,stat_scalarThroughfallSnow,ixscalarThroughfallSnow, &
! statIndex_scalarThroughfallRain,stat_scalarThroughfallRain,ixscalarThroughfallRain, &
! statIndex_scalarCanopySnowUnloading,stat_scalarCanopySnowUnloading,ixscalarCanopySnowUnloading, &
! statIndex_scalarCanopyLiqDrainage,stat_scalarCanopyLiqDrainage,ixscalarCanopyLiqDrainage, &
! statIndex_scalarCanopyMeltFreeze,stat_scalarCanopyMeltFreeze,ixscalarCanopyMeltFreeze, &
! statIndex_scalarSnowDrainage,stat_scalarSnowDrainage,ixscalarSnowDrainage, &
! statIndex_scalarRainPlusMelt,stat_scalarRainPlusMelt,ixscalarRainPlusMelt, &
! statIndex_scalarMaxInfilRate,stat_scalarMaxInfilRate,ixscalarMaxInfilRate, &
! statIndex_scalarInfiltration,stat_scalarInfiltration,ixscalarInfiltration, &
! statIndex_scalarExfiltration,stat_scalarExfiltration,ixscalarExfiltration, &
! statIndex_scalarSurfaceRunoff,stat_scalarSurfaceRunoff,ixscalarSurfaceRunoff, &
! resetStats,finalizeStats,statCounter)
! implicit none
! ! integer(i4b),intent(in),value :: nGRU
! ! real(rkind),intent(in),value :: data_step
! ! real(rkind) :: data(:,:)
! integer(i4b),intent(in),value :: ixScalarStomResistSunlit
! real(rkind),intent(inout) :: stat_scalarStomResistSunlit(:,:)
! integer(i4b),intent(inout) :: statIndex_scalarStomResistSunlit(:)
! integer(i4b),intent(in),value :: ixScalarStomResistShaded
! real(rkind),intent(inout) :: stat_scalarStomResistShaded(:,:)
! integer(i4b),intent(inout) :: statIndex_scalarStomResistShaded(:)
! integer(i4b),intent(in),value :: ixScalarPhotosynthesisSunlit
! real(rkind),intent(inout) :: stat_scalarPhotosynthesisSunlit(:,:)
! integer(i4b),intent(inout) :: statIndex_scalarPhotosynthesisSunlit(:)
! integer(i4b),intent(in),value :: ixScalarPhotosynthesisShaded
! real(rkind),intent(inout) :: stat_scalarPhotosynthesisShaded(:,:)
! integer(i4b),intent(inout) :: statIndex_scalarPhotosynthesisShaded(:)
! integer(i4b),intent(in),value :: ixScalarCanopyTranspiration
! real(rkind),intent(inout) :: stat_scalarCanopyTranspiration(:,:)
! integer(i4b),intent(inout) :: statIndex_scalarCanopyTranspiration(:)
! integer(i4b),intent(in),value :: ixScalarCanopyEvaporation
! real(rkind),intent(inout) :: stat_scalarCanopyEvaporation(:,:)
! integer(i4b),intent(inout) :: statIndex_scalarCanopyEvaporation(:)
! integer(i4b),intent(in),value :: ixScalarGroundEvaporation
! real(rkind),intent(inout) :: stat_scalarGroundEvaporation(:,:)
! integer(i4b),intent(inout) :: statIndex_scalarGroundEvaporation(:)
! integer(i4b),intent(in),value :: ixScalarThroughfallSnow
! real(rkind),intent(inout) :: stat_scalarThroughfallSnow(:,:)
! integer(i4b),intent(inout) :: statIndex_scalarThroughfallSnow(:)
! integer(i4b),intent(in),value :: ixScalarThroughfallRain
! real(rkind),intent(inout) :: stat_scalarThroughfallRain(:,:)
! integer(i4b),intent(inout) :: statIndex_scalarThroughfallRain(:)
! integer(i4b),intent(in),value :: ixScalarCanopySnowUnloading
! real(rkind),intent(inout) :: stat_scalarCanopySnowUnloading(:,:)
! integer(i4b),intent(inout) :: statIndex_scalarCanopySnowUnloading(:)
! integer(i4b),intent(in),value :: ixScalarCanopyLiqDrainage
! real(rkind),intent(inout) :: stat_scalarCanopyLiqDrainage(:,:)
! integer(i4b),intent(inout) :: statIndex_scalarCanopyLiqDrainage(:)
! integer(i4b),intent(in),value :: ixScalarCanopyMeltFreeze
! real(rkind),intent(inout) :: stat_scalarCanopyMeltFreeze(:,:)
! integer(i4b),intent(inout) :: statIndex_scalarCanopyMeltFreeze(:)
! integer(i4b),intent(in),value :: ixScalarSnowDrainage
! real(rkind),intent(inout) :: stat_scalarSnowDrainage(:,:)
! integer(i4b),intent(inout) :: statIndex_scalarSnowDrainage(:)
! integer(i4b),intent(in),value :: ixScalarRainPlusMelt
! real(rkind),intent(inout) :: stat_scalarRainPlusMelt(:,:)
! integer(i4b),intent(inout) :: statIndex_scalarRainPlusMelt(:)
! integer(i4b),intent(in),value :: ixScalarMaxInfilRate
! real(rkind),intent(inout) :: stat_scalarMaxInfilRate(:,:)
! integer(i4b),intent(inout) :: statIndex_scalarMaxInfilRate(:)
! integer(i4b),intent(in),value :: ixScalarInfiltration
! real(rkind),intent(inout) :: stat_scalarInfiltration(:,:)
! integer(i4b),intent(inout) :: statIndex_scalarInfiltration(:)
! integer(i4b),intent(in),value :: ixScalarExfiltration
! real(rkind),intent(inout) :: stat_scalarExfiltration(:,:)
! integer(i4b),intent(inout) :: statIndex_scalarExfiltration(:)
! integer(i4b),intent(in),value :: ixScalarSurfaceRunoff
! real(rkind),intent(inout) :: stat_scalarSurfaceRunoff(:,:)
! integer(i4b),intent(inout) :: statIndex_scalarSurfaceRunoff(:)
!      logical(lgt)   ,intent(in)         :: resetStats(:)     ! vector of flags to reset statistics
!  logical(lgt)   ,intent(in)         :: finalizeStats(:)  ! vector of flags to reset statistics
!  integer(i4b)   ,intent(in)         :: statCounter(:)   ! number of time steps in each output frequency


! end subroutine

 attributes(device) subroutine calc_stats_d_real(data_step,statIndex,stat,tdata,resetStats,finalizeStats,statCounter,err)
 use nr_type
 ! data structures
 USE data_types,only:var_info,ilength,dlength ! type dec for meta data structures
 USE var_lookup,only:maxVarFreq       ! # of output frequencies
 ! global variables
!  USE globalData,only:data_step        ! forcing timestep
 ! structures of named variables
 USE var_lookup,only:iLookVarType     ! named variables for variable types
 USE var_lookup,only:iLookFREQ        ! named variables for output frequency
 USE var_lookup,only:iLookSTAT        ! named variables for output statistics
 USE var_lookup,only:iLookTIME        ! named variables for time information
 implicit none
 real(rkind) :: data_step
 ! input variables
!  class(var_info),intent(in)         :: meta              ! meta data structure
 integer(i4b), intent(in) :: statIndex(:)
 real(rkind)       ,intent(inout)      :: stat(:)              ! statistics structure
 real(rkind)       ,intent(in)         :: tdata             ! data value
 logical(lgt)   ,intent(in)         :: resetStats(:)     ! vector of flags to reset statistics
 logical(lgt)   ,intent(in)         :: finalizeStats(:)  ! vector of flags to reset statistics
 integer(i4b)   ,intent(in)         :: statCounter(:)   ! number of time steps in each output frequency
 ! output variables
 integer(i4b)   ,intent(out)        :: err               ! error code
!  character(*)   ,intent(out)        :: message           ! error message
 ! internals
!  real(rkind),dimension(maxvarFreq*2)   :: tstat             ! temporary stats vector
 integer(i4b)                       :: iFreq             ! index of output frequency
 ! initialize error control
 err=0


 ! ---------------------------------------------
 ! reset statistics at new frequency period
 ! ---------------------------------------------
 if (size(statIndex).eq.1) return
!  print*, size(resetStats), maxVarFreq
 do iFreq=1,maxVarFreq                              ! loop through output statistics
  if(resetStats(iFreq))then                         ! flag to reset statistics
   if(statIndex(iFreq)==integerMissing) cycle  ! don't bother if output frequency is not desired for a given variable
!    if(meta%varType/=iLookVarType%outstat) cycle     ! only calculate stats for scalars
   select case(statIndex(iFreq))               ! act depending on the statistic
    ! -------------------------------------------------------------------------------------
    case (iLookSTAT%totl)                           ! * summation over period                  
     stat(iFreq) = 0._rkind                           !     - resets stat at beginning of period
    case (iLookSTAT%mean)                           ! * mean over period                       
     stat(iFreq) = 0._rkind                           !     - resets stat at beginning of period
    case (iLookSTAT%vari)                           ! * variance over period                   
     stat(iFreq) = 0._rkind                           !     - resets E[X^2] term in var calc    
     stat(maxVarFreq+iFreq) = 0._rkind                !     - resets E[X]^2 term                 
    case (iLookSTAT%mini)                           ! * minimum over period                    
     stat(iFreq) = huge(stat(iFreq))              !     - resets stat at beginning of period 
    case (iLookSTAT%maxi)                           ! * maximum over period                    
     stat(iFreq) = -huge(stat(iFreq))             !     - resets stat at beginning of period 
    case (iLookSTAT%inst)                           ! * instantaneous -- no need to reset
    case default
    !  message=trim(message)//'unable to identify type of statistic [reset]'
     err=20; return
    ! -------------------------------------------------------------------------------------
   end select
  end if
 end do ! looping through output frequencies

 ! ---------------------------------------------
 ! Calculate each statistic that is requested by user
 ! ---------------------------------------------
 do iFreq=1,maxVarFreq                                ! loop through output statistics
  if(statIndex(iFreq)==integerMissing) cycle     ! don't bother if output frequency is not desired for a given variab;e
!   if(meta%varType/=iLookVarType%outstat) cycle        ! only calculate stats for scalars
  select case(statIndex(iFreq))                  ! act depending on the statistic
   ! -------------------------------------------------------------------------------------
   case (iLookSTAT%inst)                              ! * instantaneous value 
    stat(iFreq) = tdata                              !     - data at a given time
   case (iLookSTAT%totl)                              ! * summation over period                    
    stat(iFreq) = stat(iFreq) + tdata*data_step     !     - increment data 
   case (iLookSTAT%mean)                              ! * mean over period                       
    stat(iFreq) = stat(iFreq) + tdata               !     -  increment data
   case (iLookSTAT%vari)                              ! * variance over period                   
    stat(iFreq) = stat(iFreq) + tdata**2                     ! - E[X^2] term in var calc    
    stat(maxVarFreq+iFreq) = stat(maxVarFreq+iFreq) + tdata  ! - E[X]^2 term                 
   case (iLookSTAT%mini)                              ! * minimum over period                    
    if (tdata<stat(iFreq)) stat(iFreq) = tdata      !     - check value 
   case (iLookSTAT%maxi)                              ! * maximum over period                    
    if (tdata>stat(iFreq)) stat(iFreq) = tdata      !     - check value 
   case default
    ! message=trim(message)//'unable to identify type of statistic [calculating stats]'
    err=20; return
   ! -------------------------------------------------------------------------------------
  end select
 end do ! looping through output frequencies

 ! ---------------------------------------------
 ! finalize statistics at end of frequency period
 ! ---------------------------------------------
 do iFreq=1,maxVarFreq                                ! loop through output statistics
  if(finalizeStats(iFreq))then
   if(statIndex(iFreq)==integerMissing) cycle     ! don't bother if output frequency is not desired for a given variable
!    if(meta%varType/=iLookVarType%outstat) cycle        ! only calculate stats for scalars
   select case(statIndex(iFreq))                  ! act depending on the statistic
    ! -------------------------------------------------------------------------------------
    case (iLookSTAT%mean)                              ! * mean over period
     stat(iFreq) = stat(iFreq)/statCounter(iFreq)    !     - normalize sum into mean
    case (iLookSTAT%vari)                              ! * variance over period
     stat(maxVarFreq+iFreq) = stat(maxVarFreq+1)/statCounter(iFreq)            ! E[X] term
     stat(iFreq) = stat(iFreq)/statCounter(iFreq) - stat(maxVarFreq+iFreq)**2 ! full variance
    case default ! do nothing -- don't need finalization for most stats
    ! -------------------------------------------------------------------------------------
   end select
  end if
 end do ! looping through output frequencies


 end subroutine calc_stats_d_real

  subroutine calc_stats_h_real(data_step,statIndex,stat,tdata,resetStats,finalizeStats,statCounter,err)
 use nr_type
 ! data structures
 USE data_types,only:var_info,ilength,dlength ! type dec for meta data structures
 USE var_lookup,only:maxVarFreq       ! # of output frequencies
 ! global variables
!  USE globalData,only:data_step        ! forcing timestep
 ! structures of named variables
 USE var_lookup,only:iLookVarType     ! named variables for variable types
 USE var_lookup,only:iLookFREQ        ! named variables for output frequency
 USE var_lookup,only:iLookSTAT        ! named variables for output statistics
 USE var_lookup,only:iLookTIME        ! named variables for time information
 implicit none
 real(rkind) :: data_step
 ! input variables
!  class(var_info),intent(in)         :: meta              ! meta data structure
 integer(i4b), intent(in) :: statIndex(:)
 real(rkind)       ,intent(inout)      :: stat(:)              ! statistics structure
 real(rkind)       ,intent(in)         :: tdata             ! data value
 logical(lgt)   ,intent(in)         :: resetStats(:)     ! vector of flags to reset statistics
 logical(lgt)   ,intent(in)         :: finalizeStats(:)  ! vector of flags to reset statistics
 integer(i4b)   ,intent(in)         :: statCounter(:)   ! number of time steps in each output frequency
 ! output variables
 integer(i4b)   ,intent(out)        :: err               ! error code
!  character(*)   ,intent(out)        :: message           ! error message
 ! internals
!  real(rkind),dimension(maxvarFreq*2)   :: tstat             ! temporary stats vector
 integer(i4b)                       :: iFreq             ! index of output frequency
 ! initialize error control
 err=0


 ! ---------------------------------------------
 ! reset statistics at new frequency period
 ! ---------------------------------------------
 if (size(statIndex).eq.1) return
 do iFreq=1,maxVarFreq                              ! loop through output statistics
  if(resetStats(iFreq))then                         ! flag to reset statistics
   if(statIndex(iFreq)==integerMissing) cycle  ! don't bother if output frequency is not desired for a given variable
!    if(meta%varType/=iLookVarType%outstat) cycle     ! only calculate stats for scalars
   select case(statIndex(iFreq))               ! act depending on the statistic
    ! -------------------------------------------------------------------------------------
    case (iLookSTAT%totl)                           ! * summation over period                  
     stat(iFreq) = 0._rkind                           !     - resets stat at beginning of period
    case (iLookSTAT%mean)                           ! * mean over period                       
     stat(iFreq) = 0._rkind                           !     - resets stat at beginning of period
    case (iLookSTAT%vari)                           ! * variance over period                   
     stat(iFreq) = 0._rkind                           !     - resets E[X^2] term in var calc    
     stat(maxVarFreq+iFreq) = 0._rkind                !     - resets E[X]^2 term                 
    case (iLookSTAT%mini)                           ! * minimum over period                    
     stat(iFreq) = huge(stat(iFreq))              !     - resets stat at beginning of period 
    case (iLookSTAT%maxi)                           ! * maximum over period                    
     stat(iFreq) = -huge(stat(iFreq))             !     - resets stat at beginning of period 
    case (iLookSTAT%inst)                           ! * instantaneous -- no need to reset
    case default
    !  message=trim(message)//'unable to identify type of statistic [reset]'
     err=20; return
    ! -------------------------------------------------------------------------------------
   end select
  end if
 end do ! looping through output frequencies

 ! ---------------------------------------------
 ! Calculate each statistic that is requested by user
 ! ---------------------------------------------
 do iFreq=1,maxVarFreq                                ! loop through output statistics
  if(statIndex(iFreq)==integerMissing) cycle     ! don't bother if output frequency is not desired for a given variab;e
!   if(meta%varType/=iLookVarType%outstat) cycle        ! only calculate stats for scalars
  select case(statIndex(iFreq))                  ! act depending on the statistic
   ! -------------------------------------------------------------------------------------
   case (iLookSTAT%inst)                              ! * instantaneous value 
    stat(iFreq) = tdata                              !     - data at a given time
   case (iLookSTAT%totl)                              ! * summation over period                    
    stat(iFreq) = stat(iFreq) + tdata*data_step     !     - increment data 
   case (iLookSTAT%mean)                              ! * mean over period                       
    stat(iFreq) = stat(iFreq) + tdata               !     -  increment data
   case (iLookSTAT%vari)                              ! * variance over period                   
    stat(iFreq) = stat(iFreq) + tdata**2                     ! - E[X^2] term in var calc    
    stat(maxVarFreq+iFreq) = stat(maxVarFreq+iFreq) + tdata  ! - E[X]^2 term                 
   case (iLookSTAT%mini)                              ! * minimum over period                    
    if (tdata<stat(iFreq)) stat(iFreq) = tdata      !     - check value 
   case (iLookSTAT%maxi)                              ! * maximum over period                    
    if (tdata>stat(iFreq)) stat(iFreq) = tdata      !     - check value 
   case default
    ! message=trim(message)//'unable to identify type of statistic [calculating stats]'
    err=20; return
   ! -------------------------------------------------------------------------------------
  end select
 end do ! looping through output frequencies

 ! ---------------------------------------------
 ! finalize statistics at end of frequency period
 ! ---------------------------------------------
 do iFreq=1,maxVarFreq                                ! loop through output statistics
  if(finalizeStats(iFreq))then
   if(statIndex(iFreq)==integerMissing) cycle     ! don't bother if output frequency is not desired for a given variable
!    if(meta%varType/=iLookVarType%outstat) cycle        ! only calculate stats for scalars
   select case(statIndex(iFreq))                  ! act depending on the statistic
    ! -------------------------------------------------------------------------------------
    case (iLookSTAT%mean)                              ! * mean over period
     stat(iFreq) = stat(iFreq)/statCounter(iFreq)    !     - normalize sum into mean
    case (iLookSTAT%vari)                              ! * variance over period
     stat(maxVarFreq+iFreq) = stat(maxVarFreq+1)/statCounter(iFreq)            ! E[X] term
     stat(iFreq) = stat(iFreq)/statCounter(iFreq) - stat(maxVarFreq+iFreq)**2 ! full variance
    case default ! do nothing -- don't need finalization for most stats
    ! -------------------------------------------------------------------------------------
   end select
  end if
 end do ! looping through output frequencies


 end subroutine calc_stats_h_real

 attributes(device) subroutine calc_stats_d_i4b(data_step,statIndex,stat,data,resetStats,finalizeStats,statCounter,err)
 use nr_type
 ! data structures
 USE data_types,only:var_info,ilength,dlength ! type dec for meta data structures
 USE var_lookup,only:maxVarFreq       ! # of output frequencies
 ! global variables
!  USE globalData,only:data_step        ! forcing timestep
 ! structures of named variables
 USE var_lookup,only:iLookVarType     ! named variables for variable types
 USE var_lookup,only:iLookFREQ        ! named variables for output frequency
 USE var_lookup,only:iLookSTAT        ! named variables for output statistics
 USE var_lookup,only:iLookTIME        ! named variables for time information
 implicit none
 real(rkind) :: data_step
 ! input variables
!  class(var_info),intent(in)         :: meta              ! meta data structure
 integer(i4b), intent(in) :: statIndex(:)
 real(rkind)       ,intent(inout)      :: stat(:)              ! statistics structure
 integer(i4b)       ,intent(in)         :: data             ! data value
 logical(lgt)   ,intent(in)         :: resetStats(:)     ! vector of flags to reset statistics
 logical(lgt)   ,intent(in)         :: finalizeStats(:)  ! vector of flags to reset statistics
 integer(i4b)   ,intent(in)         :: statCounter(:)   ! number of time steps in each output frequency
 ! output variables
 integer(i4b)   ,intent(out)        :: err               ! error code
!  character(*)   ,intent(out)        :: message           ! error message
 ! internals
!  real(rkind),dimension(maxvarFreq*2)   :: tstat             ! temporary stats vector
 integer(i4b)                       :: iFreq             ! index of output frequency
 real(rkind) :: tdata
 ! initialize error control
 err=0

 tdata = real(data)

 ! ---------------------------------------------
 ! reset statistics at new frequency period
 ! ---------------------------------------------
 if (size(statIndex).eq.1) return
 do iFreq=1,maxVarFreq                              ! loop through output statistics
  if(resetStats(iFreq))then                         ! flag to reset statistics
   if(statIndex(iFreq)==integerMissing) cycle  ! don't bother if output frequency is not desired for a given variable
!    if(meta%varType/=iLookVarType%outstat) cycle     ! only calculate stats for scalars
   select case(statIndex(iFreq))               ! act depending on the statistic
    ! -------------------------------------------------------------------------------------
    case (iLookSTAT%totl)                           ! * summation over period                  
     stat(iFreq) = 0._rkind                           !     - resets stat at beginning of period
    case (iLookSTAT%mean)                           ! * mean over period                       
     stat(iFreq) = 0._rkind                           !     - resets stat at beginning of period
    case (iLookSTAT%vari)                           ! * variance over period                   
     stat(iFreq) = 0._rkind                           !     - resets E[X^2] term in var calc    
     stat(maxVarFreq+iFreq) = 0._rkind                !     - resets E[X]^2 term                 
    case (iLookSTAT%mini)                           ! * minimum over period                    
     stat(iFreq) = huge(stat(iFreq))              !     - resets stat at beginning of period 
    case (iLookSTAT%maxi)                           ! * maximum over period                    
     stat(iFreq) = -huge(stat(iFreq))             !     - resets stat at beginning of period 
    case (iLookSTAT%inst)                           ! * instantaneous -- no need to reset
    case default
    !  message=trim(message)//'unable to identify type of statistic [reset]'
     err=20; return
    ! -------------------------------------------------------------------------------------
   end select
  end if
 end do ! looping through output frequencies

 ! ---------------------------------------------
 ! Calculate each statistic that is requested by user
 ! ---------------------------------------------
 do iFreq=1,maxVarFreq                                ! loop through output statistics
  if(statIndex(iFreq)==integerMissing) cycle     ! don't bother if output frequency is not desired for a given variab;e
!   if(meta%varType/=iLookVarType%outstat) cycle        ! only calculate stats for scalars
  select case(statIndex(iFreq))                  ! act depending on the statistic
   ! -------------------------------------------------------------------------------------
   case (iLookSTAT%inst)                              ! * instantaneous value 
    stat(iFreq) = tdata                              !     - data at a given time
   case (iLookSTAT%totl)                              ! * summation over period                    
    stat(iFreq) = stat(iFreq) + tdata*data_step     !     - increment data 
   case (iLookSTAT%mean)                              ! * mean over period                       
    stat(iFreq) = stat(iFreq) + tdata               !     -  increment data
   case (iLookSTAT%vari)                              ! * variance over period                   
    stat(iFreq) = stat(iFreq) + tdata**2                     ! - E[X^2] term in var calc    
    stat(maxVarFreq+iFreq) = stat(maxVarFreq+iFreq) + tdata  ! - E[X]^2 term                 
   case (iLookSTAT%mini)                              ! * minimum over period                    
    if (tdata<stat(iFreq)) stat(iFreq) = tdata      !     - check value 
   case (iLookSTAT%maxi)                              ! * maximum over period                    
    if (tdata>stat(iFreq)) stat(iFreq) = tdata      !     - check value 
   case default
    ! message=trim(message)//'unable to identify type of statistic [calculating stats]'
    err=20; return
   ! -------------------------------------------------------------------------------------
  end select
 end do ! looping through output frequencies

 ! ---------------------------------------------
 ! finalize statistics at end of frequency period
 ! ---------------------------------------------
 do iFreq=1,maxVarFreq                                ! loop through output statistics
  if(finalizeStats(iFreq))then
   if(statIndex(iFreq)==integerMissing) cycle     ! don't bother if output frequency is not desired for a given variable
!    if(meta%varType/=iLookVarType%outstat) cycle        ! only calculate stats for scalars
   select case(statIndex(iFreq))                  ! act depending on the statistic
    ! -------------------------------------------------------------------------------------
    case (iLookSTAT%mean)                              ! * mean over period
     stat(iFreq) = stat(iFreq)/statCounter(iFreq)    !     - normalize sum into mean
    case (iLookSTAT%vari)                              ! * variance over period
     stat(maxVarFreq+iFreq) = stat(maxVarFreq+1)/statCounter(iFreq)            ! E[X] term
     stat(iFreq) = stat(iFreq)/statCounter(iFreq) - stat(maxVarFreq+iFreq)**2 ! full variance
    case default ! do nothing -- don't need finalization for most stats
    ! -------------------------------------------------------------------------------------
   end select
  end if
 end do ! looping through output frequencies


 end subroutine calc_stats_d_i4b


end module output_stats
