module summa_errors
  use nr_type

implicit none
! canopySnow
integer(i4b),parameter,public :: err_canopy_snow_max_branch = 1
integer(i4b),parameter,public :: err_canopy_snow_new_snow_density = 2
integer(i4b),parameter,public :: err_canopy_snow_converge = 3
! check_icond
integer(i4b),parameter,public :: err_checkicond_iceTol = 100
integer(i4b),parameter,public :: err_checkicond_VFL0 = 101
integer(i4b),parameter,public :: err_checkicond_VFL1 = 102
integer(i4b),parameter,public :: err_checkicond_VFI_high = 103
integer(i4b),parameter,public :: err_checkicond_VFI_low = 104
integer(i4b),parameter,public :: err_checkicond_scalarTheta_high = 105
integer(i4b),parameter,public :: err_checkicond_scalarTheta_low = 106
integer(i4b),parameter,public :: err_checkicond_vGn_n = 107
integer(i4b),parameter,public :: err_checkicond_vGn_alpha = 108
integer(i4b),parameter,public :: err_checkicond_VFL_res = 109
integer(i4b),parameter,public :: err_checkicond_VFL_sat = 110
integer(i4b),parameter,public :: err_checkicond_VFI0 = 111
integer(i4b),parameter,public :: err_checkicond_VFI_sat = 112
integer(i4b),parameter,public :: err_checkicond_scalarTheta_res = 113
integer(i4b),parameter,public :: err_checkicond_scalarTheta_sat = 114
integer(i4b),parameter,public :: err_checkicond_unknown_layer = 115
integer(i4b),parameter,public :: err_checkicond_layerType = 116
integer(i4b),parameter,public :: err_checkicond_SnowTemp = 117
integer(i4b),parameter,public :: err_checkicond_heightMismatch = 118
public::handle_err
contains

subroutine handle_err(err,status,message)
  integer(i4b),intent(in),device :: err
  integer(i4b),intent(in),device :: status(:)
  character(*),intent(inout) :: message

  ! local
  integer(i4b) :: err_host,status_host,iGRU
  character(256) :: cmessage
  err_host = err
  if (err_host.ne.0) then
    do iGRU=1,size(status)
      status_host = status(iGRU)
      select case(status_host)
      case (err_canopy_snow_max_branch)
        write(cmessage,'(A,I0,A)') &
        'canopySnow/unable to identify option for maximum branch interception capacity[iGRU=', &
        iGRU, ']'
        message=trim(message)//trim(cmessage)
      case (err_canopy_snow_new_snow_density)
        write(cmessage,'(A,I0,A)') &
        'canopySnow/invalid new snow density[iGRU=', &
        iGRU, ']'
        message=trim(message)//trim(cmessage)
      case (err_canopy_snow_converge)
        write(cmessage,'(A,I0,A)') &
        'canopySnow/failed to converge [mass][iGRU=', &
        iGRU, ']'
        message=trim(message)//trim(cmessage)
      case (err_checkicond_iceTol)
        write(cmessage,'(A,I0,A)') trim(message)//'canopy ice > canIceTol when canopy temperature > Tfreeze [iGRU=',iGRU,']'
        message=trim(message)//trim(cmessage)
      end select


    end do  
  endif
end subroutine
end module summa_errors