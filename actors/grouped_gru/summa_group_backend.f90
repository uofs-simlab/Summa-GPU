! Grouped in-process CAF/SUMMA-GPU adapter; the existing GPU solver advances all columns.
! One model lifetime per process until SUMMA's saved globals are isolated.
! SPDX-License-Identifier: GPL-3.0-or-later
module summa_group_backend
  use iso_c_binding
  use nrtype
  use cudafor
  use summa_type, only: summa1_type_dec
  use summa_init, only: summa_initialize
  use summa_setup, only: summa_paramSetup
  use summa_restart, only: summa_readRestart
  use summa_forcing, only: summa_readForcing
  use summa_modelRun, only: summa_runPhysics
  use summa_writeOutput, only: summa_writeOutputFiles
  use globalData, only: numtim, ncid, integerMissing
  implicit none
  private
  public :: summa_actor_initialize, summa_actor_advance, summa_actor_finish
  type(summa1_type_dec), allocatable, save :: model
  integer, save :: completed = 0
  logical, save :: initialized = .false., started = .false., failed = .false.
contains
  subroutine reply(text, buffer)
    character(*), intent(in) :: text
    character(c_char), intent(out) :: buffer(1024)
    integer :: i
    buffer = c_null_char
    do i = 1, min(len_trim(text), 1023)
      buffer(i) = text(i:i)
    end do
  end subroutine

  logical function select_stream(stream, buffer)
    integer(c_intptr_t), intent(in) :: stream
    character(c_char), intent(out) :: buffer(1024)
    integer :: status
    status = cudaforSetDefaultStream(stream=stream)
    select_stream = status == 0
    if (select_stream) select_stream = cudaforGetDefaultStream() == stream
    if (.not. select_stream) call reply('Unable to bind Fortran stream', buffer)
  end function

  integer(c_int) function summa_actor_initialize(stream, steps, buffer) bind(C)
    integer(c_intptr_t), value :: stream
    integer(c_int), intent(out) :: steps
    character(c_char), intent(out) :: buffer(1024)
    integer :: err
    character(1024) :: message
    steps = 0
    summa_actor_initialize = 1
    call reply('Model initialization already attempted', buffer)
    if (started) return
    started = .true.
    if (.not. select_stream(stream, buffer)) return
    allocate(model)
    call summa_initialize(model, err, message)
    if (err == 0 .and. model%nGRU < 1) then
      err = 1
      message = 'Grouped adapter requires at least one GRU'
    end if
    if (err == 0) print *, 'GPU_GROUP local_grus=', model%nGRU
    if (err == 0) call summa_paramSetup(model, err, message)
    if (err == 0) call summa_readRestart(model, err, message)
    if (err == 0) then
      err = cudaDeviceSynchronize()
      message = 'CUDA initialization synchronization failed'
    end if
    if (err /= 0) then
      failed = .true.
      call reply(message, buffer)
      return
    end if
    initialized = .true.
    steps = numtim
    summa_actor_initialize = 0
    call reply('Initialized existing SUMMA-GPU physics and solver', buffer)
  end function

  integer(c_int) function summa_actor_advance(stream, expected_step, buffer) bind(C)
    integer(c_intptr_t), value :: stream
    integer(c_int), value :: expected_step
    character(c_char), intent(out) :: buffer(1024)
    integer :: err
    character(1024) :: message
    summa_actor_advance = 1
    call reply('Invalid model phase or nonconsecutive timestep', buffer)
    if (.not. initialized .or. failed) return
    if (expected_step /= completed+1 .or. expected_step > numtim) return
    if (.not. select_stream(stream, buffer)) return
    print *, 'BACKEND forcing', expected_step
    call summa_readForcing(expected_step, model, err, message)
    print *, 'BACKEND physics', expected_step
    if (err == 0) call summa_runPhysics(expected_step, model, err, message)
    print *, 'BACKEND output', expected_step
    if (err == 0) call summa_writeOutputFiles(expected_step, model, err, message)
    ! Initial correctness checkpoint: IDA/MAGMA may use additional streams.
    ! A reply certifies completion, not merely availability of a device pointer.
    if (err == 0) then
      err = cudaDeviceSynchronize()
      message = 'CUDA timestep synchronization failed'
    end if
    if (err /= 0) then
      failed = .true.
      call reply(message, buffer)
      return
    end if
    completed = expected_step
    summa_actor_advance = 0
    call reply('Timestep completed', buffer)
  end function

  integer(c_int) function summa_actor_finish(stream, buffer) bind(C)
    use netcdf, only: nf90_close, nf90_noerr, nf90_ebadid
    integer(c_intptr_t), value :: stream
    character(c_char), intent(out) :: buffer(1024)
    integer :: i, err, close_err
    summa_actor_finish = 1
    call reply('Cannot finish before all timesteps complete', buffer)
    if (.not. initialized .or. failed .or. completed /= numtim) return
    if (.not. select_stream(stream, buffer)) return
    err = cudaDeviceSynchronize()
    do i = 1, size(ncid)
      if (ncid(i) == integerMissing) cycle
      close_err = nf90_close(ncid(i))
      if (close_err /= nf90_noerr .and. close_err /= nf90_ebadid) err = close_err
      ncid(i) = integerMissing
    end do
    call reply('Failed to synchronize or close model output', buffer)
    if (err /= 0) return
    ! No Fortran STOP: CAF must receive the completion and shut down itself.
    ! Global/device allocations remain model-owned until this process exits.
    initialized = .false.
    summa_actor_finish = 0
    call reply('Model complete; output closed', buffer)
  end function
end module
