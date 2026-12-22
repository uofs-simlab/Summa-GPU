! A Fortran main initializes the NVIDIA runtime and command-line arguments.
program summa_actor_main
  use iso_c_binding, only: c_int
  implicit none
  interface
    integer(c_int) function summa_caf_main() bind(C)
      import c_int
    end function
  end interface
  integer(c_int) :: status
  status = summa_caf_main()
  if (status /= 0) stop 1
end program
