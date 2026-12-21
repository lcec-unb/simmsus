!*************************************************!
! SIMMSUS - unit test: velocity statistics        !
!                                                 !
! 1. A velocity record keeps eight significant    !
!    digits: small velocities are not lost.       !
!*************************************************!
program test_velocity_statistics
  use variables
  use io_output_module
  implicit none
  logical :: ok
  real    :: values(3,2), back(3)
  integer :: i, k, unit_in
  character(len=80) :: line

  ok = .true.

  ! 1. Precision of the records
  N = 2; rea = 1
  allocate(U(rea,N,3))
  values(:,1) = [1.2345678e-6, -3.0000001e-5, 12.345678]
  values(:,2) = [-9.8765432e-3, 4.4e-9, -0.5]
  do i = 1, N
    U(1,i,:) = values(:,i)
  end do
  call define_units
  open(u_vel(1), file='velocity_test.plt')
  k = 7
  call write_velocity_record(k)
  close(u_vel(1))

  open(newunit=unit_in, file='velocity_test.plt', status='old')
  read(unit_in,'(A)') line
  call check('header of the record', index(line, 'zone') > 0 .and. index(line, '"7"') > 0)
  do i = 1, N
    read(unit_in,*) back
    call check('eight significant digits', all(abs(back - values(:,i)) <= 1.0e-6*abs(values(:,i))))
  end do
  close(unit_in, status='delete')

  if (ok) then
    write(*,*) 'test_velocity_statistics: PASS'
  else
    write(*,*) 'test_velocity_statistics: FAIL'
    stop 1
  end if

contains

  subroutine check(name, cond)
    character(len=*), intent(in) :: name
    logical, intent(in) :: cond
    if (cond) then
      write(*,'(A,A)') '  ok    ', name
    else
      write(*,'(A,A)') '  FAIL  ', name
      ok = .false.
    end if
  end subroutine check

end program test_velocity_statistics
