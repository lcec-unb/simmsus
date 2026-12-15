!*************************************************!
! SIMMSUS - unit test: periodic boundary          !
!                                                 !
! A particle that leaves the box through a face   !
! must reappear close to the opposite face.       !
!*************************************************!
program test_pbc
  use variables
  use subroutines
  implicit none
  integer :: i
  real :: expected(6,3)
  logical :: ok

  rea = 1; N = 6; l = 10.0; h = 12.0
  allocate(X(rea,N,3))

  ! Particles slightly outside each of the six faces
  X(1,1,:) = (/ -0.3,  5.0,  5.0 /);  expected(1,:) = (/  9.7,  5.0,  5.0 /)
  X(1,2,:) = (/ 10.4,  5.0,  5.0 /);  expected(2,:) = (/  0.4,  5.0,  5.0 /)
  X(1,3,:) = (/  5.0, -0.2,  5.0 /);  expected(3,:) = (/  5.0,  9.8,  5.0 /)
  X(1,4,:) = (/  5.0, 10.1,  5.0 /);  expected(4,:) = (/  5.0,  0.1,  5.0 /)
  X(1,5,:) = (/  5.0,  5.0, -0.5 /);  expected(5,:) = (/  5.0,  5.0, 11.5 /)
  X(1,6,:) = (/  5.0,  5.0, 12.6 /);  expected(6,:) = (/  5.0,  5.0,  0.6 /)

  call periodic_boundary

  ok = .true.
  do i = 1, N
    if (any(abs(X(1,i,:) - expected(i,:)) > 1.0e-4)) then
      ok = .false.
      write(*,'(A,I2,A,3F9.4,A,3F9.4)') '   particle', i, ': got', X(1,i,:), '  expected', expected(i,:)
    end if
  end do

  if (ok) then
    write(*,*) 'test_pbc: PASS'
  else
    write(*,*) 'test_pbc: FAIL'
    error stop 1
  end if
end program test_pbc
