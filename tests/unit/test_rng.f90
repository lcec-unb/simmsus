!*************************************************!
! SIMMSUS - unit test: random number generator    !
!                                                 !
! - uniform numbers in [-1,1] with mean 0 and     !
!   variance 1/3                                  !
! - consecutive calls must continue the sequence  !
!   (the generator must not be re-seeded, which   !
!   repeats the numbers for equal call labels)    !
!*************************************************!
program test_rng
  use variables, only: rng_seed
  use subroutines, only: randomica
  implicit none
  integer, parameter :: n = 200000
  real :: a(n), b(n)
  real(8) :: mean, var
  logical :: ok

  ok = .true.
  rng_seed = 42

  call randomica(-1.0, 1.0, a, n, 3)
  mean = sum(dble(a))/n
  var  = sum((dble(a) - mean)**2)/n
  if (abs(mean) > 0.01d0 .or. abs(var - 1.0d0/3.0d0) > 0.01d0) then
    ok = .false.
    write(*,*) '   FAIL moments: mean =', mean, ' variance =', var
  end if

  ! Second call with the same label: must not repeat the first sequence
  call randomica(-1.0, 1.0, b, n, 3)
  if (all(a == b)) then
    ok = .false.
    write(*,*) '   FAIL two consecutive calls returned the same numbers (re-seeding)'
  end if

  if (ok) then
    write(*,*) 'test_rng: PASS'
  else
    write(*,*) 'test_rng: FAIL'
    error stop 1
  end if
end program test_rng
