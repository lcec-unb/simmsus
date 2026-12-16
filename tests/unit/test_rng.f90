!*************************************************!
! SIMMSUS - unit test: random number generator    !
!                                                 !
! - uniform numbers in [-1,1] with mean 0 and     !
!   variance 1/3                                  !
! - consecutive calls must continue the sequence  !
!   (the generator must not be re-seeded, which   !
!   repeats the numbers for equal call labels)    !
! - the first numbers must be those of an         !
!   independent implementation (Python) of        !
!   xoshiro128**: the sequence cannot depend on   !
!   the compiler                                  !
!*************************************************!
program test_rng
  use variables, only: rng_seed
  use subroutines, only: randomica
  implicit none
  integer, parameter :: n = 200000
  real :: a(n), b(n)
  real(8) :: mean, var
  ! First draws for seed 42, as integer multiples of 2**(-24)
  integer, parameter :: ref(8) = (/ 10817143, 15733928, 5281319, 14118430, &
                                    677199, 2995636, 5446011, 3646575 /)
  logical :: ok

  ok = .true.
  rng_seed = 42

  call randomica(-1.0, 1.0, a, n, 3)
  ! -1 + 2k/2**24 is exact in single precision: exact comparison
  if (any(a(1:8) /= -1.0 + 2.0*(real(ref)*2.0**(-24)))) then
    ok = .false.
    write(*,*) '   FAIL sequence differs from the reference xoshiro128**'
    write(*,*) a(1:8)
  end if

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
