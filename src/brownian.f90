!*************************************************!
!                      SIMMSUS                    !
! MODULE: brownian_module                         !
!*************************************************!
! Brownian forces and torques, random number generator
! (portable generator: same sequence with every compiler)
!*************************************************!

module brownian_module
use variables
use iso_fortran_env, only: error_unit
implicit none
contains


!*************************************************!
! 		     SIMMSUS			  ! 
!SUBROUTINE: brownian				  !					         
!Last update: 16/07/2023			  !
!*************************************************!

!*************************************************!
! Subroutine responsible for implementing Brownian!
! forces and torques				  !
!*************************************************!

subroutine brownian(k)
  implicit none
  ! argumentos
  integer, intent(in) :: k

  ! variáveis locais
  integer :: i, j
  real    :: nr1, nr2, nr3, modrand

  call randomica(-1.0, 1.0, nr, (3*N*rea), 3 + k)

  !$OMP PARALLEL DO private(nr1, nr2, nr3, modrand)
  do j = 1, rea
    do i = 1, N

      nr1 = nr((i*2 + (i-2) + (N*3*(j-1))))
      nr2 = nr((i*2 + (i-1) + (N*3*(j-1))))
      nr3 = nr((i*2 + (i)   + (N*3*(j-1))))

      modrand = sqrt(nr1**2.0 + nr2**2.0 + nr3**2.0)
      nr1 = nr1 / modrand
      nr2 = nr2 / modrand
      nr3 = nr3 / modrand

      if (gravidade) then
        FORCAS(F_BROWNIAN,j,i,1) = (beta(j,i)**(-2.0)) * sqrt(6.0/(Pe*dt)) * nr1
        FORCAS(F_BROWNIAN,j,i,2) = (beta(j,i)**(-2.0)) * sqrt(6.0/(Pe*dt)) * nr2
        FORCAS(F_BROWNIAN,j,i,3) = (beta(j,i)**(-2.0)) * sqrt(6.0/(Pe*dt)) * nr3
      else if (shear) then
        FORCAS(F_BROWNIAN,j,i,1) = (beta(j,i)**(-2.0)) * sqrt(6.0/(Pe*dt)) * nr1
        FORCAS(F_BROWNIAN,j,i,2) = (beta(j,i)**(-2.0)) * sqrt(6.0/(Pe*dt)) * nr2
        FORCAS(F_BROWNIAN,j,i,3) = (beta(j,i)**(-2.0)) * sqrt(6.0/(Pe*dt)) * nr3
      else
        FORCAS(F_BROWNIAN,j,i,1) = (beta(j,i)**(-2.0)) * sqrt(6.0/dt) * nr1
        FORCAS(F_BROWNIAN,j,i,2) = (beta(j,i)**(-2.0)) * sqrt(6.0/dt) * nr2
        FORCAS(F_BROWNIAN,j,i,3) = (beta(j,i)**(-2.0)) * sqrt(6.0/dt) * nr3
      end if

    end do
  end do
  !$OMP END PARALLEL DO

  if (torque) then
    call randomica(-1.0, 1.0, nr, (3*N*rea), npast + k)

    !$OMP PARALLEL DO private(nr1, nr2, nr3, modrand)
    do j = 1, rea
      do i = 1, N
        nr1 = nr((i*2 + (i-2) + (N*3*(j-1))))
        nr2 = nr((i*2 + (i-1) + (N*3*(j-1))))
        nr3 = nr((i*2 + (i)   + (N*3*(j-1))))

        modrand = sqrt(nr1**2.0 + nr2**2.0 + nr3**2.0)
        nr1 = nr1 / modrand
        nr2 = nr2 / modrand
        nr3 = nr3 / modrand

        if (gravidade) then
          TORQUES(T_BROWNIAN,j,i,1) = (beta(j,i)**(-2.0)) * sqrt(9.0/(2.0*Pe*dt)) * nr1
          TORQUES(T_BROWNIAN,j,i,2) = (beta(j,i)**(-2.0)) * sqrt(9.0/(2.0*Pe*dt)) * nr2
          TORQUES(T_BROWNIAN,j,i,3) = (beta(j,i)**(-2.0)) * sqrt(9.0/(2.0*Pe*dt)) * nr3
        else if (shear) then
          TORQUES(T_BROWNIAN,j,i,1) = (beta(j,i)**(-2.0)) * sqrt(9.0/(2.0*Pe*dt)) * nr1
          TORQUES(T_BROWNIAN,j,i,2) = (beta(j,i)**(-2.0)) * sqrt(9.0/(2.0*Pe*dt)) * nr2
          TORQUES(T_BROWNIAN,j,i,3) = (beta(j,i)**(-2.0)) * sqrt(9.0/(2.0*Pe*dt)) * nr3
        else
          TORQUES(T_BROWNIAN,j,i,1) = (beta(j,i)**(-2.0)) * sqrt(9.0/(2.0*dt)) * nr1
          TORQUES(T_BROWNIAN,j,i,2) = (beta(j,i)**(-2.0)) * sqrt(9.0/(2.0*dt)) * nr2
          TORQUES(T_BROWNIAN,j,i,3) = (beta(j,i)**(-2.0)) * sqrt(9.0/(2.0*dt)) * nr3
        end if

      end do
    end do
    !$OMP END PARALLEL DO
  end if
end subroutine brownian


!*************************************************!
! 		     SIMMSUS			  ! 
!SUBROUTINE: randomica				  !					         
!Last update: 15/12/2026			  !
!*************************************************!

!*************************************************!
! Subroutine resposible for calculating all random!
! numbers used in all simulations		  !
!*************************************************!

subroutine randomica(a,b,c,n,d)
implicit none
  ! a,b = random number range
  real,    intent(in)  :: a, b
  ! n = size of the sequence; d = label of the call (kept for compatibility,
  ! no longer used: the generator is seeded only once)
  integer, intent(in)  :: n, d
  ! c = generated random sequence (size = n)
  real,    intent(out) :: c(*)

  ! Draws discarded after seeding: without them the first numbers of
  ! consecutive seeds are correlated
  integer, parameter :: nwarmup = 20

  integer :: i
  integer :: f(8)
  integer(8) :: e, state, r
  integer(8), save :: s(4) = 0_8
  logical, save :: seeded = .false.

  ! The generator is seeded only in the first call, from rng_seed or, if it
  ! is zero, from the clock. Re-seeding at every call (as done before) makes
  ! the numbers depend on correlated seeds and repeats the sequence whenever
  ! two calls share the same label.
  if (.not. seeded) then
    if (rng_seed > 0) then
      state = rng_seed
    else
      call date_and_time(values=f)
      call system_clock(count=e)
      state = e + 1000_8*f(8) + 60000_8*f(7)
    end if
    state = modulo(state, 2147483646_8) + 1

    ! Park-Miller sequence: distinct, well spread, nonzero seed elements
    do i = 1, 4
      state = modulo(48271_8*state, 2147483647_8)
      s(i) = state
    end do
    do i = 1, nwarmup
      call xoshiro128(s, r)
    end do
    seeded = .true.
  end if

  ! The 24 most significant bits give a multiple of 2**(-24) in [0,1), which
  ! is exactly representable in single precision
  do i = 1, n
    call xoshiro128(s, r)
    c(i) = a + (b - a)*(real(ishft(r,-8))*2.0**(-24))
  end do

end subroutine randomica

!*************************************************!
!                      SIMMSUS                    !
! SUBROUTINE: xoshiro128                          !
!*************************************************!
! One step of the xoshiro128** generator (Blackman!
! and Vigna, ACM Trans. Math. Softw. 47, 2021):   !
! state s (four 32-bit words), output r (32 bits).!
! The intrinsic random_number is not used because !
! its sequence depends on the compiler. The words !
! are stored in 64-bit integers and masked, so no !
! operation overflows and gfortran, ifx and       !
! nvfortran give the same sequence bit by bit.    !
!*************************************************!

pure subroutine xoshiro128(s, r)
  implicit none
  integer(8), intent(inout) :: s(4)
  integer(8), intent(out)   :: r
  integer(8), parameter :: mask32 = 4294967295_8
  integer(8) :: t

  r = iand(s(2)*5_8, mask32)
  r = iand(ior(ishft(r,7), ishft(r,-25)), mask32)
  r = iand(r*9_8, mask32)

  t = iand(ishft(s(2),9), mask32)
  s(3) = ieor(s(3), s(1))
  s(4) = ieor(s(4), s(2))
  s(2) = ieor(s(2), s(3))
  s(1) = ieor(s(1), s(4))
  s(3) = ieor(s(3), t)
  s(4) = iand(ior(ishft(s(4),11), ishft(s(4),-21)), mask32)
end subroutine xoshiro128

end module brownian_module
