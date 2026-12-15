!*************************************************!
!                      SIMMSUS                    !
! MODULE: brownian_module                         !
!*************************************************!
! Brownian forces and torques, random number generator
! (routines moved unchanged from subroutines.f90)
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
!Last update: 16/07/2023			  !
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

  integer :: m, i
  integer :: f(8)
  integer(8) :: e, state
  integer, allocatable :: seedrand(:)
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

    call random_seed(size = m)
    if (m > 0) then
      allocate(seedrand(m))
      ! Park-Miller sequence: distinct, well spread seed elements
      do i = 1, m
        state = modulo(48271_8*state, 2147483647_8)
        seedrand(i) = int(state)
      end do
      call random_seed(put = seedrand)
      deallocate(seedrand)
    end if
    seeded = .true.
  end if

  call random_number(c(1:n))
  c(1:n) = a + (b - a) * c(1:n)

end subroutine randomica

end module brownian_module
