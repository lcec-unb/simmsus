!*************************************************!
!                      SIMMSUS                    !
! MODULE: integrators_module                      !
!*************************************************!
! time integration of velocities, positions and dipoles; periodic boundary
! (routines moved unchanged from subroutines.f90)
!*************************************************!

module integrators_module
use variables
use iso_fortran_env, only: error_unit
implicit none
contains

!*************************************************!
! 		     SIMMSUS			  ! 
!SUBROUTINE: resvel				  !					         
!Last update: 16/07/2023			  !
!*************************************************!

!*************************************************!
! Subroutine resposible for calculating the parti-!
! cles velocity using a 4th order Runge-Kutta.    !
!*************************************************!

! IT IS IMPORTANT TO NOTICE THAT THIS SUBROUTINE 
! DOES NOT APPLY FOR A MOBILITY PROBLEM. IT ONLY 
! MAKES SENSE WHEN WE CONSIDER PARTICLE INERTIA 
! (RESISTANCE FORMULATION)

subroutine resvel(a,b,c,d)
  implicit none
  real :: a                      ! velocity component
  real :: b                      ! time step
  real :: c                      ! Stokes number (null for zero inertia)
  real :: d                      ! sum of forces in a given direction
  real :: k1, k2, k3, k4         ! internal variables

  k1 = b*(-a + d)/c
  k2 = b*((-a - 0.5*k1) + d)/c
  k3 = b*((-a - 0.5*k2) + d)/c
  k4 = b*((-a - k3) + d)/c

  a = a + (1.0/6.0)*(k1 + 2.0*k2 + 2.0*k3 + k4)

end subroutine resvel

!*************************************************!
! 		     SIMMSUS			  ! 
!SUBROUTINE: respos				  !					         
!Last update: 16/07/2023			  !
!*************************************************!

!*************************************************!
! Subroutine resposible for calculating the parti-!
! cles position.				  !
!*************************************************!

subroutine respos(a,b,c)
  implicit none
  real :: a                      ! position
  real :: b                      ! time-step
  real :: c                      ! velocity component

  a = a + b*c
end subroutine respos

!*************************************************!
!                      SIMMSUS                    !
! SUBROUTINE: periodic_boundary                   !
!*************************************************!
! Brings back to the box the particles that left  !
! it during the last position update              !
!                                                 !
! With shear (Lees-Edwards), a particle that lea- !
! ves through the top is replaced by its image in !
! the cell below, which is displaced by           !
! -shear_offset in y and moves slower by          !
! shearrate*h (the opposite for the bottom).      !
! The z faces come first because they move the    !
! particle in y.                                  !
!*************************************************!

subroutine periodic_boundary
  implicit none
  integer :: i, j

!$OMP PARALLEL DO
    do j = 1, rea
      do i = 1, N
        if (shear) then
          if (X(j,i,3) .gt. h) then
            X(j,i,2) = X(j,i,2) - shear_offset
            U(j,i,2) = U(j,i,2) - shearrate*h
          else if (X(j,i,3) .lt. 0.) then
            X(j,i,2) = X(j,i,2) + shear_offset
            U(j,i,2) = U(j,i,2) + shearrate*h
          end if
        end if

        if (X(j,i,1) .gt. l)  X(j,i,1) = X(j,i,1) - l
        if (X(j,i,1) .lt. 0.) X(j,i,1) = X(j,i,1) + l

        if (X(j,i,2) .gt. l)  X(j,i,2) = X(j,i,2) - l
        if (X(j,i,2) .lt. 0.) X(j,i,2) = X(j,i,2) + l

        if (X(j,i,3) .gt. h)  X(j,i,3) = X(j,i,3) - h
        if (X(j,i,3) .lt. 0.) X(j,i,3) = X(j,i,3) + h
      end do
    end do
!$OMP END PARALLEL DO
end subroutine periodic_boundary

!*************************************************!
!                      SIMMSUS                    !
! SUBROUTINE: advance_shear_offset                !
!*************************************************!
! Advances the displacement of the periodic images!
! above the box by one time step of the flow      !
! u = shearrate*z in y, with the same explicit    !
! Euler step of the positions. The strain is accu-!
! mulated, so shearrate may change with time. Dis-!
! placements that differ by l are equivalent.     !
!*************************************************!

subroutine advance_shear_offset
  implicit none

  shear_offset = shear_offset + shearrate*h*dt
  shear_offset = shear_offset - l*nint(shear_offset/l)
end subroutine advance_shear_offset


!*************************************************!
! 		     SIMMSUS			  ! 
!SUBROUTINE: resomega				  !					         
!Last update: 16/07/2023			  !
!*************************************************!

!*************************************************!
! Subroutine resposible for calculating the angu- !
! lar velocity of the particles 		  !
!*************************************************!

subroutine resomega(omega, dt, Str, d)
  implicit none
  real, intent(inout) :: omega   ! angular velocity (each component)
  real, intent(in)    :: dt      ! dimensionless time-step
  real, intent(in)    :: Str     ! rotational Stokes number
  real, intent(in)    :: d       ! sum of dimensionless torques

  ! Numerical parameters
  real, parameter :: Str_eps = 1.0e-12   ! threshold to treat Str ~ 0
  real, parameter :: big_r   = 50.0      ! avoids underflow/overflow in the exp(-r)
  logical, parameter :: USE_EXACT = .true.  ! .true. -> exponential; .false. -> semi-implicit

  real :: r, fac

  if (Str <= Str_eps) then
    ! Quasi-static limit: Str -> 0  =>  omega = d
    omega = d
    return
  end if

  r = dt/Str

  if (USE_EXACT) then
    ! Exponential integrator (assumes d ~ const)
    if (r < big_r) then
      fac   = exp(-r)
      omega = fac*omega + (1.0 - fac)*d
    else
      ! e^{-r} ~ 0 when r >> 1
      omega = d
    end if
  else
    ! Semi-implicit Euler in the linear term
    omega = (omega + r*d) / (1.0 + r)
  end if
end subroutine resomega


!*************************************************!
!                      SIMMSUS                    !
! SUBROUTINE: rotate_dipole                       !
!*************************************************!
! Evolves the orientation of one dipole carried by!
! the particle,                                   !
!     dd/dt = omega x d,                          !
! during one time step with constant omega: exact !
! rotation of the angle |omega|*dt around omega   !
! (Rodrigues). The modulus of d is preserved.     !
!                                                 !
! Up to ablation-B12 the three components were    !
! updated one after the other with d + dt omega x !
! d, each with the values already updated, which  !
! biases the orientation in the presence of noise.!
!*************************************************!

subroutine rotate_dipole(d, omega, dt)
  implicit none
  real, intent(inout) :: d(3)      ! dipole orientation
  real, intent(in)    :: omega(3)  ! angular velocity
  real, intent(in)    :: dt        ! time-step
  real :: modw, e(3), exd(3), c, s

  modw = sqrt(sum(omega**2))
  if (modw <= tiny(1.0)) return

  e = omega/modw
  c = cos(modw*dt)
  s = sin(modw*dt)
  exd = (/ e(2)*d(3) - e(3)*d(2), e(3)*d(1) - e(1)*d(3), e(1)*d(2) - e(2)*d(1) /)

  d = c*d + s*exd + (1.0 - c)*sum(e*d)*e
end subroutine rotate_dipole

end module integrators_module
