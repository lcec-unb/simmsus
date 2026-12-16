!*************************************************!
!                      SIMMSUS                    !
! MODULE: time_step_module                        !
!*************************************************!
! Stiffness of the contact and automatic time step!
! chosen from the physical parameters of the      !
! simulation                                      !
!*************************************************!

module time_step_module
use variables
implicit none

private
public :: set_contact_stiffness, set_time_step, time_step_limits, contact_overlap
public :: N_LIMITS, limit_name

! Limits of the time step. A new mechanism enters as a new limit.
integer, parameter :: L_CONTACT  = 1   ! relaxation of an overlap (Hertz)
integer, parameter :: L_ROTATION = 2   ! relaxation of a dipole (field, dipoles, noise)
integer, parameter :: L_FLOW     = 3   ! strain of the imposed shear
integer, parameter :: L_FORCING  = 4   ! period of the field and of the shear
integer, parameter :: L_INERTIA  = 5   ! relaxation of the velocity (Stokes number)
integer, parameter :: N_LIMITS   = 5
character(len=36), parameter :: limit_name(N_LIMITS) = (/ &
  'relaxation of overlaps (contact)    ', &
  'relaxation of the dipoles           ', &
  'strain of the shear flow            ', &
  'period of the field or of the shear ', &
  'particle inertia                    ' /)

! Accuracy: largest fraction of each time scale covered by one step
real, parameter :: accuracy(N_LIMITS) = (/ 0.30, 0.05, 0.02, 0.03, 0.10 /)

! Expected overlap between particles in contact, in radius units
real, parameter :: target_overlap = 0.1
! Smallest constant of the Hertz contact
real, parameter :: kn_min = 100.0

contains

!*************************************************!
!                      SIMMSUS                    !
! SUBROUTINE: set_contact_stiffness               !
!*************************************************!
! Constant of the Hertz contact force,            !
! F = hertz_constant*eps**1.5 (repulsion,         !
! forces.f90), for which the forces that press the!
! particles (contact_overlap) produce an overlap  !
! of target_overlap, and never below kn_min.      !
!                                                 !
! If the user gives the time step, the constant is!
! limited to the largest one that this time step  !
! resolves: a contact stiffer than that would     !
! throw the particles apart.                      !
!                                                 !
! Must be called before set_time_step.            !
!*************************************************!

subroutine set_contact_stiffness
  implicit none
  real    :: kn_low, kn_high
  integer :: i

  hertz_constant = kn_min
  if (N < 2 .or. .not. stiffer()) return

  ! Bisection (in log scale)
  kn_low  = kn_min
  kn_high = 1.0e10
  do i = 1, 60
    hertz_constant = sqrt(kn_low)*sqrt(kn_high)
    if (stiffer()) then
      kn_low = hertz_constant
    else
      kn_high = hertz_constant
    end if
  end do

contains

  ! The contact should (and can) be stiffer than hertz_constant
  logical function stiffer()
    real :: eps
    eps = contact_overlap()
    stiffer = eps > target_overlap
    if (dt > 0.0) stiffer = stiffer .and. contact_rate()*dt < accuracy(L_CONTACT)
  end function stiffer
end subroutine set_contact_stiffness

!*************************************************!
!                      SIMMSUS                    !
! SUBROUTINE: set_time_step                       !
!*************************************************!
! Called after the configuration file is read:    !
!  - NUMERICAL TIME-STEP = 0: dt is set to the    !
!    smallest of the limits, rounded down;        !
!  - otherwise the value of the user is kept, with!
!    a warning if it is above that limit.         !
!*************************************************!

subroutine set_time_step
  implicit none
  real    :: limits(N_LIMITS), dtmax, eps
  integer :: i, imin

  call time_step_limits(limits)
  imin  = minloc(limits, dim=1)
  dtmax = round_down(limits(imin))

  write(*,*) ''
  if (dt <= 0.0) then
    dt = dtmax
    write(*,'(1X,A,ES9.2)') 'Automatic time step: dt =', dt
    do i = 1, N_LIMITS
      if (limits(i) < huge(1.0)) write(*,'(5X,A,A,ES9.2)') limit_name(i), ' dt <', limits(i)
    end do
    write(*,'(1X,A,I0,A,ES9.2)') 'Results stored every ', n2, ' steps, time interval =', n2*dt
  else if (dt > 1.001*dtmax) then
    write(*,'(1X,A,ES9.2,A,ES9.2)') 'WARNING: time step dt =', dt, ' above the recommended', dtmax
    write(*,'(1X,A,A)') '         limited by: ', trim(limit_name(imin))
    write(*,'(1X,A)')   '         (NUMERICAL TIME-STEP = 0 selects it automatically)'
  end if

  eps = contact_overlap()
  if (N > 1) write(*,'(1X,A,ES9.2,A,F5.2,A)') 'Contact: Hertz constant =', hertz_constant, &
    ', expected overlap =', eps, ' particle radii'
  if (eps > 0.5) then
    write(*,'(1X,A)') 'WARNING: soft contact. The time step given is too large for a stiffer one.'
  end if
  write(*,*) ''
end subroutine set_time_step

!*************************************************!
!                      SIMMSUS                    !
! SUBROUTINE: time_step_limits                    !
!*************************************************!
! Largest time step for each mechanism, huge(1.0) !
! if it is not active. Everything is dimensionless!
! (radius, reference time, unit mobilities; Pe* = !
! Pe with sedimentation or shear, 1 otherwise).   !
!                                                 !
! Contact: an overlap eps decays with the rate    !
!   2 dF/deps = 3 kn sqrt(eps), kn the Hertz      !
! constant                                        !
! (two particles), with eps of contact_overlap.   !
!                                                 !
! Dipoles: sum of the rates of the field (3 alpha/!
! 4Pe*), of two touching neighbours (2 x 2 lambda_!
! torque/8) and of the rotational diffusion       !
! (3/4Pe*).                                       !
!*************************************************!

subroutine time_step_limits(limits)
  implicit none
  real, intent(out) :: limits(N_LIMITS)
  real :: rate(N_LIMITS), pestar, gmax

  pestar = reference_peclet()
  rate   = 0.0

  if (N > 1) rate(L_CONTACT) = contact_rate()

  if (torque .and. magpart) then
    rate(L_ROTATION) = 3.0*alpha2/pestar
    if (externo)   rate(L_ROTATION) = rate(L_ROTATION) + 0.75*abs(alpha)/pestar
    if (browniano) rate(L_ROTATION) = rate(L_ROTATION) + 0.75/pestar
  end if

  gmax = maximum_shear_rate()
  rate(L_FLOW) = gmax

  if (externo .and. (oscilacampo .or. rotating)) then
    rate(L_FORCING) = abs(freqcampo)
    if (beating)     rate(L_FORCING) = max(rate(L_FORCING), abs(freqbeat))
    if (bifurcation) rate(L_FORCING) = max(rate(L_FORCING), abs(bifmax))
  end if
  if (shear .and. oscillatory) rate(L_FORCING) = max(rate(L_FORCING), abs(freq))

  if (inertia .and. .not. ligaih .and. St > 0.0) rate(L_INERTIA) = 1.0/St

  limits = huge(1.0)
  where (rate > tiny(1.0)) limits = accuracy/rate
end subroutine time_step_limits

!*************************************************!
!                      SIMMSUS                    !
! FUNCTION: contact_overlap                       !
!*************************************************!
! Overlap (radius units) at which the Hertz force !
! balances the sum of the forces that press two   !
! particles:                                      !
!  - dipolar attraction at contact, 2 lambda_force!
!    /2**4 = 3 lambda/Pe*;                        !
!  - weight (1) with sedimentation;               !
!  - drag of the shear flow on a touching pair,   !
!    shear rate x distance between centres/2;     !
!  - Brownian motion: force at the overlap whose  !
!    Hertz energy (2/5) kn eps**(5/2) is kT = 1/Pe*.!
!*************************************************!

function contact_overlap() result(eps)
  implicit none
  real :: eps, force, pestar, eps_kT

  pestar = reference_peclet()
  force  = maximum_shear_rate()
  if (magpart)   force = force + 3.0*alpha2/pestar
  if (gravidade) force = force + 1.0
  if (browniano) then
    eps_kT = (2.5/(hertz_constant*pestar))**0.4
    force  = force + hertz_constant*eps_kT**1.5
  end if
  eps = (force/hertz_constant)**(2.0/3.0)
end function contact_overlap

! Relaxation rate of the overlap of two particles, 2 dF/deps
function contact_rate() result(rate)
  implicit none
  real :: rate
  rate = 3.0*hertz_constant*sqrt(contact_overlap())
end function contact_rate

function reference_peclet() result(pestar)
  implicit none
  real :: pestar
  pestar = 1.0
  if (gravidade .or. shear) pestar = Pe
end function reference_peclet

function maximum_shear_rate() result(gmax)
  implicit none
  real :: gmax
  gmax = 0.0
  if (shear) then
    gmax = abs(shearrate)
    if (bifshear) gmax = max(gmax, abs(bifmax))
  end if
end function maximum_shear_rate

! Largest "round" number (see m) not above a
function round_down(a) result(b)
  implicit none
  real, intent(in) :: a
  real    :: b
  real(8), parameter :: m(10) = (/ 1.0d0, 1.2d0, 1.5d0, 2.0d0, 2.5d0, 3.0d0, 4.0d0, 5.0d0, 6.0d0, 8.0d0 /)
  real(8) :: scale
  if (a >= huge(1.0)) then
    b = 1.0e-2      ! no mechanism limits the time step
    return
  end if
  scale = 10.0d0**floor(log10(a))
  b = real(maxval(m, mask = m <= a/scale*(1.0d0 + 1.0d-6))*scale)
end function round_down

end module time_step_module
