!*************************************************!
! SIMMSUS - unit test: automatic time step        !
!                                                 !
! 1. NUMERICAL TIME-STEP = 0 selects dt, which    !
!    does not exceed any of the limits; a value   !
!    given by the user is kept.                   !
! 2. Each mechanism limits dt when it is the      !
!    fastest one, with the right scaling.         !
! 3. With the selected dt, two particles pressed  !
!    by the expected force reach the equilibrium  !
!    overlap without oscillations.                !
! 4. The constant of the Hertz contact keeps the  !
!    expected overlap at 0.1, is never below 100  !
!    and does not exceed what the time step given !
!    by the user resolves.                        !
!*************************************************!
program test_time_step
  use variables
  use time_step_module
  implicit none
  real    :: lim(N_LIMITS), lim2(N_LIMITS), eps, eps_old, force, lambdas(4)
  integer :: i, k
  logical :: ok

  ok = .true.
  n2 = 1

  ! 1. Selection
  call reset
  dt = 0.0
  call set_time_step
  call time_step_limits(lim)
  call check('dt below every limit', dt > 0.0 .and. all(dt <= lim*1.0001))
  call check('dt not much smaller than needed', dt >= 0.7*minval(lim))
  dt = 0.05
  call set_time_step
  call check('time step of the user kept', dt == 0.05)

  ! 2. Limits: 1 contact, 2 dipoles, 3 shear, 4 forcing, 5 inertia
  call reset
  call time_step_limits(lim)
  call check('contact is the limit by default', minloc(lim, dim=1) == 1)
  call check('inactive mechanisms', all(lim(3:5) >= huge(1.0)))
  alpha2 = 8.0
  call time_step_limits(lim2)
  call check('stronger coupling, smaller dt', lim2(1) < lim(1) .and. lim2(2) < lim(2))

  call reset
  alpha = 1000.0
  call time_step_limits(lim)
  alpha = 2000.0
  call time_step_limits(lim2)
  call check('strong field', minloc(lim, dim=1) == 2 .and. abs(lim(2)/lim2(2) - 2.0) < 0.01)

  call reset
  rotating = .true.; freqcampo = 100.0
  call time_step_limits(lim)
  call check('fast rotating field', minloc(lim, dim=1) == 4 .and. abs(lim(4) - 3.0e-4) < 1.0e-6)

  call reset
  inertia = .true.; St = 1.0e-3
  call time_step_limits(lim)
  call check('small Stokes number', minloc(lim, dim=1) == 5 .and. abs(lim(5) - 1.0e-4) < 1.0e-7)

  call reset
  shear = .true.; shearrate = 50.0; Pe = 100.0
  call time_step_limits(lim)
  call check('strong shear', minloc(lim, dim=1) == 3 .and. abs(lim(3) - 4.0e-4) < 1.0e-7)
  oscillatory = .true.; freq = 1000.0
  call time_step_limits(lim)
  call check('fast oscillatory shear', minloc(lim, dim=1) == 4)

  call reset
  N = 1; magpart = .false.; torque = .false.
  dt = 0.0
  call set_time_step
  call check('no limit: finite dt', dt > 0.0 .and. dt <= 0.01)

  ! 3. Two particles pressed together
  lambdas = (/ 0.5, 1.0, 5.0, 20.0 /)
  do i = 1, 4
    call reset
    alpha2 = lambdas(i)
    dt = 0.0
    call set_contact_stiffness
    call set_time_step
    force = hertz_constant*contact_overlap()**1.5
    eps = 0.0
    do k = 1, 200
      eps_old = eps
      eps = eps + 2.0*dt*(force - hertz_constant*eps**1.5)
      if (eps < eps_old - 1.0e-5) ok = .false.
    end do
    write(*,'(3X,A,F5.1,A,ES9.2,A,2F8.4)') 'lambda =', lambdas(i), '  dt =', dt, '  overlap, expected =', eps, contact_overlap()
    call check('overlap without oscillations', abs(eps - contact_overlap()) < 1.0e-3)
  end do

  ! 4. Constant of the Hertz contact
  do i = 1, 4
    call reset
    alpha2 = lambdas(i)
    dt = 0.0
    call set_contact_stiffness
    call check('expected overlap of 0.1 (dipoles)', abs(contact_overlap() - 0.1) < 1.0e-4)
  end do
  call reset
  shear = .true.; shearrate = 1.0; Pe = 0.1; dt = 0.0
  call set_contact_stiffness
  call check('expected overlap of 0.1 (shear)', abs(contact_overlap() - 0.1) < 1.0e-4)

  call reset
  magpart = .false.; torque = .false.; externo = .false.; browniano = .false.
  gravidade = .true.; dt = 0.0
  call set_contact_stiffness
  call check('weak forces: smallest constant', hertz_constant == 100.0 .and. contact_overlap() < 0.1)

  call reset
  dt = 0.01
  call set_contact_stiffness
  call check('large time step: smallest constant', hertz_constant == 100.0)
  dt = 1.0e-3
  call set_contact_stiffness
  call time_step_limits(lim)
  call check('constant limited by the time step', hertz_constant > 100.0 .and. &
             contact_overlap() > 0.1 .and. abs(lim(1) - dt) < 1.0e-6)

  if (ok) then
    write(*,*) 'test_time_step: PASS'
  else
    write(*,*) 'test_time_step: FAIL'
    error stop 1
  end if

contains

  ! Brownian suspension with dipoles in a steady field
  subroutine reset
    hertz_constant = 100.0
    N = 64; Pe = 1.0; St = 0.0; alpha2 = 1.0; alpha = 1.0
    torque = .true.; magpart = .true.; externo = .true.; browniano = .true.
    gravidade = .false.; ligaih = .false.; inertia = .false.
    shear = .false.; oscillatory = .false.; bifshear = .false.
    shearrate = 0.0; freq = 0.0
    oscilacampo = .false.; rotating = .false.; beating = .false.; bifurcation = .false.
    freqcampo = 0.0; freqbeat = 0.0; bifmax = 0.0
  end subroutine reset

  subroutine check(what, passed)
    character(len=*), intent(in) :: what
    logical, intent(in) :: passed
    if (passed) return
    ok = .false.
    write(*,*) '   FAIL ', what
  end subroutine check

end program test_time_step
