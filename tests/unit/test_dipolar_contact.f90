!*************************************************!
! SIMMSUS - unit test: dipolar interactions of    !
! overlapping pairs                               !
!                                                 !
! For r < 2 the pair interaction is the one of    !
! point dipoles with r replaced by the contact    !
! value 2 in 1/r^4 (force) and 1/r^3 (torque).    !
! - direct path: analytic saturated values;       !
! - Ewald path: converged sums computed           !
!   independently (Python), for three values of   !
!   the splitting parameter qsi;                  !
! - both: continuity at contact.                  !
!*************************************************!
program test_dipolar_contact
  use variables
  use subroutines
  use periodic_interactions_module
  implicit none
  real :: Fa(3), Ta(3), Fb(3), Tb(3), qsi0
  logical :: ok
  integer :: iq

  N = 2; rea = 1; nb = 125; nbr = 27; npast = 2; nnr = 3*N*rea
  torque = .true.; magpart = .true.; ligaih = .false.
  mistura = .false.; leito = .false.; bifshear = .false.
  agregado_inicial = .false.; grafmag = .false.
  periodicidade = .true.; parallel_mode = 'SERIAL'
  gravidade = .false.; shear = .false.
  Pe = 1.0; alpha2 = 1.0; shearrate = 0.0; dt = 0.01
  l = 12.0; h = 12.0
  ok = .true.

  call allocatevariables
  DIAM = 2.0; beta = 1.0
  call dipolar_prefactors
  Di(1,1,:) = (/ 0.0, 0.6, 0.8 /)
  Di(1,2,:) = (/ 1.0, 0.0, 0.0 /)
  qsi0 = (pi**0.5)/((l*l*h)**(1.0/3.0))

  ! Direct path: along x, F = 24/2^4 (0,0.6,0.8), T = 6/2^3 2 (0,0.8,-0.6)
  call evaluate(.false., (/ 1.2, 0.0, 0.0 /), 0.0, Fa, Ta)
  call check(Fa, (/ 0.0, -0.6, -0.8 /)*(-1.5), 1.0e-5, 'direct force,  r = 1.20')
  call check(Ta, (/ 0.0,  0.8, -0.6 /)*1.5,    1.0e-5, 'direct torque, r = 1.20')

  ! Ewald path
  do iq = 1, 3
    call evaluate(.true., (/ 1.2, 0.5, -0.8 /), qsi0*(0.8 + 0.2*(iq-1)), Fa, Ta)
    call check(Fa, (/ 0.698760, 1.136830, 0.253888 /),  1.0e-3, 'Ewald force,   r = 1.53')
    call check(Ta, (/ -1.018797, 0.524794, -0.393596 /), 1.0e-3, 'Ewald torque,  r = 1.53')
    call evaluate(.true., (/ 0.1, 0.05, -0.02 /), qsi0*(0.8 + 0.2*(iq-1)), Fa, Ta)
    call check(Fa, (/ -0.531768, 0.434011, 1.199774 /), 1.0e-3, 'Ewald force,   r = 0.11')
    call check(Ta, (/ -0.906972, 0.806991, -0.605243 /), 1.0e-3, 'Ewald torque,  r = 0.11')
  end do

  ! Continuity at contact
  do iq = 1, 2
    call evaluate(iq == 2, (/ 1.9999, 0.0, 0.0 /), qsi0, Fa, Ta)
    call evaluate(iq == 2, (/ 2.0001, 0.0, 0.0 /), qsi0, Fb, Tb)
    call check(Fa, Fb, 1.0e-3, 'force continuity       ')
    call check(Ta, Tb, 1.0e-3, 'torque continuity      ')
  end do

  if (ok) then
    write(*,*) 'test_dipolar_contact: PASS'
  else
    write(*,*) 'test_dipolar_contact: FAIL'
    error stop 1
  end if

contains

  subroutine evaluate(periodic, r12, qs, F, T)
    logical, intent(in) :: periodic
    real, intent(in)  :: r12(3), qs
    real, intent(out) :: F(3), T(3)
    X(1,1,:) = 6.0
    X(1,2,:) = X(1,1,:) - r12
    FORCAS = 0.0; TORQUES = 0.0; FT = 0.0; U = 0.0
    fmagper = periodic; tmagper = periodic
    if (periodic) then
      qsi = qs
      call tabelagreen(qsi, l, nb, nbr, h)
      call estrutura_periodica(1)
      call periodic_interactions(1)
    else
      call forca_magnetica
      call torque_magnetico
    end if
    F = FORCAS(F_DIPOLAR,1,1,:)
    T = TORQUES(T_DIPOLAR,1,1,:)
  end subroutine evaluate

  subroutine check(a, ref, tol, what)
    real, intent(in) :: a(3), ref(3), tol
    character(len=*), intent(in) :: what
    real :: err
    err = maxval(abs(a - ref))/maxval(abs(ref))
    write(*,'(3X,A,A,ES10.2,A,ES8.1)') what, '  error =', err, '   tol =', tol
    if (.not. (err <= tol)) then
      ok = .false.
      write(*,*) '   mismatch: ', a, ' expected ', ref
    end if
  end subroutine check

end program test_dipolar_contact
