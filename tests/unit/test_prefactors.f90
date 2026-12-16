!*************************************************!
! SIMMSUS - unit test: dipolar prefactors         !
!                                                 !
! Two dipoles in a large periodic box. For each   !
! time scale (Brownian, sedimenting, shear):      !
!  - the direct routines (forca_magnetica,        !
!    torque_magnetico) must give the physical     !
!    pair force 24 lambda/Pe* and torque          !
!    6 lambda/Pe* (see variables.f90);            !
!  - the Ewald sums (periodic_interactions) must  !
!    agree with them (small image corrections)    !
!    and must not depend on the Ewald splitting   !
!    parameter qsi (real/reciprocal consistency). !
! Small box (L = 12, reciprocal part relevant):   !
! the Ewald sums must reproduce a converged       !
! reference computed independently (Python, real  !
! + reciprocal sums with many shells). Forces and !
! torques must not change when only one of them is!
! periodic.                                       !
!*************************************************!
program test_prefactors
  use variables
  use subroutines
  use periodic_interactions_module
  implicit none
  real :: Fd(3), Td(3), Fe(3), Te(3), Fa(3), Ta(3), Fq(3), Tq(3)
  real :: qsi0, fq_scale(2), pestar
  logical :: ok
  integer :: icase, iq
  character(len=12) :: label(3)
  logical :: grav(3), shr(3)

  label = (/ 'Brownian    ', 'sedimenting ', 'shear       ' /)
  grav  = (/ .false., .true., .false. /)
  shr   = (/ .false., .false., .true. /)

  N = 2; rea = 1; nb = 125; nbr = 27; npast = 2; nnr = 3*N*rea
  torque = .true.; magpart = .true.; ligaih = .false.
  mistura = .false.; leito = .false.; bifshear = .false.
  agregado_inicial = .false.; grafmag = .false.
  periodicidade = .true.; parallel_mode = 'SERIAL'
  Pe = 0.5; alpha2 = 1.0; shearrate = 0.0; dt = 0.01
  l = 40.0; h = 40.0

  call allocatevariables
  DIAM = 2.0; beta = 1.0

  ! Pair separated by r = 4 along x, perpendicular dipoles
  X(1,1,:)  = (/ 18.0, 20.0, 20.0 /)
  X(1,2,:)  = (/ 22.0, 20.0, 20.0 /)
  Di(1,1,:) = (/ 0.0, 0.6, 0.8 /)
  Di(1,2,:) = (/ 1.0, 0.0, 0.0 /)

  qsi0 = 1.0*((pi**0.5)/((l*l*h)**(1.0/3.0)))
  fq_scale = (/ 0.75, 1.5 /)

  ok = .true.
  write(*,'(A)') '   case          path       Fx           Fy           Fz           Tx           Ty           Tz'
  do icase = 1, 3
    gravidade = grav(icase); shear = shr(icase)
    call dipolar_prefactors
    pestar = 1.0
    if (gravidade .or. shear) pestar = Pe
    call analytic_pair(24.0*alpha2/pestar, 6.0*alpha2/pestar, Fa, Ta)

    ! Direct (non-periodic) routines
    fmagper = .false.; tmagper = .false.
    FORCAS = 0.0; TORQUES = 0.0
    call forca_magnetica
    call torque_magnetico
    Fd = FORCAS(F_DIPOLAR,1,1,:)
    Td = TORQUES(T_DIPOLAR,1,1,:)

    ! Ewald sums with the default splitting parameter
    call ewald(qsi0, Fe, Te)

    write(*,'(3X,A12,1X,A8,6ES13.4)') label(icase), 'analytic', Fa, Ta
    write(*,'(3X,A12,1X,A8,6ES13.4)') label(icase), 'direct',   Fd, Td
    write(*,'(3X,A12,1X,A8,6ES13.4)') label(icase), 'Ewald',    Fe, Te
    call check(Fd, Fa, 1.0e-4, 'direct force  ')
    call check(Td, Ta, 1.0e-4, 'direct torque ')
    call check(Fe, Fa, 0.02,   'Ewald force   ')
    call check(Te, Ta, 0.02,   'Ewald torque  ')

    ! Ewald result must not depend on qsi
    do iq = 1, 2
      call ewald(qsi0*fq_scale(iq), Fq, Tq)
      write(*,'(3X,A12,1X,A8,6ES13.4)') label(icase), 'Ewald qs', Fq, Tq
      call check(Fq, Fe, 0.01, 'Ewald F(qsi)  ')
      call check(Tq, Te, 0.01, 'Ewald T(qsi)  ')
    end do
  end do

  ! Small box: compare with the independent converged Ewald reference
  gravidade = .false.; shear = .false.
  call dipolar_prefactors
  l = 12.0; h = 12.0
  X(1,1,:) = (/ 4.0, 6.0, 6.0 /)
  X(1,2,:) = (/ 8.0, 6.0, 6.0 /)
  Fa = (/ 0.0, -5.24922e-2, -6.99896e-2 /)
  Ta = (/ 0.0,  1.74491e-1, -1.30868e-1 /)
  qsi0 = 1.0*((pi**0.5)/((l*l*h)**(1.0/3.0)))
  do iq = 1, 3
    call ewald(qsi0*(0.6 + 0.2*iq), Fe, Te)
    write(*,'(3X,A12,1X,A8,6ES13.4)') 'L=12 box    ', 'Ewald', Fe, Te
    call check(Fe, Fa, 1.0e-3, 'small-box F   ')
    call check(Te, Ta, 1.0e-3, 'small-box T   ')
  end do
  write(*,'(3X,A12,1X,A8,6ES13.4)') 'L=12 box    ', 'ref.', Fa, Ta

  ! Only forces, only torques
  call ewald(qsi0, Fq, Tq, torques_on=.false.)
  call ewald(qsi0, Fe, Te, forces_on=.false.)
  write(*,'(3X,A12,1X,A8,6ES13.4)') 'one at a tim', 'Ewald', Fq, Te
  call check(Fq, Fa, 1.0e-3, 'forces alone  ')
  call check(Te, Ta, 1.0e-3, 'torques alone ')

  if (ok) then
    write(*,*) 'test_prefactors: PASS'
  else
    write(*,*) 'test_prefactors: FAIL'
    error stop 1
  end if

contains

  ! Force and torque on particle 1 due to particle 2 (no images)
  subroutine analytic_pair(cf, ct, F, T)
    real, intent(in)  :: cf, ct
    real, intent(out) :: F(3), T(3)
    real :: rv(3), r, e(3), d1(3), d2(3), b(3)
    rv = X(1,1,:) - X(1,2,:)
    r  = sqrt(sum(rv**2)); e = rv/r
    d1 = Di(1,1,:); d2 = Di(1,2,:)
    F = (cf/r**4)*( dot_product(d1,d2)*e + dot_product(d1,e)*d2 &
                  + dot_product(d2,e)*d1 - 5.0*dot_product(d1,e)*dot_product(d2,e)*e )
    b = 3.0*dot_product(d2,e)*e - d2
    T(1) = d1(2)*b(3) - d1(3)*b(2)
    T(2) = d1(3)*b(1) - d1(1)*b(3)
    T(3) = d1(1)*b(2) - d1(2)*b(1)
    T = (ct/r**3)*T
  end subroutine analytic_pair

  subroutine ewald(qs, F, T, forces_on, torques_on)
    real, intent(in)  :: qs
    real, intent(out) :: F(3), T(3)
    logical, intent(in), optional :: forces_on, torques_on
    qsi = qs
    fmagper = .true.; tmagper = .true.
    if (present(forces_on))  fmagper = forces_on
    if (present(torques_on)) tmagper = torques_on
    ! tables as in the beginning of a run
    cof4 = 0.0; cof5 = 0.0; cof6 = 0.0; cof7 = 0.0; cof8 = 0.0
    call tabelagreen(qsi, l, nb, nbr, h)
    call estrutura_periodica(0)
    FORCAS = 0.0; TORQUES = 0.0; FT = 0.0; U = 0.0
    call periodic_interactions(1)
    F = FORCAS(F_DIPOLAR,1,1,:)
    T = TORQUES(T_DIPOLAR,1,1,:)
  end subroutine ewald

  subroutine check(a, ref, tol, what)
    real, intent(in) :: a(3), ref(3), tol
    character(len=*), intent(in) :: what
    if (.not. (maxval(abs(a - ref)) <= tol*maxval(abs(ref)))) then
      write(*,*) '   mismatch: ', what
      ok = .false.
    end if
  end subroutine check

end program test_prefactors
