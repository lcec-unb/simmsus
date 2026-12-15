!*************************************************!
! SIMMSUS - unit test: dipolar prefactors         !
!                                                 !
! Two dipoles in a large periodic box: the force  !
! and the torque computed by the direct routines  !
! (forca_magnetica, torque_magnetico) must agree  !
! with the Ewald sums (periodic_interactions),    !
! apart from small periodic-image corrections.    !
! Reports the ratio Ewald/direct for each case.   !
!*************************************************!
program test_prefactors
  use variables
  use subroutines
  use periodic_interactions_module
  implicit none
  real :: Fd(3), Td(3), Fe(3), Te(3)
  logical :: ok
  integer :: icase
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

  qsi = 1.0*((pi**0.5)/((l*l*h)**(1.0/3.0)))
  fmagper = .true.; tmagper = .true.
  call tabelagreen(qsi, l, nb, nbr, h)
  call estrutura_periodica(0)

  ok = .true.
  write(*,'(A)') '   case          ratio Fx       ratio Fy       ratio Fz       ratio Tx       ratio Ty       ratio Tz'
  do icase = 1, 3
    gravidade = grav(icase); shear = shr(icase)

    ! Direct (non-periodic) routines
    fmagper = .false.; tmagper = .false.
    FORCAS = 0.0; TORQUES = 0.0
    call forca_magnetica
    call torque_magnetico
    Fd = FORCAS(4,1,1,:)
    Td = TORQUES(1,1,1,:)

    ! Ewald sums
    fmagper = .true.; tmagper = .true.
    FORCAS = 0.0; TORQUES = 0.0; FT = 0.0; U = 0.0
    call periodic_interactions(1)
    Fe = FORCAS(4,1,1,:)
    Te = TORQUES(1,1,1,:)

    write(*,'(3X,A12,6F15.4)') label(icase), ratio(Fe,Fd), ratio(Te,Td)
    if (any(abs(ratio(Fe,Fd) - 1.0) > 0.05 .and. abs(Fd) > 1.0e-3*maxval(abs(Fd)))) ok = .false.
    if (any(abs(ratio(Te,Td) - 1.0) > 0.05 .and. abs(Td) > 1.0e-3*maxval(abs(Td)))) ok = .false.
  end do

  if (ok) then
    write(*,*) 'test_prefactors: PASS'
  else
    write(*,*) 'test_prefactors: FAIL (Ewald and direct paths use different prefactors)'
    error stop 1
  end if

contains

  function ratio(a, b) result(r)
    real, intent(in) :: a(3), b(3)
    real :: r(3)
    where (abs(b) > 1.0e-12)
      r = a/b
    elsewhere
      r = 1.0
    end where
  end function ratio

end program test_prefactors
