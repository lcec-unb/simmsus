!*************************************************!
! SIMMSUS - unit test: Brownian dipoles in shear  !
!                                                 !
! 2560 dipoles without interactions in a field    !
! (alpha = 2) and in shear (rate 3, Pe = 1),      !
! without particle inertia. The whole main routine!
! is executed and the magnetization must agree    !
! with the steady solution of the Fokker-Planck   !
! equation of the orientations, computed          !
! independently (Python, spherical harmonics):    !
!   My = 0.2777, Mz = 0.3433                      !
! The angular velocity must follow the torque and !
! the flow without delay: with a relaxation time  !
! of 0.1, Mz is 7% low.                           !
!*************************************************!
program test_dipoles_in_shear
  use variables
  use subroutines
  use main_module
  implicit none
  integer, parameter :: nblocks = 10
  real(8) :: rec(7), block(2,nblocks), M(2), err(2)
  real(8), parameter :: Mref(2) = (/ 0.2777d0, 0.3433d0 /)
  integer :: ios, u1, ib, nb_rec(nblocks)
  character(len=200) :: line
  logical :: ok

  ok = .true.

  N = 16; rea = 160; phi = 1.0e-3; razao = 1
  torque = .true.;  magpart = .true.;  estatica = .false.
  gravidade = .false.; leito = .false.; browniano = .true.
  ligaih = .false.; continua = .false.; inertia = .false.
  tmagper = .false.; fmagper = .false.; periodicidade = .false.
  posicao = .false.; velocidade = .false.; gravadipolo = .false.; ovito = .true.
  ordenado = .false.; mistura = .false.; agregado_inicial = .false.
  dipolo_ordenado = .false.; polidispersidade = .false.; percentual = 0.0
  externo = .true.; grafmag = .true.; posicao_campo = 2
  oscilacampo = .false.; rotating = .false.; duffing = .false.
  beating = .false.; bifurcation = .false.; nfreq = 0
  freqcampo = 0.0; freqbeat = 0.0; bifmax = 0.0
  shear = .true.;  oscillatory = .false.; bifshear = .false.
  shearrate = 3.0; freq = 0.0
  alpha2 = 0.0; alpha = 2.0; Pe = 1.0; St = 0.0
  tempo = 25.0; dt = 0.005; n2 = 1000; n3 = 1000.0; iter = 1
  estatistica = .false.; fator = .false.; printphi = .false.
  parallel_mode = 'SERIAL'; rng_seed = 5

  call main
  close(u_mag)

  open(newunit=u1, file='magnetization.plt', status='old')
  read(u1,'(A)') line
  block = 0.0d0; nb_rec = 0
  do
    read(u1,*,iostat=ios) rec
    if (ios /= 0) exit
    if (rec(7) <= 5.0d0) cycle
    ib = min(nblocks, 1 + int(nblocks*(rec(7) - 5.0d0)/(tempo - 5.0d0)))
    block(:,ib) = block(:,ib) + rec(5:6); nb_rec(ib) = nb_rec(ib) + 1
  end do
  close(u1)
  do ib = 1, nblocks
    block(:,ib) = block(:,ib)/nb_rec(ib)
  end do
  M = sum(block, dim=2)/nblocks
  do ib = 1, 2
    err(ib) = sqrt(sum((block(ib,:) - M(ib))**2)/(nblocks*(nblocks - 1)))
  end do
  write(*,'(3X,A,2F8.4,A,2F8.4,A,2F8.4)') 'My, Mz =', M, '   std. error =', err, '   exact =', Mref
  if (.not. (maxval(abs(M - Mref)) <= 8.0d-3 .and. maxval(err) <= 4.0d-3)) ok = .false.

  if (ok) then
    write(*,*) 'test_dipoles_in_shear: PASS'
  else
    write(*,*) 'test_dipoles_in_shear: FAIL'
    error stop 1
  end if
end program test_dipoles_in_shear
