!*************************************************!
! SIMMSUS - unit test: free Brownian dipoles      !
!                                                 !
! 1. Dipole carried by a constant angular velocity!
!    (rotate_dipole) against the exact rotation.  !
! 2. 2560 dipoles without interactions in a field.!
!    The whole main routine is executed and       !
!    the equilibrium magnetization must be the one!
!    of Langevin, coth(alpha) - 1/alpha.          !
!*************************************************!
program test_free_dipoles
  use variables
  use subroutines
  use main_module
  implicit none
  integer, parameter :: nblocks = 10
  real(8) :: rec(7), block(nblocks), Mz, err, M0
  real    :: d(3), om(3), dref(3), ang
  integer :: k, ios, u1, ib, nb_rec(nblocks)
  character(len=200) :: line
  logical :: ok

  ok = .true.

  ! 1. Constant rotation around (1,2,2)/3, 200 steps of 0.1 rad
  om = 10.0*(/ 1.0, 2.0, 2.0 /)/3.0
  d  = (/ 0.0, 0.0, 1.0 /)
  do k = 1, 200
    call rotate_dipole(d, om, 0.01)
  end do
  ang  = 20.0
  dref = (/ 0.0, 0.0, 1.0 /)*cos(ang) + (/ 2.0, -1.0, 0.0 /)/3.0*sin(ang) &
       + (/ 1.0, 2.0, 2.0 /)*(2.0/9.0)*(1.0 - cos(ang))
  write(*,'(3X,A,ES10.2)') 'constant rotation, max error =', maxval(abs(d - dref))
  if (.not. (maxval(abs(d - dref)) <= 1.0e-4)) ok = .false.

  ! 2. Langevin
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
  shear = .false.; oscillatory = .false.; bifshear = .false.
  shearrate = 0.0; freq = 0.0
  alpha2 = 0.0; alpha = 2.0; Pe = 1.0; St = 0.0
  tempo = 30.0; dt = 0.01; n2 = 1000; n3 = 1000.0; iter = 1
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
    block(ib) = block(ib) + rec(6); nb_rec(ib) = nb_rec(ib) + 1
  end do
  close(u1)
  block = block/nb_rec
  Mz  = sum(block)/nblocks
  err = sqrt(sum((block - Mz)**2)/(nblocks*(nblocks - 1)))
  M0  = 1.0d0/tanh(dble(alpha)) - 1.0d0/alpha
  write(*,'(3X,A,F8.4,A,F7.4,A,F8.4)') 'Mz =', Mz, ' +-', err, '   Langevin =', M0
  if (.not. (abs(Mz - M0) <= 6.0d-3 .and. err <= 4.0d-3)) ok = .false.

  if (ok) then
    write(*,*) 'test_free_dipoles: PASS'
  else
    write(*,*) 'test_free_dipoles: FAIL'
    error stop 1
  end if
end program test_free_dipoles
