!*************************************************!
! SIMMSUS - unit test: forces used in each step   !
!                                                 !
! Aligned dipoles with Ewald dipolar forces and   !
! hydrodynamic interactions, without Brownian     !
! motion, rotation and contacts (dilute: the stiff!
! repulsion would amplify the rounding of the     !
! positions in the files). The main routine is    !
! executed, and the velocities of each step,      !
! read from the output files, must be those given !
! by the forces at the positions of the beginning !
! of the step (explicit Euler).                   !
!*************************************************!
program test_force_order
  use variables
  use subroutines
  use main_module
  use periodic_interactions_module
  implicit none
  integer, parameter :: np = 8, ns = 4
  real    :: pos(np,3,ns), vel(np,3,ns), r7(7), err, umax
  integer :: i, k, u1, u2
  character(len=80) :: line
  logical :: ok

  N = np; rea = 1; phi = 1.0e-2; razao = 1
  torque = .false.; magpart = .true.;  estatica = .false.
  gravidade = .false.; leito = .false.; browniano = .false.
  ligaih = .true.;  continua = .false.; inertia = .false.
  tmagper = .false.; fmagper = .true.; periodicidade = .true.
  posicao = .true.; velocidade = .true.; gravadipolo = .true.; ovito = .true.
  ordenado = .false.; mistura = .false.; agregado_inicial = .false.
  dipolo_ordenado = .true.; polidispersidade = .false.; percentual = 0.0
  externo = .false.; grafmag = .false.; posicao_campo = 2
  oscilacampo = .false.; rotating = .false.; duffing = .false.
  beating = .false.; bifurcation = .false.; nfreq = 0
  freqcampo = 0.0; freqbeat = 0.0; bifmax = 0.0
  shear = .false.; oscillatory = .false.; bifshear = .false.
  shearrate = 0.0; freq = 0.0
  alpha2 = 5.0; alpha = 0.0; Pe = 1.0; St = 0.0
  dt = 0.05; tempo = (ns + 1.5)*dt; n2 = 1; n3 = 1.0; iter = 1
  estatistica = .false.; fator = .false.; printphi = .false.
  parallel_mode = 'SERIAL'; rng_seed = 13

  call main

  open(newunit=u1, file='position  1.xyz', status='old')
  open(newunit=u2, file='velocity  1.plt', status='old')
  read(u2,'(A)') line
  do k = 1, ns
    read(u1,'(A)') line
    read(u1,'(A)') line
    read(u2,'(A)') line
    do i = 1, N
      read(u1,*) r7
      pos(i,:,k) = r7(1:3)
      read(u2,*) vel(i,:,k)
    end do
  end do
  close(u1); close(u2)

  ! Independent evaluation at the positions of the previous record. The first
  ! step starts from the initial positions, recovered from the first record
  call allocatevariables
  DIAM = 2.0; beta = 1.0
  Di(1,:,2) = 1.0
  ok = .true.
  do k = 1, ns
    if (k == 1) then
      X(1,:,:) = pos(:,:,1) - dt*vel(:,:,1)
    else
      X(1,:,:) = pos(:,:,k-1)
    end if
    FORCAS = 0.0; FT = 0.0
    call repulsion
    call periodic_interactions(k)
    call sum_forces
    call periodic_interactions(k)
    if (maxval(abs(FORCAS(F_REPULSION,:,:,:))) > 0.0) ok = .false.
    umax = maxval(abs(U(1,:,:)))
    err  = maxval(abs(U(1,:,:) - vel(:,:,k)))
    write(*,'(3X,A,I2,A,F8.4,A,ES10.2)') 'step', k, '   max velocity =', umax, '   max error =', err
    if (.not. (err <= 3.0e-4 .and. umax > 0.05)) ok = .false.
  end do

  if (ok) then
    write(*,*) 'test_force_order: PASS'
  else
    write(*,*) 'test_force_order: FAIL'
    error stop 1
  end if
end program test_force_order
