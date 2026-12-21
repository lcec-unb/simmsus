!*************************************************!
! SIMMSUS - unit test: particles in simple shear  !
!                                                 !
! Dilute suspension without Brownian motion and   !
! without magnetic torques, carried by the flow   !
! u = shearrate*z in y. The whole main routine is !
! executed, with particle inertia. After the      !
! transient every particle must move with the     !
! fluid and rotate with half of its vorticity,    !
!   U = (0, shearrate*z, 0)                       !
!   W = (-shearrate/2, 0, 0)                      !
! The velocity file contains the velocity         !
! relative to the imposed flow, which must vanish.!
!*************************************************!
program test_shear_flow
  use variables
  use subroutines
  use main_module
  implicit none
  real, parameter :: gdot = 0.4
  real    :: pos(7), vel(3), errw, erru
  integer :: i, k, u1, u2, nrec
  character(len=80) :: line
  logical :: ok

  N = 8; rea = 1; phi = 1.0e-3; razao = 1
  torque = .true.;  magpart = .true.;  estatica = .false.
  gravidade = .false.; leito = .false.; browniano = .false.
  ligaih = .false.; continua = .false.; inertia = .true.
  tmagper = .false.; fmagper = .false.; periodicidade = .false.
  posicao = .true.; velocidade = .true.; gravadipolo = .true.; ovito = .true.
  ordenado = .false.; mistura = .false.; agregado_inicial = .false.
  dipolo_ordenado = .false.; polidispersidade = .false.; percentual = 0.0
  externo = .true.; grafmag = .true.; posicao_campo = 2
  oscilacampo = .false.; rotating = .false.; duffing = .false.
  beating = .false.; bifurcation = .false.; nfreq = 0
  freqcampo = 0.0; freqbeat = 0.0; bifmax = 0.0
  shear = .true.; oscillatory = .false.; bifshear = .false.
  shearrate = gdot; freq = 0.0
  alpha2 = 0.0; alpha = 0.0; Pe = 1.0; St = 0.1
  tempo = 2.0; dt = 0.01; n2 = 10; n3 = 10.0; iter = 1
  estatistica = .false.; fator = .false.; printphi = .false.
  parallel_mode = 'SERIAL'; rng_seed = 5

  call main

  ! Last record of the position and velocity files. Positions are also
  ! written at the first step; velocities only every n2 steps
  open(newunit=u1, file='position  1.xyz', status='old')
  open(newunit=u2, file='velocity  1.plt', status='old')
  read(u2,'(A)') line
  nrec = (npast - 1)/n2 + 1
  erru = 0.0
  do k = 1, nrec
    read(u1,'(A)') line
    read(u1,'(A)') line
    if (k > 1) read(u2,'(A)') line
    do i = 1, N
      read(u1,*) pos
      if (k > 1) read(u2,*) vel
      if (k == nrec) erru = max(erru, maxval(abs(vel)))
    end do
  end do
  close(u1); close(u2)

  errw = max(maxval(abs(W(1,:,1) + 0.5*gdot)), maxval(abs(W(1,:,2:3))))

  write(*,'(3X,A,F9.4,A,F9.4)') 'W_x =', W(1,1,1), '   expected', -0.5*gdot
  write(*,'(3X,A,ES10.2)') 'max error in the velocity         =', erru
  write(*,'(3X,A,ES10.2)') 'max error in the angular velocity =', errw

  ok = (erru <= 2.0e-4 .and. errw <= 1.0e-4)
  if (ok) then
    write(*,*) 'test_shear_flow: PASS'
  else
    write(*,*) 'test_shear_flow: FAIL'
    error stop 1
  end if
end program test_shear_flow
