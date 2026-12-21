!*************************************************!
! SIMMSUS - unit test: Brownian motion with       !
! hydrodynamic interactions                       !
!                                                 !
! For a dense random suspension with overlapping  !
! particles, in cubic, elongated and sheared      !
! boxes, and in the three parallel modes:         !
!                                                 !
! - M.f with the assembled matrix must be equal to!
!   the velocities of periodic_hydrodynamics;     !
! - M^(1/2) applied twice must give M. It is this !
!   property that makes the covariance of the     !
!   Brownian displacements proportional to M      !
!   (fluctuation-dissipation theorem).            !
!                                                 !
! The main routine is then executed with one      !
! particle in a periodic box: the variance of its !
! Brownian velocity must be that of the mobility  !
! of the cubic lattice (Hasimoto).                !
!*************************************************!
program test_brownian_hydrodynamics
  use variables
  use subroutines
  use main_module
  use periodic_interactions_module
  implicit none
  character(len=7), parameter :: modes(3) = (/ 'SERIAL ', 'OPENMP ', 'OPENACC' /)
  logical :: ok
  integer :: im

  nb = 125; nbr = 27; npast = 2
  torque = .false.; magpart = .false.; ligaih = .true.
  fmagper = .false.; tmagper = .false.
  mistura = .false.; leito = .false.; bifshear = .false.
  agregado_inicial = .false.; grafmag = .false.
  periodicidade = .true.; gravidade = .false.
  Pe = 1.0; alpha2 = 0.0; dt = 0.01; shearrate = 0.0
  rng_seed = 5
  ok = .true.

  do im = 1, 3
    parallel_mode = modes(im)
    call square_root(60, 2, 12.0, 12.0, 0.0, 'cubic box')
    call square_root(40, 3, 7.0, 21.0, 0.0, 'elongated box')
    call square_root(60, 2, 12.0, 12.0, 3.7, 'sheared box')
    call square_root(1, 2, 6.0, 6.0, 0.0, 'one particle')
  end do
  parallel_mode = 'SERIAL'
  call one_particle_in_main

  if (ok) then
    write(*,*) 'test_brownian_hydrodynamics: PASS'
  else
    write(*,*) 'test_brownian_hydrodynamics: FAIL'
    error stop 1
  end if

contains

  subroutine check(err, tol, what)
    real, intent(in) :: err, tol
    character(len=*), intent(in) :: what
    write(*,'(3X,A,ES10.2,A,ES8.1)') what//'  error =', err, '   tol =', tol
    if (.not. (err <= tol)) then
      ok = .false.
      write(*,*) '   mismatch'
    end if
  end subroutine check

  subroutine square_root(np, nrea, lbox, hbox, offset, what)
    integer, intent(in) :: np, nrea
    real, intent(in)    :: lbox, hbox, offset
    character(len=*), intent(in) :: what
    real, allocatable :: z(:,:,:), v(:,:,:), vv(:,:,:), mz(:,:,:)
    integer :: i, j
    N = np; rea = nrea; nnr = 3*N*rea; l = lbox; h = hbox
    shear = offset /= 0.0; shear_offset = offset
    call ewald_parameters
    call allocatevariables
    DIAM = 2.0; beta = 1.0
    allocate(z(3,N,rea), v(3,N,rea), vv(3,N,rea), mz(3,N,rea))
    call randomica(0.0, 1.0, nr, nnr, 0)
    do j = 1, rea
      do i = 1, N
        X(j,i,:) = nr(3*(N*(j-1) + i)-2:3*(N*(j-1) + i))*(/ l, l, h /)
      end do
    end do
    call randomica(-1.0, 1.0, nr, nnr, 0)
    do j = 1, rea
      do i = 1, N
        z(:,i,j) = nr(3*(N*(j-1) + i)-2:3*(N*(j-1) + i))
        FT(j,i,:) = z(:,i,j)
      end do
    end do
    call tabelagreen(qsi, l, nb, nbr, h)
    call estrutura_periodica(0)
    U = 0.0
    call periodic_hydrodynamics(1)
    call periodic_mobility_matrix
    call periodic_mobility_product(z, mz)
    do j = 1, rea
      do i = 1, N
        v(:,i,j) = U(j,i,:)
      end do
    end do
    call check(maxval(abs(mz - v))/maxval(abs(v)), 1.0e-5, trim(parallel_mode)//' '//what//', matrix')
    call periodic_mobility_square_root(z, v)
    call periodic_mobility_square_root(v, vv)
    call check(sqrt(sum((vv - mz)**2)/sum(mz**2)), 3.0e-3, trim(parallel_mode)//' '//what//', square root')
    write(*,'(6X,A,I3)') 'iterations:', lanczos_iterations
  end subroutine square_root

  ! Displacements of one particle in a periodic box, from the files written by
  ! main. Variance of each component in one step: 2 M dt/Pe*, M = mobility of
  ! the cubic lattice. The recorded velocity has no Brownian part: without
  ! forces it vanishes
  subroutine one_particle_in_main
    integer, parameter :: ns = 1000, nrea = 10
    real    :: vel(3), mob, var, umax
    real(8) :: s0(3), s1(3)
    integer :: j, k, iu
    character(len=20) :: name
    character(len=80) :: line

    N = 1; rea = nrea; phi = 0.15; razao = 1
    torque = .false.; magpart = .false.; estatica = .false.
    gravidade = .false.; leito = .false.; browniano = .true.
    ligaih = .true.; continua = .false.; inertia = .false.
    tmagper = .false.; fmagper = .false.; periodicidade = .true.
    posicao = .false.; velocidade = .true.; gravadipolo = .false.; ovito = .true.
    ordenado = .false.; mistura = .false.; agregado_inicial = .false.
    dipolo_ordenado = .false.; polidispersidade = .false.; percentual = 0.0
    externo = .false.; grafmag = .false.; posicao_campo = 2
    oscilacampo = .false.; rotating = .false.; duffing = .false.
    beating = .false.; bifurcation = .false.; nfreq = 0
    freqcampo = 0.0; freqbeat = 0.0; bifmax = 0.0
    shear = .false.; oscillatory = .false.; bifshear = .false.
    shearrate = 0.0; freq = 0.0
    alpha2 = 0.0; alpha = 0.0; Pe = 1.0; St = 0.0
    dt = 1.0e-3; tempo = (ns + 1.5)*dt; n2 = 1; n3 = 1.0; iter = 1
    estatistica = .false.; fator = .false.; printphi = .false.
    call main

    var = 0.0
    umax = 0.0
    do j = 1, rea
      write(name,'(A,I3,A)') 'velocity', j, '.plt'
      open(newunit=iu, file=name, status='old')
      read(iu,'(A)') line
      do k = 1, ns
        read(iu,'(A)') line
        read(iu,*) vel
        umax = max(umax, maxval(abs(vel)))
      end do
      close(iu)
      write(name,'(A,I3,A)') 'displacement', j, '.plt'
      open(newunit=iu, file=name, status='old')
      read(iu,'(A)') line
      do k = 1, ns
        read(iu,'(A)') line
        read(iu,*) s1
        if (k > 1) var = var + real(sum((s1 - s0)**2))
        s0 = s1
      end do
      close(iu)
    end do
    var = var/(3*(ns - 1)*rea)
    mob = 1.0 - 1.7601189*phi**(1.0/3.0) + phi
    call check(abs(var/(2.0*mob*dt) - 1.0), 0.03, 'variance of the Brownian displacement')
    call check(umax, 1.0e-6, 'recorded velocity without the Brownian part')
  end subroutine one_particle_in_main

end program test_brownian_hydrodynamics
