!*************************************************!
! SIMMSUS - unit test: parallel modes             !
!                                                 !
! One evaluation of the periodic interactions     !
! (velocities with HI, Ewald dipolar forces and   !
! torques) for a random suspension with random    !
! forces and dipoles. The OPENMP and OPENACC      !
! kernels must reproduce the SERIAL ones.         !
!                                                 !
! There is no time integration, so the comparison !
! is not affected by the chaotic growth of        !
! round-off errors that limits the regression     !
! runs. Only a build with -acc (make openacc)     !
! executes the OPENACC kernels on the GPU.        !
!*************************************************!
program test_parallel_modes
  use variables
  use subroutines
  use periodic_interactions_module
  implicit none
  real, parameter :: tol = 2.0e-5
  real, allocatable :: Uref(:,:,:), Fref(:,:,:), Tref(:,:,:)
  character(len=7) :: modes(2)
  logical :: ok
  integer :: im, ish, j, i, c, p

  modes = (/ 'OPENMP ', 'OPENACC' /)

  N = 64; rea = 2; nb = 125; nbr = 27; npast = 2; nnr = 3*N*rea
  torque = .true.; magpart = .true.
  ligaih = .true.; fmagper = .true.; tmagper = .true.
  mistura = .false.; leito = .false.; bifshear = .false.
  agregado_inicial = .false.; grafmag = .false.
  periodicidade = .true.; gravidade = .false.
  Pe = 1.0; alpha2 = 1.0; dt = 0.01; shearrate = 1.0
  l = 12.0; h = 12.0
  rng_seed = 7

  call allocatevariables
  allocate(Uref(rea,N,3), Fref(rea,N,3), Tref(rea,N,3))
  DIAM = 2.0; beta = 1.0
  qsi = 1.0*((pi**0.5)/((l*l*h)**(1.0/3.0)))

  call fill(X, 0.0, l)
  call fill(FT, -1.0, 1.0)
  call fill(Di, -1.0, 1.0)
  do j = 1, rea
    do i = 1, N
      Di(j,i,:) = Di(j,i,:)/sqrt(sum(Di(j,i,:)**2))
    end do
  end do

  call tabelagreen(qsi, l, nb, nbr, h)
  call estrutura_periodica(0)

  ok = .true.
  do ish = 1, 2
    shear = (ish == 2)
    call dipolar_prefactors
    call evaluate('SERIAL')
    Uref = U; Fref = FORCAS(F_DIPOLAR,:,:,:); Tref = TORQUES(T_DIPOLAR,:,:,:)
    if (min(maxval(abs(Uref)), maxval(abs(Fref)), maxval(abs(Tref))) <= 0.0) then
      ok = .false.
      write(*,*) '   FAIL null reference: the test compares nothing'
    end if
    do im = 1, 2
      call evaluate(modes(im))
      call check(U, Uref, 'velocity')
      call check(FORCAS(F_DIPOLAR,:,:,:), Fref, 'force   ')
      call check(TORQUES(T_DIPOLAR,:,:,:), Tref, 'torque  ')
    end do
  end do

  if (ok) then
    write(*,*) 'test_parallel_modes: PASS'
  else
    write(*,*) 'test_parallel_modes: FAIL'
    error stop 1
  end if

contains

  subroutine fill(a, lo, hi)
    real, intent(out) :: a(:,:,:)
    real, intent(in)  :: lo, hi
    call randomica(lo, hi, nr, nnr, 0)
    p = 0
    do c = 1, 3
      do i = 1, N
        do j = 1, rea
          p = p + 1
          a(j,i,c) = nr(p)
        end do
      end do
    end do
  end subroutine fill

  subroutine evaluate(mode)
    character(len=*), intent(in) :: mode
    parallel_mode = mode
    U = 0.0; FORCAS = 0.0; TORQUES = 0.0
    call periodic_interactions(1)
  end subroutine evaluate

  subroutine check(a, ref, what)
    real, intent(in) :: a(:,:,:), ref(:,:,:)
    character(len=*), intent(in) :: what
    real :: err
    err = maxval(abs(a - ref))/maxval(abs(ref))
    write(*,'(3X,A7,1X,A8,A,L1,A,ES9.2)') parallel_mode, what, '  shear=', shear, '  max diff/max =', err
    if (.not. (err <= tol)) then
      ok = .false.
      write(*,*) '   mismatch'
    end if
  end subroutine check

end program test_parallel_modes
