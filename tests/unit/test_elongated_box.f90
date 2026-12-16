!*************************************************!
! SIMMSUS - unit test: Ewald sums in elongated    !
! boxes (BOX ASPECT RATIO > 1)                    !
!                                                 !
! Pair of particles in a box 12 x 12 x 12A, with  !
! A = 2, 3 and 4. Self and pair mobilities,       !
! dipolar force and torque must agree with        !
! converged sums computed independently (Python)  !
! in the SERIAL, OPENMP and OPENACC modes.        !
! In a cubic box the reciprocal lattice must be   !
! the usual one (27 vectors).                     !
!*************************************************!
program test_elongated_box
  use variables
  use subroutines
  use periodic_interactions_module
  implicit none
  real :: ref(8,2:4), torque_x(2:4), M(3,3), S(3,3), F(3), T(3)
  character(len=7) :: modes(3)
  logical :: ok
  integer :: ia, im, c

  ! M12 (xx, xy, xz, yy, yz, zz) and self-mobility (xx, zz)
  ref(:,2) = (/ 0.296286, 0.066088, -0.045718, 0.209323, -0.027931, 0.049980, 0.896652, 0.758871 /)
  ref(:,3) = (/ 0.425673, 0.066088, -0.045723, 0.338715, -0.027935, 0.049968, 1.026954, 0.758847 /)
  ref(:,4) = (/ 0.555815, 0.066088, -0.045723, 0.468857, -0.027935, 0.049968, 1.157551, 0.758847 /)
  ! x torque, with the one of the particle's own images (null in a cubic box)
  torque_x = (/ -0.299554, -0.303048, -0.304793 /)
  modes = (/ 'SERIAL ', 'OPENMP ', 'OPENACC' /)

  N = 2; rea = 1; nb = 125; npast = 2; nnr = 3*N*rea
  torque = .true.; magpart = .true.; ligaih = .true.
  fmagper = .true.; tmagper = .true.
  mistura = .false.; leito = .false.; bifshear = .false.
  agregado_inicial = .false.; grafmag = .false.
  periodicidade = .true.; gravidade = .false.; shear = .false.
  Pe = 1.0; alpha2 = 1.0; shearrate = 0.0; dt = 0.01
  ok = .true.

  call allocatevariables
  DIAM = 2.0; beta = 1.0
  call dipolar_prefactors
  Di(1,1,:) = (/ 0.0, 0.6, 0.8 /)
  Di(1,2,:) = (/ 1.0, 0.0, 0.0 /)
  X(1,1,:)  = (/ 6.0, 6.0, 6.0 /)
  X(1,2,:)  = (/ 3.5, 4.5, 7.0 /)

  l = 12.0; h = 12.0
  call ewald_parameters
  if (nbr /= 27) then
    ok = .false.
    write(*,*) '   FAIL cubic box with nbr =', nbr
  end if

  do ia = 2, 4
    h = 12.0*ia
    call ewald_parameters
    call tabelagreen(qsi, l, nb, nbr, h)
    call estrutura_periodica(1)
    do im = 1, 3
      parallel_mode = modes(im)
      do c = 1, 3
        FT = 0.0; FT(1,2,c) = 1.0
        U = 0.0; FORCAS = 0.0; TORQUES = 0.0
        call periodic_interactions(1)
        M(:,c) = U(1,1,:)
        S(:,c) = U(1,2,:)
      end do
      F = FORCAS(F_DIPOLAR,1,1,:)
      T = TORQUES(T_DIPOLAR,1,1,:)
      call check((/ M(1,1), M(1,2), M(1,3), M(2,2), M(2,3), M(3,3) /), ref(1:6,ia), 'pair mobility')
      call check((/ S(1,1), S(3,3) /), ref(7:8,ia), 'self-mobility')
      call check(F, (/ -0.019998, 0.110336, 0.182175 /), 'dipolar force')
      call check(T, (/ torque_x(ia), 0.174738, -0.131053 /), 'dipolar torque')
    end do
  end do

  if (ok) then
    write(*,*) 'test_elongated_box: PASS'
  else
    write(*,*) 'test_elongated_box: FAIL'
    error stop 1
  end if

contains

  subroutine check(a, r, what)
    real, intent(in) :: a(:), r(:)
    character(len=*), intent(in) :: what
    real, parameter :: tol = 2.0e-4
    real :: err
    err = maxval(abs(a - r))
    write(*,'(3X,A,I2,1X,A7,1X,A,T45,A,ES10.2)') 'h/l =', ia, parallel_mode, what, 'error =', err
    if (.not. (err <= tol)) then
      ok = .false.
      write(*,*) '   mismatch'
    end if
  end subroutine check

end program test_elongated_box
