!*************************************************!
! SIMMSUS - unit test: initial arrangement of the !
! particles                                       !
!                                                 !
! Ordered: for N = n**3 the particles occupy all  !
! the sites of a cubic lattice (stretched in z in !
! an elongated box); for any other N the sites are!
! distinct.                                       !
!*************************************************!
program test_initial_arrangement
  use variables
  use subroutines
  implicit none
  integer :: cubes(6) = (/ 8, 27, 64, 125, 216, 1000 /)
  integer :: i
  logical :: ok

  ok = .true.
  rng_seed = 7
  agregado_inicial = .false.; continua = .false.

  ordenado = .true.
  do i = 1, size(cubes)
    call arrange(cubes(i), 1, 0.1, 1)
    call check('cubic arrangement', abs(smallest_distance() - l/nint(cubes(i)**(1.0/3.0))) < 1.0e-3*l)
    call check('cubic arrangement inside the box', minval(X) >= 0.0 .and. maxval(X) < l)
  end do
  call arrange(125, 1, 0.1, 3)
  call check('elongated box', abs(smallest_distance() - l/5) < 1.0e-3*l .and. abs(maxval(X(1,:,3)) - 0.9*h) < 1.0e-3*h)
  call arrange(100, 1, 0.1, 1)
  call check('N is not a cube', abs(smallest_distance() - l/5) < 1.0e-3*l)

  if (ok) then
    write(*,*) 'test_initial_arrangement: PASS'
  else
    write(*,*) 'test_initial_arrangement: FAIL'
    error stop 1
  end if

contains

  subroutine arrange(npar, nreal, fraction, aspect)
    integer, intent(in) :: npar, nreal, aspect
    real, intent(in) :: fraction
    N = npar; rea = nreal; phi = fraction; razao = aspect
    if (allocated(X)) deallocate(X, U, DIAM, nr)
    allocate(X(rea,N,3), U(rea,N,3), DIAM(rea,N), nr(3*N*rea))
    DIAM = 2.0
    call box_size
    call initial_condition
  end subroutine arrange

  ! Smallest distance between two particles of a realization, closest image
  function smallest_distance() result(dmin)
    real :: dmin, d(3)
    integer :: j, a, b
    dmin = huge(1.0)
    do j = 1, rea
      do a = 1, N-1
        do b = a+1, N
          d = X(j,a,:) - X(j,b,:)
          d = d - (/ l, l, h /)*nint(d/(/ l, l, h /))
          dmin = min(dmin, norm2(d))
        end do
      end do
    end do
  end function smallest_distance

  subroutine check(what, passed)
    character(len=*), intent(in) :: what
    logical, intent(in) :: passed
    if (passed) return
    ok = .false.
    write(*,*) '   FAIL ', what, N
  end subroutine check

end program test_initial_arrangement
