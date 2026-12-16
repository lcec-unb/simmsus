!*************************************************!
! SIMMSUS - unit test: initial arrangement of the !
! particles                                       !
!                                                 !
! Ordered: for N = n**3 the particles occupy all  !
! the sites of a cubic lattice (stretched in z in !
! an elongated box); for any other N the sites are!
! distinct.                                       !
! Random: no overlaps, including with the periodic!
! images, and no clusters: the number of close    !
! pairs is that of a hard-sphere suspension.      !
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

  ordenado = .false.
  call arrange(128, 100, 0.2, 1)
  call check('random, no overlaps', smallest_distance() > 2.0)
  ! Pair distribution near contact. For hard spheres it is (1-phi/2)/(1-phi)**3
  ! = 1.76 at contact, about 1.6 in this range
  write(*,'(3X,A,F6.2)') 'g(2.1) =', g_contact()
  call check('random, no clusters', g_contact() > 1.5 .and. g_contact() < 1.75)
  call arrange(128, 5, 0.2, 4)
  call check('random, elongated box', smallest_distance() > 2.0 .and. maxval(X(:,:,3)) > 0.9*h)
  call arrange(64, 5, 0.1, 1)
  call check('random, uniform in the box', all(abs(sum(sum(X,1),1)/(5*64)/l - 0.5) < 0.06))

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

  ! Average pair distribution function for 2.01 < r < 2.2
  function g_contact() result(g)
    real :: g, d(3), r
    integer :: j, a, b, npairs
    npairs = 0
    do j = 1, rea
      do a = 1, N-1
        do b = a+1, N
          d = X(j,a,:) - X(j,b,:)
          r = norm2(d - (/ l, l, h /)*nint(d/(/ l, l, h /)))
          if (r > 2.01 .and. r < 2.2) npairs = npairs + 1
        end do
      end do
    end do
    g = npairs/(0.5*rea*real(N)*(N-1)/(l*l*h)*4.18879*(2.2**3 - 2.01**3))
  end function g_contact

  subroutine check(what, passed)
    character(len=*), intent(in) :: what
    logical, intent(in) :: passed
    if (passed) return
    ok = .false.
    write(*,*) '   FAIL ', what, N
  end subroutine check

end program test_initial_arrangement
