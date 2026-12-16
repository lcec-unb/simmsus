!*************************************************!
! SIMMSUS - unit test: short-range forces         !
!                                                 !
! Model (repulsion): F = 10 exp(-(r-rc)/0.01) r^  !
!   for rc <= r <= rc + 0.2                       !
! Model (contact):   F = kn eps^(3/2) r^          !
!   for eps = rc - r > 0, kn = hertz_constant     !
!   (100 by default)                              !
! with rc = (D_i + D_q)/2 and r^ = (X_i - X_q)/r. !
! Forces of every neighbor must add up, obey      !
! Newton's third law and use the minimum image.   !
!*************************************************!
program test_contact
  use variables
  use subroutines
  implicit none
  logical :: ok_all
  real :: F(3)

  rea = 1; N = 3; l = 20.0; h = 20.0
  mistura = .false.
  allocate(X(rea,N,3), FORCAS(6,rea,N,3), DIAM(rea,N), beta(rea,N))
  DIAM = 2.0; beta = 1.0
  ok_all = .true.

  ! 1) Overlapping pair (eps = 0.1) and a third particle far away
  call place((/ 10.0, 10.0, 10.0 /), (/ 11.9, 10.0, 10.0 /), (/ 3.0, 3.0, 3.0 /))
  F = total(1)
  call check('contact, pair + far particle', F, (/ -100.0*0.1**1.5, 0.0, 0.0 /))
  call check('third law', total(2), -F)

  ! 2) Two overlapping neighbors: forces must add up
  call place((/ 10.0, 10.0, 10.0 /), (/ 11.9, 10.0, 10.0 /), (/ 10.0, 11.95, 10.0 /))
  call check('contact, two neighbors', total(1), (/ -100.0*0.1**1.5, -100.0*0.05**1.5, 0.0 /))

  ! 3) Repulsion inside the shell (gap = 0.05)
  call place((/ 10.0, 10.0, 10.0 /), (/ 12.05, 10.0, 10.0 /), (/ 3.0, 3.0, 3.0 /))
  call check('repulsion, gap 0.05', total(1), (/ -10.0*exp(-5.0), 0.0, 0.0 /))

  ! 4) Overlap through the periodic face x = 0 / x = l (eps = 0.05)
  call place((/ 0.95, 10.0, 10.0 /), (/ 19.0, 10.0, 10.0 /), (/ 10.0, 3.0, 3.0 /))
  call check('contact through the face', total(1), (/ 100.0*0.05**1.5, 0.0, 0.0 /))

  ! 5) Stiffer contact (eps = 0.1)
  hertz_constant = 1000.0
  call place((/ 10.0, 10.0, 10.0 /), (/ 11.9, 10.0, 10.0 /), (/ 3.0, 3.0, 3.0 /))
  call check('contact, hertz_constant = 1000', total(1), (/ -1000.0*0.1**1.5, 0.0, 0.0 /))

  if (ok_all) then
    write(*,*) 'test_contact: PASS'
  else
    write(*,*) 'test_contact: FAIL'
    error stop 1
  end if

contains

  subroutine place(a, b, c)
    real, intent(in) :: a(3), b(3), c(3)
    X(1,1,:) = a; X(1,2,:) = b; X(1,3,:) = c
    FORCAS = 0.0
    call repulsion
  end subroutine place

  function total(i) result(f)
    integer, intent(in) :: i
    real :: f(3)
    f = FORCAS(1,1,i,:) + FORCAS(2,1,i,:)
  end function total

  subroutine check(name, got, expected)
    character(*), intent(in) :: name
    real, intent(in) :: got(3), expected(3)
    real :: scale
    scale = max(maxval(abs(expected)), 1.0e-6)
    if (any(abs(got - expected) > 1.0e-3*scale)) then
      ok_all = .false.
      write(*,'(A,A,A,3ES12.4,A,3ES12.4)') '   FAIL ', name, ': got', got, '  expected', expected
    end if
  end subroutine check

end program test_contact
