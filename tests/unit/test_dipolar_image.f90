!*************************************************!
! SIMMSUS - unit test: minimum image in the       !
! direct dipolar force and torque                 !
!                                                 !
! The same pair (separation vector -4 x^) placed  !
! in the middle of the box and through the face   !
! x = 0 / x = l must give the same force and      !
! torque.                                         !
!*************************************************!
program test_dipolar_image
  use variables
  use subroutines
  implicit none
  real :: Fa(3), Ta(3), Fb(3), Tb(3)

  rea = 1; N = 2; l = 20.0; h = 20.0
  mistura = .false.; gravidade = .false.; shear = .false.
  alpha2 = 1.0; Pe = 1.0
  call dipolar_prefactors
  allocate(X(rea,N,3), Di(rea,N,3), FORCAS(6,rea,N,3), TORQUES(3,rea,N,3))
  allocate(aux1(rea,N), aux2(rea,N), aux3(rea,N))
  aux1 = 0.0; aux2 = 0.0; aux3 = 0.0
  Di(1,1,:) = (/ 0.0, 0.6, 0.8 /)
  Di(1,2,:) = (/ 1.0, 0.0, 0.0 /)

  ! Pair in the middle of the box
  X(1,1,:) = (/ 10.0, 10.0, 10.0 /)
  X(1,2,:) = (/ 14.0, 10.0, 10.0 /)
  call evaluate(Fa, Ta)

  ! Same pair through the face: X1 - X2 = 16 -> -4 by minimum image
  X(1,1,:) = (/ 17.0, 10.0, 10.0 /)
  X(1,2,:) = (/  1.0, 10.0, 10.0 /)
  call evaluate(Fb, Tb)

  if (maxval(abs(Fa)) > 0.0 .and. all(abs(Fa - Fb) <= 1.0e-5*maxval(abs(Fa))) .and. &
      all(abs(Ta - Tb) <= 1.0e-5*maxval(abs(Ta)))) then
    write(*,*) 'test_dipolar_image: PASS'
  else
    write(*,'(A,3ES12.4,A,3ES12.4)') '    force  middle:', Fa, '  through face:', Fb
    write(*,'(A,3ES12.4,A,3ES12.4)') '    torque middle:', Ta, '  through face:', Tb
    write(*,*) 'test_dipolar_image: FAIL'
    error stop 1
  end if

contains

  subroutine evaluate(F, T)
    real, intent(out) :: F(3), T(3)
    FORCAS = 0.0; TORQUES = 0.0
    call forca_magnetica
    call torque_magnetico
    F = FORCAS(4,1,1,:)
    T = TORQUES(1,1,1,:)
  end subroutine evaluate

end program test_dipolar_image
