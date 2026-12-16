!*************************************************!
! SIMMSUS - unit test: Lees-Edwards boundary      !
! conditions (u = shearrate*z in y)               !
!                                                 !
! 1. Strain accumulated with a variable shear rate!
!    and reduced to [-l/2,l/2].                   !
! 2. Particles that cross the z faces: jump of    !
!    position and velocity.                       !
! 3. Ewald sums in the sheared lattice: mobility, !
!    dipolar force and torque against converged   !
!    sums computed independently (Python), in     !
!    cubic and elongated boxes, in the SERIAL,    !
!    OPENMP and OPENACC modes.                    !
! 4. Direct interactions: closest sheared image.  !
! 5. Trajectory of a pair in shear: the relative  !
!    motion cannot depend on the z position of the!
!    box faces.                                   !
!*************************************************!
program test_lees_edwards
  use variables
  use subroutines
  use periodic_interactions_module
  implicit none
  integer, parameter :: nc = 5
  ! box height, offset, pair (1 = centre of the box, 2 = across the faces)
  real    :: hbox(nc), off(nc), ref(16,nc), val(16)
  integer :: pair(nc)
  character(len=7) :: modes(3)
  real    :: sep1(3), sep2(3), F1(3), F2(3), T1(3), T2(3), G1(3), G2(3)
  logical :: ok
  integer :: ic, im, c

  hbox = (/ 12.0, 12.0, 12.0, 12.0, 24.0 /)
  off  = (/  3.6,  6.0, -4.2,  3.6, -4.2 /)
  pair = (/    1,    1,    1,    2,    2 /)
  ! pair mobility (xx, xy, xz, yy, yz, zz), self-mobility (xx, yy, yz, zz),
  ! force (x, y, z), torque (x, y, z)
  ref(:,1) = (/ 0.168714, 0.066134, -0.044754, 0.084530, -0.026084, 0.048989, &
                0.764935, 0.769306,  0.002979, 0.760994, &
               -0.019939, 0.110245,  0.181595, -0.289047, 0.174517, -0.130888 /)
  ref(:,2) = (/ 0.168544, 0.065894, -0.044618, 0.085097, -0.028868, 0.048237, &
                0.764388, 0.771015,  0.000000, 0.758416, &
               -0.019942, 0.110342,  0.181682, -0.289371, 0.174519, -0.130889 /)
  ref(:,3) = (/ 0.169121, 0.065881, -0.044363, 0.083752, -0.030318, 0.050246, &
                0.764714, 0.769999, -0.002526, 0.759950, &
               -0.019924, 0.110421,  0.181617, -0.288553, 0.174502, -0.130876 /)
  ref(:,4) = (/ 0.115454, 0.056626,  0.032621, 0.224022,  0.071810, 0.128825, &
                0.764935, 0.769306,  0.002979, 0.760994, &
               -0.114577, 0.548430,  0.224424, -0.141521, -0.140193, 0.105145 /)
  ref(:,5) = (/-0.127156, -0.000097, -0.000934, -0.124917, 0.001762, 0.004570, &
                0.896650, 0.896668, -0.000009, 0.758852, &
                0.000451, 0.000022,  0.000421, -0.012331, -0.000907, 0.000680 /)
  modes = (/ 'SERIAL ', 'OPENMP ', 'OPENACC' /)

  N = 2; rea = 1; nb = 125; npast = 2; nnr = 3*N*rea
  torque = .true.; magpart = .true.; ligaih = .true.
  fmagper = .true.; tmagper = .true.
  mistura = .false.; leito = .false.; bifshear = .false.
  agregado_inicial = .false.; grafmag = .false.
  periodicidade = .true.; gravidade = .false.; shear = .true.
  Pe = 1.0; alpha2 = 1.0; dt = 0.01
  ok = .true.

  call allocatevariables
  DIAM = 2.0; beta = 1.0
  call dipolar_prefactors
  l = 12.0

  ! 1. Accumulated strain
  h = 24.0; shear_offset = 0.0
  shearrate = 1.0
  do c = 1, 20
    call advance_shear_offset
  end do
  shearrate = -0.5
  do c = 1, 10
    call advance_shear_offset
  end do
  call check((/ shear_offset /), (/ 3.6 /), 1.0e-4, 'accumulated strain')
  shearrate = 1.0
  do c = 1, 50
    call advance_shear_offset
  end do
  call check((/ shear_offset /), (/ 3.6 /), 1.0e-4, 'strain reduced modulo l')

  ! 2. Particles crossing the z faces (offset 3.6, shearrate*h = 24)
  X(1,1,:) = (/ 5.0, 2.0, 24.3 /);  U(1,1,:) = (/ 0.1, 24.2,  0.3 /)
  X(1,2,:) = (/ 5.0, 9.5, -0.2 /);  U(1,2,:) = (/ 0.1, -0.1, -0.3 /)
  call periodic_boundary
  call check(X(1,1,:), (/ 5.0, 10.4,  0.3 /), 1.0e-4, 'position, top face')
  call check(X(1,2,:), (/ 5.0,  1.1, 23.8 /), 1.0e-4, 'position, bottom face')
  call check(U(1,1,:), (/ 0.1,  0.2,  0.3 /), 1.0e-4, 'velocity, top face')
  call check(U(1,2,:), (/ 0.1, 23.9, -0.3 /), 1.0e-4, 'velocity, bottom face')

  ! 3. Ewald sums in the sheared lattice
  Di(1,1,:) = (/ 0.0, 0.6, 0.8 /)
  Di(1,2,:) = (/ 1.0, 0.0, 0.0 /)
  do ic = 1, nc
    h = hbox(ic); shear_offset = off(ic)
    if (pair(ic) == 1) then
      X(1,1,:) = (/ 6.0, 6.0, 6.0 /);    X(1,2,:) = (/ 3.5, 4.5, 7.0 /)
    else
      X(1,1,:) = (/ 11.5, 0.5, 11.3 /);  X(1,2,:) = (/ 0.5, 11.0, 0.5 /)
    end if
    call ewald_parameters
    call tabelagreen(qsi, l, nb, nbr, h)
    call estrutura_periodica(1)
    do im = 1, 3
      parallel_mode = modes(im)
      do c = 1, 3
        FT = 0.0; FT(1,2,c) = 1.0
        U = 0.0; FORCAS = 0.0; TORQUES = 0.0
        call periodic_interactions(1)
        if (c == 1) val(1) = U(1,1,1)
        if (c == 2) val((/2,4/)) = U(1,1,1:2)
        if (c == 3) val((/3,5,6/)) = U(1,1,1:3)
        if (c == 1) val(7) = U(1,2,1)
        if (c == 2) val(8) = U(1,2,2)
        if (c == 3) val(9:10) = U(1,2,2:3)
      end do
      val(11:13) = FORCAS(F_DIPOLAR,1,1,:)
      val(14:16) = TORQUES(T_DIPOLAR,1,1,:)
      write(*,'(3X,A,F5.1,A,F5.1,1X,A)') 'h =', h, '  offset =', shear_offset, parallel_mode
      call check(val(1:6),   ref(1:6,ic),   1.0e-4, 'pair mobility')
      call check(val(7:10),  ref(7:10,ic),  1.0e-4, 'self-mobility')
      call check(val(11:13), ref(11:13,ic), 1.0e-4, 'dipolar force')
      call check(val(14:16), ref(14:16,ic), 1.0e-4, 'dipolar torque')
    end do
  end do

  ! 4. Direct interactions: overlapping pair across the z face, compared with
  ! the same pair at the centre of the box
  h = 12.0; shear_offset = 3.6
  parallel_mode = 'SERIAL'
  X(1,1,:) = (/ 6.0, 6.0, 6.0 /);   X(1,2,:) = (/ 6.9, 7.4, 6.9 /)
  call direct(F1, T1, G1)
  X(1,1,:) = (/ 6.0, 3.0, 11.8 /);  X(1,2,:) = (/ 6.9, 4.4 - 3.6 + 12.0, 0.7 /)
  call periodic_boundary
  call direct(F2, T2, G2)
  call check(F2, F1, 1.0e-4, 'direct dipolar force')
  call check(T2, T1, 1.0e-4, 'direct dipolar torque')
  call check(G2, G1, 1.0e-3, 'contact force')
  if (maxval(abs(G1)) < 1.0) ok = .false.

  ! 5. Pair trajectory in a box shifted in z: pair at the centre, across the
  ! faces, and crossing the top face with a uniform drift
  alpha2 = 0.1
  call dipolar_prefactors
  call trajectory(6.0, 0.0, sep1)
  call trajectory(0.4, 0.0, sep2)
  write(*,'(3X,A,3F9.4)') 'final separation       ', sep1
  call check(sep2, sep1, 2.0e-4, 'pair trajectory across the faces')
  call trajectory(11.3, 1.0, sep2)
  call check(sep2, sep1, 2.0e-4, 'pair trajectory crossing the faces')

  if (ok) then
    write(*,*) 'test_lees_edwards: PASS'
  else
    write(*,*) 'test_lees_edwards: FAIL'
    error stop 1
  end if

contains

  subroutine direct(F, T, G)
    real, intent(out) :: F(3), T(3), G(3)
    FORCAS = 0.0; TORQUES = 0.0
    call forca_magnetica
    call torque_magnetico
    call repulsion
    F = FORCAS(F_DIPOLAR,1,1,:)
    T = TORQUES(T_DIPOLAR,1,1,:)
    G = FORCAS(F_CONTACT,1,1,:)
  end subroutine direct

  ! Pair with HI, Ewald dipolar forces and a constant opposite force in y,
  ! strain 3 (the images above are displaced by 3 boxes)
  subroutine trajectory(z0, drift, sep)
    real, intent(in)  :: z0, drift
    real, intent(out) :: sep(3)
    integer :: it, i
    h = 12.0; shear_offset = 0.0; shearrate = 1.0
    call ewald_parameters
    call tabelagreen(qsi, l, nb, nbr, h)
    call estrutura_periodica(1)
    X(1,1,:) = (/ 6.0, 2.0, z0 /)
    X(1,2,:) = (/ 6.5, 6.0, z0 - 0.9 /)
    call periodic_boundary
    do it = 1, 300
      FORCAS = 0.0; TORQUES = 0.0
      FT = 0.0; U = 0.0
      call periodic_interactions(it)
      FT(1,:,:) = FORCAS(F_DIPOLAR,1,:,:)
      FT(1,1,2) = FT(1,1,2) + 0.5
      FT(1,2,2) = FT(1,2,2) - 0.5
      call periodic_interactions(it)
      do i = 1, N
        U(1,i,2) = U(1,i,2) + shearrate*X(1,i,3)
        U(1,i,3) = U(1,i,3) + drift
        X(1,i,:) = X(1,i,:) + dt*U(1,i,:)
      end do
      call advance_shear_offset
      call periodic_boundary
    end do
    sep = X(1,1,:) - X(1,2,:)
    sep(2) = sep(2) - shear_offset*nint(sep(3)/h)
    sep = sep - (/ l, l, h /)*nint(sep/(/ l, l, h /))
  end subroutine trajectory

  subroutine check(a, r, tol, what)
    real, intent(in) :: a(:), r(:), tol
    character(len=*), intent(in) :: what
    real :: err
    err = maxval(abs(a - r))
    write(*,'(5X,A,T45,A,ES10.2)') what, 'error =', err
    if (.not. (err <= tol)) then
      ok = .false.
      write(*,'(8X,A,16F10.5)') 'got     ', a
      write(*,'(8X,A,16F10.5)') 'expected', r
    end if
  end subroutine check

end program test_lees_edwards
