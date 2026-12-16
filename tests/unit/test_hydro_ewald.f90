!*************************************************!
! SIMMSUS - unit test: periodic hydrodynamic      !
! interactions (Ewald sums of the RPY mobility)   !
!                                                 !
! - cubic lattice (one particle per box): the     !
!   mobility must be the exact one (Hasimoto,     !
!   with the Rotne-Prager finite-size term),      !
!   U/U0 = 1 - 1.7601189 phi^(1/3) + phi;         !
! - pair in a periodic box: the mobility must     !
!   agree with converged sums computed            !
!   independently (Python);                       !
! - random suspension with random forces: the     !
!   velocities must not depend on the splitting   !
!   parameter qsi (real/reciprocal consistency)   !
!   and the mobility must be symmetric            !
!   (reciprocal theorem);                         !
! - overlapping pairs (r < 2): Rotne-Prager form, !
!   against converged sums, continuous at r = 2;  !
!   with overlaps the velocities must not depend  !
!   on qsi and the mobility must be positive      !
!   definite.                                     !
!*************************************************!
program test_hydro_ewald
  use variables
  use subroutines
  use periodic_interactions_module
  implicit none
  logical :: ok

  nb = 125; nbr = 27; npast = 2; rea = 1
  torque = .false.; magpart = .false.; ligaih = .true.
  fmagper = .false.; tmagper = .false.
  mistura = .false.; leito = .false.; bifshear = .false.
  agregado_inicial = .false.; grafmag = .false.
  periodicidade = .true.; gravidade = .false.; shear = .false.
  parallel_mode = 'SERIAL'
  Pe = 1.0; alpha2 = 0.0; dt = 0.01; shearrate = 0.0
  rng_seed = 11
  ok = .true.

  call cubic_lattice(4.0)
  call cubic_lattice(6.0)
  call cubic_lattice(12.0)
  ! Mobility M12 from converged sums (xx, xy, xz, yy, yz, zz)
  call pair_in_box((/ 2.5, 1.5, -1.0 /), 1.0e-4, &
       (/ 0.169995, 0.066285, -0.044335, 0.081389, -0.026982, 0.053597 /))
  call pair_in_box((/ 1.2, 0.5, -0.8 /), 1.0e-4, &
       (/ 0.4293374, 0.0352767, -0.0564205, 0.3537005, -0.0235381, 0.3784902 /))
  call pair_in_box((/ 0.1, 0.05, -0.02 /), 2.0e-4, &
       (/ 0.7423212, 0.0041137, -0.0016455, 0.7361140, -0.0008227, 0.7343760 /))
  call continuity
  call random_suspension(.false.)
  call random_suspension(.true.)
  call positive_definite

  if (ok) then
    write(*,*) 'test_hydro_ewald: PASS'
  else
    write(*,*) 'test_hydro_ewald: FAIL'
    error stop 1
  end if

contains

  subroutine start(np, lbox, hbox)
    integer, intent(in) :: np
    real, intent(in)    :: lbox, hbox
    N = np; nnr = 3*N*rea; l = lbox; h = hbox
    call allocatevariables
    DIAM = 2.0; beta = 1.0
  end subroutine start

  ! Velocities with the splitting parameter fq times the one of main.f90
  subroutine velocities(fq)
    real, intent(in) :: fq
    qsi = fq*(pi**0.5)/((l*l*h)**(1.0/3.0))
    call tabelagreen(qsi, l, nb, nbr, h)
    call estrutura_periodica(0)
    U = 0.0
    call periodic_interactions(1)
  end subroutine velocities

  subroutine check(err, tol, what)
    real, intent(in) :: err, tol
    character(len=*), intent(in) :: what
    write(*,'(3X,A,ES10.2,A,ES8.1)') what//'  error =', err, '   tol =', tol
    if (.not. (err <= tol)) then
      ok = .false.
      write(*,*) '   mismatch'
    end if
  end subroutine check

  subroutine cubic_lattice(lbox)
    real, intent(in) :: lbox
    real :: fi, exact
    character(len=40) :: what
    call start(1, lbox, lbox)
    X(1,1,:)  = 0.3*lbox
    FT(1,1,:) = (/ 1.0, -0.5, 0.25 /)
    fi    = 4.0*pi/(3.0*lbox**3)
    exact = 1.0 - 1.7601189*fi**(1.0/3.0) + fi
    call velocities(1.0)
    write(what,'(A,F5.1)') 'cubic lattice, L =', lbox
    call check(maxval(abs(U(1,1,:) - exact*FT(1,1,:))), 1.0e-3, trim(what))
  end subroutine cubic_lattice

  subroutine pair_in_box(r12, tol, ref)
    ! Mobility M12 for X1 - X2 = r12, box 12 x 12 x 12
    real, intent(in) :: r12(3), tol, ref(6)
    real :: M12(3,3), exact(3,3)
    character(len=40) :: what
    integer :: c
    call start(2, 12.0, 12.0)
    X(1,1,:) = (/ 6.0, 6.0, 6.0 /)
    X(1,2,:) = X(1,1,:) - r12
    exact = reshape((/ ref(1), ref(2), ref(3), ref(2), ref(4), ref(5), &
                       ref(3), ref(5), ref(6) /), (/ 3, 3 /))
    do c = 1, 3
      FT = 0.0; FT(1,2,c) = 1.0
      call velocities(1.0)
      M12(:,c) = U(1,1,:)
    end do
    write(what,'(A,F5.2)') 'pair mobility, r =', sqrt(sum(r12**2))
    call check(maxval(abs(M12 - exact)), tol, trim(what))
  end subroutine pair_in_box

  subroutine continuity
    real :: u1(3), u2(3)
    call start(2, 12.0, 12.0)
    X(1,1,:)  = 6.0
    FT(1,2,:) = (/ 1.0, 0.7, -0.4 /)
    X(1,2,:)  = (/ 6.0 - 1.9999, 6.0, 6.0 /)
    call velocities(1.0)
    u1 = U(1,1,:)
    X(1,2,:)  = (/ 6.0 - 2.0001, 6.0, 6.0 /)
    call velocities(1.0)
    u2 = U(1,1,:)
    call check(maxval(abs(u1 - u2)), 1.0e-4, 'continuity at contact')
  end subroutine continuity

  subroutine random_suspension(overlaps)
    logical, intent(in) :: overlaps
    character(len=32) :: what
    real, allocatable :: U1(:,:,:), F1(:,:,:)
    real :: p12, p21
    integer :: iq, i, a, b, c
    real, parameter :: fq(2) = (/ 0.9, 1.1 /)
    call start(27, 12.0, 12.0)
    allocate(U1(1,N,3), F1(1,N,3))
    ! Cubic sites with spacing 4 and random displacements: up to 0.9 there
    ! are no overlaps
    what = 'random suspension, '
    if (overlaps) what = 'suspension with overlaps, '
    call randomica(-0.9, 0.9, nr, nnr, 0)
    if (overlaps) nr = nr*2.5
    i = 0
    do a = 0, 2
      do b = 0, 2
        do c = 0, 2
          i = i + 1
          X(1,i,:) = (/ 2.0 + 4.0*a, 2.0 + 4.0*b, 2.0 + 4.0*c /) + nr(3*i-2:3*i)
        end do
      end do
    end do
    call randomica(-1.0, 1.0, nr, nnr, 0)
    do i = 1, N
      FT(1,i,:) = nr(3*i-2:3*i)
    end do
    call velocities(1.0)
    U1 = U; F1 = FT
    do iq = 1, 2
      call velocities(fq(iq))
      call check(maxval(abs(U - U1))/maxval(abs(U1)), 2.0e-3, trim(what)//' qsi invariance')
    end do
    ! Reciprocal theorem: F2.(M F1) = F1.(M F2)
    call randomica(-1.0, 1.0, nr, nnr, 0)
    do i = 1, N
      FT(1,i,:) = nr(3*i-2:3*i)
    end do
    p21 = sum(FT*U1)
    call velocities(1.0)
    p12 = sum(F1*U)
    call check(abs(p12 - p21)/sqrt(sum(U**2)*sum(F1**2)), 1.0e-5, trim(what)//' symmetry')
  end subroutine random_suspension

  ! Cholesky factorization of the mobility matrix of a dense random
  ! configuration with overlaps. The shift covers the truncation error of the
  ! sums (about 4e-4 for this box).
  subroutine positive_definite
    integer, parameter :: np = 12
    real(8), parameter :: shift = 1.0d-3
    real(8) :: A(3*np,3*np), d
    real    :: dmin
    integer :: i, c, m, q
    call start(np, 6.0, 6.0)
    call randomica(0.0, l, nr, nnr, 0)
    do i = 1, np
      X(1,i,:) = nr(3*i-2:3*i)
    end do
    do i = 1, np
      do c = 1, 3
        FT = 0.0; FT(1,i,c) = 1.0
        call velocities(1.0)
        do q = 1, np
          A(3*q-2:3*q, 3*(i-1)+c) = dble(U(1,q,:))
        end do
      end do
    end do
    dmin = huge(1.0)
    do i = 1, 3*np
      d = A(i,i) + shift - sum(A(i,1:i-1)**2)
      dmin = min(dmin, real(d))
      if (d <= 0.0d0) exit
      A(i,i) = sqrt(d)
      do m = i + 1, 3*np
        A(m,i) = (A(m,i) - sum(A(m,1:i-1)*A(i,1:i-1)))/A(i,i)
      end do
    end do
    write(*,'(3X,A,ES10.2)') 'mobility with overlaps, smallest Cholesky pivot =', dmin
    if (.not. (dmin > 0.0)) then
      ok = .false.
      write(*,*) '   mobility is not positive definite'
    end if
  end subroutine positive_definite

end program test_hydro_ewald
