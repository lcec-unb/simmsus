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
!   (reciprocal theorem).                         !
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
  call pair_in_box
  call random_suspension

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

  subroutine pair_in_box
    ! Mobility M12 for r = (2.5,1.5,-1), box 12 x 12 x 12
    real, parameter :: ref(6) = (/ 0.169995, 0.066285, -0.044335, &
                                   0.081389, -0.026982, 0.053597 /)
    real :: M12(3,3), exact(3,3)
    integer :: c
    call start(2, 12.0, 12.0)
    X(1,1,:) = (/ 6.0, 6.0, 6.0 /)
    X(1,2,:) = (/ 3.5, 4.5, 7.0 /)
    exact = reshape((/ ref(1), ref(2), ref(3), ref(2), ref(4), ref(5), &
                       ref(3), ref(5), ref(6) /), (/ 3, 3 /))
    do c = 1, 3
      FT = 0.0; FT(1,2,c) = 1.0
      call velocities(1.0)
      M12(:,c) = U(1,1,:)
    end do
    call check(maxval(abs(M12 - exact)), 1.0e-4, 'pair mobility, L = 12.0')
  end subroutine pair_in_box

  subroutine random_suspension
    real, allocatable :: U1(:,:,:), F1(:,:,:)
    real :: p12, p21
    integer :: iq, i, a, b, c
    real, parameter :: fq(2) = (/ 0.9, 1.1 /)
    call start(27, 12.0, 12.0)
    allocate(U1(1,N,3), F1(1,N,3))
    ! Cubic sites with spacing 4 and random displacements: no overlaps
    call randomica(-0.9, 0.9, nr, nnr, 0)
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
      call check(maxval(abs(U - U1))/maxval(abs(U1)), 2.0e-3, 'random suspension, qsi invariance')
    end do
    ! Reciprocal theorem: F2.(M F1) = F1.(M F2)
    call randomica(-1.0, 1.0, nr, nnr, 0)
    do i = 1, N
      FT(1,i,:) = nr(3*i-2:3*i)
    end do
    p21 = sum(FT*U1)
    call velocities(1.0)
    p12 = sum(F1*U)
    call check(abs(p12 - p21)/sqrt(sum(U**2)*sum(F1**2)), 1.0e-5, 'random suspension, symmetry')
  end subroutine random_suspension

end program test_hydro_ewald
