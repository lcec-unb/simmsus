!*************************************************!
!                      SIMMSUS                    !
! MODULE: diagnostics                             !
! Last update: 21/12/2026                         !
!*************************************************!
! Additional diagnostic outputs, written without  !
! changing the dynamics of the simulation:        !
!                                                 !
! magnetization_realizations.plt                  !
!   M of each realization every n2 steps (error   !
!   bars across independent realizations)         !
! contacts.plt                                    !
!   fraction of overlapping pairs, minimum gap    !
!   and mean overlap depth every n2 steps         !
! pair_distribution.plt                           !
!   g(r) accumulated over the last 30% of the run !
! density_fluctuation.plt (with gravity)          !
!   lowest Fourier mode of the number density     !
!   along x, y and z, |sum exp(2 pi i x/L)|^2/N,  !
!   mean and standard error over realizations,    !
!   every n2 steps (1 for independent positions)  !
!                                                 !
! Distances use the minimum image convention.     !
!*************************************************!

module diagnostics
  use variables
  implicit none

  private
  public :: diagnostics_step, diagnostics_finalize, density_mode

  ! Fraction of the run used to accumulate g(r)
  real, parameter :: frac_gr = 0.30
  ! g(r) histogram
  real, parameter :: gr_rmax = 6.0, gr_dr = 0.02
  integer, parameter :: gr_nbins = nint(gr_rmax/gr_dr)

  logical :: opened = .false.
  integer :: u_magrea, u_contacts, u_density
  integer :: gr_nsamples = 0
  real(8) :: gr_hist(gr_nbins) = 0.0d0

contains

  subroutine diagnostics_open
    open(newunit=u_contacts, file='contacts.plt')
    write(u_contacts,'(1X,A)') 'Variables="t","overlap_fraction","min_gap","mean_overlap"'
    if (magpart) then
      open(newunit=u_magrea, file='magnetization_realizations.plt')
      write(u_magrea,'(1X,A)') 'Variables="t","rea","Mx","My","Mz"'
    end if
    if (gravidade) then
      open(newunit=u_density, file='density_fluctuation.plt')
      write(u_density,'(1X,A)') 'Variables="t","nx2","ny2","nz2","dnx2","dny2","dnz2"'
    end if
    opened = .true.
  end subroutine diagnostics_open

  subroutine diagnostics_step(k)
    integer, intent(in) :: k
    integer :: j, i, q, ib, npairs, noverlap
    real    :: dx, dy, dz, r, rc, gap, mingap
    real(8) :: sumover
    logical :: accumulate_gr

1000 format(E15.8e2,3x,I4,3(3x,E15.8e2))
1001 format(E15.8e2,3(3x,E15.8e2))

    if (mod(k, n2) /= 0) return
    if (.not. opened) call diagnostics_open

    ! Magnetization of each realization
    if (magpart) then
      do j = 1, rea
        write(u_magrea,1000) k*dt, j, sum(Di(j,:,1))/N, sum(Di(j,:,2))/N, sum(Di(j,:,3))/N
      end do
    end if

    ! Density fluctuations of the lowest modes (sedimentation)
    if (gravidade) call write_density(k)

    ! Contacts and pair distribution
    accumulate_gr = (k > nint((1.0 - frac_gr)*auxiliar_continua))
    npairs   = 0
    noverlap = 0
    sumover  = 0.0d0
    mingap   = huge(1.0)

    do j = 1, rea
      do i = 1, N - 1
        do q = i + 1, N
          dx = X(j,i,1) - X(j,q,1)
          dy = X(j,i,2) - X(j,q,2)
          dz = X(j,i,3) - X(j,q,3)
          dy = dy - shear_offset*nint(dz/h)   ! Lees-Edwards (0 without shear)
          dx = dx - l*nint(dx/l)
          dy = dy - l*nint(dy/l)
          dz = dz - h*nint(dz/h)
          r  = sqrt(dx*dx + dy*dy + dz*dz)

          ! Contact distance (radius units): (D_i + D_q)/2
          rc  = 0.5*(DIAM(j,i) + DIAM(j,q))
          gap = r - rc
          npairs = npairs + 1
          if (gap < mingap) mingap = gap
          if (gap < 0.0) then
            noverlap = noverlap + 1
            sumover  = sumover - gap
          end if

          if (accumulate_gr) then
            ib = int(r/gr_dr) + 1
            if (ib <= gr_nbins) gr_hist(ib) = gr_hist(ib) + 2.0d0
          end if
        end do
      end do
    end do

    if (accumulate_gr) gr_nsamples = gr_nsamples + 1

    if (noverlap > 0) then
      write(u_contacts,1001) k*dt, real(noverlap)/real(npairs), mingap, real(sumover/noverlap)
    else
      write(u_contacts,1001) k*dt, 0.0, mingap, 0.0
    end if
  end subroutine diagnostics_step

  ! Mean and standard error over the realizations of the lowest Fourier mode
  ! of the number density along x, y (period l) and z (period h)
  subroutine write_density(k)
    integer, intent(in) :: k
    integer :: j, c
    real(8) :: v(rea), m(3), e(3)
    real :: per(3)
    per = [l, l, h]
    do c = 1, 3
      do j = 1, rea
        v(j) = density_mode(X(j,:,c), per(c))
      end do
      m(c) = sum(v)/rea
      e(c) = 0.0d0
      if (rea > 1) e(c) = sqrt(sum((v - m(c))**2)/dble(rea - 1)/dble(rea))
    end do
    write(u_density,'(7(1X,ES15.8E2))') k*dt, m, e
  end subroutine write_density

  ! Lowest Fourier mode of the number density along one direction of period
  ! length, |sum_i exp(2 pi i x_i/length)|^2/N: its mean is 1 when the
  ! positions are independent and 0 for a lattice
  pure real(8) function density_mode(x, length)
    real, intent(in) :: x(:), length
    real(8) :: a
    a = 2.0d0*acos(-1.0d0)/dble(length)
    density_mode = (sum(cos(a*dble(x)))**2 + sum(sin(a*dble(x)))**2)/dble(size(x))
  end function density_mode

  subroutine diagnostics_finalize
    integer :: u, ib
    real(8) :: rho, rin, rout, shell, norm

1002 format(E15.8e2,3x,E15.8e2)

    if (.not. opened) return

    close(u_contacts)
    if (magpart) close(u_magrea)
    if (gravidade) close(u_density)

    if (gr_nsamples > 0) then
      rho = dble(N) / (dble(l)*dble(l)*dble(h))
      open(newunit=u, file='pair_distribution.plt')
      write(u,'(1X,A)') 'Variables="r","g"'
      do ib = 1, gr_nbins
        rin   = (ib - 1)*dble(gr_dr)
        rout  = ib*dble(gr_dr)
        shell = (4.0d0/3.0d0)*acos(-1.0d0)*(rout**3 - rin**3)
        norm  = dble(gr_nsamples)*dble(rea)*dble(N)*rho*shell
        write(u,1002) real(0.5d0*(rin + rout)), real(gr_hist(ib)/norm)
      end do
      close(u)
    end if

    ! Ready for another run in the same program (unit tests)
    opened = .false.
    gr_nsamples = 0
    gr_hist = 0.0d0
  end subroutine diagnostics_finalize

end module diagnostics
