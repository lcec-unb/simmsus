!*************************************************!
!                      SIMMSUS                    !
! MODULE: diagnostics                             !
! Last update: 14/12/2026                         !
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
!                                                 !
! Distances use the minimum image convention.     !
!*************************************************!

module diagnostics
  use variables
  implicit none

  private
  public :: diagnostics_step, diagnostics_finalize

  ! Fraction of the run used to accumulate g(r)
  real, parameter :: frac_gr = 0.30
  ! g(r) histogram
  real, parameter :: gr_rmax = 6.0, gr_dr = 0.02
  integer, parameter :: gr_nbins = nint(gr_rmax/gr_dr)

  logical :: opened = .false.
  integer :: u_magrea, u_contacts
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

  subroutine diagnostics_finalize
    integer :: u, ib
    real(8) :: rho, rin, rout, shell, norm

1002 format(E15.8e2,3x,E15.8e2)

    if (.not. opened) return

    close(u_contacts)
    if (magpart) close(u_magrea)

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
