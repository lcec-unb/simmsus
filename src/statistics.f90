!*************************************************!
!                      SIMMSUS                    !
! MODULE: statistics_module                       !
!*************************************************!
! Statistical post-processing at the end of the   !
! run: velocity statistics and autocorrelation of !
! the nematic order tensor.                       !
!*************************************************!

module statistics_module
implicit none

! Fraction of the record considered statistically stationary (the last part)
real(8), parameter :: stationary_fraction = 0.30d0

contains

!*************************************************!
!                      SIMMSUS                    !
! SUBROUTINE: statistics                          !
! Last update: 21/12/2026                         !
!*************************************************!
! Statistics of the particle velocities, read     !
! from the files velocity<j>.plt written during   !
! the run (records every n2 steps):               !
!                                                 !
!  ubar_j(t)  mean velocity of realization j      !
!  u'_i(t)    u_i(t) - ubar_j(t)                  !
!  V_ab(t)    <u'_a u'_b> over the particles      !
!  R_a(tau)   self autocorrelation of u'_a        !
!  T_a(tau)   running integral of R_a             !
!                                                 !
! Each file is read once. The averages over time  !
! and the correlations use the stationary window  !
! (the last stationary_fraction of the records).  !
! Errors are standard errors over the independent !
! realizations. See the formulation, Section      !
! "Velocity statistics".                          !
!*************************************************!

subroutine statistics
  use variables, only: N, rea, dt, mistura, percentual, grafmag
  implicit none

  integer :: j, m, i, L, c, nrec, mw, m0, lmax, uin, uout, ios, step
  integer, allocatable :: steps(:)
  logical, allocatable :: sel(:)
  real(8) :: nsel, s
  real(8), allocatable :: t(:), vel(:,:,:), up(:,:,:)
  real(8), allocatable :: ubar(:,:,:), vv(:,:,:), rc(:,:,:), uwin(:,:), vwin(:,:)
  real(8), allocatable :: mean(:), err(:), tint(:,:)
  integer, parameter :: ia(6) = [1,1,1,2,2,3], ib(6) = [1,2,3,2,3,3]

  write(*,*) 'Statistics of the particle velocities...'
  write(*,*) ''

  ! Number of records, from the first file
  nrec = 0
  call open_velocity(1, uin)
  do
    call read_record(uin, N, step, ios)
    if (ios /= 0) exit
    nrec = nrec + 1
  end do
  close(uin)
  if (nrec < 4) then
    write(*,*) 'WARNING: too few velocity records - velocity statistics skipped'
    return
  end if

  ! Stationary window and longest delay
  mw   = min(nrec, max(4, nint(stationary_fraction*dble(nrec))))
  m0   = nrec - mw + 1
  lmax = mw/2

  ! Particles whose fluctuations are analysed
  allocate(sel(N))
  if (mistura) then
    sel = [(dble(i) <= N*percentual, i = 1, N)]
  else
    sel = .true.
  end if
  nsel = dble(count(sel))

  allocate(steps(nrec), t(nrec), vel(3,N,nrec), up(3,N,nrec))
  allocate(ubar(3,nrec,rea), vv(6,nrec,rea), rc(3,0:lmax,rea))
  allocate(uwin(3,rea), vwin(6,rea), mean(13), err(13), tint(3,0:lmax))

  do j = 1, rea
    ! All the records of realization j
    call open_velocity(j, uin)
    do m = 1, nrec
      call read_record(uin, N, steps(m), ios, vel(:,:,m))
      if (ios /= 0) then
        write(*,*) 'WARNING: velocity file of realization', j, 'is incomplete - velocity statistics skipped'
        close(uin)
        return
      end if
    end do
    close(uin)

    ! Mean velocity, fluctuations and their covariance
    do m = 1, nrec
      do c = 1, 3
        ubar(c,m,j) = sum(vel(c,:,m))/dble(N)
        up(c,:,m) = vel(c,:,m) - ubar(c,m,j)
      end do
      do c = 1, 6
        vv(c,m,j) = sum(up(ia(c),:,m)*up(ib(c),:,m), mask=sel)/nsel
      end do
    end do

    ! Self autocorrelation over the time origins of the window: the ratio
    ! is taken at each origin and then averaged
    do L = 0, lmax
      do c = 1, 3
        s = 0.0d0
        do m = m0, nrec - L
          s = s + sum(up(c,:,m+L)*up(c,:,m), mask=sel)/sum(up(c,:,m)**2, mask=sel)
        end do
        rc(c,L,j) = s/dble(nrec - L - m0 + 1)
      end do
    end do

    ! Averages of realization j over the window
    do c = 1, 3
      uwin(c,j) = sum(ubar(c,m0:nrec,j))/dble(mw)
    end do
    do c = 1, 6
      vwin(c,j) = sum(vv(c,m0:nrec,j))/dble(mw)
    end do
  end do

  t = dble(steps)*dble(dt)

  ! Mean velocity at every record, with its standard error
  open(newunit=uout, file='average_velocity.plt')
  write(uout,'(1X,A)') 'Variables="U","V","W","UAVERAGE","DU","DV","DW","T"'
  do m = 1, nrec
    do c = 1, 3
      call mean_error(ubar(c,m,:), mean(c), err(c))
    end do
    write(uout,'(8(1X,ES15.8E2))') mean(1:3), sqrt(sum(mean(1:3)**2)), err(1:3), t(m)
  end do
  close(uout)

  ! Covariance of the fluctuations at every record
  open(newunit=uout, file='variance.plt')
  write(uout,'(1X,A)') 'Variables="V11","V12","V13","V22","V23","V33","DV11","DV12","DV13","DV22","DV23","DV33","T"'
  do m = 1, nrec
    do c = 1, 6
      call mean_error(vv(c,m,:), mean(c), err(c))
    end do
    write(uout,'(13(1X,ES15.8E2))') mean(1:6), err(1:6), t(m)
  end do
  close(uout)

  ! Autocorrelation and its running integral (trapezoidal rule)
  tint(:,0) = 0.0d0
  open(newunit=uout, file='self_correlation.plt')
  write(uout,'(1X,A)') 'Variables="R1","R2","R3","DR1","DR2","DR3","T"'
  do L = 0, lmax
    do c = 1, 3
      call mean_error(rc(c,L,:), mean(c), err(c))
      if (L > 0) tint(c,L) = tint(c,L-1) + 0.5d0*(mean(c) + sum(rc(c,L-1,:))/dble(rea))*(t(2) - t(1))
    end do
    write(uout,'(7(1X,ES15.8E2))') mean(1:3), err(1:3), dble(L)*(t(2) - t(1))
  end do
  close(uout)

  open(newunit=uout, file='correlation_time.plt')
  write(uout,'(1X,A)') 'Variables="T1","T2","T3","T"'
  do L = 0, lmax
    write(uout,'(4(1X,ES15.8E2))') tint(:,L), dble(L)*(t(2) - t(1))
  end do
  close(uout)

  ! Final values: each realization is averaged over the window first, and the
  ! errors come from the spread of these averages
  write(*,'(1X,A,ES12.4,A,ES12.4)') 'Stationary window: t from', t(m0), ' to', t(nrec)
  open(newunit=uout, file='velocity_statistics.dat')
  write(uout,'(A,ES14.6,A,ES14.6)') '# Averages over the stationary window, t from', t(m0), ' to', t(nrec)
  write(uout,'(A)') '# Errors: standard errors over the realizations'
  write(uout,'(A)') '# quantity               x              error          y              error          z              error'
  do c = 1, 3
    call mean_error(uwin(c,:), mean(c), err(c))
  end do
  call summary_line('mean_velocity', mean(1:3), err(1:3))
  write(*,'(1X,A,3(ES14.6,A,ES10.2,2X))') 'Final average velocity =', &
       (mean(c), ' +/-', err(c), c = 1, 3)
  do c = 1, 6
    call mean_error(vwin(c,:), mean(c), err(c))
  end do
  call summary_line('variance', [mean(1), mean(4), mean(6)], [err(1), err(4), err(6)])
  write(*,'(1X,A,3(ES14.6,A,ES10.2,2X))') 'Variances V11, V22, V33 =', &
       mean(1), ' +/-', err(1), mean(4), ' +/-', err(4), mean(6), ' +/-', err(6)
  close(uout)
  write(*,*) ''

  ! Autocorrelation of the nematic order tensor and collective relaxation time
  if (grafmag) then
    call nematic_autocorrelation
  end if

contains

  subroutine summary_line(name, x, e)
    character(len=*), intent(in) :: name
    real(8), intent(in) :: x(3), e(3)
    write(uout,'(A22,6(1X,ES15.8E2))') name, x(1), e(1), x(2), e(2), x(3), e(3)
  end subroutine summary_line

  subroutine open_velocity(jr, un)
    integer, intent(in)  :: jr
    integer, intent(out) :: un
    character(len=3) :: cj
    write(cj,'(I3)') jr
    open(newunit=un, file='velocity'//cj//'.plt', status='old', action='read')
    read(un,'(A)')
  end subroutine open_velocity

end subroutine statistics

!*************************************************!
! SIMMSUS                                         !
! SUBROUTINE: read_record                         !
!*************************************************!
! Reads one record of a velocity file: the header !
! 'zone t="<step>"' and np lines of three values. !
! ios /= 0 at the end of the file.                !
!*************************************************!
subroutine read_record(un, np, step, ios, v)
  integer, intent(in)  :: un, np
  integer, intent(out) :: step, ios
  real(8), intent(out), optional :: v(3,np)
  character(len=64) :: line
  real(8) :: w(3)
  integer :: i, q1, q2

  read(un,'(A)',iostat=ios) line
  if (ios /= 0) return
  q1 = index(line, '"')
  q2 = index(line, '"', back=.true.)
  step = 0
  if (q2 > q1 + 1) read(line(q1+1:q2-1),*,iostat=ios) step
  if (ios /= 0) return
  do i = 1, np
    read(un,*,iostat=ios) w
    if (ios /= 0) return
    if (present(v)) v(:,i) = w
  end do
end subroutine read_record

!*************************************************!
! Mean of x over the realizations and its         !
! standard error, s/sqrt(n) with s^2 = sum of the !
! squared deviations divided by n - 1.            !
!*************************************************!
subroutine mean_error(x, xm, xe)
  real(8), intent(in)  :: x(:)
  real(8), intent(out) :: xm, xe
  integer :: n
  n  = size(x)
  xm = sum(x)/dble(n)
  if (n > 1) then
    xe = sqrt(sum((x - xm)**2)/dble(n - 1)/dble(n))
  else
    xe = 0.0d0
  end if
end subroutine mean_error




!*************************************************!
!                      SIMMSUS                    !
! SUBROUTINE: nematic_autocorrelation             !
! Last update: 13/12/2026                         !
!*************************************************!
! Normalized autocorrelation of the nematic order !
! tensor and collective orientational relaxation  !
! time (Appendix A of the SAR / relaxation paper):!
!                                                 !
!  dQ(t)   = Q(t) - <Q>(phase)                    !
!  C_Q(dt) = <dQ(t0+dt):dQ(t0)> / <dQ(t0):dQ(t0)> !
!  tau_M   = int_0^inf C_Q(dt) d(dt)              !
!  De_mag  = omega * tau_M                        !
!                                                 !
! Q(t) of each realization is read from the file  !
! nematic_tensor.plt written by main. Only the    !
! last frac_stat of the record is used. Under a   !
! periodic field, <Q> is a phase-resolved average !
! (cyclostationary statistics), otherwise a plain !
! time and ensemble average.                      !
!*************************************************!

subroutine nematic_autocorrelation
  use variables, only: rea, pi, freqcampo, externo, rotating, oscilacampo, beating, linha1
  implicit none

  ! Fraction of the record considered statistically stationary
  real(8), parameter :: frac_stat = stationary_fraction
  ! Minimum number of samples per period (warning only)
  integer, parameter :: min_bins  = 8

  integer :: u, ios, nlines, nsamp, Mw, m0, Lmax, Lzero, nbins
  integer :: m, j, jj, L, ib
  real(8) :: tt, qq(6), Tper, ds, phase, ncyc, acc, den, frac
  real(8) :: tau_dyn, De_dyn
  logical :: periodic
  real(8), allocatable :: tq(:), Qt(:,:,:), Qmean(:,:), cnt(:)
  real(8), allocatable :: Cnum(:,:), CQ(:), DCQ(:), tauint(:)
  integer, allocatable :: bin(:)

1012 FORMAT(E11.4e2,3x,E11.4e2,3x,E11.4e2)
1013 FORMAT(E11.4e2,3x,E11.4e2)

  write(*,*) ''
  write(*,*) 'Autocorrelation of the nematic order tensor...'

  !------------------------------- Reading Q(t) ------------------------------!

  open(newunit=u, file='nematic_tensor.plt', status='old', action='read', iostat=ios)
  if (ios /= 0) then
    write(*,*) 'WARNING: nematic_tensor.plt not found - nematic autocorrelation skipped'
    return
  end if

  read(u,'(A)') linha1
  nlines = 0
  do
    read(u,*,iostat=ios) tt
    if (ios /= 0) exit
    nlines = nlines + 1
  end do
  nsamp = nlines / rea

  if (nsamp < 8) then
    write(*,*) 'WARNING: too few samples in nematic_tensor.plt - nematic autocorrelation skipped'
    close(u)
    return
  end if

  allocate(tq(nsamp), Qt(6,rea,nsamp))

  rewind(u)
  read(u,'(A)') linha1
  do m = 1, nsamp
    do j = 1, rea
      read(u,*) tt, jj, qq
      tq(m)       = tt
      Qt(:,jj,m)  = qq
    end do
  end do
  close(u)

  ! Sampling interval and stationary window
  ds = tq(nsamp) - tq(nsamp-1)
  Mw = max(4, nint(frac_stat*dble(nsamp)))
  Mw = min(Mw, nsamp)
  m0 = nsamp - Mw + 1

  !------------------------ Phase-resolved mean <Q> --------------------------!

  periodic = externo .and. (freqcampo > 0.0) .and. &
             (rotating .or. (oscilacampo .and. (.not. beating)))

  if (periodic) then
    Tper  = 2.0d0*dble(pi)/dble(freqcampo)
    nbins = max(1, nint(Tper/ds))
    ncyc  = dble(Mw)*ds/Tper
    if (nbins < min_bins) then
      write(*,*) 'WARNING: only', nbins, 'samples per field period (reduce n2)'
    end if
    if (ncyc < 5.0d0) then
      write(*,*) 'WARNING: stationary window contains only', real(ncyc), 'field periods'
    end if
  else
    Tper  = 0.0d0
    nbins = 1
    if (externo .and. beating) then
      write(*,*) 'WARNING: beating field has no single period - using a global mean <Q>'
    end if
  end if

  allocate(bin(m0:nsamp), Qmean(6,nbins), cnt(nbins))

  do m = m0, nsamp
    if (nbins > 1) then
      phase  = modulo(tq(m), Tper) / Tper
      bin(m) = modulo(nint(phase*dble(nbins)), nbins) + 1
    else
      bin(m) = 1
    end if
  end do

  Qmean = 0.0d0
  cnt   = 0.0d0
  do m = m0, nsamp
    ib = bin(m)
    do j = 1, rea
      Qmean(:,ib) = Qmean(:,ib) + Qt(:,j,m)
    end do
    cnt(ib) = cnt(ib) + dble(rea)
  end do

  if (any(cnt == 0.0d0)) then
    write(*,*) 'WARNING: empty phase bins - using a global mean <Q>'
    nbins    = 1
    bin(:)   = 1
    Qmean(:,1) = sum(Qmean, dim=2)
    cnt(1)     = sum(cnt)
  end if

  do ib = 1, nbins
    Qmean(:,ib) = Qmean(:,ib) / cnt(ib)
  end do

  ! Fluctuations dQ = Q - <Q>(phase)
  do m = m0, nsamp
    do j = 1, rea
      Qt(:,j,m) = Qt(:,j,m) - Qmean(:,bin(m))
    end do
  end do

  !--------------------------- Autocorrelation C_Q ---------------------------!

  Lmax = Mw / 2
  allocate(Cnum(0:Lmax,rea), CQ(0:Lmax), DCQ(0:Lmax), tauint(0:Lmax))

  do j = 1, rea
    do L = 0, Lmax
      acc = 0.0d0
      do m = m0, nsamp - L
        acc = acc + ddot_sym(Qt(:,j,m+L), Qt(:,j,m))
      end do
      Cnum(L,j) = acc / dble(Mw - L)
    end do
  end do

  den = sum(Cnum(0,:))
  if (den <= 0.0d0) then
    write(*,*) 'WARNING: null fluctuations of Q - nematic autocorrelation skipped'
    deallocate(tq, Qt, bin, Qmean, cnt, Cnum, CQ, DCQ, tauint)
    return
  end if

  do L = 0, Lmax
    CQ(L) = sum(Cnum(L,:)) / den
    acc = 0.0d0
    do j = 1, rea
      if (Cnum(0,j) > 0.0d0) then
        acc = acc + (Cnum(L,j)/Cnum(0,j) - CQ(L))**2
      end if
    end do
    DCQ(L) = sqrt(acc / dble(rea))
  end do

  !----------------------- Integral relaxation time --------------------------!

  tauint(0) = 0.0d0
  do L = 1, Lmax
    tauint(L) = tauint(L-1) + (CQ(L) + CQ(L-1)) * ds / 2.0d0
  end do

  ! The integral is truncated at the first zero crossing of C_Q
  Lzero = -1
  do L = 1, Lmax
    if (CQ(L) <= 0.0d0) then
      Lzero = L
      exit
    end if
  end do

  if (Lzero > 0) then
    frac    = CQ(Lzero-1) / (CQ(Lzero-1) - CQ(Lzero))
    tau_dyn = tauint(Lzero-1) + CQ(Lzero-1) * frac * ds / 2.0d0
  else
    tau_dyn = tauint(Lmax)
    write(*,*) 'WARNING: C_Q does not cross zero - tau_M may not have converged'
  end if

  if (periodic) then
    De_dyn = dble(freqcampo) * tau_dyn
  else
    De_dyn = 0.0d0
  end if

  !-------------------------------- Output -----------------------------------!

  open(newunit=u, file='nematic_autocorrelation.plt')
  write(u,'(1X,A)') 'Variables="DT","CQ","DCQ"'
  do L = 0, Lmax
    write(u,1012) L*ds, CQ(L), DCQ(L)
  end do
  close(u)

  open(newunit=u, file='nematic_correlation_time.plt')
  write(u,'(1X,A)') 'Variables="DT","TAU_INT"'
  do L = 0, Lmax
    write(u,1013) L*ds, tauint(L)
  end do
  close(u)

  open(newunit=u, file='nematic_relaxation.dat')
  write(u,'(A)') '# tau_M_dyn   De_mag_dyn   L_zero   nbins   Mw   rea'
  write(u,'(2(E15.8e2,3x),4(I8,3x))') tau_dyn, De_dyn, Lzero, nbins, Mw, rea
  close(u)

  write(*,*) 'Collective relaxation time tau_M_dyn =', real(tau_dyn)
  if (periodic) then
    write(*,*) 'Dynamic magnetic Deborah number De_mag_dyn =', real(De_dyn)
  end if
  write(*,*) 'Statistical analysis over the nematic autocorrelation - OK'

  deallocate(tq, Qt, bin, Qmean, cnt, Cnum, CQ, DCQ, tauint)

contains

  ! Double contraction A:B of two symmetric tensors stored as
  ! (11,12,13,22,23,33)
  pure function ddot_sym(a, b) result(r)
    real(8), intent(in) :: a(6), b(6)
    real(8) :: r
    r = a(1)*b(1) + a(4)*b(4) + a(6)*b(6) &
      + 2.0d0*(a(2)*b(2) + a(3)*b(3) + a(5)*b(5))
  end function ddot_sym

end subroutine nematic_autocorrelation

end module statistics_module
