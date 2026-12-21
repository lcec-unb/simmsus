!*************************************************!
!                      SIMMSUS                    !
! SUBROUTINE: statistics                          !
! Last update: 07/10/2025                         !
!*************************************************!

! Module wrapping the statistical post-processing

module statistics_module
implicit none
contains

subroutine statistics
  use variables
  use subroutines
  implicit none

  ! Local variables
  integer :: i, j, k
  integer :: ncor
  integer :: nt0
  integer :: uvel(rea)   ! units of the velocity files
  ! Work arrays of the statistical analysis
  real, allocatable :: V(:,:,:)
  real, allocatable :: var(:,:)
  real, allocatable :: errovar(:,:)
  real, allocatable :: auxiliarcor(:,:)
  real, allocatable :: aux_erro_vel(:,:,:)
  real, allocatable :: aux_erro_var(:,:,:)
  real, allocatable :: variancia(:,:,:)
  real, allocatable :: flut(:,:,:,:)
  real, allocatable :: auxcor(:,:,:)
  real, allocatable :: errocor(:,:)
  real, allocatable :: funcaor(:,:)
  real, allocatable :: dif(:,:)
  real, allocatable :: velmedia(:,:,:)
  real, allocatable :: vmedia(:,:)
  real, allocatable :: errovmedia(:,:)
  real    :: UMEDIAFINAL
  real    :: DESVFINAL
  
  write(*,*) 'Initializing statistics module...'
  write(*,*) ''

  ! Allocating some variables
  npast = npast / n2
  ncor  = ((1 + (N - 1)) * (N - 1)) / 2

  allocate(U(rea, N, 3))
  allocate(V(rea, N, 6))
  allocate(flut(N, npast, rea, 3))
  allocate(velmedia(npast, rea, 3))
  allocate(vmedia(npast, 3))
  allocate(errovmedia(npast, 3))
  allocate(auxcor(rea, npast, 3))
  allocate(auxiliarcor(rea, 3))
  allocate(errocor(npast, 3))
  allocate(funcaor(npast, 3))
  allocate(dif(npast, 3))
  allocate(aux_erro_vel(npast, rea, 3))
  allocate(aux_erro_var(npast, rea, 6))
  allocate(variancia(npast, rea, 6))
  allocate(var(npast, 6))
  allocate(errovar(npast, 6))


  U            = 0.0
  V            = 0.0
  flut         = 0.0
  velmedia     = 0.0
  vmedia       = 0.0
  errovmedia   = 0.0
  auxcor       = 0.0
  auxiliarcor  = 0.0
  errocor      = 0.0
  funcaor      = 0.0
  dif          = 0.0
  aux_erro_vel = 0.0
  aux_erro_var = 0.0
  variancia    = 0.0
  var          = 0.0
  errovar      = 0.0


  ! Defining some formats
510  FORMAT(E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2,3x)
513  FORMAT(E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2)
514  FORMAT(E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2,3x)
1012 FORMAT(E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2)

  !********************************** AVERAGE VELOCITY ***************************************!

  ! The average velocity of the suspension in a given time-step is considered here as an 
  ! ensemble average based on all particles in all simultaneous numerical experiments.

  do i = 1, rea
    write(rea_char, '(I3)') i
    open (newunit=uvel(i), file='velocity'//rea_char//'.plt', STATUS='OLD')
  end do

  do j = 1, rea
    read (uvel(j), '(A)') linha1
    do k = 1, npast - 1
      read(uvel(j), '(A)') linha2
      do i = 1, N
        read(uvel(j), *) U(j,i,1), U(j,i,2), U(j,i,3)
      end do
      velmedia(k,j,1) = sum(U(j,:,1)) / N
      velmedia(k,j,2) = sum(U(j,:,2)) / N
      velmedia(k,j,3) = sum(U(j,:,3)) / N
    end do
  end do

  do k = 1, npast - 1
    vmedia(k,1) = sum(velmedia(k,:,1)) / rea
    vmedia(k,2) = sum(velmedia(k,:,2)) / rea
    vmedia(k,3) = sum(velmedia(k,:,3)) / rea
  end do

  do k = 1, npast - 1
    do j = 1, rea
      aux_erro_vel(k,j,1) = (velmedia(k,j,1) - vmedia(k,1))**2.0
      aux_erro_vel(k,j,2) = (velmedia(k,j,2) - vmedia(k,2))**2.0
      aux_erro_vel(k,j,3) = (velmedia(k,j,3) - vmedia(k,3))**2.0
    end do
  end do

  do k = 1, npast - 1
    errovmedia(k,1) = ( (1.0/rea) * sum(aux_erro_vel(k,:,1)) )**0.5
    errovmedia(k,2) = ( (1.0/rea) * sum(aux_erro_vel(k,:,2)) )**0.5
    errovmedia(k,3) = ( (1.0/rea) * sum(aux_erro_vel(k,:,3)) )**0.5
  end do

  do j = 1, rea
    close(uvel(j))
  end do

  open (newunit=i, file='average_velocity.plt')
  write(i,'(1X,A)') 'Variables="U","V","W","UAVERAGE","DU","DV","DW","T"'

  do k = 1, npast - 1
    write(i,510) vmedia(k,1), vmedia(k,2), vmedia(k,3), &
      ( (vmedia(k,1)**2.0 + vmedia(k,2)**2.0 + vmedia(k,3)**2.0)**0.5 ), &
      errovmedia(k,1), errovmedia(k,2), errovmedia(k,3), k*dt*n2
  end do   
  close(i)
  write(*,*) 'Statistical analysis over the average velocity - OK'

  !****************************************** VARIANCE ***************************************!

  do i = 1, rea
    write(rea_char, '(I3)') i
    open (newunit=uvel(i), file='velocity'//rea_char//'.plt', STATUS='OLD')
  end do

  do j = 1, rea
    read (uvel(j), '(A)') linha1
    do k = 1, npast - 1
      read(uvel(j), '(A)') linha2
      do i = 1, N
        read(uvel(j), *) U(j,i,1), U(j,i,2), U(j,i,3)

        if (mistura) then
          if (i .le. (N*percentual)) then
            V(j,i,1) = (U(j,i,1) - velmedia(k,j,1))**2.0
            V(j,i,2) = (U(j,i,1) - velmedia(k,j,1))*(U(j,i,2) - velmedia(k,j,2))
            V(j,i,3) = (U(j,i,1) - velmedia(k,j,1))*(U(j,i,3) - velmedia(k,j,3))
            V(j,i,4) = (U(j,i,2) - velmedia(k,j,2))**2.0
            V(j,i,5) = (U(j,i,2) - velmedia(k,j,2))*(U(j,i,3) - velmedia(k,j,3))
            V(j,i,6) = (U(j,i,3) - velmedia(k,j,3))**2.0
          else
            V(j,i,1) = 0.0
            V(j,i,2) = 0.0
            V(j,i,3) = 0.0
            V(j,i,4) = 0.0
            V(j,i,5) = 0.0
            V(j,i,6) = 0.0
          end if
        else
          V(j,i,1) = (U(j,i,1) - velmedia(k,j,1))**2.0
          V(j,i,2) = (U(j,i,1) - velmedia(k,j,1))*(U(j,i,2) - velmedia(k,j,2))
          V(j,i,3) = (U(j,i,1) - velmedia(k,j,1))*(U(j,i,3) - velmedia(k,j,3))
          V(j,i,4) = (U(j,i,2) - velmedia(k,j,2))**2.0
          V(j,i,5) = (U(j,i,2) - velmedia(k,j,2))*(U(j,i,3) - velmedia(k,j,3))
          V(j,i,6) = (U(j,i,3) - velmedia(k,j,3))**2.0
        end if
      end do

      if (mistura) then
        variancia(k,j,1) = sum(V(j,:,1)) / (N*percentual)
        variancia(k,j,2) = sum(V(j,:,2)) / (N*percentual)
        variancia(k,j,3) = sum(V(j,:,3)) / (N*percentual)
        variancia(k,j,4) = sum(V(j,:,4)) / (N*percentual)
        variancia(k,j,5) = sum(V(j,:,5)) / (N*percentual)
        variancia(k,j,6) = sum(V(j,:,6)) / (N*percentual)
      else
        variancia(k,j,1) = sum(V(j,:,1)) / N
        variancia(k,j,2) = sum(V(j,:,2)) / N
        variancia(k,j,3) = sum(V(j,:,3)) / N
        variancia(k,j,4) = sum(V(j,:,4)) / N
        variancia(k,j,5) = sum(V(j,:,5)) / N
        variancia(k,j,6) = sum(V(j,:,6)) / N
      end if
      V = 0.0
    end do
  end do

  do k = 1, npast - 1
    var(k,1) = sum(variancia(k,:,1)) / rea
    var(k,2) = sum(variancia(k,:,2)) / rea
    var(k,3) = sum(variancia(k,:,3)) / rea
    var(k,4) = sum(variancia(k,:,4)) / rea
    var(k,5) = sum(variancia(k,:,5)) / rea
    var(k,6) = sum(variancia(k,:,6)) / rea
  end do

  do k = 1, npast - 1
    do j = 1, rea
      aux_erro_var(k,j,1) = (variancia(k,j,1) - var(k,1))**2.0
      aux_erro_var(k,j,2) = (variancia(k,j,2) - var(k,2))**2.0
      aux_erro_var(k,j,3) = (variancia(k,j,3) - var(k,3))**2.0
      aux_erro_var(k,j,4) = (variancia(k,j,4) - var(k,4))**2.0
      aux_erro_var(k,j,5) = (variancia(k,j,5) - var(k,5))**2.0
      aux_erro_var(k,j,6) = (variancia(k,j,6) - var(k,6))**2.0
    end do
  end do

  do k = 1, npast - 1
    errovar(k,1) = ( (1.0/rea) * sum(aux_erro_var(k,:,1)) )**0.5
    errovar(k,2) = ( (1.0/rea) * sum(aux_erro_var(k,:,2)) )**0.5
    errovar(k,3) = ( (1.0/rea) * sum(aux_erro_var(k,:,3)) )**0.5
    errovar(k,4) = ( (1.0/rea) * sum(aux_erro_var(k,:,4)) )**0.5
    errovar(k,5) = ( (1.0/rea) * sum(aux_erro_var(k,:,5)) )**0.5
    errovar(k,6) = ( (1.0/rea) * sum(aux_erro_var(k,:,6)) )**0.5
  end do

  do j = 1, rea
    close(uvel(j))
  end do

  open (newunit=i, file='variance.plt')
  write(i,'(1X,A)') 'Variables="V11","V12","V13","V22","V23","V33","DV11","DV12","DV13","DV22","DV23","DV33","T"'

  ! the 13 numbers of a record on one line
  do k = 1, npast - 1
    write(i,'(13(E11.4e2,3x))') var(k,1), var(k,2), var(k,3), &
                 var(k,4), var(k,5), var(k,6), &
                 errovar(k,1), errovar(k,2), errovar(k,3), errovar(k,4), errovar(k,5), errovar(k,6), k*dt*n2
  end do

  close(i)
  write(*,*) 'Statistical analysis over the variance - OK'

  !********************************* SELF-CORRELATION FUNCTION *******************************!

  do i = 1, rea
    write(rea_char, '(I3)') i
    open (newunit=uvel(i), file='velocity'//rea_char//'.plt', STATUS='OLD')
  end do

  do j = 1, rea
    read (uvel(j), '(A)') linha1
    do k = 1, npast - 1
      read(uvel(j), '(A)') linha2

      do i = 1, N
        read(uvel(j), *) U(j,i,1), U(j,i,2), U(j,i,3)

        if (mistura) then
          if (i .le. (N*percentual)) then
            flut(i,k,j,1) = U(j,i,1) - velmedia(k,j,1)
            flut(i,k,j,2) = U(j,i,2) - velmedia(k,j,2)
            flut(i,k,j,3) = U(j,i,3) - velmedia(k,j,3)
          else
            flut(i,k,j,1) = 0.0
            flut(i,k,j,2) = 0.0
            flut(i,k,j,3) = 0.0
          end if
        else
          flut(i,k,j,1) = U(j,i,1) - velmedia(k,j,1)
          flut(i,k,j,2) = U(j,i,2) - velmedia(k,j,2)
          flut(i,k,j,3) = U(j,i,3) - velmedia(k,j,3)
        end if
      end do
    end do
  end do

  do j = 1, rea
    close(uvel(j))
  end do

  ! For each lag i-1, the normalized correlation is averaged over the
  ! npast-i initial times of each realization; R is the ensemble mean over
  ! the realizations and DR the standard deviation among them.
  funcaor = 0.0
  errocor = 0.0
  do i = 1, npast - 1
    nt0 = npast - i
    do j = 1, rea
      do k = 1, nt0
        auxcor(j,k,1) = sum( flut(:,k,j,1) * flut(:,k+i-1,j,1) ) / sum( flut(:,k,j,1)**2.0 )
        auxcor(j,k,2) = sum( flut(:,k,j,2) * flut(:,k+i-1,j,2) ) / sum( flut(:,k,j,2)**2.0 )
        auxcor(j,k,3) = sum( flut(:,k,j,3) * flut(:,k+i-1,j,3) ) / sum( flut(:,k,j,3)**2.0 )
      end do
      auxiliarcor(j,1) = sum( auxcor(j,1:nt0,1) ) / nt0
      auxiliarcor(j,2) = sum( auxcor(j,1:nt0,2) ) / nt0
      auxiliarcor(j,3) = sum( auxcor(j,1:nt0,3) ) / nt0
    end do

    funcaor(i,1) = sum( auxiliarcor(:,1) ) / rea
    funcaor(i,2) = sum( auxiliarcor(:,2) ) / rea
    funcaor(i,3) = sum( auxiliarcor(:,3) ) / rea

    errocor(i,1) = ( sum( (auxiliarcor(:,1) - funcaor(i,1))**2.0 ) / rea )**0.5
    errocor(i,2) = ( sum( (auxiliarcor(:,2) - funcaor(i,2))**2.0 ) / rea )**0.5
    errocor(i,3) = ( sum( (auxiliarcor(:,3) - funcaor(i,3))**2.0 ) / rea )**0.5
  end do

  open (newunit=i, file='self_correlation.plt')
  write(i,'(1X,A)') 'Variables="R1","R2","R3","DR1","DR2","DR3","T"'

  ! funcaor(k) is the correlation at the delay (k-1) records
  do k = 1, npast - 1
    write(i,510) funcaor(k,1), funcaor(k,2), funcaor(k,3), errocor(k,1), errocor(k,2), errocor(k,3), (k-1)*dt*n2
  end do

  close(i)
  write(*,*) 'Statistical analysis over the self-correlation function- OK'

  !********************************* SYSTEM CORRELATION TIME **********************************!

  dif(1,1) = 0.0
  dif(1,2) = 0.0
  dif(1,3) = 0.0

  do k = 2, npast - 1
    dif(k,1) = dif(k-1,1) + ( (funcaor(k,1) + funcaor(k-1,1)) * (n2*dt) / 2.0 )
    dif(k,2) = dif(k-1,2) + ( (funcaor(k,2) + funcaor(k-1,2)) * (n2*dt) / 2.0 )
    dif(k,3) = dif(k-1,3) + ( (funcaor(k,3) + funcaor(k-1,3)) * (n2*dt) / 2.0 )
  end do

  open (newunit=i, file='correlation_time.plt')
  write(i,'(1X,A)') 'Variables="T1","T2","T3","T"'

  do k = 1, npast - 1
    write(i,510) dif(k,1), dif(k,2), dif(k,3), (k-1)*dt*n2
  end do

  close(i)
  write(*,*) 'Statistical analysis over the calculation time - OK'

  !*******************************************************************************************!

  write(*,*) 'Generation of output files - OK'
  
  ! --- Média final usando apenas as linhas preenchidas (1:npast-1) ---
  if (npast > 1) then
    UMEDIAFINAL = sum( vmedia(1:npast-1, 3) ) / real(npast - 1)
    DESVFINAL   = sum( errovmedia(1:npast-1, 3) ) / real(npast - 1)
  else
    UMEDIAFINAL = 0.0
    DESVFINAL   = 0.0
  end if
  write(*,*) 'Final average velocity =', UMEDIAFINAL, '+/-', DESVFINAL

  ! Autocorrelation of the nematic order tensor and collective relaxation time
  if (grafmag) then
    call nematic_autocorrelation
  end if


  ! Deallocating variables 
  write(*,*) ''
  write(*,*) 'Deallocating the variables used in the statistics module...'
  write(*,*) ''

  deallocate(U)
  write(*,*) 'Deallocating matrix 1 - OK'
  deallocate(V)
  write(*,*) 'Deallocating matrix 2 - OK'
  deallocate(flut)
  write(*,*) 'Deallocating matrix 3 - OK'
  deallocate(velmedia)
  write(*,*) 'Deallocating matrix 4 - OK'
  deallocate(vmedia)
  write(*,*) 'Deallocating matrix 5 - OK'
  deallocate(errovmedia)
  write(*,*) 'Deallocating matrix 6 - OK'
  deallocate(auxcor)
  write(*,*) 'Deallocating matrix 7 - OK'
  deallocate(funcaor)
  write(*,*) 'Deallocating matrix 8 - OK'
  deallocate(dif)
  write(*,*) 'Deallocating matrix 9 - OK'
  deallocate(aux_erro_vel)
  write(*,*) 'Deallocating matrix 10- OK'
  deallocate(aux_erro_var)
  write(*,*) 'Deallocating matrix 11- OK'
  deallocate(variancia)
  write(*,*) 'Deallocating matrix 12- OK'
  deallocate(var)
  write(*,*) 'Deallocating matrix 13- OK'
  deallocate(errovar)
  write(*,*) 'Deallocating matrix 14- OK'

end subroutine statistics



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
  real(8), parameter :: frac_stat = 0.30d0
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
