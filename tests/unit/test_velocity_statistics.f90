!*************************************************!
! SIMMSUS - unit test: velocity statistics        !
!                                                 !
! 1. A velocity record keeps eight significant    !
!    digits: small velocities are not lost.       !
! 2. Records are equally spaced, every n2 steps,  !
!    and the outputs carry the right times: the   !
!    autocorrelation is 1 at the delay 0.         !
! 3. The final values use only the stationary     !
!    window, and the errors are standard errors   !
!    over the realizations.                       !
! 4. For velocities with exponential memory       !
!    (Ornstein-Uhlenbeck), the autocorrelation,   !
!    the correlation time and the dispersion      !
!    V T are recovered within their errors, and   !
!    the dispersion from the displacements        !
!    agrees with V T.                             !
! 5. Brownian particles without interactions that !
!    settle, moved by the main routine: the       !
!    recorded velocity has no Brownian part (it   !
!    is the Stokes velocity, without              !
!    fluctuations), and the particles disperse    !
!    with D = (1 - 1/N)/Pe*.                      !
! 6. In a mixture, the statistics refer to the     !
!    non-magnetic particles, measured from their  !
!    own mean.                                    !
! 7. Without fluctuations, or without particles to !
!    analyse, no NaN is written.                  !
!                                                 !
! Synthetic velocity files are written, the       !
! subroutine statistics reads them, and its       !
! output files are checked.                       !
!*************************************************!
program test_velocity_statistics
  use variables
  use io_output_module
  use statistics_module
  use main_module
  use diagnostics, only: density_mode
  implicit none
  logical :: ok
  real    :: values(3,2), back(3)
  integer :: i, k, unit_in, m, nrec, j
  character(len=80) :: line
  real(8), allocatable :: vel(:,:,:,:), table(:,:)
  real(8) :: cj(3), d, se, row(6), vrow(6), tau_c, phi1, sig, vexp, rmax
  integer :: m0, c
  logical :: ex
  integer(8) :: state

  ok = .true.

  ! 1. Precision of the records
  N = 2; rea = 1
  allocate(UR(rea,N,3), SD(rea,N,3))
  SD = 0.0d0
  values(:,1) = [1.2345678e-6, -3.0000001e-5, 12.345678]
  values(:,2) = [-9.8765432e-3, 4.4e-9, -0.5]
  do i = 1, N
    UR(1,i,:) = values(:,i)
  end do
  call define_units
  open(u_vel(1), file='velocity_test.plt')
  open(u_disp(1), file='displacement_test.plt')
  k = 7
  call write_velocity_record(k)
  close(u_vel(1)); close(u_disp(1), status='delete')

  open(newunit=unit_in, file='velocity_test.plt', status='old')
  read(unit_in,'(A)') line
  call check('header of the record', index(line, 'zone') > 0 .and. index(line, '"7"') > 0)
  do i = 1, N
    read(unit_in,*) back
    call check('eight significant digits', all(abs(back - values(:,i)) <= 1.0e-6*abs(values(:,i))))
  end do
  close(unit_in, status='delete')
  deallocate(UR, SD)

  ! 2. Times of the records and of the outputs
  N = 4; rea = 2; n2 = 5; dt = 0.01; nrec = 20
  allocate(vel(3,N,nrec,rea))
  call random_number(vel)
  vel = vel - 0.5d0
  call write_synthetic(vel)
  call statistics
  call read_table('average_velocity.plt', table)
  call check('one line per record', size(table,1) == nrec)
  call check('time of the first record', abs(table(1,8) - n2*dt) < 1.0d-6)
  call check('time of the last record', abs(table(nrec,8) - nrec*n2*dt) < 1.0d-6)
  call read_table('variance.plt', table)
  call check('variance from the first record', size(table,1) == nrec .and. abs(table(1,13) - n2*dt) < 1.0d-6)
  call read_table('self_correlation.plt', table)
  call check('autocorrelation starts at the delay 0', abs(table(1,7)) < 1.0d-12)
  call check('autocorrelation 1 at the delay 0', all(abs(table(1,1:3) - 1.0d0) < 1.0d-6))
  call check('delays one record apart', abs(table(2,7) - n2*dt) < 1.0d-6)
  call read_table('correlation_time.plt', table)
  m = size(table,1)
  call check('correlation time starts at 0', abs(table(1,4)) < 1.0d-12 .and. all(table(1,1:3) == 0.0d0))
  call check('no lines left at zero at the end', all(table(m,1:3) /= 0.0d0))
  deallocate(vel)
  call remove_outputs

  ! 3. Stationary window and standard errors. Realization j moves with the
  !    velocity cj(j) along z after a transient at 100; the particles deviate
  !    from it by +-d, the same at every record
  N = 4; rea = 3; n2 = 1; dt = 0.1; nrec = 40
  cj = [1.0d0, 2.0d0, 4.0d0]; d = 0.5d0
  m0 = nrec - nint(0.3d0*nrec) + 1
  allocate(vel(3,N,nrec,rea))
  do j = 1, rea
    do m = 1, nrec
      vel(1,:,m,j) = d*[1, 1, -1, -1]
      vel(2,:,m,j) = d*[1, -1, -1, 1]
      vel(3,:,m,j) = d*[1, -1, 1, -1] + merge(cj(j), 100.0d0, m >= m0)
    end do
  end do
  call write_synthetic(vel)
  call statistics
  se = sqrt(sum((cj - sum(cj)/3)**2)/2.0d0/3.0d0)
  call summary_value('mean_velocity', row)
  call check('mean velocity over the window only', abs(row(5) - sum(cj)/3) < 1.0d-7 .and. abs(row(1)) < 1.0d-12)
  call check('standard error over the realizations', abs(row(6) - se) < 1.0d-7)
  call summary_value('variance', row)
  call check('variances over the window', all(abs(row([1,3,5]) - d**2) < 1.0d-7))
  call read_table('average_velocity.plt', table)
  call check('standard error at every record', abs(table(nrec,7) - se) < 1.0d-7)
  call check('transient kept in the time series', abs(table(1,3) - 100.0d0) < 1.0d-6)
  deallocate(vel)
  call remove_outputs

  ! 4. Ornstein-Uhlenbeck velocities: x(m+1) = phi x(m) + sqrt(1-phi^2) sig xi,
  !    correlation time tau_c = 5 records
  N = 20; rea = 4; n2 = 1; dt = 0.2; nrec = 1500
  tau_c = 5.0d0*dt; phi1 = exp(-1.0d0/5.0d0); sig = 0.3d0
  state = 12345_8
  allocate(vel(3,N,nrec,rea))
  do j = 1, rea
    do i = 1, N
      do c = 1, 3
        vel(c,i,1,j) = sig*gauss()
        do m = 2, nrec
          vel(c,i,m,j) = phi1*vel(c,i,m-1,j) + sqrt(1.0d0 - phi1**2)*sig*gauss()
        end do
      end do
    end do
  end do
  call write_synthetic(vel)
  call statistics
  vexp = sig**2*(1.0d0 - 1.0d0/N)
  call read_table('self_correlation.plt', table)
  rmax = 0.0d0
  do m = 1, 16
    rmax = max(rmax, maxval(abs(table(m,1:3) - phi1**(m-1))))
  end do
  write(*,'(3X,A,ES10.2)') 'max |R - exp(-t/tau_c)| up to 3 tau_c =', rmax
  call check('exponential autocorrelation', rmax < 0.05d0)
  call summary_value('variance', row)
  call check('variance sig^2 (1 - 1/N)', all(abs(row([1,3,5]) - vexp) < 4.0d0*row([2,4,6])))
  call summary_value('correlation_time', row)
  write(*,'(3X,A,3F8.4,A,F8.4)') 'correlation times', row([1,3,5]), '   expected', tau_c
  call check('correlation time', all(abs(row([1,3,5]) - tau_c) < 4.0d0*row([2,4,6]) + 0.02d0*tau_c))
  call check('errors of the correlation time', all(row([2,4,6]) > 0.0d0 .and. row([2,4,6]) < 0.2d0*tau_c))
  call summary_value('dispersion_taylor', row)
  call check('dispersion V T', all(abs(row([1,3,5]) - vexp*tau_c) < 4.0d0*row([2,4,6]) + 0.02d0*vexp*tau_c))
  d = row(1)
  call summary_value('dispersion', row)
  write(*,'(3X,A,3F8.4,A,F8.4)') 'dispersion (MSD)', row([1,3,5]), '   V tau_c', vexp*tau_c
  call check('dispersion from the displacements', all(abs(row([1,3,5]) - vexp*tau_c) < 4.0d0*row([2,4,6]) + 0.02d0*vexp*tau_c))
  deallocate(vel)
  call remove_outputs

  ! 6. Mixture: the first int(percentual*N) particles move with cj(j) +- d,
  !    the others with 10 + 3 d (+-). Only the first group is analysed
  N = 6; rea = 3; n2 = 1; dt = 0.1; nrec = 20
  mistura = .true.; percentual = 0.7          ! int(4.2) = 4 particles
  allocate(vel(3,N,nrec,rea))
  do j = 1, rea
    do m = 1, nrec
      do c = 1, 3
        vel(c,1:4,m,j) = cj(j) + d*[1, -1, 1, -1]
        vel(c,5:6,m,j) = 10.0d0 + 3.0d0*d*[1, -1]
      end do
    end do
  end do
  call write_synthetic(vel)
  call statistics
  call summary_value('mean_velocity', row)
  call check('mixture: mean velocity of the group', all(abs(row([1,3,5]) - sum(cj)/3) < 1.0d-7))
  call summary_value('variance', row)
  call check('mixture: fluctuations from the mean of the group', all(abs(row([1,3,5]) - d**2) < 1.0d-7))
  mistura = .false.; percentual = 0.0
  deallocate(vel)
  call remove_outputs

  ! 7. All the particles with the same velocity: no fluctuations
  N = 4; rea = 3; n2 = 1; dt = 0.1; nrec = 20
  allocate(vel(3,N,nrec,rea))
  vel = 0.25d0
  call write_synthetic(vel)
  call statistics
  call check('no NaN without fluctuations', no_nan('self_correlation.plt') .and. &
             no_nan('correlation_time.plt') .and. no_nan('variance.plt') .and. &
             no_nan('dispersion.plt') .and. no_nan('velocity_statistics.dat'))
  call summary_value('correlation_time', row)
  call check('correlation time 0 without fluctuations', all(row == 0.0d0))
  call remove_outputs
  mistura = .true.; percentual = 0.1           ! int(0.4) = 0 particles
  call write_synthetic(vel)
  call statistics
  inquire(file='average_velocity.plt', exist=ex)
  call check('mixture without non-magnetic particles: skipped', .not. ex)
  mistura = .false.; percentual = 0.0
  deallocate(vel)
  call remove_outputs

  ! 10. Lowest Fourier mode of the number density: 0 for a lattice, mean 1
  ! for independent positions
  allocate(vel(1,64,1,1))
  vel(1,:,1,1) = [((dble(i) + 0.3d0)*2.5d0, i = 0, 63)]
  call check('density mode of a lattice', density_mode(real(vel(1,:,1,1)), 160.0) < 1.0d-6)
  state = 12345_8
  d = 0.0d0
  do m = 1, 2000
    do i = 1, 64
      vel(1,i,1,1) = 160.0d0*uniform()
    end do
    d = d + density_mode(real(vel(1,:,1,1)), 160.0)/2000.0d0
  end do
  write(*,'(3X,A,F8.4)') 'density mode of random positions', d
  call check('density mode of random positions', abs(d - 1.0d0) < 0.07d0)
  deallocate(vel)

  ! 8. Fewer than 4 records (a static simulation): mean and variances only
  N = 4; rea = 3; n2 = 1; dt = 0.1; nrec = 2
  allocate(vel(3,N,nrec,rea))
  vel = 0.0d0
  do i = 1, N
    vel(1,i,:,:) = 0.5d0*(-1)**i
  end do
  vel(3,:,:,:) = -1.0d0
  call write_synthetic(vel)
  call statistics
  call summary_value('variance', row)
  call check('few records: variance', abs(row(1) - 0.25d0) < 1.0d-7 .and. all(abs(row(3:6)) < 1.0d-7))
  call summary_value('mean_velocity', row)
  call check('few records: mean velocity', abs(row(5) + 1.0d0) < 1.0d-7)
  call summary_value('correlation_time', row)
  inquire(file='self_correlation.plt', exist=ex)
  call check('few records: no correlation time', row(1) == huge(1.0d0) .and. .not. ex)
  deallocate(vel)
  call remove_outputs

  ! 5. Free Brownian particles that settle, in the main routine
  call free_brownian(row)
  call summary_value('mean_velocity', vrow)
  call check('recorded velocity: Stokes velocity', abs(vrow(5) + 1.0d0) < 1.0d-6 .and. &
             all(abs(vrow([1,2,3,4,6])) < 1.0d-6))
  call summary_value('variance', vrow)
  ! The Brownian velocity alone would give 2/(Pe* dt) = 2000; what is left
  ! comes from the repulsion between particles that approach each other
  write(*,'(3X,A,3ES10.2,A,ES10.2)') 'variances', vrow([1,3,5]), '   Brownian alone', 2.0/(Pe*dt)
  call check('no Brownian part in the variances', all(abs(vrow([1,3,5])) < 1.0d-3*2.0d0/(Pe*dt)))
  write(*,'(3X,A,3F8.4,A,F8.4)') 'Brownian dispersion', row([1,3,5]), '   expected', (1.0 - 1.0/N)/Pe
  call check('Brownian dispersion (1 - 1/N)/Pe*', &
             all(abs(row([1,3,5]) - (1.0d0 - 1.0d0/N)/Pe) < 4.0d0*row([2,4,6])))
  call check('errors of the Brownian dispersion', all(row([2,4,6]) < 0.15d0/Pe))
  ! Density fluctuations: one line per record. Their mean is checked above,
  ! with independent positions; here a mode keeps its memory for about
  ! l^2/(4 pi^2 D) = 66, longer than the run
  call read_table('density_fluctuation.plt', table)
  write(*,'(3X,A,3F8.4)') 'density fluctuations', (sum(table(:,c))/size(table,1), c = 2, 4)
  call check('density fluctuation file: one line per record', size(table,1) == npast/n2 .and. &
             size(table,2) == 7)
  call check('density fluctuations finite and positive', no_nan('density_fluctuation.plt') .and. &
             all(table(:,2:4) >= 0.0d0) .and. all(table(:,2:4) <= N))
  call remove_outputs

  ! 9. The same particles in a static simulation: the first step is recorded
  ! even when it is not a multiple of n2
  estatica = .true.
  call main
  call statistics
  call summary_value('mean_velocity', vrow)
  call check('static simulation: recorded velocity', abs(vrow(5) + 1.0d0) < 1.0d-6)
  estatica = .false.
  call remove_outputs

  if (ok) then
    write(*,*) 'test_velocity_statistics: PASS'
  else
    write(*,*) 'test_velocity_statistics: FAIL'
    stop 1
  end if

contains

  ! Velocity files velocity<j>.plt with the records vel(:,:,m,j) at the steps
  ! m*n2, and displacement files with their running sum times the interval
  subroutine write_synthetic(v)
    real(8), intent(in) :: v(:,:,:,:)
    integer :: j, m, i, un, ud
    character(len=3) :: c
    real(8) :: sd_(3,size(v,2))
    npast = (size(v,3) + 1)*n2
    do j = 1, size(v,4)
      write(c,'(I3)') j
      open(newunit=un, file='velocity'//c//'.plt')
      open(newunit=ud, file='displacement'//c//'.plt')
      write(un,'(A)') ' Variables="U","V","W"'
      write(ud,'(A)') ' Variables="SX","SY","SZ"'
      sd_ = 0.0d0
      do m = 1, size(v,3)
        write(un,'(A,I0,A)') 'zone t="', m*n2, '"'
        write(ud,'(A,I0,A)') 'zone t="', m*n2, '"'
        do i = 1, size(v,2)
          write(un,'(3(1X,ES15.8E2))') v(:,i,m,j)
          write(ud,'(3(1X,ES16.9E2))') sd_(:,i)
          sd_(:,i) = sd_(:,i) + v(:,i,m,j)*n2*dt
        end do
      end do
      close(un); close(ud)
    end do
  end subroutine write_synthetic

  ! Brownian particles that settle, without interactions, without
  ! hydrodynamic interactions and without inertia, moved by main;
  ! r: dispersion line
  subroutine free_brownian(r)
    real(8), intent(out) :: r(6)
    N = 32; rea = 16; phi = 1.0e-3; razao = 1
    torque = .false.; magpart = .false.; estatica = .false.
    gravidade = .true.; leito = .false.; browniano = .true.
    ligaih = .false.; continua = .false.; inertia = .false.
    tmagper = .false.; fmagper = .false.; periodicidade = .false.
    posicao = .false.; velocidade = .true.; gravadipolo = .false.; ovito = .true.
    ordenado = .false.; mistura = .false.; agregado_inicial = .false.
    dipolo_ordenado = .false.; polidispersidade = .false.; percentual = 0.0
    externo = .false.; grafmag = .false.; posicao_campo = 2
    oscilacampo = .false.; rotating = .false.; duffing = .false.
    beating = .false.; bifurcation = .false.; nfreq = 0
    freqcampo = 0.0; freqbeat = 0.0; bifmax = 0.0
    shear = .false.; oscillatory = .false.; bifshear = .false.
    shearrate = 0.0; freq = 0.0
    alpha2 = 0.0; alpha = 0.0; Pe = 1.0; St = 0.0
    dt = 1.0e-3; tempo = 6.0; n2 = 10; n3 = 10.0; iter = 1
    estatistica = .false.; fator = .false.; printphi = .false.
    parallel_mode = 'SERIAL'; rng_seed = 21
    call main
    call statistics
    call summary_value('dispersion', r)
  end subroutine free_brownian

  ! Numbers of a Tecplot output file, one row per line
  subroutine read_table(name, t)
    character(len=*), intent(in) :: name
    real(8), allocatable, intent(out) :: t(:,:)
    character(len=1000) :: l
    integer :: un, ios, rows, cols, r
    real(8) :: x(40)
    open(newunit=un, file=name, status='old')
    read(un,'(A)') l
    rows = 0
    do
      read(un,'(A)',iostat=ios) l
      if (ios /= 0) exit
      if (len_trim(l) > 0) rows = rows + 1
    end do
    cols = 0
    do
      read(l,*,iostat=ios) x(1:cols+1)
      if (ios /= 0) exit
      cols = cols + 1
      if (cols == 40) exit
    end do
    allocate(t(rows,cols))
    rewind(un)
    read(un,'(A)') l
    do r = 1, rows
      read(un,*) t(r,:)
    end do
    close(un)
  end subroutine read_table

  ! Normal random numbers (xorshift and Box-Muller), the same in every run
  real(8) function gauss()
    real(8) :: u1, u2
    u1 = uniform(); u2 = uniform()
    gauss = sqrt(-2.0d0*log(u1))*cos(2.0d0*acos(-1.0d0)*u2)
  end function gauss

  real(8) function uniform()
    state = ieor(state, ishft(state, 13))
    state = ieor(state, ishft(state, -7))
    state = ieor(state, ishft(state, 17))
    uniform = (dble(ishft(state, -11)) + 0.5d0)/2.0d0**53
  end function uniform

  ! True if no number of the file is NaN
  logical function no_nan(name)
    character(len=*), intent(in) :: name
    character(len=1000) :: l
    integer :: un, ios
    no_nan = .true.
    open(newunit=un, file=name, status='old')
    do
      read(un,'(A)',iostat=ios) l
      if (ios /= 0) exit
      if (index(l, 'NaN') > 0 .or. index(l, 'nan') > 0) no_nan = .false.
    end do
    close(un)
  end function no_nan

  ! The six numbers of a line of velocity_statistics.dat
  subroutine summary_value(name, r)
    character(len=*), intent(in) :: name
    real(8), intent(out) :: r(6)
    character(len=300) :: l
    character(len=40) :: w
    integer :: un, ios
    r = huge(1.0d0)
    open(newunit=un, file='velocity_statistics.dat', status='old')
    do
      read(un,'(A)',iostat=ios) l
      if (ios /= 0) exit
      if (l(1:1) == '#') cycle
      read(l,*) w
      if (trim(w) == name) read(l,*) w, r
    end do
    close(un)
  end subroutine summary_value

  subroutine remove_outputs
    character(len=24), parameter :: f(6) = [character(len=24) :: 'average_velocity.plt', &
      'variance.plt', 'self_correlation.plt', 'correlation_time.plt', 'velocity_statistics.dat', &
      'dispersion.plt']
    integer :: q, un, j
    character(len=3) :: c
    logical :: ex
    do q = 1, size(f)
      inquire(file=trim(f(q)), exist=ex)
      if (ex) then
        open(newunit=un, file=trim(f(q))); close(un, status='delete')
      end if
    end do
    do j = 1, rea
      write(c,'(I3)') j
      open(newunit=un, file='velocity'//c//'.plt'); close(un, status='delete')
      open(newunit=un, file='displacement'//c//'.plt'); close(un, status='delete')
    end do
  end subroutine remove_outputs

  subroutine check(name, cond)
    character(len=*), intent(in) :: name
    logical, intent(in) :: cond
    if (cond) then
      write(*,'(A,A)') '  ok    ', name
    else
      write(*,'(A,A)') '  FAIL  ', name
      ok = .false.
    end if
  end subroutine check

end program test_velocity_statistics
