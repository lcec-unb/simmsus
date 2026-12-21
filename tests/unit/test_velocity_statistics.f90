!*************************************************!
! SIMMSUS - unit test: velocity statistics        !
!                                                 !
! 1. A velocity record keeps eight significant    !
!    digits: small velocities are not lost.       !
! 2. Records are equally spaced, every n2 steps,  !
!    and the outputs carry the right times: the   !
!    autocorrelation is 1 at the delay 0.         !
!                                                 !
! Synthetic velocity files are written, the       !
! subroutine statistics reads them, and its       !
! output files are checked.                       !
!*************************************************!
program test_velocity_statistics
  use variables
  use io_output_module
  use statistics_module
  implicit none
  logical :: ok
  real    :: values(3,2), back(3)
  integer :: i, k, unit_in, m, nrec
  character(len=80) :: line
  real(8), allocatable :: vel(:,:,:,:), table(:,:)

  ok = .true.

  ! 1. Precision of the records
  N = 2; rea = 1
  allocate(U(rea,N,3))
  values(:,1) = [1.2345678e-6, -3.0000001e-5, 12.345678]
  values(:,2) = [-9.8765432e-3, 4.4e-9, -0.5]
  do i = 1, N
    U(1,i,:) = values(:,i)
  end do
  call define_units
  open(u_vel(1), file='velocity_test.plt')
  k = 7
  call write_velocity_record(k)
  close(u_vel(1))

  open(newunit=unit_in, file='velocity_test.plt', status='old')
  read(unit_in,'(A)') line
  call check('header of the record', index(line, 'zone') > 0 .and. index(line, '"7"') > 0)
  do i = 1, N
    read(unit_in,*) back
    call check('eight significant digits', all(abs(back - values(:,i)) <= 1.0e-6*abs(values(:,i))))
  end do
  close(unit_in, status='delete')
  deallocate(U)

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

  if (ok) then
    write(*,*) 'test_velocity_statistics: PASS'
  else
    write(*,*) 'test_velocity_statistics: FAIL'
    stop 1
  end if

contains

  ! Velocity files velocity<j>.plt with the records vel(:,:,m,j) at the steps m*n2
  subroutine write_synthetic(v)
    real(8), intent(in) :: v(:,:,:,:)
    integer :: j, m, i, un
    character(len=3) :: c
    npast = (size(v,3) + 1)*n2
    do j = 1, size(v,4)
      write(c,'(I3)') j
      open(newunit=un, file='velocity'//c//'.plt')
      write(un,'(A)') ' Variables="U","V","W"'
      do m = 1, size(v,3)
        write(un,'(A,I0,A)') 'zone t="', m*n2, '"'
        do i = 1, size(v,2)
          write(un,'(3(1X,ES15.8E2))') v(:,i,m,j)
        end do
      end do
      close(un)
    end do
  end subroutine write_synthetic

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

  subroutine remove_outputs
    character(len=24), parameter :: f(4) = [character(len=24) :: 'average_velocity.plt', &
      'variance.plt', 'self_correlation.plt', 'correlation_time.plt']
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
