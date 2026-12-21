!*************************************************!
!                      SIMMSUS                    !
! MODULE: setup_module                            !
!*************************************************!
! allocation, particle sizes, box, initial positions and dipoles
! (routines moved unchanged from subroutines.f90)
!*************************************************!

module setup_module
use variables
use iso_fortran_env, only: error_unit
use brownian_module
implicit none
contains

!*************************************************!
! 		     SIMMSUS			                          ! 
!SUBROUTINE: allocatevariables			              !					         
!Last update: 16/07/2023			                    !
!*************************************************!

subroutine allocatevariables
  use iso_fortran_env, only: error_unit
  implicit none
  integer :: istat

  if (bifshear) then
    if (allocated(gpvetor)) deallocate(gpvetor, stat=istat)
    allocate(gpvetor(npast), stat=istat); if (istat/=0) goto 900
  end if

  if (allocated(X)) deallocate(X, stat=istat)
  allocate(X(rea,N,3), stat=istat); if (istat/=0) goto 900

  if (allocated(U)) deallocate(U, stat=istat)
  allocate(U(rea,N,3), stat=istat); if (istat/=0) goto 900

  if (allocated(UR)) deallocate(UR, stat=istat)
  allocate(UR(rea,N,3), stat=istat); if (istat/=0) goto 900
  UR = 0.0

  if (allocated(SD)) deallocate(SD, stat=istat)
  allocate(SD(rea,N,3), stat=istat); if (istat/=0) goto 900
  SD = 0.0d0

  if (allocated(W)) deallocate(W, stat=istat)
  allocate(W(rea,N,3), stat=istat); if (istat/=0) goto 900

  if (allocated(FORCAS)) deallocate(FORCAS, stat=istat)
  allocate(FORCAS(N_FORCE_SLOTS,rea,N,3), stat=istat); if (istat/=0) goto 900

  if (allocated(TORQUES)) deallocate(TORQUES, stat=istat)
  allocate(TORQUES(N_TORQUE_SLOTS,rea,N,3), stat=istat); if (istat/=0) goto 900

  if (allocated(FT)) deallocate(FT, stat=istat)
  allocate(FT(rea,N,3), stat=istat); if (istat/=0) goto 900

  if (allocated(Tt)) deallocate(Tt, stat=istat)
  allocate(Tt(rea,N,3), stat=istat); if (istat/=0) goto 900

  if (allocated(Di)) deallocate(Di, stat=istat)
  allocate(Di(rea,N,3), stat=istat); if (istat/=0) goto 900

  if (allocated(aux1)) deallocate(aux1, stat=istat)
  allocate(aux1(rea,N), stat=istat); if (istat/=0) goto 900

  if (allocated(aux2)) deallocate(aux2, stat=istat)
  allocate(aux2(rea,N), stat=istat); if (istat/=0) goto 900

  if (allocated(aux3)) deallocate(aux3, stat=istat)
  allocate(aux3(rea,N), stat=istat); if (istat/=0) goto 900

  if (allocated(aux4)) deallocate(aux4, stat=istat)
  allocate(aux4(rea,N), stat=istat); if (istat/=0) goto 900

  if (allocated(nr)) deallocate(nr, stat=istat)
  allocate(nr(nnr), stat=istat); if (istat/=0) goto 900


  if (leito) then
    if (allocated(usistema)) deallocate(usistema, stat=istat)
    allocate(usistema(rea,3), stat=istat); if (istat/=0) goto 900
  end if

  if (grafmag) then
    if (allocated(magtempo)) deallocate(magtempo, stat=istat)
    allocate(magtempo(3,npast), stat=istat); if (istat/=0) goto 900

    if (allocated(flutmag)) deallocate(flutmag, stat=istat)
    allocate(flutmag(N,rea), stat=istat); if (istat/=0) goto 900

    if (allocated(Qrea)) deallocate(Qrea, stat=istat)
    allocate(Qrea(rea,6), stat=istat); if (istat/=0) goto 900
  end if

  if (allocated(tempototal)) deallocate(tempototal, stat=istat)
  allocate(tempototal(npast), stat=istat); if (istat/=0) goto 900

  if (agregado_inicial) then
    if (allocated(centro_massa)) deallocate(centro_massa, stat=istat)
    allocate(centro_massa(rea,3), stat=istat); if (istat/=0) goto 900
  end if

  if (allocated(DIAM)) deallocate(DIAM, stat=istat)
  allocate(DIAM(rea,N), stat=istat); if (istat/=0) goto 900

  if (allocated(beta)) deallocate(beta, stat=istat)
  allocate(beta(rea,N), stat=istat); if (istat/=0) goto 900

  if (allocated(diarand)) deallocate(diarand, stat=istat)
  allocate(diarand(rea*N), stat=istat); if (istat/=0) goto 900

  if (allocated(campo)) deallocate(campo, stat=istat)
  allocate(campo(npast), stat=istat); if (istat/=0) goto 900

  if (allocated(y)) deallocate(y, stat=istat)
  allocate(y(npast), stat=istat); if (istat/=0) goto 900


  ! allocate does not initialize memory: every array starts from zero.
  ! Without this, W (used by resomega through its previous value) and the
  ! torque slots never written in a given run start with garbage.
  if (bifshear) gpvetor = 0.0
  X = 0.0;  U = 0.0;  W = 0.0
  FORCAS = 0.0;  TORQUES = 0.0
  FT = 0.0;  Tt = 0.0;  Di = 0.0
  aux1 = 0.0;  aux2 = 0.0;  aux3 = 0.0;  aux4 = 0.0
  nr = 0.0
  if (leito) usistema = 0.0
  if (grafmag) then
    magtempo = 0.0;  flutmag = 0.0;  Qrea = 0.0
  end if
  tempototal = 0.0
  if (agregado_inicial) centro_massa = 0.0
  DIAM = 0.0;  beta = 0.0;  diarand = 0.0
  campo = 0.0;  y = 0.0

  return

900 continue
  write(error_unit,*) 'Allocation has failed in subroutine allocatevariables(). Check your dimensions/entry.'
  stop 2
end subroutine allocatevariables

!*************************************************!
! 		     SIMMSUS			                          ! 
!SUBROUTINE: particle_distribution		            !					         
!Last update: 16/07/2023			                    !
!*************************************************!

subroutine particle_distribution
implicit none
integer i, j

if(polidispersidade)then

call randomica(1.5,2.5,diarand,(N*rea),8)

do j=1,rea
do i=1,N
DIAM(j,i)=diarand((j-1)*N + i)
end do
end do

else

do j=1,rea
do i=1,N
DIAM(j,i)=2.0
end do
end do

end if

do j=1,rea
do i=1,n
beta(j,i) = DIAM(j,i)/DIAM(j,1)
end do
end do

end subroutine particle_distribution

!*************************************************!
! 		     SIMMSUS			                          ! 
!SUBROUTINE: box_size				                      !					         
!Last update: 16/07/2023			                    !
!*************************************************!

subroutine box_size
implicit none
real :: razao2

if(agregado_inicial) then

ragreg=(N/phi)**(1.0/3.0)
l=100.0*ragreg
h=l

else
 l=((N/(razao*phi))*(4.0*3.1416)/(3.0))**(1.0/3.0)
 razao2=razao
 h=razao2*l
end if

end subroutine box_size

!*************************************************!
! 		     SIMMSUS			  ! 
!SUBROUTINE: dipole_distribution		  !					         
!Last update: 16/07/2023			  !
!*************************************************!

!*************************************************!
! Subroutine responsible for creating an initial  !
! distribution of the dipole moments of all parti-!
! cles in all realizations			  !
!*************************************************!

subroutine dipole_distribution(a,b,c)
  implicit none
  ! arguments
  integer b, c             ! b = number of realizations, c = number of particles
  real    a(b,c,3)         ! Dipoles

  ! variáveis locais
  real    d, e
  integer f
  integer i, j

  ! If dipoles are distributed in an ordered way
  if (dipolo_ordenado) then

    do j = 1, rea
      do i = 1, N
        a(j,i,1) = 0.0
        a(j,i,2) = 1.0
        a(j,i,3) = 0.0
      end do
    end do

  else
    ! For a random dipole distribution
    e = percentual*c
    f = e

    call randomica(-1.0, 1.0, nr, (3*N*rea), 3)

    ! If we are mixing magnetic particles with non magnetic ones...
    if (mistura) then
      !$OMP PARALLEL DO
      do j = 1, b
        do i = 1, f
          a(j,i,1) = 0.0
          a(j,i,2) = 0.0
          a(j,i,3) = 0.0
        end do
      end do
      !$OMP END PARALLEL DO

      !$OMP PARALLEL DO
      do j = 1, b
        do i = f+1, c
          a(j,i,1) = nr((i*2+(i-2)+(c*3*(j-1))))
          a(j,i,2) = nr((i*2+(i-1)+(c*3*(j-1))))
          a(j,i,3) = nr((i*2+(i)+(c*3*(j-1))))
        end do
      end do
      !$OMP END PARALLEL DO

      ! Normalizing the vectors
      !$OMP PARALLEL DO
      do j = 1, b
        do i = 1, f
          a(j,i,1) = 0.0
          a(j,i,2) = 0.0
          a(j,i,3) = 0.0
        end do
      end do
      !$OMP END PARALLEL DO

      !$OMP PARALLEL DO private(d)
      do j = 1, b
        do i = f+1, N
          d = ((a(j,i,1)**2.0) + (a(j,i,2)**2.0) + (a(j,i,3)**2.0))**0.5
          a(j,i,1) = a(j,i,1)/d
          a(j,i,2) = a(j,i,2)/d
          a(j,i,3) = a(j,i,3)/d
        end do
      end do
      !$OMP END PARALLEL DO

      Di = a

    else
      ! If all the particles are magnetic particles, then...
      !$OMP PARALLEL DO
      do j = 1, b
        do i = 1, c
          a(j,i,1) = nr((i*2+(i-2)+(c*3*(j-1))))
          a(j,i,2) = nr((i*2+(i-1)+(c*3*(j-1))))
          a(j,i,3) = nr((i*2+(i)+(c*3*(j-1))))
        end do
      end do
      !$OMP END PARALLEL DO

      ! Normalizing the vectors
      !$OMP PARALLEL DO private(d)
      do j = 1, rea
        do i = 1, N
          d = ((a(j,i,1)**2.0) + (a(j,i,2)**2.0) + (a(j,i,3)**2.0))**0.5
          a(j,i,1) = a(j,i,1)/d
          a(j,i,2) = a(j,i,2)/d
          a(j,i,3) = a(j,i,3)/d
        end do
      end do
      !$OMP END PARALLEL DO

      Di = a
    end if
  end if

end subroutine dipole_distribution


!*************************************************!
! 		     SIMMSUS			  ! 
!SUBROUTINE: initial_condition			  !					         
!Last update: 16/07/2023			  !
!*************************************************!

!*************************************************!
! Subroutine responsible for creating the initial !
! particle distribution for all simultaneous 	  !
! numerical experiments.			  !
!						  !
! Several possible initial configurations are im- !
! plemented here. These include:		  !
!						  !
! 1 - An initial random distribution		  !
! 2 - An ordered NxNxN array of particles 	  !
! 3 - An initial spherical aggregate		  !
!*************************************************!

subroutine initial_condition
  implicit none
  
  ! local variables
  real    :: xcentro, ycentro, zcentro, xmin, xmax, ymin, ymax, zmin, zmax
  integer :: i, j, k

  ! If you have to continue a previous simulation, then get into this "if clause"
  if (continua) then

    open(u_test, file='particula_teste.plt', STATUS='OLD')

509 FORMAT(F30.4,F30.4,F30.4)
666 FORMAT(F30.4,F30.4,F30.4,F30.4,F30.4,F30.4,F30.4)

    do i = 1, rea
      write(rea_char, '(I3)') i
      open (u_vel(i), file='velocidade'//rea_char//'.plt', STATUS='OLD')
    end do

    do j = 1, rea
      read (u_vel(j),'(A)') linha1
      do k = 1, (iter/n2)
        read(u_vel(j),'(A)') linha2
        do i = 1, N
          read(u_vel(j),509) U(j,i,1), U(j,i,2), U(j,i,3)
        end do
      end do
    end do

    do i = 1, rea
      write(rea_char, '(I3)') i
      open (u_pos(i), file='posicao'//rea_char//'.plt', STATUS='OLD')
    end do

    do j = 1, rea
      read (u_pos(j),'(A)') linha1
      do k = 1, (iter/n2)
        read(u_pos(j),'(A)') linha2
        do i = 1, N
          read(u_pos(j),666) X(j,i,1), X(j,i,2), X(j,i,3), Di(j,i,1), Di(j,i,2), Di(j,i,3), DIAM(j,i)
        end do
      end do
    end do

  else

    if (agregado_inicial) then

      open(666, file='vel_tempo.plt')
      write(666,'(1X,A)') 'Variables="t","Ux","Uy","Uz"'

      ragreg = (N/phi)**(1.0/3.0)
      l = 100.0*ragreg
      h = l

      call randomica(-1.0, 1.0, nr, (3*N*rea), 5)

      xcentro = l/2.0
      ycentro = l/2.0
      zcentro = h - 2.0*ragreg

      do j = 1, rea
        do i = 1, N
          xmin = l/2.0 - ragreg
          xmax = xmin + 2.0*ragreg

          X(j,i,1) = xcentro + (xmax-xmin)*0.5*nr((i*2+(i-2)+(N*3*(j-1))))

          ymin = ycentro - (ragreg**2.0 - (X(j,i,1)-xcentro)**2.0)**0.5
          ymax = ycentro + (ragreg**2.0 - (X(j,i,1)-xcentro)**2.0)**0.5

          X(j,i,2) = ycentro + (ymax-ymin)*0.5*nr((i*2+(i-1)+(N*3*(j-1))))

          zmin = zcentro - (ragreg**2.0 - (X(j,i,1)-xcentro)**2.0 - (X(j,i,2)-ycentro)**2.0)**0.5
          zmax = zcentro + (ragreg**2.0 - (X(j,i,1)-xcentro)**2.0 - (X(j,i,2)-ycentro)**2.0)**0.5

          X(j,i,3) = zcentro + (zmax-zmin)*0.5*nr((i*2+(i)+(N*3*(j-1))))
        end do
      end do

      write(*,*) 'Aggregate radius =', ragreg
      write(*,*) 'Box length =', l
      write(*,*) 'Box height =', h

      call randomica(-1.0, 1.0, nr, (3*N*rea), 6)
      
      do k = 1, rea	
      centro_massa(k,1) = sum(X(k,:,1))/N
      centro_massa(k,2) = sum(X(k,:,2))/N
      centro_massa(k,3) = sum(X(k,:,3))/N
      end do
      
    else

      if (ordenado) then
        call ordered_arrangement
      else
        call random_arrangement
      end if

      !$OMP PARALLEL DO
      do j = 1, rea
        do i = 1, N
          U(j,i,1) = 0.0
          U(j,i,2) = 0.0
          U(j,i,3) = -1.0
        end do
      end do
      !$OMP END PARALLEL DO
    end if

  end if

end subroutine initial_condition

!*************************************************!
!                      SIMMSUS                    !
! SUBROUTINE: ordered_arrangement                 !
!*************************************************!
! Simple cubic arrangement (stretched in z if the !
! box is elongated) of n1 x n1 x n1 sites. If N is!
! not a perfect cube, the smallest arrangement    !
! that holds N particles is used and the last     !
! sites stay empty.                               !
!*************************************************!

subroutine ordered_arrangement
  implicit none
  integer :: i, j, n1, site(3)

  n1 = nint(real(N)**(1.0/3.0))
  if (n1**3 < N) n1 = n1 + 1
  if (n1**3 /= N) write(*,'(1X,A,I0,A,I0,A)') 'WARNING: ordered arrangement with ', n1**3, &
    ' sites for ', N, ' particles (use a perfect cube)'

  do j = 1, rea
    do i = 1, N
      site = (/ mod(i-1, n1), mod((i-1)/n1, n1), (i-1)/n1**2 /)
      X(j,i,1) = (site(1) + 0.5)*l/n1
      X(j,i,2) = (site(2) + 0.5)*l/n1
      X(j,i,3) = (site(3) + 0.5)*h/n1
    end do
  end do
end subroutine ordered_arrangement

!*************************************************!
!                      SIMMSUS                    !
! SUBROUTINE: random_arrangement                  !
!*************************************************!
! Random arrangement without overlaps, considering!
! the periodic images:                            !
!  1. particles are placed one by one, at         !
!     positions drawn uniformly in the box until  !
!     there is no overlap with those already      !
!     placed;                                     !
!  2. N_SWEEPS sweeps of a hard-sphere Monte Carlo!
!     (small random displacements, rejected if    !
!     they cause an overlap) lead to the          !
!     equilibrium structure of hard spheres.      !
!                                                 !
! In very concentrated suspensions (phi > 0.35,   !
! approximately) there may be no room left. After !
! MAX_DRAWS draws the position with the largest   !
! gap is used, and the contact force separates the!
! particles in the first time steps.              !
!*************************************************!

subroutine random_arrangement
  implicit none
  integer, parameter :: MAX_DRAWS = 5000
  integer, parameter :: N_SWEEPS  = 100
  real, parameter    :: step = 0.5       ! largest displacement of a sweep
  real, parameter    :: gap_min = 0.01   ! smallest distance between surfaces
  integer :: i, j, k, m, tries, noverlap
  real    :: box(3), trial(3), best(3), gap, gap_best

  box = (/ l, l, h /)
  noverlap = 0

  ! Sequential on purpose: randomica has a single state
  do j = 1, rea
    do i = 1, N
      gap_best = -huge(1.0)
      do tries = 1, MAX_DRAWS
        call randomica(0.0, 1.0, trial, 3, 1)
        trial = trial*box
        gap = smallest_gap(i, j, i-1, trial, gap_best)
        if (gap > gap_best) then
          gap_best = gap
          best     = trial
        end if
        if (gap_best > gap_min) exit
      end do
      X(j,i,:) = best
      if (gap_best < 0.0) noverlap = noverlap + 1
    end do
  end do

  if (noverlap > 0) write(*,'(1X,A,I0,A,I0,A)') 'WARNING: ', noverlap, ' of ', N*rea, &
    ' particles overlap in the initial arrangement (concentrated suspension)'

  do k = 1, N_SWEEPS
    call randomica(-step, step, nr, 3*N*rea, 1)
    !$OMP PARALLEL DO private(i, m, trial, gap)
    do j = 1, rea
      do i = 1, N
        m     = 3*((j-1)*N + i-1)
        trial = modulo(X(j,i,:) + nr(m+1:m+3), box)
        gap   = smallest_gap(i, j, N, trial, gap_min)
        if (gap > gap_min) X(j,i,:) = trial
      end do
    end do
    !$OMP END PARALLEL DO
  end do

contains

  ! Smallest gap between particle i at position p and particles 1 to last of
  ! realization j (closest image). The search stops below gap_stop
  function smallest_gap(i, j, last, p, gap_stop) result(gap)
    integer, intent(in) :: i, j, last
    real, intent(in) :: p(3), gap_stop
    real    :: gap, d(3)
    integer :: q
    gap = huge(1.0)
    do q = 1, last
      if (q == i) cycle
      d   = p - X(j,q,:)
      d   = d - box*nint(d/box)
      gap = min(gap, sqrt(d(1)**2 + d(2)**2 + d(3)**2) - 0.5*(DIAM(j,i) + DIAM(j,q)))
      if (gap < gap_stop) exit
    end do
  end function smallest_gap
end subroutine random_arrangement

end module setup_module
