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

  if (allocated(trap)) deallocate(trap, stat=istat)
  allocate(trap(npast), stat=istat); if (istat/=0) goto 900

  if (allocated(X)) deallocate(X, stat=istat)
  allocate(X(rea,N,3), stat=istat); if (istat/=0) goto 900

  if (allocated(U)) deallocate(U, stat=istat)
  allocate(U(rea,N,3), stat=istat); if (istat/=0) goto 900

  if (allocated(W)) deallocate(W, stat=istat)
  allocate(W(rea,N,3), stat=istat); if (istat/=0) goto 900

  if (allocated(FORCAS)) deallocate(FORCAS, stat=istat)
  allocate(FORCAS(6,rea,N,3), stat=istat); if (istat/=0) goto 900

  if (allocated(TORQUES)) deallocate(TORQUES, stat=istat)
  allocate(TORQUES(3,rea,N,3), stat=istat); if (istat/=0) goto 900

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

  if (allocated(XI)) deallocate(XI, stat=istat)
  allocate(XI(nb,rea,N,3), stat=istat); if (istat/=0) goto 900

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

  if (allocated(S_rea)) deallocate(S_rea, stat=istat)
  allocate(S_rea(rea), stat=istat); if (istat/=0) goto 900

  ! allocate does not initialize memory: every array starts from zero.
  ! Without this, W (used by resomega through its previous value) and the
  ! torque slots never written in a given run start with garbage.
  if (bifshear) gpvetor = 0.0
  trap = 0.0
  X = 0.0;  U = 0.0;  W = 0.0
  FORCAS = 0.0;  TORQUES = 0.0
  FT = 0.0;  Tt = 0.0;  Di = 0.0
  aux1 = 0.0;  aux2 = 0.0;  aux3 = 0.0;  aux4 = 0.0
  nr = 0.0;  XI = 0.0
  if (leito) usistema = 0.0
  if (grafmag) then
    magtempo = 0.0;  flutmag = 0.0;  Qrea = 0.0
  end if
  tempototal = 0.0
  if (agregado_inicial) centro_massa = 0.0
  DIAM = 0.0;  beta = 0.0;  diarand = 0.0
  campo = 0.0;  y = 0.0;  S_rea = 0.0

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
  integer :: auxiliar1, loop, loop2
  integer :: i, j, k
  integer :: a, b, c
  integer, parameter :: MAX_KICKS = 200
  integer :: tries
  real    :: r, reale, reale2
  real    :: nr1, nr2, nr3, modrand, scalefac
  real    :: eps

  eps = max(1.0e-12, tiny(1.0))

  ! If you have to continue a previous simulation, then get into this "if clause"
  if (continua) then

    open(uoff+100*rea, file='particula_teste.plt', STATUS='OLD')

509 FORMAT(F30.4,F30.4,F30.4)
666 FORMAT(F30.4,F30.4,F30.4,F30.4,F30.4,F30.4,F30.4)

    do i = 1, rea
      write(rea_char, '(I3)') i
      open (uoff+rea+i, file='velocidade'//rea_char//'.plt', STATUS='OLD')
    end do

    do j = 1, rea
      read (uoff+rea+j,'(A)') linha1
      do k = 1, (iter/n2)
        read(uoff+rea+j,'(A)') linha2
        do i = 1, N
          read(uoff+rea+j,509) U(j,i,1), U(j,i,2), U(j,i,3)
        end do
      end do
    end do

    do i = 1, rea
      write(rea_char, '(I3)') i
      open (uoff+i, file='posicao'//rea_char//'.plt', STATUS='OLD')
    end do

    do j = 1, rea
      read (uoff+j,'(A)') linha1
      do k = 1, (iter/n2)
        read(uoff+j,'(A)') linha2
        do i = 1, N
          read(uoff+j,666) X(j,i,1), X(j,i,2), X(j,i,3), Di(j,i,1), Di(j,i,2), Di(j,i,3), DIAM(j,i)
        end do
      end do
    end do

  else

    if (agregado_inicial) then

      open(666, file='vel_tempo.plt')
      write(666,*) 'Variables="t","Ux","Uy","Uz"'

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
        !$OMP PARALLEL DO private(loop, loop2, reale, reale2, inteiro, inteiro2, auxiliar1, a, b, c)
        do j = 1, rea
          loop  = 0
          loop2 = 0
          do i = 1, N
            reale    = (i-1.0)/(N**(1.0/3.0))
            inteiro  = (i-1)/(N**(1.0/3.0))
            reale2   = (loop+1.0)/(N**(1.0/3.0))
            inteiro2 = (loop+1)/(N**(1.0/3.0))

            if (reale  .ne. 0.0 .and. reale  .eq. inteiro ) loop  = loop  + 1
            if (reale2 .ne. 1.0 .and. reale2 .eq. inteiro2) loop2 = loop2 + 1

            auxiliar1 = i/(N**(2.0/3.0))

            a = i - loop*(N**(1.0/3.0))
            b = 1 + loop - auxiliar1*(N**(1.0/3.0))
            c = i/(N**(2.0/3.0))

            X(j,i,1) = l/(2.0*(N**(1.0/3.0))) + a*(l - (l/(N**(1.0/3.0))))/((N**(1.0/3.0))-1.0)
            X(j,i,2) = l/(2.0*(N**(1.0/3.0))) + b*(l - (l/(N**(1.0/3.0))))/((N**(1.0/3.0))-1.0)
            X(j,i,3) = h/(2.0*(N**(1.0/3.0))) + c*(h - (h/(N**(1.0/3.0))))/((N**(1.0/3.0))-1.0)
          end do
        end do
        !$OMP END PARALLEL DO

      else
        call randomica(0.0, 1.0, nr, (3*N*rea), 1)

        !$OMP PARALLEL DO
        do j = 1, rea
          do i = 1, N
            X(j,i,1) = (l) * nr((i*2+(i-2)+(N*3*(j-1))))
            X(j,i,2) = (l) * nr((i*2+(i-1)+(N*3*(j-1))))
            X(j,i,3) = (h) * nr((i*2+(i)+(N*3*(j-1))))
          end do
        end do
        !$OMP END PARALLEL DO

        ! Checking overlaps
        ! Sequential on purpose: the loop calls randomica, which writes the
        ! shared array nr and the state of the random number generator
        do k = 1, rea
          do i = 1, N
            do j = 1, N
              if (i .ne. j) then
                tries = 0
                do
                  r = ((X(k,i,1)-X(k,j,1))**2.0 + (X(k,i,2)-X(k,j,2))**2.0 + (X(k,i,3)-X(k,j,3))**2.0)**0.5
                  if (r .gt. 2.01) exit

                  ! new brownian "kick" 
                  call randomica(-1.0, 1.0, nr, 3, 2)
                  nr1 = nr(1); nr2 = nr(2); nr3 = nr(3)
                  modrand = (nr1**2.0 + nr2**2.0 + nr3**2.0)**0.5

                  if (modrand .le. eps) then
                    ! small kick
                    nr1 = 0.25; nr2 = 0.0; nr3 = 0.0
                  else
                    scalefac = 0.25/modrand
                    nr1 = nr1*scalefac; nr2 = nr2*scalefac; nr3 = nr3*scalefac
                  end if

                  X(k,i,1) = X(k,i,1) + nr1
                  X(k,i,2) = X(k,i,2) + nr2
                  X(k,i,3) = X(k,i,3) + nr3

                  ! keep inside the box
                  if (X(k,i,1) .lt. 0.0) X(k,i,1) = abs(X(k,i,1))
                  if (X(k,i,2) .lt. 0.0) X(k,i,2) = abs(X(k,i,2))
                  if (X(k,i,3) .lt. 0.0) X(k,i,3) = abs(X(k,i,3))

                  if (X(k,i,1) .gt. l) X(k,i,1) = X(k,i,1) - l
                  if (X(k,i,2) .gt. l) X(k,i,2) = X(k,i,2) - l
                  if (X(k,i,3) .gt. h) X(k,i,3) = X(k,i,3) - h

                  tries = tries + 1
                  if (tries >= MAX_KICKS) exit   ! avoid infinity loop
                end do
              end if
            end do
          end do
        end do
        !End of overlap checking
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

end module setup_module
