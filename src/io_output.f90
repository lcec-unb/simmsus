!*************************************************!
!                      SIMMSUS                    !
! MODULE: io_output_module                        !
!*************************************************!
! output files
! (routines moved unchanged from subroutines.f90)
!*************************************************!

module io_output_module
use variables
use iso_fortran_env, only: error_unit
implicit none
contains

!*************************************************!
! 		     SIMMSUS			                          ! 
!SUBROUTINE: gera_arquivos			                  !					         
!Last update: 16/07/2023			                    !
!*************************************************!

!*************************************************!
! Subroutine responsible for creating all the fi- !
! les used in the simulation 			                !
!*************************************************!
subroutine gera_arquivos(a,b,c)
implicit none

logical a,b
integer c,i

! Subtitle of the units used for file storage
! (all the units below are shifted by uoff, see module variables)

! From 1 to rea -> posicao.plt
! From rea+1 to 2*rea -> velocidade.plt
! From 2*rea+1 to 3*rea -> dipolo.plt
! From 3*rea+1 to 4*rea -> dip_parcial.plt
! 5*rea -> mag_tempo.plt
! 100*rea-> particula_teste.plt
! 200*rea-> distribuicao_agregados.plt
! 300*rea -> duffing_field.plt
! 1093*j para j=1,rea -> phi_local.plt
! 2012*j para j=1,rea -> energia.plt
! From 400*rea +1 to 400*rea + nfreq


! Creating a file that will be used to plot the trajectory of an arbitrary test particle

open(uoff+100*c,file='test_particle.plt')
write(uoff+100*c,*) 'Variables="X","Y","Z","Dx","Dy","Dz","t"'


if(bifurcation.or.bifshear) then
do i=1,nfreq
write(rea_char, '(I3)') i
open (uoff+400*c+i,file='magnetization'//rea_char//'.plt')
write(uoff+400*c+i,*) 'Variables="Hx","Hy","Hz","Mx","My","Mz","t"'
end do
end if

if(duffing) then
open(uoff+300*c,file='duffing_field.plt')
write(uoff+300*c,*)'Variables="t","H(t)","dH/dt"'
end if

if(fator)then
open(uoff+6*rea,file='structure_factor.plt')
end if

! Creating the files for each realization

if(a)then
do i=1,c
write(rea_char, '(I3)') i
if(.not.ovito)then
open (uoff+i,file='position'//rea_char//'.plt')
else
open (uoff+i,file='position'//rea_char//'.xyz')
end if
if(.not.ovito)then
if(gravadipolo) then
write(uoff+i,*) 'Variables="X","Y","Z","Dx","Dy","Dz","D"'
else
write(uoff+i,*) 'Variables="X","Y","Z","D"'
end if
end if
end do
end if

if(b)then
do i=1,c
write(rea_char, '(I3)') i
open (uoff+c+i,file='velocity'//rea_char//'.plt')
write(uoff+c+i,*) 'Variables="U","V","W"'
end do
end if

if(grafmag) then
  open(uoff+5*c,file='magnetization.plt')
  write(uoff+5*c,*)'Variables="Hx","Hy","Hz","Mx","My","Mz","t"'
  open(uoff+12*c, file="nematic_order.plt")
  write(uoff+12*c,*) 'Variables= "t", "mean_nematic_order","std_no", "n_nematic_x", "n_nematic_y","n_nematic_z","nH_align"'
  open(uoff+13*c, file="nematic_tensor.plt")
  write(uoff+13*c,*) 'Variables="t","rea","Q11","Q12","Q13","Q22","Q23","Q33"'
end if

if(printphi) then
do i=1,rea
write(rea_char, '(I3)') i
open (uoff+1093*i,file='local_phi'//rea_char//'.plt')
write(uoff+1093*i,*) 'Variables="X","Y","Z","Phi"'
end do
end if

! Right now all the necessary files for storaging the position, 
! velocity, magnetization and other important physical variables 
! have been created!

write(*,*) 'All output files have been created'
write(*,*) ''

end subroutine gera_arquivos

!*************************************************!
! 		     SIMMSUS			  ! 
!SUBROUTINE: writting_files			  !					         
!Last update: 16/07/2023			  !
!*************************************************!

!*************************************************!
! Subroutine resposible for writting output files !
! containing the positions, velocities and orien- !
! tations of all particles in all realiations     !
!*************************************************!

subroutine writting_files(k,k_real)
  implicit none
  integer :: k, teste2
  real    :: k_real, teste1
  integer :: i, j

509 FORMAT(F30.4,F30.4,F30.4,F30.4)
666 FORMAT(F30.4,F30.4,F30.4,F30.4,F30.4,F30.4,F30.4)
if(continua)then
teste1=k/n3
teste2=k/n2

if(teste1.eq.teste2) then

if(posicao)then
do j=1,rea
if(.not.ovito) then
write(uoff+j,'(A12,I6,A1)') 'zone t="',k,'"'
else
write(uoff+j,*) N
write(uoff+j,*) 'Time =',k*dt
end if
do i=1,N
write(uoff+j,666)X(j,i,1),X(j,i,2),   &
X(j,i,3),Di(j,i,1),Di(j,i,2),Di(j,i,3),DIAM(j,i)
end do
end do
end if

write(uoff+100*rea,*) X(1,1,1),X(1,1,2),X(1,1,3), Di(1,1,1), Di(1,1,2), Di(1,1,3), k*dt

write(error_unit,'(A,"     🧲 SIMULATION PROGRESS:  ",F6.2," %")',advance='no') &
     achar(27)//'[2K'//achar(13), 100.0d0*real(k_real,8)/real(aux_real,8)
flush(error_unit)

if(agregado_inicial) then
write(666,*) k*dt, sum(U(:,:,1))/(N*rea),sum(U(:,:,2))/(N*rea),sum(U(:,:,3))/(N*rea)
end if

if(velocidade)then
do j=1,rea
write(uoff+rea+j,'(A12,I6,A1)') 'zone t="',k,'"'
do i=1,N
write(uoff+rea+j,509)U(j,i,1),U(j,i,2),   &
U(j,i,3)
end do
end do
end if

end if

else

if(k.eq.1) then
if(posicao)then
do j=1,rea
if(.not.ovito) then
write(uoff+j,'(A12,I6,A1)') 'zone t="',k,'"'
else
write(uoff+j,*) N
write(uoff+j,*) 'Time =',k*dt
end if
do i=1,N
if(gravadipolo)then
write(uoff+j,666)X(j,i,1),X(j,i,2),   &
X(j,i,3),Di(j,i,1),Di(j,i,2),Di(j,i,3),DIAM(j,i)
else
write(uoff+j,509)X(j,i,1),X(j,i,2),X(j,i,3),DIAM(j,i)
end if
end do
end do
end if

write(uoff+100*rea,*) X(1,1,1),X(1,1,2),X(1,1,3), Di(1,1,1), Di(1,1,2), Di(1,1,3), k*dt

write(error_unit,'(A,"     🧲 SIMULATION PROGRESS: ",F6.2," %")',advance='no') &
     achar(27)//'[2K'//achar(13), 100.0d0*real(k_real,8)/real(aux_real,8)
flush(error_unit)

if(agregado_inicial) then
write(666,*) k*dt, sum(U(:,:,1))/(N*rea),sum(U(:,:,2))/(N*rea),sum(U(:,:,3))/(N*rea)
end if

if(velocidade)then
do j=1,rea
write(uoff+rea+j,'(A12,I6,A1)') 'zone t="',k,'"'
do i=1,N
write(uoff+rea+j,509)U(j,i,1),U(j,i,2),   &
U(j,i,3)
end do
end do
end if

end if

teste1=k/n3
teste2=k/n2

if(k.ne.1) then

if(teste1.eq.teste2) then
if(posicao)then
do j=1,rea
if(.not.ovito) then
write(uoff+j,*) 'zone t="',k,'"'
else
write(uoff+j,*) N
write(uoff+j,*) 'Time =',k*dt
end if
do i=1,N
if(gravadipolo)then
write(uoff+j,666)X(j,i,1),X(j,i,2),   &
X(j,i,3),Di(j,i,1),Di(j,i,2),Di(j,i,3),DIAM(j,i)
else
write(uoff+j,509)X(j,i,1),X(j,i,2),X(j,i,3),DIAM(j,i)
end if
end do
end do
end if

write(uoff+100*rea,*) X(1,1,1),X(1,1,2),X(1,1,3), Di(1,1,1), Di(1,1,2), Di(1,1,3), k*dt

write(error_unit,'(A,"     🧲 SIMULATION PROGRESS: ",F6.2," %")',advance='no') &
     achar(27)//'[2K'//achar(13), 100.0d0*real(k_real,8)/real(aux_real,8)
flush(error_unit)


if(agregado_inicial) then
write(666,*) k*dt, sum(U(:,:,1))/(N*rea),sum(U(:,:,2))/(N*rea),sum(U(:,:,3))/(N*rea)
end if

if(velocidade)then
do j=1,rea
write(uoff+rea+j,'(A12,I6,A1)') 'zone t="',k,'"'
do i=1,N
write(uoff+rea+j,509)U(j,i,1),U(j,i,2),   &
U(j,i,3)
end do
end do
end if
end if
end if
end if

end subroutine writting_files
 

!*************************************************!
! 		     SIMMSUS			  ! 
!SUBROUTINE: campo_phi				  !					         
!Last update: 16/07/2023			  !
!*************************************************!

!*************************************************!
! Subroutine responsible for creating a tecplot   !	
! format file with a 3D field of the local volume !
! fraction of particles inside the simulation box !
! domain. This subroutine divides the simulation  !
! box space into 10x10x10 cells, counts the number!
! of particles in each cell and divide by the num-!
! ber of particles within the suspension space.   !
!*************************************************!

subroutine campo_phi(a,s)
  implicit none
  ! argumentos
  integer :: a, s

  ! variáveis locais
  real    :: dx, dy, dz
  integer :: nc, ncubo
  integer :: i, j, k, o, p, auxiliar
  integer, allocatable :: auxper(:), auxper2(:), auxper3(:)
  real,    allocatable :: philocal(:,:)
  real    :: reali, realj, realk, realn

  nc     = 10
  ncubo  = nc**3        ! inteiro**inteiro → inteiro (evita conversão implícita)
  realn  = nc

  allocate(philocal(a,ncubo))
  allocate(auxper(nc))
  allocate(auxper2(nc))
  allocate(auxper3(nc))

  dx = l/realn
  dy = l/realn
  dz = h/realn

  philocal = 0.0

  do i = 1, nc
    auxper(i)  = i
    auxper2(i) = (i-1)*nc
    auxper3(i) = (i-1)*(nc**2)
  end do

  do i = 1, nc
    do j = 1, nc
      do k = 1, nc
        do p = 1, rea
          do o = 1, N
            if (X(p,o,1) .ge. (i-1)*dx .and. X(p,o,1) .le. i*dx) then
              if (X(p,o,2) .ge. (j-1)*dy .and. X(p,o,2) .le. j*dy) then
                if (X(p,o,3) .ge. (k-1)*dz .and. X(p,o,3) .le. k*dz) then
                  auxiliar = auxper3(k) + auxper2(j) + auxper(i)
                  philocal(p,auxiliar) = philocal(p,auxiliar) + 1
                end if
              end if
            end if
          end do
        end do
      end do
    end do
  end do

  do p = 1, rea
    ! (Se quiser, troque "10" por nc no texto:)
    write(uoff+1093*p,*) 'zone F=POINT,I=10,J=10,K=10'
    do i = 1, nc
      do j = 1, nc
        do k = 1, nc
          auxiliar = auxper3(k) + auxper2(j) + auxper(i)

          reali = i; realj = j; realk = k
          write(uoff+1093*p,*) (reali-1.0)*dx*(1.0 + 1.2/realn), &
                           (realj-1.0)*dy*(1.0 + 1.2/realn), &
                           (realk-1.0)*dz*(1.0 + 1.2/realn),  &
                           philocal(p,auxiliar)
        end do
      end do
    end do
  end do

  deallocate(philocal)
  deallocate(auxper, auxper2, auxper3)
end subroutine campo_phi

end module io_output_module
