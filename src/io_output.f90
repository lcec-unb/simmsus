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
! (all the units are shifted by uoff and stored in named variables,
! see define_units)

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

open(u_test,file='test_particle.plt')
write(u_test,'(1X,A)') 'Variables="X","Y","Z","Dx","Dy","Dz","t"'


if(bifurcation.or.bifshear) then
do i=1,nfreq
write(rea_char, '(I3)') i
open (u_bif0+i,file='magnetization'//rea_char//'.plt')
write(u_bif0+i,'(1X,A)') 'Variables="Hx","Hy","Hz","Mx","My","Mz","t"'
end do
end if

if(duffing) then
open(u_duffing,file='duffing_field.plt')
write(u_duffing,'(1X,A)') 'Variables="t","H(t)","dH/dt"'
end if

if(fator)then
open(u_sfactor,file='structure_factor.plt')
end if

! Creating the files for each realization

if(a)then
do i=1,c
write(rea_char, '(I3)') i
if(.not.ovito)then
open (u_pos(i),file='position'//rea_char//'.plt')
else
open (u_pos(i),file='position'//rea_char//'.xyz')
end if
if(.not.ovito)then
if(gravadipolo) then
write(u_pos(i),'(1X,A)') 'Variables="X","Y","Z","Dx","Dy","Dz","D"'
else
write(u_pos(i),'(1X,A)') 'Variables="X","Y","Z","D"'
end if
end if
end do
end if

if(b)then
do i=1,c
write(rea_char, '(I3)') i
open (u_vel(i),file='velocity'//rea_char//'.plt')
write(u_vel(i),'(1X,A)') 'Variables="U","V","W"'
open (u_disp(i),file='displacement'//rea_char//'.plt')
write(u_disp(i),'(1X,A)') 'Variables="SX","SY","SZ"'
end do
end if

if(grafmag) then
  open(u_mag,file='magnetization.plt')
  write(u_mag,'(1X,A)') 'Variables="Hx","Hy","Hz","Mx","My","Mz","t"'
  open(u_nematic, file="nematic_order.plt")
  write(u_nematic,'(1X,A)') 'Variables= "t", "mean_nematic_order","std_no", "n_nematic_x", "n_nematic_y","n_nematic_z","nH_align"'
  open(u_qtensor, file="nematic_tensor.plt")
  write(u_qtensor,'(1X,A)') 'Variables="t","rea","Q11","Q12","Q13","Q22","Q23","Q33"'
end if

if(printphi) then
do i=1,rea
write(rea_char, '(I3)') i
open (u_phi(i),file='local_phi'//rea_char//'.plt')
write(u_phi(i),'(1X,A)') 'Variables="X","Y","Z","Phi"'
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
write(u_pos(j),'(A12,I6,A1)') 'zone t="',k,'"'
else
write(u_pos(j),'(I12)') N
write(u_pos(j),'(1X,A,1X,ES15.8E2)') 'Time =',k*dt
end if
do i=1,N
write(u_pos(j),666)X(j,i,1),X(j,i,2),   &
X(j,i,3),Di(j,i,1),Di(j,i,2),Di(j,i,3),DIAM(j,i)
end do
end do
end if

write(u_test,'(7(1X,ES15.8E2))') X(1,1,1),X(1,1,2),X(1,1,3), Di(1,1,1), Di(1,1,2), Di(1,1,3), k*dt

write(error_unit,'(A,"     🧲 SIMULATION PROGRESS:  ",F6.2," %")',advance='no') &
     achar(27)//'[2K'//achar(13), 100.0d0*real(k_real,8)/real(aux_real,8)
flush(error_unit)

if(agregado_inicial) then
write(666,'(4(1X,ES15.8E2))') k*dt, sum(U(:,:,1))/(N*rea),sum(U(:,:,2))/(N*rea),sum(U(:,:,3))/(N*rea)
end if

if(velocidade) call write_velocity_record(k)

end if

else

if(k.eq.1) then
if(posicao)then
do j=1,rea
if(.not.ovito) then
write(u_pos(j),'(A12,I6,A1)') 'zone t="',k,'"'
else
write(u_pos(j),'(I12)') N
write(u_pos(j),'(1X,A,1X,ES15.8E2)') 'Time =',k*dt
end if
do i=1,N
if(gravadipolo)then
write(u_pos(j),666)X(j,i,1),X(j,i,2),   &
X(j,i,3),Di(j,i,1),Di(j,i,2),Di(j,i,3),DIAM(j,i)
else
write(u_pos(j),509)X(j,i,1),X(j,i,2),X(j,i,3),DIAM(j,i)
end if
end do
end do
end if

write(u_test,'(7(1X,ES15.8E2))') X(1,1,1),X(1,1,2),X(1,1,3), Di(1,1,1), Di(1,1,2), Di(1,1,3), k*dt

write(error_unit,'(A,"     🧲 SIMULATION PROGRESS: ",F6.2," %")',advance='no') &
     achar(27)//'[2K'//achar(13), 100.0d0*real(k_real,8)/real(aux_real,8)
flush(error_unit)

if(agregado_inicial) then
write(666,'(4(1X,ES15.8E2))') k*dt, sum(U(:,:,1))/(N*rea),sum(U(:,:,2))/(N*rea),sum(U(:,:,3))/(N*rea)
end if

! velocity records only every n2 steps, so that they are equally spaced;
! a static simulation always records its first step
if(velocidade .and. (mod(k,n2) == 0 .or. estatica)) call write_velocity_record(k)

end if

teste1=k/n3
teste2=k/n2

if(k.ne.1) then

if(teste1.eq.teste2) then
if(posicao)then
do j=1,rea
if(.not.ovito) then
write(u_pos(j),'(A12,I6,A1)') 'zone t="',k,'"'
else
write(u_pos(j),'(I12)') N
write(u_pos(j),'(1X,A,1X,ES15.8E2)') 'Time =',k*dt
end if
do i=1,N
if(gravadipolo)then
write(u_pos(j),666)X(j,i,1),X(j,i,2),   &
X(j,i,3),Di(j,i,1),Di(j,i,2),Di(j,i,3),DIAM(j,i)
else
write(u_pos(j),509)X(j,i,1),X(j,i,2),X(j,i,3),DIAM(j,i)
end if
end do
end do
end if

write(u_test,'(7(1X,ES15.8E2))') X(1,1,1),X(1,1,2),X(1,1,3), Di(1,1,1), Di(1,1,2), Di(1,1,3), k*dt

write(error_unit,'(A,"     🧲 SIMULATION PROGRESS: ",F6.2," %")',advance='no') &
     achar(27)//'[2K'//achar(13), 100.0d0*real(k_real,8)/real(aux_real,8)
flush(error_unit)


if(agregado_inicial) then
write(666,'(4(1X,ES15.8E2))') k*dt, sum(U(:,:,1))/(N*rea),sum(U(:,:,2))/(N*rea),sum(U(:,:,3))/(N*rea)
end if

if(velocidade) call write_velocity_record(k)
end if
end if
end if

end subroutine writting_files
 

!*************************************************!
! SIMMSUS                                         !
! SUBROUTINE: write_velocity_record               !
!*************************************************!
! One record of velocity<j>.plt for every         !
! realization: a header with the time step and    !
! the velocity of every particle without its      !
! Brownian part and the imposed flow (UR), with   !
! eight significant digits (ES15.8), so that      !
! small velocity fluctuations are not lost. The   !
! same record of displacement<j>.plt contains     !
! the displacement of every particle since the    !
! start.                                          !
!*************************************************!
subroutine write_velocity_record(k)
  implicit none
  integer, intent(in) :: k
  integer :: i, j

  do j = 1, rea
    write(u_vel(j),'(A,I0,A)') 'zone t="', k, '"'
    do i = 1, N
      write(u_vel(j),'(3(1X,ES15.8E2))') UR(j,i,1), UR(j,i,2), UR(j,i,3)
    end do
    write(u_disp(j),'(A,I0,A)') 'zone t="', k, '"'
    do i = 1, N
      write(u_disp(j),'(3(1X,ES16.9E2))') SD(j,i,1), SD(j,i,2), SD(j,i,3)
    end do
  end do
end subroutine write_velocity_record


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
    write(u_phi(p),'(1X,A)') 'zone F=POINT,I=10,J=10,K=10'
    do i = 1, nc
      do j = 1, nc
        do k = 1, nc
          auxiliar = auxper3(k) + auxper2(j) + auxper(i)

          reali = i; realj = j; realk = k
          write(u_phi(p),'(4(1X,ES15.8E2))') (reali-1.0)*dx*(1.0 + 1.2/realn), &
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

!*************************************************!
!                      SIMMSUS                    !
! SUBROUTINE: define_units                        !
!*************************************************!
! Defines once the file units of every output     !
! file. The numbering (offset uoff, see module    !
! variables) is the historical one of SIMMSUS.    !
!*************************************************!

subroutine define_units
  implicit none
  integer :: j

  if (allocated(u_pos)) deallocate(u_pos)
  if (allocated(u_vel)) deallocate(u_vel)
  if (allocated(u_phi)) deallocate(u_phi)
  if (allocated(u_disp)) deallocate(u_disp)
  allocate(u_pos(rea), u_vel(rea), u_phi(rea), u_disp(rea))

  do j = 1, rea
    u_pos(j) = uoff + j            ! position<j>.plt / .xyz
    u_vel(j) = uoff + rea + j      ! velocity<j>.plt
    u_disp(j) = uoff + 2*rea + j   ! displacement<j>.plt
    u_phi(j) = uoff + 1093*j       ! local_phi<j>.plt
  end do
  u_mag     = uoff + 5*rea         ! magnetization.plt
  u_sfactor = uoff + 6*rea         ! structure_factor.plt
  u_nematic = uoff + 12*rea        ! nematic_order.plt
  u_qtensor = uoff + 13*rea        ! nematic_tensor.plt
  u_test    = uoff + 100*rea       ! test_particle.plt
  u_duffing = uoff + 300*rea       ! duffing_field.plt
  u_bif0    = uoff + 400*rea       ! magnetization<m>.plt -> unit u_bif0 + m
end subroutine define_units

end module io_output_module
