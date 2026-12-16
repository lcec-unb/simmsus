!*************************************************!
!                      SIMMSUS                    !
! MODULE: magnetic_module                         !
!*************************************************!
! applied field and magnetic torques
! (routines moved unchanged from subroutines.f90)
!*************************************************!

module magnetic_module
use variables
use iso_fortran_env, only: error_unit
implicit none
contains



!*************************************************!
! 		     SIMMSUS			  ! 
!SUBROUTINE: field_excitations			  !					         
!Last update: 16/07/2023			  !
!*************************************************!

!*************************************************!
! Subroutine resonsible for pre-calculating the	  !
! magnetic field excitation and shear-rate ramp in!
! case the user wants to build a bifurcation dia- ! 
! gram of the magnetization response		  !
!						  !
! The following possibilities are considered for  !
! the magnetic field H(t)			  !	
!						  !	
! 1 - H(t) as a solution of the Duffing oscilator !
! 2 - H(t) = cos(w1*t) + cos(w2*t) 		  !
! 3 - H(t) = sin(w*t) [oscillatory field]	  !
! 4 - H(t) = sin(i*w*t) [i varying periodically]  !
! 5 - H(t) = sin(w*t)ex + cos(w*t)ey [rotating]   !
!					          !
! Field excitation number 4 implies that the field!
! frequency will periodically change as the simula!
! tion evolves. This is useful to build bifurca-  !
! tion diagrams. 				  !
! 						  !
! This subroutine also produces an oscillatory    !
! shear ramp.				   	  !
!*************************************************!

subroutine field_excitations
  implicit none
  integer  k
  real     k1, k2, k3, k4, g1, g2, g3, g4
510 FORMAT(F30.4,F30.4,F30.4)

  if (duffing) then
    ! Initial conditions for field H and its derivative H'=y
    y(1)         = 0.0
    campo(1)     = 1.0
    tempototal(1)= 0.0

    write(u_duffing,510) tempototal(1), campo(1), y(1)

    ! 4th order Runge–Kutta to solve H(t) and H'(t)
    do k = 2, npast
      k1 = C4*cos(freqcampo*tempototal(k-1)) - (C1*y(k-1) + C2*campo(k-1) + C3*(campo(k-1)**3.0))
      k2 = C4*cos(freqcampo*(tempototal(k-1)+ 0.5*dt))-(C1*(y(k-1)+ 0.5*dt*k1)+C2*campo(k-1)+C3*(campo(k-1)**3.0))
      k3 = C4*cos(freqcampo*(tempototal(k-1)+ 0.5*dt))-(C1*(y(k-1)+ 0.5*dt*k2)+C2*campo(k-1)+C3*(campo(k-1)**3.0))
      k4 = C4*cos(freqcampo*(tempototal(k-1)+dt))     -(C1*(y(k-1)+ dt*k3)   +C2*campo(k-1)+C3*(campo(k-1)**3.0))

      g1 = y(k-1)
      g2 = y(k-1) + dt*0.5*g1
      g3 = y(k-1) + dt*0.5*g2
      g4 = y(k-1) + dt*g3

      y(k)      = y(k-1)      + (dt/6.0)*(k1 + 2.0*k2 + 2.0*k3 + k4)
      campo(k)  = campo(k-1)  + (dt/6.0)*(g1 + 2.0*g2 + 2.0*g3 + g4)
      tempototal(k) = tempototal(k-1) + dt 
      write(u_duffing,510) tempototal(k), campo(k), y(k)
    end do
 
print *,"*****************************************"
print *,'*      DUFFING HARMONIC EXCITATION      *'
print *,'*      SUCCESSFULLY PRE-CALCULATED      *'  
print *,"*****************************************"

  end if

  ! Double frequency excitation
  if (beating) then
    y(1)         = 0.0
    campo(1)     = 2.0
    tempototal(1)= 0.0

    do k = 2, npast
      tempototal(k) = tempototal(k-1) + dt 
      campo(k) = cos(freqcampo*tempototal(k)) + cos(freqbeat*tempototal(k))
      y(k)     = -freqcampo*sin(freqcampo*tempototal(k)) - freqbeat*sin(freqbeat*tempototal(k))
    end do

print *,"*****************************************"
print *,'*      DOUBLE FREQUENCY EXCITATION      *'
print *,'*      SUCCESSFULLY PRE-CALCULATED      *'  
print *,"*****************************************"

  end if

  ! Oscillating field (not duffing nor beating (double-frequency))
  if (oscilacampo) then
    if (.not. duffing) then
      if (.not. beating) then
        y(1)         = freqcampo
        campo(1)     = 0.0
        tempototal(1)= 0.0

        intervalo    = npast*dt/nfreq
        multiplofreq = 0

        do k = 2, npast
          if (bifurcation) then
            tempototal(k) = tempototal(k-1) + dt 
            contfreqinteiro1 = tempototal(k-1)/intervalo
            contfreqinteiro2 = tempototal(k)/intervalo
            if (contfreqinteiro1 .ne. contfreqinteiro2) multiplofreq = multiplofreq + 1
            campo(k) = sin((freqcampo + (bifmax - freqcampo)*multiplofreq)*tempototal(k))
            y(k)     = (freqcampo + (bifmax - freqcampo)*multiplofreq)* &
                        cos((freqcampo + (bifmax - freqcampo)*multiplofreq)*tempototal(k))
          else
            tempototal(k) = tempototal(k-1) + dt 
            campo(k) = sin(freqcampo*tempototal(k)) 
            y(k)     = freqcampo*cos(freqcampo*tempototal(k))
          end if
        end do
        multiplofreq = 0


print *,"*****************************************"
print *,'*        HARMONIC FIELD EXCITATION      *'
print *,'*      SUCCESSFULLY PRE-CALCULATED      *'  
print *,"*****************************************"

      end if
    end if
  end if

  ! Shear ramp (shear rate bifurcation)
  do k = 2, npast
    if (bifshear) then
      tempototal(k) = tempototal(k-1) + dt 
      contfreqinteiro1 = tempototal(k-1)/intervalo
      contfreqinteiro2 = tempototal(k)/intervalo
      if (contfreqinteiro1 .ne. contfreqinteiro2) multiplofreq = multiplofreq + 1
      gpvetor(k) = shearrate + multiplofreq*((bifmax - shearrate)/nfreq) 
    end if
  end do
  multiplofreq = 0

end subroutine field_excitations

!*************************************************!
! 		     SIMMSUS			  ! 
!SUBROUTINE: torque_magnetico			  !					         
!Last update: 16/07/2023			  !
!*************************************************!

!*************************************************!
! Subroutine resposible for computing magnetic    !
! torques due to dipolar interactions when this   !
! computation is performed in a non-periodic way  !
!*************************************************!
subroutine torque_magnetico
  implicit none
  integer :: auxiliary
  integer :: i, j, q
  real    :: r, modrij
  real    :: termo1, termo2, termo3
  real    :: rij(3)

! These subroutine may consider a magnetic fluidized 
! bed mixing magnetic and non-magnetic particles, 
! the logical variable "mistura" activates this po-
! ssibility. If mistura = TRUE then we have to set 
! zero dipoles for a certain percentage "percentual" 
! of the particles.

if(mistura)then
 auxiliary = int(percentual*N) + 1
else
 auxiliary=1
end if

do j=1,rea
do i=auxiliary,N
do q=auxiliary,N
if(i.ne.q) then
! Calculating the distance between all the pairs of particles
! (minimum image convention)
rij(1)=X(j,i,1)-X(j,q,1)
rij(2)=X(j,i,2)-X(j,q,2)
rij(3)=X(j,i,3)-X(j,q,3)
rij(2)=rij(2)-shear_offset*nint(rij(3)/h)   ! Lees-Edwards (0 without shear)
rij(1)=rij(1)-l*nint(rij(1)/l)
rij(2)=rij(2)-l*nint(rij(2)/l)
rij(3)=rij(3)-h*nint(rij(3)/h)
r=((rij(1)**2.0)+(rij(2)**2.0)+(rij(3)**2.0))**0.5
if(r.lt.1.0e-6) then
! coincident particles: undefined direction
aux1(j,q)=0.0
aux2(j,q)=0.0
aux3(j,q)=0.0
else

! Normalizing the vector that connects a particle i to a particle j
modrij=((rij(1)**2.0)+(rij(2)**2.0)+(rij(3)**2.0))**0.5
rij(1)=rij(1)/modrij
rij(2)=rij(2)/modrij
rij(3)=rij(3)/modrij

! Overlapping pairs: interaction saturated at its contact value
r=max(r,rsat)

termo2=((Di(j,q,1)*rij(1))+(Di(j,q,2)*rij(2))+(Di(j,q,3)*rij(3)))

termo1=((Di(j,i,2)*Di(j,q,3))-(Di(j,i,3)*Di(j,q,2)))
termo3=((Di(j,i,2)*rij(3))-(Di(j,i,3)*rij(2)))

aux1(j,q)=(lambda_torque/(r**3.0))*(-termo1+(3.0*termo2*termo3))

termo1=((Di(j,i,3)*Di(j,q,1))-(Di(j,i,1)*Di(j,q,3)))
termo3=((Di(j,i,3)*rij(1))-(Di(j,i,1)*rij(3)))

aux2(j,q)=(lambda_torque/(r**3.0))*(-termo1+(3.0*termo2*termo3))

termo1=((Di(j,i,1)*Di(j,q,2))-(Di(j,i,2)*Di(j,q,1)))
termo3=((Di(j,i,1)*rij(2))-(Di(j,i,2)*rij(1)))

aux3(j,q)=(lambda_torque/(r**3.0))*(-termo1+(3.0*termo2*termo3))

end if
end if
end do
TORQUES(T_DIPOLAR,j,i,1)=sum(aux1(j,:))
TORQUES(T_DIPOLAR,j,i,2)=sum(aux2(j,:))
TORQUES(T_DIPOLAR,j,i,3)=sum(aux3(j,:))

aux1=0.0
aux2=0.0
aux3=0.0
r=0.0
modrij=0.0

end do
end do

end subroutine torque_magnetico


!*************************************************!
! 		     SIMMSUS			  ! 
!SUBROUTINE: torque_externo			  !					         
!Last update: 16/07/2023			  !
!*************************************************!

!*************************************************!
! Subroutine resposible for computing magnetic    !
! torques due to an external field		  !
!*************************************************!

subroutine torque_externo(alfa)
  implicit none
  integer :: auxiliary
  real    :: alfa
  integer :: i, j

! This subroutine may consider a magnetic fluidized 
! bed mixing magnetic and non-magnetic particles, 
! the logical variable "mistura" activates this po-
! ssibility. If mistura = TRUE then we have to set 
! zero dipoles for a certain percentage "percentual" 
! of the particles.

  if(mistura)then
    auxiliary = int(percentual*N) + 1
  else
    auxiliary = 1
  end if

 !$OMP PARALLEL DO
  do j=1,rea
    do i=auxiliary,N

! posicao_campo = 1 -> Applied field on the lower wall

      if(posicao_campo.eq.1)then
        if(gravidade) then
          TORQUES(T_EXTERNAL,j,i,1)=-(3.0*alfa*Di(j,i,2)/(4.0*Pe))
          TORQUES(T_EXTERNAL,j,i,2)=( 3.0*alfa*Di(j,i,1)/(4.0*Pe))
          TORQUES(T_EXTERNAL,j,i,3)=0.0
        else
          if(shear) then
            TORQUES(T_EXTERNAL,j,i,1)=-(3.0*alfa*Di(j,i,2)/(4.0*Pe))
            TORQUES(T_EXTERNAL,j,i,2)=( 3.0*alfa*Di(j,i,1)/(4.0*Pe))
            TORQUES(T_EXTERNAL,j,i,3)=0.0
          else
            TORQUES(T_EXTERNAL,j,i,1)=-(3.0*alfa*Di(j,i,2)/4.0)
            TORQUES(T_EXTERNAL,j,i,2)=( 3.0*alfa*Di(j,i,1)/4.0)
            TORQUES(T_EXTERNAL,j,i,3)=0.0
          end if
        end if
      end if

! posicao_campo = 2 ->  Applied field on the upper wall

      if(posicao_campo.eq.2)then
        if(gravidade) then
          TORQUES(T_EXTERNAL,j,i,1)=( 3.0*alfa*Di(j,i,2)/(4.0*Pe))
          TORQUES(T_EXTERNAL,j,i,2)=-(3.0*alfa*Di(j,i,1)/(4.0*Pe))
          TORQUES(T_EXTERNAL,j,i,3)=0.0
        else
          if(shear) then
            TORQUES(T_EXTERNAL,j,i,1)=( 3.0*alfa*Di(j,i,2)/(4.0*Pe))
            TORQUES(T_EXTERNAL,j,i,2)=-(3.0*alfa*Di(j,i,1)/(4.0*Pe))
            TORQUES(T_EXTERNAL,j,i,3)=0.0
          else
            TORQUES(T_EXTERNAL,j,i,1)=( 3.0*alfa*Di(j,i,2)/4.0)
            TORQUES(T_EXTERNAL,j,i,2)=-(3.0*alfa*Di(j,i,1)/4.0)
            TORQUES(T_EXTERNAL,j,i,3)=0.0
          end if
        end if
      end if

! posicao_campo = 3 ->  Applied field on the right side

      if(posicao_campo.eq.3) then
        if(gravidade) then
          TORQUES(T_EXTERNAL,j,i,1)=0.0
          TORQUES(T_EXTERNAL,j,i,2)=-(3.0*alfa*Di(j,i,3)/(4.0*Pe))
          TORQUES(T_EXTERNAL,j,i,3)=( 3.0*alfa*Di(j,i,2)/(4.0*Pe))
        else
          if(shear) then
            TORQUES(T_EXTERNAL,j,i,1)=0.0
            TORQUES(T_EXTERNAL,j,i,2)=-(3.0*alfa*Di(j,i,3)/(4.0*Pe))
            TORQUES(T_EXTERNAL,j,i,3)=( 3.0*alfa*Di(j,i,2)/(4.0*Pe))
          else
            TORQUES(T_EXTERNAL,j,i,1)=0.0
            TORQUES(T_EXTERNAL,j,i,2)=-(3.0*alfa*Di(j,i,3)/4.0)
            TORQUES(T_EXTERNAL,j,i,3)=( 3.0*alfa*Di(j,i,2)/4.0)
          end if
        end if
      end if

! posicao_campo = 4 ->  Applied field on the left side

      if(posicao_campo.eq.4) then
        if(gravidade) then
          TORQUES(T_EXTERNAL,j,i,1)=0.0
          TORQUES(T_EXTERNAL,j,i,2)=( 3.0*alfa*Di(j,i,3)/(4.0*Pe))
          TORQUES(T_EXTERNAL,j,i,3)=-(3.0*alfa*Di(j,i,2)/(4.0*Pe))
        else
          if(shear) then
            TORQUES(T_EXTERNAL,j,i,1)=0.0
            TORQUES(T_EXTERNAL,j,i,2)=( 3.0*alfa*Di(j,i,3)/(4.0*Pe))
            TORQUES(T_EXTERNAL,j,i,3)=-(3.0*alfa*Di(j,i,2)/(4.0*Pe))
          else
            TORQUES(T_EXTERNAL,j,i,1)=0.0
            TORQUES(T_EXTERNAL,j,i,2)=( 3.0*alfa*Di(j,i,3)/4.0)
            TORQUES(T_EXTERNAL,j,i,3)=-(3.0*alfa*Di(j,i,2)/4.0)
          end if
        end if
      end if

    end do
  end do
 !$OMP END PARALLEL DO
end subroutine torque_externo

!*************************************************!
! 		     SIMMSUS			  ! 
!SUBROUTINE: rotating_field			  !					         
!Last update: 16/07/2023			  !
!*************************************************!

!*************************************************!
! Subroutine resposible for computing magnetic    !
! torques due to an external rotating field	  !
!*************************************************!

subroutine rotating_field(alfa, wt)
  implicit none
  integer :: auxiliary
  real    :: alfa, wt
  integer :: i, j

! This subroutine may consider a magnetic fluidized 
! bed mixing magnetic and non-magnetic particles, 
! the logical variable "mistura" activates this po-
! ssibility. If mistura = TRUE then we have to set 
! zero dipoles for a certain percentage "percentual" 
! of the particles.

  if(mistura)then
    auxiliary = int(percentual*N) + 1
  else
    auxiliary = 1
  end if

 !$OMP PARALLEL DO
  do j=1,rea
    do i=auxiliary,N

! Rotating field on the upper side

      if(gravidade) then
        TORQUES(T_EXTERNAL,j,i,1)=(3.0*alfa/(4.0*Pe))*( Di(j,i,2)*cos(wt) - Di(j,i,3)*sin(wt) )
        TORQUES(T_EXTERNAL,j,i,2)=(3.0*alfa/(4.0*Pe))*( - Di(j,i,1)*cos(wt) )
        TORQUES(T_EXTERNAL,j,i,3)=(3.0*alfa/(4.0*Pe))*(   Di(j,i,1)*sin(wt) )
      else
        if(shear) then
          TORQUES(T_EXTERNAL,j,i,1)=(3.0*alfa/(4.0*Pe))*( Di(j,i,2)*cos(wt) - Di(j,i,3)*sin(wt) )
          TORQUES(T_EXTERNAL,j,i,2)=(3.0*alfa/(4.0*Pe))*( - Di(j,i,1)*cos(wt) )
          TORQUES(T_EXTERNAL,j,i,3)=(3.0*alfa/(4.0*Pe))*(   Di(j,i,1)*sin(wt) )
        else
          TORQUES(T_EXTERNAL,j,i,1)=(3.0*alfa/4.0)*( Di(j,i,2)*cos(wt) - Di(j,i,3)*sin(wt) )
          TORQUES(T_EXTERNAL,j,i,2)=(3.0*alfa/4.0)*( - Di(j,i,1)*cos(wt) )
          TORQUES(T_EXTERNAL,j,i,3)=(3.0*alfa/4.0)*(   Di(j,i,1)*sin(wt) )
        end if
      end if
    end do
  end do
 !$OMP END PARALLEL DO

end subroutine rotating_field

!*************************************************!
!                      SIMMSUS                    !
! SUBROUTINE: sum_torques                         !
!*************************************************!
! Total torque on each particle: sum of the slots !
! of the torque ledger TORQUES (the Brownian slot !
! only when Brownian motion is on)                !
!*************************************************!

subroutine sum_torques
  implicit none
  integer :: i, j, m, c, mlast

  if (browniano) then
    mlast = N_TORQUE_SLOTS
  else
    mlast = T_BROWNIAN - 1
  end if

  do j = 1, rea
    do i = 1, N
      do c = 1, 3
        Tt(j,i,c) = TORQUES(1,j,i,c)
        do m = 2, mlast
          Tt(j,i,c) = Tt(j,i,c) + TORQUES(m,j,i,c)
        end do
      end do
    end do
  end do
end subroutine sum_torques

!*************************************************!
! 		     SIMMSUS			  !
!SUBROUTINE: dipolar_prefactors			  !
!*************************************************!
! Single place where the coefficients of the dipo-!
! lar forces and torques are derived from lambda  !
! (alpha2) and the time scale (see variables.f90).!
! Used by the direct and the Ewald paths.         !
!*************************************************!
subroutine dipolar_prefactors
  implicit none
  real :: pestar

  if (gravidade .or. shear) then
    pestar = Pe
  else
    pestar = 1.0
  end if

  lambda_force  = 24.0*alpha2/pestar
  lambda_torque =  6.0*alpha2/pestar
end subroutine dipolar_prefactors

end module magnetic_module
