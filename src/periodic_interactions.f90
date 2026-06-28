module periodic_interactions_module

use variables
use subroutines, only: interpola_reciproco

implicit none

contains

!*************************************************!
! 		     SIMMSUS			  !
!SUBROUTINE: periodic_interactions		  !
!Last update: 25/06/2026			  !
!*************************************************!

!*************************************************!
! Suroutine responsible for computing properly all!
! periodic interactions. 			  !
!						  !
! This subroutine is called whenever the program  !
! identifies the presence of any periodic interac-!
! tion. These periodic interactions can be of the !
! following kinds:				  !
!						  !
! 1 - Long range hydrodynamic interactions	  !
! 2 - Long range periodic magnetic torques        !
! 3 - Long range periodic magnetic forces  	  !
!						  !
! This is probably the most expensive and complex !
! subroutine in this code.			  !
!*************************************************!

subroutine periodic_interactions(k)
 implicit none
 integer, intent(in) :: k

!------------------- cutoff parameters -------------------
 logical :: cutoff
 real :: Y1H, Y2H, Y1M, Y2M
 real :: rcut_h, rcut_h2, kcut_h
 real :: rcut_m, rcut_m2, kcut_m
 real :: rcut_max, kcut_max
!--------------------------------------------------------------------------------------------

! local variables
 real    :: mobilidade_self(3,3), mobilidade1(3,3), mobilidade2(3,3)
 real    :: coeficiente1, coeficiente2, coeficiente3, coeficiente4
 real    :: coeficiente5, coeficiente6, coeficiente7, coeficiente8
 real    :: rn(3)
 integer :: aux_periodico
 integer :: q, i, s, j, a, d
 integer, parameter :: dmin = 2, dmax = 9999
 real    :: eps, diferenca_interpol1, lambda_local
 real    :: rijx, rijy, rijz
 real    :: Tx, Ty, Tz, T2, diag_caixa, r2, modrij
 real    :: kr, kr2, modk
 real    :: termo1, termo2, termo3, termo4, termo5
 real :: kondax, konday, kondaz
 real :: knormalx, knormaly, knormalz

! local acumulators for GPU parallelization

real :: ux_real_local, uy_real_local, uz_real_local
real :: ux_recip_local, uy_recip_local, uz_recip_local
real :: fx_real_local, fy_real_local, fz_real_local
real :: fx_recip_local, fy_recip_local, fz_recip_local
real :: tx_real_local, ty_real_local, tz_real_local
real :: tx_recip_local, ty_recip_local, tz_recip_local

! local variables for optimization of the reciprocal space calculation

real :: konda_x_s(27), konda_y_s(27), konda_z_s(27)
real :: knormal_x_s(27), knormal_y_s(27), knormal_z_s(27)
real :: modk_s(27)
real :: coef3_s(27), coef7_s(27), coef8_s(27)
integer :: aux_periodico_s(27)

! OBS: cof1..cof8, FT, ILF, ILR, etc. come from 'use variables'

! robust numerical values
 eps = max(1.0e-12, tiny(1.0))


! ----------------- cutoff choice ----------------
 cutoff = .true.

! Cutoffs for hydrodynamic interactions
 Y1H = 4.5          ! rcut_h = Y1H/qsi
 Y2H = 6.5          ! kcut_h = 2*qsi*Y2H

! Cutoffs for dipolar interactions
 Y1M = 4.5          ! rcut_m = Y1M/qsi
 Y2M = 10.0         ! kcut_m = 2*qsi*Y2M
! ----------------------------------------------------------------------------------------

if (cutoff) then ! Beginning of the conditional (cutoff)
 rcut_h  = Y1H / qsi
 kcut_h  = 2.0 * qsi * Y2H
 rcut_m  = Y1M / qsi
 kcut_m  = 2.0 * qsi * Y2M
else ! Alternative branch of the conditional (cutoff)
! just to avoid acidental usage (will not be used - conditional bypasses)
 rcut_h  = 0.0 ; kcut_h  = 0.0
 rcut_m  = 0.0 ; kcut_m  = 0.0
end if ! End of the conditional (cutoff)
 rcut_h2 = rcut_h*rcut_h
 rcut_m2 = rcut_m*rcut_m
 rcut_max = max(rcut_h, rcut_m)
 kcut_max = max(kcut_h, kcut_m)

 diag_caixa = sqrt(l*l + l*l + h*h)

!=================================== REAL SPACE ===================================!
do q=1,rea ! Beginning of the loop in "q"
do i=1,N ! Beginning of the loop in "i"

! ------------------- reseting some crictical variables -----------

ux_real_local = 0.0
uy_real_local = 0.0
uz_real_local = 0.0

fx_real_local = 0.0
fy_real_local = 0.0
fz_real_local = 0.0

tx_real_local = 0.0
ty_real_local = 0.0
tz_real_local = 0.0

! Self-mobility (do not depend on j,s)
if (ligaih) then ! Beginning of the conditional (ligaih)
 mobilidade_self = 0.0
do a=1,3 ! Beginning of the loop in "a"
 mobilidade_self(a,a)= 1.0 - (6.0*(pi**(-0.5))*qsi) + ((40.0/3.0)*(pi**(-0.5))*(qsi**3.0))
end do ! End of the loop in "a"
end if ! End of the conditional (ligaih)

do s=1,nb ! Beginning of the loop in "s"
do j=1,N ! Beginning of the loop in "j"

 aux_periodico = abs(ILF(s,1)) + abs(ILF(s,2)) + abs(ILF(s,3))

! Periodic translations
if (.not. shear) then ! Beginning of the conditional (.not. shear)
 Tx = ILF(s,1)*l
 Ty = ILF(s,2)*l
 Tz = ILF(s,3)*h
else ! Alternative branch of the conditional (.not. shear)
 Tx = ILF(s,1)*l
 Ty = (ILF(s,2)*l) + (k*ILF(s,3)*shearrate*dt)
 Tz = ILF(s,3)*h
end if ! End of the conditional (.not. shear)

! Culling by image box: only when cutoff = true
if (cutoff) then ! Beginning of the conditional (cutoff)
 T2 = Tx*Tx + Ty*Ty + Tz*Tz
 if (sqrt(T2) - diag_caixa > rcut_max) cycle
end if ! End of the conditional (cutoff)

! vector r_ij
 rijx = X(q,i,1) - (X(q,j,1) + Tx)
 rijy = X(q,i,2) - (X(q,j,2) + Ty)
 rijz = X(q,i,3) - (X(q,j,3) + Tz)

 r2 = rijx*rijx + rijy*rijy + rijz*rijz
 if (r2 <= 4.0) cycle         ! ignores internal sphere (r <= 2a)

 modrij = sqrt(r2)
if (modrij .ge. eps) then ! Beginning of the conditional (modrij .ge. eps)
 rn(1) = rijx/modrij
 rn(2) = rijy/modrij
 rn(3) = rijz/modrij
else ! Alternative branch of the conditional (modrij .ge. eps)
 rn = 0.0
end if ! End of the conditional (modrij .ge. eps)

 d = 1 + int(9999.0*(modrij-2.0)/((3.0**0.5)*l*(nb**(1.0/3.0))))
 if (d < dmin) d = dmin
 if (d > dmax) d = dmax
 diferenca_interpol1 = (modrij - cof1(1,d))

!======================= HIDRODINAMIC INTERACTIONS (real space) =======================!
if (ligaih) then ! Beginning of the conditional (ligaih)
if ( .not. cutoff ) then ! Beginning of the conditional ( .not. cutoff )
if (modrij.gt.2.0) then ! Beginning of the conditional (modrij.gt.2.0)
if (diferenca_interpol1.gt.0.0) then ! Beginning of the conditional (diferenca_interpol1.gt.0.0)
 coeficiente1 = cof1(2,d) + ((modrij-cof1(1,d)) / (cof1(1,d+1)-cof1(1,d))) * (cof1(2,d+1)-cof1(2,d))
 coeficiente2 = cof2(2,d) + ((modrij-cof2(1,d)) / (cof2(1,d+1)-cof2(1,d))) * (cof2(2,d+1)-cof2(2,d))
else ! Alternative branch of the conditional (diferenca_interpol1.gt.0.0)
 coeficiente1 = cof1(2,d-1) + ((modrij-cof1(1,d-1)) / (cof1(1,d)-cof1(1,d-1))) * (cof1(2,d)-cof1(2,d-1))
 coeficiente2 = cof2(2,d-1) + ((modrij-cof2(1,d-1)) / (cof2(1,d)-cof2(1,d-1))) * (cof2(2,d)-cof2(2,d-1))
end if ! End of the conditional (diferenca_interpol1.gt.0.0)

 mobilidade1(1,1)=coeficiente1 + coeficiente2*(rn(1)*rn(1))
 mobilidade1(1,2)=coeficiente2*(rn(1)*rn(2))
 mobilidade1(1,3)=coeficiente2*(rn(1)*rn(3))
 mobilidade1(2,1)=coeficiente2*(rn(2)*rn(1))
 mobilidade1(2,2)=coeficiente1 + coeficiente2*(rn(2)*rn(2))
 mobilidade1(2,3)=coeficiente2*(rn(2)*rn(3))
 mobilidade1(3,1)=coeficiente2*(rn(3)*rn(1))
 mobilidade1(3,2)=coeficiente2*(rn(3)*rn(2))
 mobilidade1(3,3)=coeficiente1 + coeficiente2*(rn(3)*rn(3))

 ux_real_local= ux_real_local + mobilidade1(1,1)*FT(q,j,1)+mobilidade1(1,2)*FT(q,j,2)+mobilidade1(1,3)*FT(q,j,3)
 uy_real_local= uy_real_local + mobilidade1(2,1)*FT(q,j,1)+mobilidade1(2,2)*FT(q,j,2)+mobilidade1(2,3)*FT(q,j,3)
 uz_real_local= uz_real_local + mobilidade1(3,1)*FT(q,j,1)+mobilidade1(3,2)*FT(q,j,2)+mobilidade1(3,3)*FT(q,j,3)
 
end if ! End of the conditional (modrij.gt.2.0)
else ! Alternative branch of the conditional ( .not. cutoff )
if (modrij.gt.2.0 .and. r2 <= rcut_h2) then ! Beginning of the conditional (modrij.gt.2.0 .and. r2 <= rcut_h2)
if (diferenca_interpol1.gt.0.0) then ! Beginning of the conditional (diferenca_interpol1.gt.0.0)
 coeficiente1 = cof1(2,d) + ((modrij-cof1(1,d)) / (cof1(1,d+1)-cof1(1,d))) * (cof1(2,d+1)-cof1(2,d))
 coeficiente2 = cof2(2,d) + ((modrij-cof2(1,d)) / (cof2(1,d+1)-cof2(1,d))) * (cof2(2,d+1)-cof2(2,d))
else ! Alternative branch of the conditional (diferenca_interpol1.gt.0.0)
 coeficiente1 = cof1(2,d-1) + ((modrij-cof1(1,d-1)) / (cof1(1,d)-cof1(1,d-1))) * (cof1(2,d)-cof1(2,d-1))
 coeficiente2 = cof2(2,d-1) + ((modrij-cof2(1,d-1)) / (cof2(1,d)-cof2(1,d-1))) * (cof2(2,d)-cof2(2,d-1))
end if ! End of the conditional (diferenca_interpol1.gt.0.0)

 mobilidade1(1,1)=coeficiente1 + coeficiente2*(rn(1)*rn(1))
 mobilidade1(1,2)=coeficiente2*(rn(1)*rn(2))
 mobilidade1(1,3)=coeficiente2*(rn(1)*rn(3))
 mobilidade1(2,1)=coeficiente2*(rn(2)*rn(1))
 mobilidade1(2,2)=coeficiente1 + coeficiente2*(rn(2)*rn(2))
 mobilidade1(2,3)=coeficiente2*(rn(2)*rn(3))
 mobilidade1(3,1)=coeficiente2*(rn(3)*rn(1))
 mobilidade1(3,2)=coeficiente2*(rn(3)*rn(2))
 mobilidade1(3,3)=coeficiente1 + coeficiente2*(rn(3)*rn(3))

 ux_real_local= ux_real_local + mobilidade1(1,1)*FT(q,j,1)+mobilidade1(1,2)*FT(q,j,2)+mobilidade1(1,3)*FT(q,j,3)
 uy_real_local= uy_real_local + mobilidade1(2,1)*FT(q,j,1)+mobilidade1(2,2)*FT(q,j,2)+mobilidade1(2,3)*FT(q,j,3)
 uz_real_local= uz_real_local + mobilidade1(3,1)*FT(q,j,1)+mobilidade1(3,2)*FT(q,j,2)+mobilidade1(3,3)*FT(q,j,3)
end if ! End of the conditional (modrij.gt.2.0 .and. r2 <= rcut_h2)
end if ! End of the conditional ( .not. cutoff )
end if ! End of the conditional (ligaih)

!======================= MAGNETIC TORQUES (real space) =======================!
if (tmagper) then ! Beginning of the conditional (tmagper)
if ( .not. cutoff ) then ! Beginning of the conditional ( .not. cutoff )
if (modrij.gt.2.0) then ! Beginning of the conditional (modrij.gt.2.0)

if (diferenca_interpol1.gt.0.0) then 
 coeficiente4=cof4(2,d) + ((modrij-cof4(1,d)) / (cof4(1,d+1)-cof4(1,d))) * (cof4(2,d+1)-cof4(2,d))
 coeficiente5=cof5(2,d) + ((modrij-cof5(1,d)) / (cof5(1,d+1)-cof5(1,d))) * (cof5(2,d+1)-cof5(2,d))
else
 coeficiente4=cof4(2,d-1) + ((modrij-cof4(1,d-1)) / (cof4(1,d)-cof4(1,d-1))) * (cof4(2,d)-cof4(2,d-1))
 coeficiente5=cof5(2,d-1) + ((modrij-cof5(1,d-1)) / (cof5(1,d)-cof5(1,d-1))) * (cof5(2,d)-cof5(2,d-1))
end if 

 termo5 = 0.0
 termo2 = (Di(q,j,1)*rijx) + (Di(q,j,2)*rijy) + (Di(q,j,3)*rijz)

if (gravidade) then ! Beginning of the conditional (gravidade)
 lambda_local=alpha2*6.0*pi/Pe
else ! Alternative branch of the conditional (gravidade)
 lambda_local=alpha2*6.0*pi
end if ! End of the conditional (gravidade)

 termo1 = (Di(q,i,3)*Di(q,j,2))-(Di(q,i,2)*Di(q,j,3))
 termo3 = (Di(q,i,2)*rijz)-(Di(q,i,3)*rijy)
 tx_real_local = tx_real_local + lambda_local*((termo1*coeficiente4)+(termo2*termo3*coeficiente5) + termo5*termo1)

 termo1 = (Di(q,i,1)*Di(q,j,3))-(Di(q,i,3)*Di(q,j,1))
 termo3 = (Di(q,i,3)*rijx)-(Di(q,i,1)*rijz)
 ty_real_local = ty_real_local + lambda_local*((termo1*coeficiente4)+(termo2*termo3*coeficiente5) + termo5*termo1)

 termo1 = (Di(q,i,2)*Di(q,j,1))-(Di(q,i,1)*Di(q,j,2))
 termo3 = (Di(q,i,1)*rijy)-(Di(q,i,2)*rijx)
 tz_real_local = tz_real_local + lambda_local*((termo1*coeficiente4)+(termo2*termo3*coeficiente5) + termo5*termo1)
end if ! End of the conditional (modrij.gt.2.0)
else ! Alternative branch of the conditional ( .not. cutoff )
if (modrij.gt.2.0 .and. r2 <= rcut_m2) then ! Beginning of the conditional (modrij.gt.2.0 .and. r2 <= rcut_m2)
if (diferenca_interpol1.gt.0.0) then ! Beginning of the conditional (diferenca_interpol1.gt.0.0)
 coeficiente4=cof4(2,d) + ((modrij-cof4(1,d)) / (cof4(1,d+1)-cof4(1,d))) * (cof4(2,d+1)-cof4(2,d))
 coeficiente5=cof5(2,d) + ((modrij-cof5(1,d)) / (cof5(1,d+1)-cof5(1,d))) * (cof5(2,d+1)-cof5(2,d))
else ! Alternative branch of the conditional (diferenca_interpol1.gt.0.0)
 coeficiente4=cof4(2,d-1) + ((modrij-cof4(1,d-1)) / (cof4(1,d)-cof4(1,d-1))) * (cof4(2,d)-cof4(2,d-1))
 coeficiente5=cof5(2,d-1) + ((modrij-cof5(1,d-1)) / (cof5(1,d)-cof5(1,d-1))) * (cof5(2,d)-cof5(2,d-1))
end if ! End of the conditional (diferenca_interpol1.gt.0.0)
 termo5 = 0.0
 termo2 = (Di(q,j,1)*rijx) + (Di(q,j,2)*rijy) + (Di(q,j,3)*rijz)

if (gravidade) then ! Beginning of the conditional (gravidade)
 lambda_local=alpha2*6.0*pi/Pe
else ! Alternative branch of the conditional (gravidade)
 lambda_local=alpha2*6.0*pi
end if ! End of the conditional (gravidade)

 termo1 = (Di(q,i,3)*Di(q,j,2))-(Di(q,i,2)*Di(q,j,3))
 termo3 = (Di(q,i,2)*rijz)-(Di(q,i,3)*rijy)
 tx_real_local = tx_real_local + lambda_local*((termo1*coeficiente4)+(termo2*termo3*coeficiente5) + termo5*termo1)

 termo1 = (Di(q,i,1)*Di(q,j,3))-(Di(q,i,3)*Di(q,j,1))
 termo3 = (Di(q,i,3)*rijx)-(Di(q,i,1)*rijz)
 ty_real_local = ty_real_local + lambda_local*((termo1*coeficiente4)+(termo2*termo3*coeficiente5) + termo5*termo1)

 termo1 = (Di(q,i,2)*Di(q,j,1))-(Di(q,i,1)*Di(q,j,2))
 termo3 = (Di(q,i,1)*rijy)-(Di(q,i,2)*rijx)
 tz_real_local = tz_real_local + lambda_local*((termo1*coeficiente4)+(termo2*termo3*coeficiente5) + termo5*termo1)
end if ! End of the conditional (modrij.gt.2.0 .and. r2 <= rcut_m2)
end if ! End of the conditional ( .not. cutoff )
end if ! End of the conditional (tmagper)

!======================= MAGNETIC FORCES (real space) =======================!
if (fmagper) then ! Beginning of the conditional (fmagper)
if ( .not. cutoff ) then ! Beginning of the conditional ( .not. cutoff )
if (modrij.gt.2.0) then ! Beginning of the conditional (modrij.gt.2.0)

if (diferenca_interpol1.gt.0.0) then 
 coeficiente6=cof6(2,d) + ((modrij-cof6(1,d)) / (cof6(1,d+1)-cof6(1,d))) * (cof6(2,d+1)-cof6(2,d))
else 
 coeficiente6=cof6(2,d-1) + ((modrij-cof6(1,d-1)) / (cof6(1,d)-cof6(1,d-1))) * (cof6(2,d)-cof6(2,d-1))
end if 

if (gravidade) then ! Beginning of the conditional (gravidade)
 lambda_local=alpha2*8.0*pi/Pe
else ! Alternative branch of the conditional (gravidade)
 lambda_local=alpha2*8.0*pi
end if ! End of the conditional (gravidade)

! (di.dj)rij_x
 termo1 = ( (Di(q,i,1)*Di(q,j,1)) + (Di(q,i,2)*Di(q,j,2)) + (Di(q,i,3)*Di(q,j,3)) ) * rijx
! (dj.rij)di_x
 termo3 = ( (Di(q,j,1)*rijx) + (Di(q,j,2)*rijy) + (Di(q,j,3)*rijz) ) * Di(q,i,1)
! (di.rij)dj_x
 termo2 = ( (Di(q,i,1)*rijx) + (Di(q,i,2)*rijy) + (Di(q,i,3)*rijz) ) * Di(q,j,1)
! ((di.rij)(dj.rij)) rij_x
 termo4 = ( ( Di(q,i,1)*rijx + Di(q,i,2)*rijy + Di(q,i,3)*rijz ) &
 *( Di(q,j,1)*rijx + Di(q,j,2)*rijy + Di(q,j,3)*rijz ) )*rijx

 fx_real_local = fx_real_local + lambda_local*( ((termo1+termo2+termo3)*coeficiente5) - termo4*coeficiente6 )

! y
 termo1 = ( (Di(q,i,1)*Di(q,j,1)) + (Di(q,i,2)*Di(q,j,2)) + (Di(q,i,3)*Di(q,j,3)) ) * rijy
 termo3 = ( (Di(q,j,1)*rijx) + (Di(q,j,2)*rijy) + (Di(q,j,3)*rijz) ) * Di(q,i,2)
 termo2 = ( (Di(q,i,1)*rijx) + (Di(q,i,2)*rijy) + (Di(q,i,3)*rijz) ) * Di(q,j,2)
 termo4 = ( ( Di(q,i,1)*rijx + Di(q,i,2)*rijy + Di(q,i,3)*rijz ) &
 *( Di(q,j,1)*rijx + Di(q,j,2)*rijy + Di(q,j,3)*rijz ) )* rijy

 fy_real_local = fy_real_local + lambda_local*( ((termo1+termo2+termo3)*coeficiente5) - termo4*coeficiente6 )

! z
 termo1 = ( (Di(q,i,1)*Di(q,j,1)) + (Di(q,i,2)*Di(q,j,2)) + (Di(q,i,3)*Di(q,j,3)) ) * rijz
 termo3 = ( (Di(q,j,1)*rijx) + (Di(q,j,2)*rijy) + (Di(q,j,3)*rijz) ) * Di(q,i,3)
 termo2 = ( (Di(q,i,1)*rijx) + (Di(q,i,2)*rijy) + (Di(q,i,3)*rijz) ) * Di(q,j,3)
 termo4 = ( ( Di(q,i,1)*rijx + Di(q,i,2)*rijy + Di(q,i,3)*rijz ) &
 *( Di(q,j,1)*rijx + Di(q,j,2)*rijy + Di(q,j,3)*rijz ) )*rijz

 fz_real_local = fz_real_local + lambda_local*( ((termo1+termo2+termo3)*coeficiente5) - termo4*coeficiente6 )
end if ! End of the conditional (modrij.gt.2.0)

else ! Alternative branch of the conditional ( .not. cutoff )

if (modrij.gt.2.0 .and. r2 <= rcut_m2) then ! Beginning of the conditional (modrij.gt.2.0 .and. r2 <= rcut_m2)

if (diferenca_interpol1.gt.0.0) then 
 coeficiente6=cof6(2,d) + ((modrij-cof6(1,d)) / (cof6(1,d+1)-cof6(1,d))) * (cof6(2,d+1)-cof6(2,d))
else
 coeficiente6=cof6(2,d-1) + ((modrij-cof6(1,d-1)) / (cof6(1,d)-cof6(1,d-1))) * (cof6(2,d)-cof6(2,d-1))
end if 

if (gravidade) then ! Beginning of the conditional (gravidade)
 lambda_local=alpha2*8.0*pi/Pe
else ! Alternative branch of the conditional (gravidade)
 lambda_local=alpha2*8.0*pi
end if ! End of the conditional (gravidade)

! x
 termo1 = ( (Di(q,i,1)*Di(q,j,1)) + (Di(q,i,2)*Di(q,j,2)) + (Di(q,i,3)*Di(q,j,3)) ) * rijx
 termo3 = ( (Di(q,j,1)*rijx) + (Di(q,j,2)*rijy) + (Di(q,j,3)*rijz) ) * Di(q,i,1)
 termo2 = ( (Di(q,i,1)*rijx) + (Di(q,i,2)*rijy) + (Di(q,i,3)*rijz) ) * Di(q,j,1)
 termo4 = ( ( Di(q,i,1)*rijx + Di(q,i,2)*rijy + Di(q,i,3)*rijz ) &
 *( Di(q,j,1)*rijx + Di(q,j,2)*rijy + Di(q,j,3)*rijz ) )* rijx

 fx_real_local = fx_real_local + lambda_local*( ((termo1+termo2+termo3)*coeficiente5) - termo4*coeficiente6 )

! y
 termo1 = ( (Di(q,i,1)*Di(q,j,1)) + (Di(q,i,2)*Di(q,j,2)) + (Di(q,i,3)*Di(q,j,3)) ) * rijy
 termo3 = ( (Di(q,j,1)*rijx) + (Di(q,j,2)*rijy) + (Di(q,j,3)*rijz) ) * Di(q,i,2)
 termo2 = ( (Di(q,i,1)*rijx) + (Di(q,i,2)*rijy) + (Di(q,i,3)*rijz) ) * Di(q,j,2)
 termo4 = ( ( Di(q,i,1)*rijx + Di(q,i,2)*rijy + Di(q,i,3)*rijz ) &
 *( Di(q,j,1)*rijx + Di(q,j,2)*rijy + Di(q,j,3)*rijz ) )*rijy

 fy_real_local = fy_real_local + lambda_local*( ((termo1+termo2+termo3)*coeficiente5) - termo4*coeficiente6 )

! z
 termo1 = ( (Di(q,i,1)*Di(q,j,1)) + (Di(q,i,2)*Di(q,j,2)) + (Di(q,i,3)*Di(q,j,3)) ) * rijz
 termo3 = ( (Di(q,j,1)*rijx) + (Di(q,j,2)*rijy) + (Di(q,j,3)*rijz) ) * Di(q,i,3)
 termo2 = ( (Di(q,i,1)*rijx) + (Di(q,i,2)*rijy) + (Di(q,i,3)*rijz) ) * Di(q,j,3)
 termo4 = ( ( Di(q,i,1)*rijx + Di(q,i,2)*rijy + Di(q,i,3)*rijz ) &
 *( Di(q,j,1)*rijx + Di(q,j,2)*rijy + Di(q,j,3)*rijz ) )* rijz

 fz_real_local = fz_real_local + lambda_local*( ((termo1+termo2+termo3)*coeficiente5) - termo4*coeficiente6 )
end if ! End of the conditional (modrij.gt.2.0 .and. r2 <= rcut_m2)
end if ! End of the conditional ( .not. cutoff )
end if ! End of the conditional (fmagper)

end do ! End of the loop in "j"
end do ! End of the loop in "s"

! Realspace contributions
if (ligaih) then ! Beginning of the conditional (ligaih)
 U(q,i,1)=mobilidade_self(1,1)*FT(q,i,1) + ux_real_local
 U(q,i,2)=mobilidade_self(2,2)*FT(q,i,2) + uy_real_local
 U(q,i,3)=mobilidade_self(3,3)*FT(q,i,3) + uz_real_local
end if ! End of the conditional (ligaih)


if (fmagper) then ! Beginning of the conditional (fmagper)
 FORCAS(4,q,i,1)=fx_real_local
 FORCAS(4,q,i,2)=fy_real_local
 FORCAS(4,q,i,3)=fz_real_local
end if ! End of the conditional (fmagper)
if (tmagper) then ! Beginning of the conditional (tmagper)
 TORQUES(1,q,i,1)=tx_real_local
 TORQUES(1,q,i,2)=ty_real_local
 TORQUES(1,q,i,3)=tz_real_local
end if ! End of the conditional (tmagper)

end do ! End of the loop in "i"
end do ! End of the loop in "q"

!=================================== FOURIER SPACE ===================================!

!=========================== PRECOMPUTE RECIPROCAL SPACE =============================!

do s = 1, nbr ! Beginning of the precompute loop in "s"

 aux_periodico_s(s) = abs(ILR(s,1)) + abs(ILR(s,2)) + abs(ILR(s,3))

 konda_x_s(s) = ILR(s,1)*2.0*pi/l
 konda_y_s(s) = ILR(s,2)*2.0*pi/l
 konda_z_s(s) = ILR(s,3)*2.0*pi/h

 modk_s(s) = sqrt(konda_x_s(s)*konda_x_s(s) + &
                  konda_y_s(s)*konda_y_s(s) + &
                  konda_z_s(s)*konda_z_s(s))

 if (modk_s(s) /= 0.0) then
  knormal_x_s(s) = konda_x_s(s)/modk_s(s)
  knormal_y_s(s) = konda_y_s(s)/modk_s(s)
  knormal_z_s(s) = konda_z_s(s)/modk_s(s)

  call interpola_reciproco(nbr,cof3,cof3,coef3_s(s),modk_s(s),l)
  call interpola_reciproco(nbr,cof3,cof7,coef7_s(s),modk_s(s),l)
  call interpola_reciproco(nbr,cof3,cof8,coef8_s(s),modk_s(s),l)
 else
  knormal_x_s(s) = 0.0
  knormal_y_s(s) = 0.0
  knormal_z_s(s) = 0.0

  coef3_s(s) = 0.0
  coef7_s(s) = 0.0
  coef8_s(s) = 0.0
 end if

end do ! End of the precompute loop in "s"

do q=1,rea ! Beginning of the loop in "q"
do i=1,N ! Beginning of the loop in "i"

! --------- Reseting crictical values for GPU parallelization -----------

ux_recip_local = 0.0
uy_recip_local = 0.0
uz_recip_local = 0.0

fx_recip_local = 0.0
fy_recip_local = 0.0
fz_recip_local = 0.0

tx_recip_local = 0.0
ty_recip_local = 0.0
tz_recip_local = 0.0

do s=1,nbr ! Beginning of the loop in "s"
do j=1,N ! Beginning of the loop in "j"

aux_periodico = aux_periodico_s(s)
if (aux_periodico.eq.0) cycle

rijx = X(q,i,1) - X(q,j,1)
rijy = X(q,i,2) - X(q,j,2)
rijz = X(q,i,3) - X(q,j,3)

modrij = sqrt(rijx*rijx + rijy*rijy + rijz*rijz)

if (modrij .ne. 0.0) then
 rn(1) = rijx/modrij
 rn(2) = rijy/modrij
 rn(3) = rijz/modrij
else
 rn = 0.0
end if

kondax = konda_x_s(s)
konday = konda_y_s(s)
kondaz = konda_z_s(s)

modk = modk_s(s)
if (modk == 0.0) cycle

if (cutoff) then
 if (modk > kcut_max) cycle
end if

knormalx = knormal_x_s(s)
knormaly = knormal_y_s(s)
knormalz = knormal_z_s(s)

coeficiente3 = coef3_s(s)
coeficiente7 = coef7_s(s)
coeficiente8 = coef8_s(s)

!----------------------- HIDRODYNAMICS (reciprocal space) -----------------------!
if (ligaih) then ! Beginning of the conditional (ligaih)
if ( .not. cutoff .or. modk <= kcut_h ) then ! Beginning of the conditional ( .not. cutoff .or. modk <= kcut_h )

 mobilidade2(1,1)=coeficiente3*(1.0 - knormalx*knormalx)
 mobilidade2(1,2)=coeficiente3*(-knormalx*knormaly)
 mobilidade2(1,3)=coeficiente3*(-knormalx*knormalz)
 mobilidade2(2,1)=coeficiente3*(-knormaly*knormalx)
 mobilidade2(2,2)=coeficiente3*(1.0 - knormaly*knormaly)
 mobilidade2(2,3)=coeficiente3*(- knormaly*knormalz)
 mobilidade2(3,1)=coeficiente3*(-knormalz*knormalx)
 mobilidade2(3,2)=coeficiente3*(-knormalz*knormaly)
 mobilidade2(3,3)=coeficiente3*(1.0 - knormalz*knormalz)

 kr  = (knormalx*rn(1)) + (knormaly*rn(2)) + (knormalz*rn(3))
 kr2 = cos((kondax*rijx)+(konday*rijy)+(kondaz*rijz))

 ux_recip_local = ux_recip_local + &
 kr*(mobilidade2(1,1)*FT(q,j,1)+mobilidade2(1,2)*FT(q,j,2)+mobilidade2(1,3)*FT(q,j,3))
 
 uy_recip_local= uy_recip_local + &
 kr*(mobilidade2(2,1)*FT(q,j,1)+mobilidade2(2,2)*FT(q,j,2)+mobilidade2(2,3)*FT(q,j,3))
 
 uz_recip_local= uz_recip_local + &
 kr*(mobilidade2(3,1)*FT(q,j,1)+mobilidade2(3,2)*FT(q,j,2)+mobilidade2(3,3)*FT(q,j,3))
 
end if ! End of the conditional ( .not. cutoff .or. modk <= kcut_h )
end if ! End of the conditional (ligaih)

!----------------------- MAGNETIC TORQUES  (reciprocal space) -----------------------!
if (tmagper) then ! Beginning of the conditional (tmagper)
if ( .not. cutoff .or. modk <= kcut_m ) then ! Beginning of the conditional ( .not. cutoff .or. modk <= kcut_m )
 kr2 = (kondax*rijx) + (konday*rijy) + (kondaz*rijz)

 termo2 = (Di(q,j,1)*kondax)+(Di(q,j,2)*konday)+(Di(q,j,3)*kondaz)

if (gravidade) then ! Beginning of the conditional (gravidade)
 lambda_local=alpha2*6.0*pi/Pe
else ! Alternative branch of the conditional (gravidade)
 lambda_local=alpha2*6.0*pi
end if ! End of the conditional (gravidade)

 termo1=(Di(q,i,2)*kondaz)-(Di(q,i,3)*konday)
 tx_recip_local =  tx_recip_local + lambda_local*(coeficiente7*(termo1*termo2)*cos(kr2))
 termo1=(Di(q,i,3)*kondax)-(Di(q,i,1)*kondaz)
 ty_recip_local =  ty_recip_local +lambda_local*(coeficiente7*(termo1*termo2)*cos(kr2))
 termo1=(Di(q,i,1)*konday)-(Di(q,i,2)*kondax)
 tz_recip_local =  tz_recip_local +lambda_local*(coeficiente7*(termo1*termo2)*cos(kr2))
end if ! End of the conditional ( .not. cutoff .or. modk <= kcut_m )
end if ! End of the conditional (tmagper)

!----------------------- MAGNETIC FORCES  (reciprocal space) -----------------------!
if (fmagper) then ! Beginning of the conditional (fmagper)
if ( .not. cutoff .or. modk <= kcut_m ) then ! Beginning of the conditional ( .not. cutoff .or. modk <= kcut_m )

 kr     = (kondax*rijx)+(konday*rijy)+(kondaz*rijz)
 termo1 = (Di(q,i,1)*kondax)+(Di(q,i,2)*konday)+(Di(q,i,3)*kondaz)
 termo2 = (Di(q,j,1)*kondax)+(Di(q,j,2)*konday)+(Di(q,j,3)*kondaz)

if (Pe.eq.0.0) then ! Beginning of the conditional (Pe.eq.0.0)
 lambda_local=alpha2*8.0
else ! Alternative branch of the conditional (Pe.eq.0.0)
 lambda_local=alpha2*8.0/Pe
end if ! End of the conditional (Pe.eq.0.0)

 fx_recip_local =  fx_recip_local + lambda_local*(coeficiente8*termo1*termo2*sin(kr))*kondax
 fy_recip_local =  fy_recip_local + lambda_local*(coeficiente8*termo1*termo2*sin(kr))*konday
 fz_recip_local =  fz_recip_local + lambda_local*(coeficiente8*termo1*termo2*sin(kr))*kondaz
end if ! End of the conditional ( .not. cutoff .or. modk <= kcut_m )
end if ! End of the conditional (fmagper)

end do ! End of the loop in "j"
end do ! End of the loop in "s"

! Reciprocal contributions
if (ligaih) then ! Beginning of the conditional (ligaih)
 U(q,i,1)= U(q,i,1) + ux_recip_local
 U(q,i,2)= U(q,i,2) + uy_recip_local
 U(q,i,3)= U(q,i,3) + uz_recip_local
end if ! End of the conditional (ligaih)

if (fmagper) then ! Beginning of the conditional (fmagper)
 FORCAS(4,q,i,1)=FORCAS(4,q,i,1) + fx_recip_local
 FORCAS(4,q,i,2)=FORCAS(4,q,i,2) + fy_recip_local
 FORCAS(4,q,i,3)=FORCAS(4,q,i,3) + fz_recip_local
end if ! End of the conditional (fmagper)
if (tmagper) then ! Beginning of the conditional (tmagper)
 TORQUES(1,q,i,1)=TORQUES(1,q,i,1) + tx_recip_local
 TORQUES(1,q,i,2)=TORQUES(1,q,i,2) + ty_recip_local
 TORQUES(1,q,i,3)=TORQUES(1,q,i,3) + tz_recip_local
end if ! End of the conditional (tmagper)

end do ! End of the loop in "i"
end do ! End of the loop in "q"
  
end subroutine periodic_interactions

end module periodic_interactions_module
