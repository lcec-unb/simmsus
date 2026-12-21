module periodic_interactions_module

use variables
use subroutines, only: interpola_reciproco

implicit none

! Brownian motion with hydrodynamic interactions: mobility matrix of every
! realization (periodic_mobility_matrix); tolerance, first and next groups of
! iterations and largest number of iterations of the square root; iterations
! used in the last step
real, allocatable, private :: mobility(:,:,:,:)
real(8), parameter :: lanczos_tol = 1.0d-3
integer, parameter :: lanczos_first = 8, lanczos_more = 2, lanczos_max = 60
integer :: lanczos_iterations = 0

contains

!***************************************************!
! Subroutine responsible for computing properly all !
! periodic interactions.                            !
!                                                   !
! This subroutine is called whenever the program    !
! identifies the presence of any periodic interac-  !
! tion. These periodic interactions can be of the   !
! following kinds:                                  !
!                                                   !
! 1 - Long range hydrodynamic interactions          !
! 2 - Long range periodic magnetic torques          !
! 3 - Long range periodic magnetic forces           !
!                                                   !
! This is probably the most expensive and complex   !
! subroutine in this code.                          !
!***************************************************!

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_interactions                 !
! Last update: 25/06/2026                           !
!***************************************************!

subroutine periodic_interactions(k)
 implicit none
 integer, intent(in) :: k

!---------------- cutoff parameters -----------------
 logical :: cutoff
 real :: rcut_h, rcut_h2, kcut_h
 real :: rcut_m, rcut_m2, kcut_m
 real :: rcut_max, kcut_max
 real :: diag_caixa
!----------------------------------------------------

! local variables for optimization of the           !
! reciprocal space calculation                      !

 real :: konda_x_s(nbr), konda_y_s(nbr), konda_z_s(nbr)
 real :: knormal_x_s(nbr), knormal_y_s(nbr), knormal_z_s(nbr)
 real :: modk_s(nbr)
 real :: coef3_s(nbr), coef7_s(nbr), coef8_s(nbr)
 integer :: aux_periodico_s(nbr)

!--------- cutoff choice and preprocessing ----------
 call periodic_setup_cutoffs(cutoff, rcut_h, rcut_h2, kcut_h, &
                             rcut_m, rcut_m2, kcut_m, &
                             rcut_max, kcut_max, diag_caixa)

!==================== REAL SPACE ====================
!$acc update device(X, FT, ILF, Di, cof1, cof2, cof4, cof5, cof6, cofov)
!$acc update device(ligaih, fmagper, tmagper, gravidade)
!$acc update device(alpha2, Pe, pi, lambda_force, lambda_torque)
 call periodic_real_space_kernel(k, cutoff, rcut_h2, rcut_m2, rcut_max, diag_caixa)
!$acc update self(U, FORCAS, TORQUES)

!================== FOURIER SPACE ===================

!=========== PRECOMPUTE RECIPROCAL SPACE ============
 call periodic_precompute_reciprocal(konda_x_s, konda_y_s, konda_z_s, &
                                     knormal_x_s, knormal_y_s, knormal_z_s, &
                                     modk_s, coef3_s, coef7_s, coef8_s, &
                                     aux_periodico_s)

!$acc update device(X, FT, ILF, Di, cof1, cof2, cof4, cof5, cof6, cofov)
!$acc update device(ligaih, fmagper, tmagper, gravidade)
!$acc update device(alpha2, Pe, pi, lambda_force, lambda_torque)
 call periodic_reciprocal_space_kernel(cutoff, kcut_h, kcut_m, kcut_max, &
                                konda_x_s, konda_y_s, konda_z_s, &
                                knormal_x_s, knormal_y_s, knormal_z_s, &
                                modk_s, coef3_s, coef7_s, coef8_s, &
                                aux_periodico_s)
!$acc update self(U, FORCAS, TORQUES)
  
end subroutine periodic_interactions

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINES: periodic_dipolar                     !
!              periodic_hydrodynamics               !
!***************************************************!
! Dipolar part (forces and torques) and hydrodynamic!
! part (velocities) of periodic_interactions, for   !
! runs with periodic magnetic forces: the forces    !
! must be known before the velocities are computed. !
! The kernels select what to compute by the flags   !
! ligaih, fmagper and tmagper.                      !
!***************************************************!

subroutine periodic_dipolar(k)
 implicit none
 integer, intent(in) :: k
 logical :: hydro

 hydro   = ligaih
 ligaih  = .false.
 call periodic_interactions(k)
 ligaih  = hydro

end subroutine periodic_dipolar

subroutine periodic_hydrodynamics(k)
 implicit none
 integer, intent(in) :: k
 logical :: forces, torques_on

 forces     = fmagper
 torques_on = tmagper
 fmagper    = .false.
 tmagper    = .false.
 call periodic_interactions(k)
 fmagper    = forces
 tmagper    = torques_on

end subroutine periodic_hydrodynamics

!====================================================
! Cutoff parameters and general geometric           !
! preprocessing.                                    !
!====================================================

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_setup_cutoffs                !
! Last update: 25/06/2026                           !
!***************************************************!

subroutine periodic_setup_cutoffs(cutoff, rcut_h, rcut_h2, kcut_h, &
                                  rcut_m, rcut_m2, kcut_m, &
                                  rcut_max, kcut_max, diag_caixa)
 implicit none
 logical, intent(out) :: cutoff
 real, intent(out) :: rcut_h, rcut_h2, kcut_h
 real, intent(out) :: rcut_m, rcut_m2, kcut_m
 real, intent(out) :: rcut_max, kcut_max
 real, intent(out) :: diag_caixa

 real :: Y1H, Y2H, Y1M, Y2M

!------------------ cutoff choice -------------------
 cutoff = .true.

! Cutoffs for hydrodynamic interactions             !
 Y1H = 4.5          ! rcut_h = Y1H/qsi
 Y2H = 6.5          ! kcut_h = 2*qsi*Y2H

! Cutoffs for dipolar interactions                  !
 Y1M = 4.5          ! rcut_m = Y1M/qsi
 Y2M = 10.0         ! kcut_m = 2*qsi*Y2M
!----------------------------------------------------

if (cutoff) then ! Beginning of the conditional (cutoff)
 rcut_h  = Y1H / qsi
 kcut_h  = 2.0 * qsi * Y2H
 rcut_m  = Y1M / qsi
 kcut_m  = 2.0 * qsi * Y2M
else ! Alternative branch of the conditional (cutoff)
! just to avoid acidental usage (will not be used - !
! conditional bypasses)                             !
 rcut_h  = 0.0 ; kcut_h  = 0.0
 rcut_m  = 0.0 ; kcut_m  = 0.0
end if ! End of the conditional (cutoff)
 rcut_h2 = rcut_h*rcut_h
 rcut_m2 = rcut_m*rcut_m
 rcut_max = max(rcut_h, rcut_m)
 kcut_max = max(kcut_h, kcut_m)

 diag_caixa = sqrt(l*l + l*l + h*h)

end subroutine periodic_setup_cutoffs


subroutine periodic_real_space_qi(k, q, i, cutoff, rcut_h2, rcut_m2, rcut_max, diag_caixa)
 implicit none
 !$acc routine seq
 integer, intent(in) :: k, q, i
 logical, intent(in) :: cutoff
 real, intent(in) :: rcut_h2, rcut_m2, rcut_max, diag_caixa

! local variables                                   !
 real    :: mobilidade_self(3,3)
 real    :: rn(3)
 integer :: aux_periodico
 integer :: s, j, a, d
 integer, parameter :: dmin = 2, dmax = 9999
 real    :: eps, diferenca_interpol1
 real    :: rijx, rijy, rijz
 real    :: Tx, Ty, Tz, T2, r2, modrij

! local acumulators for GPU parallelization         !
 real :: ux_real_local, uy_real_local, uz_real_local
 real :: fx_real_local, fy_real_local, fz_real_local
 real :: tx_real_local, ty_real_local, tz_real_local

! contribution of an overlapping pair               !
 real :: dux, duy, duz
 real :: dfx, dfy, dfz
 real :: dtx, dty, dtz

! robust numerical values                           !
 eps = max(1.0e-12, tiny(1.0))


!-------- reseting some crictical variables ---------

ux_real_local = 0.0
uy_real_local = 0.0
uz_real_local = 0.0

fx_real_local = 0.0
fy_real_local = 0.0
fz_real_local = 0.0

tx_real_local = 0.0
ty_real_local = 0.0
tz_real_local = 0.0

! Self-mobility (do not depend on j,s)              !
if (ligaih) then ! Beginning of the conditional (ligaih)
 mobilidade_self = 0.0
do a=1,3 ! Beginning of the loop in "a"
 mobilidade_self(a,a)= 1.0 - (6.0*(pi**(-0.5))*qsi) + ((40.0/3.0)*(pi**(-0.5))*(qsi**3.0))
end do ! End of the loop in "a"
end if ! End of the conditional (ligaih)

do s=1,nb ! Beginning of the loop in "s"
do j=1,N ! Beginning of the loop in "j"

 aux_periodico = abs(ILF(s,1)) + abs(ILF(s,2)) + abs(ILF(s,3))

! Periodic translations                             !
 Tx = ILF(s,1)*l
 Ty = ILF(s,2)*l
 Tz = ILF(s,3)*h

! Culling by image box: only when cutoff = true     !
if (cutoff) then ! Beginning of the conditional (cutoff)
 T2 = Tx*Tx + Ty*Ty + Tz*Tz
 if (sqrt(T2) - diag_caixa > rcut_max) cycle
end if ! End of the conditional (cutoff)

! vector r_ij                                       !
 rijx = X(q,i,1) - (X(q,j,1) + Tx)
 rijy = X(q,i,2) - (X(q,j,2) + Ty)
 rijz = X(q,i,3) - (X(q,j,3) + Tz)

! Lees-Edwards: the cells with ILF(s,3) = n are displaced by n*shear_offset
! in y. The separation is reduced to [-l/2,l/2] before adding Ty, so that the
! images kept are always the closest ones
if (shear) then ! Beginning of the conditional (shear)
 rijy = X(q,i,2) - X(q,j,2) - ILF(s,3)*shear_offset
 rijy = rijy - l*nint(rijy/l) - Ty
end if ! End of the conditional (shear)

 r2 = rijx*rijx + rijy*rijy + rijz*rijz

 if (j == i .and. aux_periodico == 0) cycle   ! self term

 modrij = sqrt(r2)
if (modrij .ge. eps) then ! Beginning of the conditional (modrij .ge. eps)
 rn(1) = rijx/modrij
 rn(2) = rijy/modrij
 rn(3) = rijz/modrij
else ! Alternative branch of the conditional (modrij .ge. eps)
 rn = 0.0
end if ! End of the conditional (modrij .ge. eps)

! Overlapping pair (r <= 2a)                        !
if (r2 <= 4.0) then
 call periodic_overlap_contrib(q, i, j, modrij, rn, dux, duy, duz, &
                               dtx, dty, dtz, dfx, dfy, dfz)
 ux_real_local = ux_real_local + dux
 uy_real_local = uy_real_local + duy
 uz_real_local = uz_real_local + duz
 fx_real_local = fx_real_local + dfx
 fy_real_local = fy_real_local + dfy
 fz_real_local = fz_real_local + dfz
 tx_real_local = tx_real_local + dtx
 ty_real_local = ty_real_local + dty
 tz_real_local = tz_real_local + dtz
 cycle
end if

 d = 1 + int(9999.0*(modrij-2.0)/((3.0**0.5)*l*(nb**(1.0/3.0))))
 if (d < dmin) d = dmin
 if (d > dmax) d = dmax
 diferenca_interpol1 = (modrij - cof1(1,d))

!====== HIDRODINAMIC INTERACTIONS (real space) ======
 call periodic_hydrodynamic_real(q, j, cutoff, modrij, r2, rcut_h2, d, &
                                 diferenca_interpol1, rn, &
                                 ux_real_local, uy_real_local, uz_real_local)

!========== MAGNETIC TORQUES (real space) ===========
 call periodic_magnetic_torques_real(q, i, j, cutoff, modrij, r2, rcut_m2, d, &
                                     diferenca_interpol1, rijx, rijy, rijz, &
                                     tx_real_local, ty_real_local, tz_real_local)


!=========== MAGNETIC FORCES (real space) ===========
 call periodic_magnetic_forces_real(q, i, j, cutoff, modrij, r2, rcut_m2, d, &
                                    diferenca_interpol1, rijx, rijy, rijz, &
                                    fx_real_local, fy_real_local, fz_real_local)

end do ! End of the loop in "j"
end do ! End of the loop in "s"

! Realspace contributions                           !
if (ligaih) then ! Beginning of the conditional (ligaih)
 U(q,i,1)=mobilidade_self(1,1)*FT(q,i,1) + ux_real_local
 U(q,i,2)=mobilidade_self(2,2)*FT(q,i,2) + uy_real_local
 U(q,i,3)=mobilidade_self(3,3)*FT(q,i,3) + uz_real_local
end if ! End of the conditional (ligaih)

if (fmagper) then ! Beginning of the conditional (fmagper)
 FORCAS(F_DIPOLAR,q,i,1)=fx_real_local
 FORCAS(F_DIPOLAR,q,i,2)=fy_real_local
 FORCAS(F_DIPOLAR,q,i,3)=fz_real_local
end if ! End of the conditional (fmagper)
if (tmagper) then ! Beginning of the conditional (tmagper)
 TORQUES(T_DIPOLAR,q,i,1)=tx_real_local
 TORQUES(T_DIPOLAR,q,i,2)=ty_real_local
 TORQUES(T_DIPOLAR,q,i,3)=tz_real_local
end if ! End of the conditional (tmagper)


end subroutine periodic_real_space_qi

!====================================================
! Real-space hydrodynamic interactions.             !
!====================================================

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_hydrodynamic_real            !
! Last update: 25/06/2026                           !
!***************************************************!

subroutine periodic_hydrodynamic_real(q, j, cutoff, modrij, r2, rcut_h2, d, &
                                      diferenca_interpol1, rn, &
                                      ux_real_local, uy_real_local, uz_real_local)
 implicit none
 !$acc routine seq
 integer, intent(in) :: q, j, d
 logical, intent(in) :: cutoff
 real, intent(in) :: modrij, r2, rcut_h2, diferenca_interpol1
 real, intent(in) :: rn(3)
 real, intent(inout) :: ux_real_local, uy_real_local, uz_real_local

 real :: coeficiente1, coeficiente2
 real :: mobilidade1(3,3)

if (ligaih) then ! Beginning of the conditional (ligaih)
if ( .not. cutoff ) then ! Beginning of the conditional ( .not. cutoff )
if (modrij.gt.2.0) then ! Beginning of the conditional (modrij.gt.2.0)
 call periodic_real_hydrodynamic_coefficients(d, modrij, diferenca_interpol1, coeficiente1, coeficiente2)
 call periodic_real_hydrodynamic_accumulation(q, j, rn, coeficiente1, coeficiente2, &
                                              ux_real_local, uy_real_local, uz_real_local)
end if ! End of the conditional (modrij.gt.2.0)
else ! Alternative branch of the conditional ( .not. cutoff )
if (modrij.gt.2.0 .and. r2 <= rcut_h2) then ! Beginning of the conditional (modrij.gt.2.0 .and. r2 <= rcut_h2)
 call periodic_real_hydrodynamic_coefficients(d, modrij, diferenca_interpol1, coeficiente1, coeficiente2)
 call periodic_real_hydrodynamic_accumulation(q, j, rn, coeficiente1, coeficiente2, &
                                              ux_real_local, uy_real_local, uz_real_local)
end if ! End of the conditional (modrij.gt.2.0 .and. r2 <= rcut_h2)
end if ! End of the conditional ( .not. cutoff )
end if ! End of the conditional (ligaih)

end subroutine periodic_hydrodynamic_real

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_real_hydrodynamic_coefficien !
!             ts                                    !
! Last update: 25/06/2026                           !
!***************************************************!

subroutine periodic_real_hydrodynamic_coefficients(d, modrij, diferenca_interpol1, coeficiente1, coeficiente2)
 implicit none
 !$acc routine seq
 integer, intent(in) :: d
 real, intent(in) :: modrij, diferenca_interpol1
 real, intent(out) :: coeficiente1, coeficiente2

if (diferenca_interpol1.gt.0.0) then ! Beginning of the conditional (diferenca_interpol1.gt.0.0)
 coeficiente1 = cof1(2,d) + ((modrij-cof1(1,d)) / (cof1(1,d+1)-cof1(1,d))) * (cof1(2,d+1)-cof1(2,d))
 coeficiente2 = cof2(2,d) + ((modrij-cof2(1,d)) / (cof2(1,d+1)-cof2(1,d))) * (cof2(2,d+1)-cof2(2,d))
else ! Alternative branch of the conditional (diferenca_interpol1.gt.0.0)
 coeficiente1 = cof1(2,d-1) + ((modrij-cof1(1,d-1)) / (cof1(1,d)-cof1(1,d-1))) * (cof1(2,d)-cof1(2,d-1))
 coeficiente2 = cof2(2,d-1) + ((modrij-cof2(1,d-1)) / (cof2(1,d)-cof2(1,d-1))) * (cof2(2,d)-cof2(2,d-1))
end if ! End of the conditional (diferenca_interpol1.gt.0.0)

end subroutine periodic_real_hydrodynamic_coefficients

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_real_hydrodynamic_accumulati !
!             on                                    !
! Last update: 25/06/2026                           !
!***************************************************!

subroutine periodic_real_hydrodynamic_accumulation(q, j, rn, coeficiente1, coeficiente2, &
                                                   ux_real_local, uy_real_local, uz_real_local)
 implicit none
 !$acc routine seq
 integer, intent(in) :: q, j
 real, intent(in) :: rn(3), coeficiente1, coeficiente2
 real, intent(inout) :: ux_real_local, uy_real_local, uz_real_local

 real :: mobilidade1(3,3)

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

end subroutine periodic_real_hydrodynamic_accumulation

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_hydrodynamic_real_contrib    !
! Last update: 06/07/2026                           !
!***************************************************!
! OPENACC EXPERIMENTAL: returns the elementary       !
! (q,i,s,j) contribution dux,duy,duz instead of      !
! accumulating in-place, so the caller can sum it    !
! explicitly under an "!$acc loop vector reduction". !
! Reuses periodic_hydrodynamic_real unchanged: the   !
! local accumulator is zero-initialized here, so the !
! inout increment performed inside equals exactly    !
! the contribution of this single (s,j) pair -- no   !
! physics is duplicated.                             !
!***************************************************!

subroutine periodic_hydrodynamic_real_contrib(q, j, cutoff, modrij, r2, rcut_h2, d, &
                                              diferenca_interpol1, rn, &
                                              dux, duy, duz)
 implicit none
 !$acc routine seq
 integer, intent(in) :: q, j, d
 logical, intent(in) :: cutoff
 real, intent(in) :: modrij, r2, rcut_h2, diferenca_interpol1
 real, intent(in) :: rn(3)
 real, intent(out) :: dux, duy, duz

 dux = 0.0
 duy = 0.0
 duz = 0.0

 call periodic_hydrodynamic_real(q, j, cutoff, modrij, r2, rcut_h2, d, &
                                 diferenca_interpol1, rn, dux, duy, duz)

end subroutine periodic_hydrodynamic_real_contrib

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_overlap_contrib              !
!***************************************************!
! Real-space contribution of an overlapping pair     !
! (r <= 2a), with the coefficients of overlap_table  !
! (ewald_tables.f90). rn is the unit vector.         !
!***************************************************!

subroutine periodic_overlap_contrib(q, i, j, modrij, rn, dux, duy, duz, &
                                    dtx, dty, dtz, dfx, dfy, dfz)
 implicit none
 !$acc routine seq
 integer, intent(in) :: q, i, j
 real, intent(in) :: modrij, rn(3)
 real, intent(out) :: dux, duy, duz
 real, intent(out) :: dtx, dty, dtz
 real, intent(out) :: dfx, dfy, dfz

 integer :: m
 real :: t, c1, c2

 dux = 0.0
 duy = 0.0
 duz = 0.0
 dtx = 0.0
 dty = 0.0
 dtz = 0.0
 dfx = 0.0
 dfy = 0.0
 dfz = 0.0

 t = 0.5*modrij*(nov - 1)
 m = min(int(t) + 1, nov - 1)
 t = t - (m - 1)

if (ligaih) then ! Beginning of the conditional (ligaih)
 c1 = cofov(1,m) + t*(cofov(1,m+1) - cofov(1,m))
 c2 = cofov(2,m) + t*(cofov(2,m+1) - cofov(2,m))
 call periodic_real_hydrodynamic_accumulation(q, j, rn, c1, c2, dux, duy, duz)
end if ! End of the conditional (ligaih)

if (tmagper) then ! Beginning of the conditional (tmagper)
 c1 = cofov(3,m) + t*(cofov(3,m+1) - cofov(3,m))
 c2 = cofov(4,m) + t*(cofov(4,m+1) - cofov(4,m))
 call periodic_real_torque_accumulation(q, i, j, rn(1), rn(2), rn(3), c1, c2, dtx, dty, dtz)
end if ! End of the conditional (tmagper)

if (fmagper) then ! Beginning of the conditional (fmagper)
 c1 = cofov(5,m) + t*(cofov(5,m+1) - cofov(5,m))
 c2 = cofov(6,m) + t*(cofov(6,m+1) - cofov(6,m))
 call periodic_real_force_accumulation(q, i, j, rn(1), rn(2), rn(3), c1, c2, dfx, dfy, dfz)
end if ! End of the conditional (fmagper)

end subroutine periodic_overlap_contrib

!====================================================
! Real-space magnetic torques.                      !
!====================================================

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_magnetic_torques_real        !
! Last update: 25/06/2026                           !
!***************************************************!

subroutine periodic_magnetic_torques_real(q, i, j, cutoff, modrij, r2, rcut_m2, d, &
                                          diferenca_interpol1, rijx, rijy, rijz, &
                                          tx_real_local, ty_real_local, tz_real_local)
 implicit none
 !$acc routine seq
 integer, intent(in) :: q, i, j, d
 logical, intent(in) :: cutoff
 real, intent(in) :: modrij, r2, rcut_m2, diferenca_interpol1
 real, intent(in) :: rijx, rijy, rijz
 real, intent(inout) :: tx_real_local, ty_real_local, tz_real_local

 real :: coeficiente4, coeficiente5

if (tmagper) then ! Beginning of the conditional (tmagper)
if ( .not. cutoff ) then ! Beginning of the conditional ( .not. cutoff )
if (modrij.gt.2.0) then ! Beginning of the conditional (modrij.gt.2.0)
 call periodic_real_torque_coefficients(d, modrij, diferenca_interpol1, coeficiente4, coeficiente5)
 call periodic_real_torque_accumulation(q, i, j, rijx, rijy, rijz, coeficiente4, coeficiente5, &
                                        tx_real_local, ty_real_local, tz_real_local)
end if ! End of the conditional (modrij.gt.2.0)
else ! Alternative branch of the conditional ( .not. cutoff )
if (modrij.gt.2.0 .and. r2 <= rcut_m2) then ! Beginning of the conditional (modrij.gt.2.0 .and. r2 <= rcut_m2)
 call periodic_real_torque_coefficients(d, modrij, diferenca_interpol1, coeficiente4, coeficiente5)
 call periodic_real_torque_accumulation(q, i, j, rijx, rijy, rijz, coeficiente4, coeficiente5, &
                                        tx_real_local, ty_real_local, tz_real_local)
end if ! End of the conditional (modrij.gt.2.0 .and. r2 <= rcut_m2)
end if ! End of the conditional ( .not. cutoff )
end if ! End of the conditional (tmagper)

end subroutine periodic_magnetic_torques_real

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_real_torque_coefficients     !
! Last update: 25/06/2026                           !
!***************************************************!

subroutine periodic_real_torque_coefficients(d, modrij, diferenca_interpol1, coeficiente4, coeficiente5)
 implicit none
 !$acc routine seq
 integer, intent(in) :: d
 real, intent(in) :: modrij, diferenca_interpol1
 real, intent(out) :: coeficiente4, coeficiente5

if (diferenca_interpol1.gt.0.0) then 
 coeficiente4=cof4(2,d) + ((modrij-cof4(1,d)) / (cof4(1,d+1)-cof4(1,d))) * (cof4(2,d+1)-cof4(2,d))
 coeficiente5=cof5(2,d) + ((modrij-cof5(1,d)) / (cof5(1,d+1)-cof5(1,d))) * (cof5(2,d+1)-cof5(2,d))
else
 coeficiente4=cof4(2,d-1) + ((modrij-cof4(1,d-1)) / (cof4(1,d)-cof4(1,d-1))) * (cof4(2,d)-cof4(2,d-1))
 coeficiente5=cof5(2,d-1) + ((modrij-cof5(1,d-1)) / (cof5(1,d)-cof5(1,d-1))) * (cof5(2,d)-cof5(2,d-1))
end if 

end subroutine periodic_real_torque_coefficients

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_real_torque_accumulation     !
! Last update: 25/06/2026                           !
!***************************************************!

subroutine periodic_real_torque_accumulation(q, i, j, rijx, rijy, rijz, coeficiente4, coeficiente5, &
                                             tx_real_local, ty_real_local, tz_real_local)
 implicit none
 !$acc routine seq
 integer, intent(in) :: q, i, j
 real, intent(in) :: rijx, rijy, rijz, coeficiente4, coeficiente5
 real, intent(inout) :: tx_real_local, ty_real_local, tz_real_local

 real :: termo1, termo2, termo3, termo5, lambda_local

 termo5 = 0.0
 termo2 = (Di(q,j,1)*rijx) + (Di(q,j,2)*rijy) + (Di(q,j,3)*rijz)

 lambda_local = lambda_torque

 termo1 = (Di(q,i,3)*Di(q,j,2))-(Di(q,i,2)*Di(q,j,3))
 termo3 = (Di(q,i,2)*rijz)-(Di(q,i,3)*rijy)
 tx_real_local = tx_real_local + lambda_local*((termo1*coeficiente4)+(termo2*termo3*coeficiente5) + termo5*termo1)

 termo1 = (Di(q,i,1)*Di(q,j,3))-(Di(q,i,3)*Di(q,j,1))
 termo3 = (Di(q,i,3)*rijx)-(Di(q,i,1)*rijz)
 ty_real_local = ty_real_local + lambda_local*((termo1*coeficiente4)+(termo2*termo3*coeficiente5) + termo5*termo1)

 termo1 = (Di(q,i,2)*Di(q,j,1))-(Di(q,i,1)*Di(q,j,2))
 termo3 = (Di(q,i,1)*rijy)-(Di(q,i,2)*rijx)
 tz_real_local = tz_real_local + lambda_local*((termo1*coeficiente4)+(termo2*termo3*coeficiente5) + termo5*termo1)

end subroutine periodic_real_torque_accumulation

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_magnetic_torques_real_contri !
!             b                                     !
! Last update: 06/07/2026                           !
!***************************************************!
! OPENACC EXPERIMENTAL: elementary (q,i,s,j) torque  !
! contribution dtx,dty,dtz. Wraps                    !
! periodic_magnetic_torques_real unchanged (see      !
! periodic_hydrodynamic_real_contrib for rationale). !
!***************************************************!

subroutine periodic_magnetic_torques_real_contrib(q, i, j, cutoff, modrij, r2, rcut_m2, d, &
                                                   diferenca_interpol1, rijx, rijy, rijz, &
                                                   dtx, dty, dtz)
 implicit none
 !$acc routine seq
 integer, intent(in) :: q, i, j, d
 logical, intent(in) :: cutoff
 real, intent(in) :: modrij, r2, rcut_m2, diferenca_interpol1
 real, intent(in) :: rijx, rijy, rijz
 real, intent(out) :: dtx, dty, dtz

 dtx = 0.0
 dty = 0.0
 dtz = 0.0

 call periodic_magnetic_torques_real(q, i, j, cutoff, modrij, r2, rcut_m2, d, &
                                     diferenca_interpol1, rijx, rijy, rijz, &
                                     dtx, dty, dtz)

end subroutine periodic_magnetic_torques_real_contrib

!====================================================
! Real-space magnetic forces.                       !
!====================================================

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_magnetic_forces_real         !
! Last update: 25/06/2026                           !
!***************************************************!

subroutine periodic_magnetic_forces_real(q, i, j, cutoff, modrij, r2, rcut_m2, d, &
                                         diferenca_interpol1, rijx, rijy, rijz, &
                                         fx_real_local, fy_real_local, fz_real_local)
 implicit none
 !$acc routine seq
 integer, intent(in) :: q, i, j, d
 logical, intent(in) :: cutoff
 real, intent(in) :: modrij, r2, rcut_m2, diferenca_interpol1
 real, intent(in) :: rijx, rijy, rijz
 real, intent(inout) :: fx_real_local, fy_real_local, fz_real_local

 real :: coeficiente5, coeficiente6

if (fmagper) then ! Beginning of the conditional (fmagper)
if ( .not. cutoff ) then ! Beginning of the conditional ( .not. cutoff )
if (modrij.gt.2.0) then ! Beginning of the conditional (modrij.gt.2.0)
 call periodic_real_force_coefficients(d, modrij, diferenca_interpol1, coeficiente5, coeficiente6)
 call periodic_real_force_accumulation(q, i, j, rijx, rijy, rijz, coeficiente5, coeficiente6, &
                                       fx_real_local, fy_real_local, fz_real_local)
end if ! End of the conditional (modrij.gt.2.0)
else ! Alternative branch of the conditional ( .not. cutoff )
if (modrij.gt.2.0 .and. r2 <= rcut_m2) then ! Beginning of the conditional (modrij.gt.2.0 .and. r2 <= rcut_m2)
 call periodic_real_force_coefficients(d, modrij, diferenca_interpol1, coeficiente5, coeficiente6)
 call periodic_real_force_accumulation(q, i, j, rijx, rijy, rijz, coeficiente5, coeficiente6, &
                                       fx_real_local, fy_real_local, fz_real_local)
end if ! End of the conditional (modrij.gt.2.0 .and. r2 <= rcut_m2)
end if ! End of the conditional ( .not. cutoff )
end if ! End of the conditional (fmagper)

end subroutine periodic_magnetic_forces_real

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_real_force_coefficients      !
! Last update: 25/06/2026                           !
!***************************************************!

subroutine periodic_real_force_coefficients(d, modrij, diferenca_interpol1, coeficiente5, coeficiente6)
 implicit none
 !$acc routine seq
 integer, intent(in) :: d
 real, intent(in) :: modrij, diferenca_interpol1
 real, intent(out) :: coeficiente5, coeficiente6

if (diferenca_interpol1.gt.0.0) then 
 coeficiente5=cof5(2,d) + ((modrij-cof5(1,d)) / (cof5(1,d+1)-cof5(1,d))) * (cof5(2,d+1)-cof5(2,d))
 coeficiente6=cof6(2,d) + ((modrij-cof6(1,d)) / (cof6(1,d+1)-cof6(1,d))) * (cof6(2,d+1)-cof6(2,d))
else 
 coeficiente5=cof5(2,d-1) + ((modrij-cof5(1,d-1)) / (cof5(1,d)-cof5(1,d-1))) * (cof5(2,d)-cof5(2,d-1))
 coeficiente6=cof6(2,d-1) + ((modrij-cof6(1,d-1)) / (cof6(1,d)-cof6(1,d-1))) * (cof6(2,d)-cof6(2,d-1))
end if 

end subroutine periodic_real_force_coefficients

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_real_force_accumulation      !
! Last update: 25/06/2026                           !
!***************************************************!

subroutine periodic_real_force_accumulation(q, i, j, rijx, rijy, rijz, coeficiente5, coeficiente6, &
                                            fx_real_local, fy_real_local, fz_real_local)
 implicit none
 !$acc routine seq
 integer, intent(in) :: q, i, j
 real, intent(in) :: rijx, rijy, rijz, coeficiente5, coeficiente6
 real, intent(inout) :: fx_real_local, fy_real_local, fz_real_local

 real :: termo1, termo2, termo3, termo4, lambda_local

! coeficiente5 ~ 3/r^5 and coeficiente6 ~ 15/r^7 for large r (rij not normalized)
 lambda_local = lambda_force/3.0

! (di.dj)rij_x                                      !
 termo1 = ( (Di(q,i,1)*Di(q,j,1)) + (Di(q,i,2)*Di(q,j,2)) + (Di(q,i,3)*Di(q,j,3)) ) * rijx
! (dj.rij)di_x                                      !
 termo3 = ( (Di(q,j,1)*rijx) + (Di(q,j,2)*rijy) + (Di(q,j,3)*rijz) ) * Di(q,i,1)
! (di.rij)dj_x                                      !
 termo2 = ( (Di(q,i,1)*rijx) + (Di(q,i,2)*rijy) + (Di(q,i,3)*rijz) ) * Di(q,j,1)
! ((di.rij)(dj.rij)) rij_x                          !
 termo4 = ( ( Di(q,i,1)*rijx + Di(q,i,2)*rijy + Di(q,i,3)*rijz ) &
 *( Di(q,j,1)*rijx + Di(q,j,2)*rijy + Di(q,j,3)*rijz ) )*rijx

 fx_real_local = fx_real_local + lambda_local*( ((termo1+termo2+termo3)*coeficiente5) - termo4*coeficiente6 )

! y                                                 !
 termo1 = ( (Di(q,i,1)*Di(q,j,1)) + (Di(q,i,2)*Di(q,j,2)) + (Di(q,i,3)*Di(q,j,3)) ) * rijy
 termo3 = ( (Di(q,j,1)*rijx) + (Di(q,j,2)*rijy) + (Di(q,j,3)*rijz) ) * Di(q,i,2)
 termo2 = ( (Di(q,i,1)*rijx) + (Di(q,i,2)*rijy) + (Di(q,i,3)*rijz) ) * Di(q,j,2)
 termo4 = ( ( Di(q,i,1)*rijx + Di(q,i,2)*rijy + Di(q,i,3)*rijz ) &
 *( Di(q,j,1)*rijx + Di(q,j,2)*rijy + Di(q,j,3)*rijz ) )* rijy

 fy_real_local = fy_real_local + lambda_local*( ((termo1+termo2+termo3)*coeficiente5) - termo4*coeficiente6 )

! z                                                 !
 termo1 = ( (Di(q,i,1)*Di(q,j,1)) + (Di(q,i,2)*Di(q,j,2)) + (Di(q,i,3)*Di(q,j,3)) ) * rijz
 termo3 = ( (Di(q,j,1)*rijx) + (Di(q,j,2)*rijy) + (Di(q,j,3)*rijz) ) * Di(q,i,3)
 termo2 = ( (Di(q,i,1)*rijx) + (Di(q,i,2)*rijy) + (Di(q,i,3)*rijz) ) * Di(q,j,3)
 termo4 = ( ( Di(q,i,1)*rijx + Di(q,i,2)*rijy + Di(q,i,3)*rijz ) &
 *( Di(q,j,1)*rijx + Di(q,j,2)*rijy + Di(q,j,3)*rijz ) )*rijz

 fz_real_local = fz_real_local + lambda_local*( ((termo1+termo2+termo3)*coeficiente5) - termo4*coeficiente6 )

end subroutine periodic_real_force_accumulation

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_magnetic_forces_real_contrib !
! Last update: 06/07/2026                           !
!***************************************************!
! OPENACC EXPERIMENTAL: elementary (q,i,s,j) force   !
! contribution dfx,dfy,dfz. Wraps                    !
! periodic_magnetic_forces_real unchanged (see       !
! periodic_hydrodynamic_real_contrib for rationale). !
!***************************************************!

subroutine periodic_magnetic_forces_real_contrib(q, i, j, cutoff, modrij, r2, rcut_m2, d, &
                                                 diferenca_interpol1, rijx, rijy, rijz, &
                                                 dfx, dfy, dfz)
 implicit none
 !$acc routine seq
 integer, intent(in) :: q, i, j, d
 logical, intent(in) :: cutoff
 real, intent(in) :: modrij, r2, rcut_m2, diferenca_interpol1
 real, intent(in) :: rijx, rijy, rijz
 real, intent(out) :: dfx, dfy, dfz

 dfx = 0.0
 dfy = 0.0
 dfz = 0.0

 call periodic_magnetic_forces_real(q, i, j, cutoff, modrij, r2, rcut_m2, d, &
                                    diferenca_interpol1, rijx, rijy, rijz, &
                                    dfx, dfy, dfz)

end subroutine periodic_magnetic_forces_real_contrib


!====================================================
! Real-space contribution.                          !
!====================================================

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_real_space_kernel            !
! Last update: 25/06/2026                           !
!***************************************************!

subroutine periodic_real_space_kernel(k, cutoff, rcut_h2, rcut_m2, rcut_max, diag_caixa)
 implicit none
 integer, intent(in) :: k
 logical, intent(in) :: cutoff
 real, intent(in) :: rcut_h2, rcut_m2, rcut_max, diag_caixa

! local variables                                   !
 integer :: q, i

 select case (trim(adjustl(parallel_mode)))

 case ("SERIAL")

do q=1,rea ! Beginning of the loop in "q"
do i=1,N ! Beginning of the loop in "i"

 call periodic_real_space_qi(k, q, i, cutoff, rcut_h2, rcut_m2, rcut_max, diag_caixa)

end do ! End of the loop in "i"
end do ! End of the loop in "q"

 case ("OPENMP")

!$omp parallel do collapse(2) private(q,i)
do q=1,rea ! Beginning of the loop in "q"
do i=1,N ! Beginning of the loop in "i"

 call periodic_real_space_qi(k, q, i, cutoff, rcut_h2, rcut_m2, rcut_max, diag_caixa)

end do ! End of the loop in "i"
end do ! End of the loop in "q"
!$omp end parallel do

 case ("OPENACC")

!$acc update device(ligaih, fmagper, tmagper, gravidade)
!$acc update device(shear, l, h, dt, shearrate, shear_offset)
!$acc update device(N, Nb, qsi, pi, alpha2, Pe, lambda_force, lambda_torque)
!$acc update device(X, U, Di, FT, ILF)
!$acc update device(cof1, cof2, cof4, cof5, cof6, cofov)

! OPENACC EXPERIMENTAL: (q,i) gang + (s,j) vector    !
! reduction. Replaces the previous (q,i)-only         !
! parallelization, which left the (s,j) loops         !
! sequential inside each GPU thread.                  !
 call periodic_real_space_kernel_openacc(k, cutoff, rcut_h2, rcut_m2, rcut_max, diag_caixa)

! --- Previous OpenACC implementation (fallback) -----
! kept commented for reference / rollback. It relied  !
! on periodic_real_space_qi running the (s,j) loops   !
! sequentially per (q,i) GPU thread.                  !
!
!!$acc parallel loop collapse(2)
!do q=1,rea ! Beginning of the loop in "q"
!do i=1,N ! Beginning of the loop in "i"
!
! call periodic_real_space_qi(k, q, i, cutoff, rcut_h2, rcut_m2, rcut_max, diag_caixa)
!
!end do ! End of the loop in "i"
!end do ! End of the loop in "q"
!!$acc end parallel loop

 case default

  print *, "Error: invalid parallel_mode in periodic_real_space_kernel: ", trim(parallel_mode)
  stop

 end select

end subroutine periodic_real_space_kernel

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_real_space_kernel_openacc    !
! Last update: 06/07/2026                           !
!***************************************************!
! OPENACC EXPERIMENTAL: (q,i) gang + (s,j) vector    !
! reduction kernel.                                  !
!                                                    !
! Physics is identical to periodic_real_space_qi;    !
! only the parallelization strategy changes: the     !
! (s,j) loops are collapsed and exposed to the GPU    !
! vector lanes instead of running sequentially inside !
! each (q,i) gang. Elementary per-(s,j) contributions !
! are computed by the *_contrib routines and summed   !
! explicitly via "reduction(+:...)", since the        !
! original *_real routines accumulate by reference    !
! (inout), which is not safe to use directly as an     !
! OpenACC reduction target.                           !
!                                                    !
! U, FORCAS and TORQUES are written exactly once per  !
! (q,i), after the (s,j) reduction completes, so there !
! is no race condition on those arrays.               !
!***************************************************!

subroutine periodic_real_space_kernel_openacc(k, cutoff, rcut_h2, rcut_m2, rcut_max, diag_caixa)
 implicit none
 integer, intent(in) :: k
 logical, intent(in) :: cutoff
 real, intent(in) :: rcut_h2, rcut_m2, rcut_max, diag_caixa

! local variables                                   !
 integer :: q, i, s, j, a, d
 integer, parameter :: dmin = 2, dmax = 9999
 real    :: eps, diferenca_interpol1
 real    :: mobilidade_self(3,3)
 real    :: rn(3)
 integer :: aux_periodico
 real    :: rijx, rijy, rijz
 real    :: Tx, Ty, Tz, T2, r2, modrij

! per-(q,i) accumulators: private to the gang,       !
! reduced across the (s,j) vector loop               !
 real :: ux_real_local, uy_real_local, uz_real_local
 real :: fx_real_local, fy_real_local, fz_real_local
 real :: tx_real_local, ty_real_local, tz_real_local

! per-(s,j) elementary contributions                 !
 real :: dux, duy, duz
 real :: dfx, dfy, dfz
 real :: dtx, dty, dtz

 eps = max(1.0e-12, tiny(1.0))

!$acc parallel loop gang collapse(2) &
!$acc private(mobilidade_self,a) &
!$acc private(ux_real_local,uy_real_local,uz_real_local) &
!$acc private(fx_real_local,fy_real_local,fz_real_local) &
!$acc private(tx_real_local,ty_real_local,tz_real_local)
do q=1,rea ! Beginning of the loop in "q"
do i=1,N ! Beginning of the loop in "i"

 ux_real_local = 0.0
 uy_real_local = 0.0
 uz_real_local = 0.0

 fx_real_local = 0.0
 fy_real_local = 0.0
 fz_real_local = 0.0

 tx_real_local = 0.0
 ty_real_local = 0.0
 tz_real_local = 0.0

! Self-mobility (does not depend on j,s)             !
if (ligaih) then ! Beginning of the conditional (ligaih)
 mobilidade_self = 0.0
do a=1,3 ! Beginning of the loop in "a"
 mobilidade_self(a,a)= 1.0 - (6.0*(pi**(-0.5))*qsi) + ((40.0/3.0)*(pi**(-0.5))*(qsi**3.0))
end do ! End of the loop in "a"
end if ! End of the conditional (ligaih)

!$acc loop vector collapse(2) &
!$acc private(s,j,aux_periodico,Tx,Ty,Tz,T2,rijx,rijy,rijz,r2,modrij,rn,d,diferenca_interpol1) &
!$acc private(dux,duy,duz,dfx,dfy,dfz,dtx,dty,dtz) &
!$acc reduction(+:ux_real_local,uy_real_local,uz_real_local) &
!$acc reduction(+:fx_real_local,fy_real_local,fz_real_local) &
!$acc reduction(+:tx_real_local,ty_real_local,tz_real_local)
do s=1,nb ! Beginning of the loop in "s"
do j=1,N ! Beginning of the loop in "j"

 aux_periodico = abs(ILF(s,1)) + abs(ILF(s,2)) + abs(ILF(s,3))

! Periodic translations                             !
 Tx = ILF(s,1)*l
 Ty = ILF(s,2)*l
 Tz = ILF(s,3)*h

 dux = 0.0; duy = 0.0; duz = 0.0
 dfx = 0.0; dfy = 0.0; dfz = 0.0
 dtx = 0.0; dty = 0.0; dtz = 0.0

! Culling by image box: only when cutoff = true     !
if (cutoff) then ! Beginning of the conditional (cutoff)
 T2 = Tx*Tx + Ty*Ty + Tz*Tz
 if (sqrt(T2) - diag_caixa > rcut_max) cycle
end if ! End of the conditional (cutoff)

! vector r_ij                                       !
 rijx = X(q,i,1) - (X(q,j,1) + Tx)
 rijy = X(q,i,2) - (X(q,j,2) + Ty)
 rijz = X(q,i,3) - (X(q,j,3) + Tz)

! Lees-Edwards: the cells with ILF(s,3) = n are displaced by n*shear_offset
! in y. The separation is reduced to [-l/2,l/2] before adding Ty, so that the
! images kept are always the closest ones
if (shear) then ! Beginning of the conditional (shear)
 rijy = X(q,i,2) - X(q,j,2) - ILF(s,3)*shear_offset
 rijy = rijy - l*nint(rijy/l) - Ty
end if ! End of the conditional (shear)

 r2 = rijx*rijx + rijy*rijy + rijz*rijz

 if (j == i .and. aux_periodico == 0) cycle   ! self term

 modrij = sqrt(r2)
if (modrij .ge. eps) then ! Beginning of the conditional (modrij .ge. eps)
 rn(1) = rijx/modrij
 rn(2) = rijy/modrij
 rn(3) = rijz/modrij
else ! Alternative branch of the conditional (modrij .ge. eps)
 rn = 0.0
end if ! End of the conditional (modrij .ge. eps)

! Overlapping pair (r <= 2a)                        !
if (r2 <= 4.0) then
 call periodic_overlap_contrib(q, i, j, modrij, rn, dux, duy, duz, &
                               dtx, dty, dtz, dfx, dfy, dfz)
else
 d = 1 + int(9999.0*(modrij-2.0)/((3.0**0.5)*l*(nb**(1.0/3.0))))
 if (d < dmin) d = dmin
 if (d > dmax) d = dmax
 diferenca_interpol1 = (modrij - cof1(1,d))

!====== HIDRODINAMIC INTERACTIONS (real space) ======
 call periodic_hydrodynamic_real_contrib(q, j, cutoff, modrij, r2, rcut_h2, d, &
                                         diferenca_interpol1, rn, &
                                         dux, duy, duz)

!========== MAGNETIC TORQUES (real space) ===========
 call periodic_magnetic_torques_real_contrib(q, i, j, cutoff, modrij, r2, rcut_m2, d, &
                                             diferenca_interpol1, rijx, rijy, rijz, &
                                             dtx, dty, dtz)

!=========== MAGNETIC FORCES (real space) ===========
 call periodic_magnetic_forces_real_contrib(q, i, j, cutoff, modrij, r2, rcut_m2, d, &
                                            diferenca_interpol1, rijx, rijy, rijz, &
                                            dfx, dfy, dfz)
end if

 ux_real_local = ux_real_local + dux
 uy_real_local = uy_real_local + duy
 uz_real_local = uz_real_local + duz

 fx_real_local = fx_real_local + dfx
 fy_real_local = fy_real_local + dfy
 fz_real_local = fz_real_local + dfz

 tx_real_local = tx_real_local + dtx
 ty_real_local = ty_real_local + dty
 tz_real_local = tz_real_local + dtz

end do ! End of the loop in "j"
end do ! End of the loop in "s"

! Realspace contributions -- written once per (q,i) -
if (ligaih) then ! Beginning of the conditional (ligaih)
 U(q,i,1)=mobilidade_self(1,1)*FT(q,i,1) + ux_real_local
 U(q,i,2)=mobilidade_self(2,2)*FT(q,i,2) + uy_real_local
 U(q,i,3)=mobilidade_self(3,3)*FT(q,i,3) + uz_real_local
end if ! End of the conditional (ligaih)

if (fmagper) then ! Beginning of the conditional (fmagper)
 FORCAS(F_DIPOLAR,q,i,1)=fx_real_local
 FORCAS(F_DIPOLAR,q,i,2)=fy_real_local
 FORCAS(F_DIPOLAR,q,i,3)=fz_real_local
end if ! End of the conditional (fmagper)
if (tmagper) then ! Beginning of the conditional (tmagper)
 TORQUES(T_DIPOLAR,q,i,1)=tx_real_local
 TORQUES(T_DIPOLAR,q,i,2)=ty_real_local
 TORQUES(T_DIPOLAR,q,i,3)=tz_real_local
end if ! End of the conditional (tmagper)

end do ! End of the loop in "i"
end do ! End of the loop in "q"
!$acc end parallel loop

end subroutine periodic_real_space_kernel_openacc

!====================================================
! Reciprocal-space preprocessing.                   !
!====================================================

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_precompute_reciprocal        !
! Last update: 25/06/2026                           !
!***************************************************!

subroutine periodic_precompute_reciprocal(konda_x_s, konda_y_s, konda_z_s, &
                                          knormal_x_s, knormal_y_s, knormal_z_s, &
                                          modk_s, coef3_s, coef7_s, coef8_s, &
                                          aux_periodico_s)
 implicit none
 real, intent(out) :: konda_x_s(nbr), konda_y_s(nbr), konda_z_s(nbr)
 real, intent(out) :: knormal_x_s(nbr), knormal_y_s(nbr), knormal_z_s(nbr)
 real, intent(out) :: modk_s(nbr)
 real, intent(out) :: coef3_s(nbr), coef7_s(nbr), coef8_s(nbr)
 integer, intent(out) :: aux_periodico_s(nbr)
 integer :: s

do s = 1, nbr ! Beginning of the precompute loop in "s"

 aux_periodico_s(s) = abs(ILR(s,1)) + abs(ILR(s,2)) + abs(ILR(s,3))

 konda_x_s(s) = ILR(s,1)*2.0*pi/l
 konda_y_s(s) = ILR(s,2)*2.0*pi/l
 konda_z_s(s) = ILR(s,3)*2.0*pi/h
 ! reciprocal of the sheared lattice (l,0,0), (0,l,0), (0,shear_offset,h)
 if (shear) konda_z_s(s) = (ILR(s,3) - ILR(s,2)*shear_offset/l)*2.0*pi/h

 modk_s(s) = sqrt(konda_x_s(s)*konda_x_s(s) + &
                  konda_y_s(s)*konda_y_s(s) + &
                  konda_z_s(s)*konda_z_s(s))

 if (modk_s(s) /= 0.0) then
  knormal_x_s(s) = konda_x_s(s)/modk_s(s)
  knormal_y_s(s) = konda_y_s(s)/modk_s(s)
  knormal_z_s(s) = konda_z_s(s)/modk_s(s)

  ! Only the tables actually filled by tabelagreen are interpolated
  ! (an empty table has null abscissas and gives 0/0)
  coef3_s(s) = 0.0
  coef7_s(s) = 0.0
  coef8_s(s) = 0.0
  if (ligaih)  call interpola_reciproco(nbr,cof3,cof3,coef3_s(s),modk_s(s),l)
  if (tmagper) call interpola_reciproco(nbr,cof3,cof7,coef7_s(s),modk_s(s),l)
  if (fmagper) call interpola_reciproco(nbr,cof3,cof8,coef8_s(s),modk_s(s),l)
 else
  knormal_x_s(s) = 0.0
  knormal_y_s(s) = 0.0
  knormal_z_s(s) = 0.0

  coef3_s(s) = 0.0
  coef7_s(s) = 0.0
  coef8_s(s) = 0.0
 end if

end do ! End of the precompute loop in "s"

end subroutine periodic_precompute_reciprocal



subroutine periodic_reciprocal_space_qi(q, i, cutoff, kcut_h, kcut_m, kcut_max, &
                                      konda_x_s, konda_y_s, konda_z_s, &
                                      knormal_x_s, knormal_y_s, knormal_z_s, &
                                      modk_s, coef3_s, coef7_s, coef8_s, &
                                      aux_periodico_s)
 implicit none
 !$acc routine seq
 integer, intent(in) :: q, i
 logical, intent(in) :: cutoff
 real, intent(in) :: kcut_h, kcut_m, kcut_max
 real, intent(in) :: konda_x_s(nbr), konda_y_s(nbr), konda_z_s(nbr)
 real, intent(in) :: knormal_x_s(nbr), knormal_y_s(nbr), knormal_z_s(nbr)
 real, intent(in) :: modk_s(nbr)
 real, intent(in) :: coef3_s(nbr), coef7_s(nbr), coef8_s(nbr)
 integer, intent(in) :: aux_periodico_s(nbr)

! local variables                                   !
 real    :: rn(3)
 integer :: aux_periodico
 integer :: s, j
 real    :: rijx, rijy, rijz
 real    :: modrij, modk
 real :: kondax, konday, kondaz
 real :: knormalx, knormaly, knormalz
 real :: coeficiente3, coeficiente7, coeficiente8

! local acumulators for GPU parallelization         !
 real :: ux_recip_local, uy_recip_local, uz_recip_local
 real :: fx_recip_local, fy_recip_local, fz_recip_local
 real :: tx_recip_local, ty_recip_local, tz_recip_local


! Reseting crictical values for GPU parallelization -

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

!--------- HIDRODYNAMICS (reciprocal space) ---------
 call periodic_hydrodynamic_reciprocal(q, j, cutoff, modk, kcut_h, &
                                       rijx, rijy, rijz, rn, &
                                       kondax, konday, kondaz, &
                                       knormalx, knormaly, knormalz, &
                                       coeficiente3, &
                                       ux_recip_local, uy_recip_local, uz_recip_local)

!------- MAGNETIC TORQUES  (reciprocal space) -------
 call periodic_magnetic_torques_reciprocal(q, i, j, cutoff, modk, kcut_m, &
                                           kondax, konday, kondaz, coeficiente7, &
                                           tx_recip_local, ty_recip_local, tz_recip_local)

!------- MAGNETIC FORCES  (reciprocal space) --------
 call periodic_magnetic_forces_reciprocal(q, i, j, cutoff, modk, kcut_m, &
                                          kondax, konday, kondaz, coeficiente8, &
                                          fx_recip_local, fy_recip_local, fz_recip_local)

end do ! End of the loop in "j"
end do ! End of the loop in "s"

! Reciprocal contributions                          !
if (ligaih) then ! Beginning of the conditional (ligaih)
 U(q,i,1)= U(q,i,1) + ux_recip_local
 U(q,i,2)= U(q,i,2) + uy_recip_local
 U(q,i,3)= U(q,i,3) + uz_recip_local
end if ! End of the conditional (ligaih)

if (fmagper) then ! Beginning of the conditional (fmagper)
 FORCAS(F_DIPOLAR,q,i,1)=FORCAS(F_DIPOLAR,q,i,1) + fx_recip_local
 FORCAS(F_DIPOLAR,q,i,2)=FORCAS(F_DIPOLAR,q,i,2) + fy_recip_local
 FORCAS(F_DIPOLAR,q,i,3)=FORCAS(F_DIPOLAR,q,i,3) + fz_recip_local
end if ! End of the conditional (fmagper)
if (tmagper) then ! Beginning of the conditional (tmagper)
 TORQUES(T_DIPOLAR,q,i,1)=TORQUES(T_DIPOLAR,q,i,1) + tx_recip_local
 TORQUES(T_DIPOLAR,q,i,2)=TORQUES(T_DIPOLAR,q,i,2) + ty_recip_local
 TORQUES(T_DIPOLAR,q,i,3)=TORQUES(T_DIPOLAR,q,i,3) + tz_recip_local
end if ! End of the conditional (tmagper)

end subroutine periodic_reciprocal_space_qi

!====================================================
! Reciprocal-space hydrodynamic interactions.       !
!====================================================

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_hydrodynamic_reciprocal      !
! Last update: 25/06/2026                           !
!***************************************************!

subroutine periodic_hydrodynamic_reciprocal(q, j, cutoff, modk, kcut_h, &
                                            rijx, rijy, rijz, rn, &
                                            kondax, konday, kondaz, &
                                            knormalx, knormaly, knormalz, &
                                            coeficiente3, &
                                            ux_recip_local, uy_recip_local, uz_recip_local)
 implicit none
 !$acc routine seq
 integer, intent(in) :: q, j
 logical, intent(in) :: cutoff
 real, intent(in) :: modk, kcut_h
 real, intent(in) :: rijx, rijy, rijz
 real, intent(in) :: rn(3)
 real, intent(in) :: kondax, konday, kondaz
 real, intent(in) :: knormalx, knormaly, knormalz
 real, intent(in) :: coeficiente3
 real, intent(inout) :: ux_recip_local, uy_recip_local, uz_recip_local

 real :: mobilidade2(3,3)
 real :: kr2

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

! Phase of the lattice sum: cos(k.r), equal to 1 in the self term (j = i).
! (k/|k|).(r/|r|), used here until ablation-B6, is odd in k and made the
! whole reciprocal sum vanish between k and -k.
 kr2 = cos((kondax*rijx)+(konday*rijy)+(kondaz*rijz))

 ux_recip_local = ux_recip_local + &
 kr2*(mobilidade2(1,1)*FT(q,j,1)+mobilidade2(1,2)*FT(q,j,2)+mobilidade2(1,3)*FT(q,j,3))
 
 uy_recip_local= uy_recip_local + &
 kr2*(mobilidade2(2,1)*FT(q,j,1)+mobilidade2(2,2)*FT(q,j,2)+mobilidade2(2,3)*FT(q,j,3))
 
 uz_recip_local= uz_recip_local + &
 kr2*(mobilidade2(3,1)*FT(q,j,1)+mobilidade2(3,2)*FT(q,j,2)+mobilidade2(3,3)*FT(q,j,3))
 
end if ! End of the conditional ( .not. cutoff .or. modk <= kcut_h )
end if ! End of the conditional (ligaih)

end subroutine periodic_hydrodynamic_reciprocal

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_hydrodynamic_reciprocal_cont !
!             rib                                   !
! Last update: 06/07/2026                           !
!***************************************************!
! OPENACC EXPERIMENTAL: elementary (q,i,s,j)         !
! reciprocal-space hydrodynamic contribution         !
! dux,duy,duz. Wraps periodic_hydrodynamic_reciprocal !
! unchanged (see periodic_hydrodynamic_real_contrib  !
! for rationale).                                    !
!***************************************************!

subroutine periodic_hydrodynamic_reciprocal_contrib(q, j, cutoff, modk, kcut_h, &
                                                     rijx, rijy, rijz, rn, &
                                                     kondax, konday, kondaz, &
                                                     knormalx, knormaly, knormalz, &
                                                     coeficiente3, &
                                                     dux, duy, duz)
 implicit none
 !$acc routine seq
 integer, intent(in) :: q, j
 logical, intent(in) :: cutoff
 real, intent(in) :: modk, kcut_h
 real, intent(in) :: rijx, rijy, rijz
 real, intent(in) :: rn(3)
 real, intent(in) :: kondax, konday, kondaz
 real, intent(in) :: knormalx, knormaly, knormalz
 real, intent(in) :: coeficiente3
 real, intent(out) :: dux, duy, duz

 dux = 0.0
 duy = 0.0
 duz = 0.0

 call periodic_hydrodynamic_reciprocal(q, j, cutoff, modk, kcut_h, &
                                       rijx, rijy, rijz, rn, &
                                       kondax, konday, kondaz, &
                                       knormalx, knormaly, knormalz, &
                                       coeficiente3, &
                                       dux, duy, duz)

end subroutine periodic_hydrodynamic_reciprocal_contrib

!====================================================
! Reciprocal-space magnetic torques.                !
!====================================================

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_magnetic_torques_reciprocal  !
! Last update: 25/06/2026                           !
!***************************************************!

subroutine periodic_magnetic_torques_reciprocal(q, i, j, cutoff, modk, kcut_m, &
                                                kondax, konday, kondaz, coeficiente7, &
                                                tx_recip_local, ty_recip_local, tz_recip_local)
 implicit none
 !$acc routine seq
 integer, intent(in) :: q, i, j
 logical, intent(in) :: cutoff
 real, intent(in) :: modk, kcut_m
 real, intent(in) :: kondax, konday, kondaz, coeficiente7
 real, intent(inout) :: tx_recip_local, ty_recip_local, tz_recip_local

 real :: kr2, termo1, termo2, lambda_local

if (tmagper) then ! Beginning of the conditional (tmagper)
if ( .not. cutoff .or. modk <= kcut_m ) then ! Beginning of the conditional ( .not. cutoff .or. modk <= kcut_m )
 kr2 = (kondax*X(q,i,1) - kondax*X(q,j,1)) + &
       (konday*X(q,i,2) - konday*X(q,j,2)) + &
       (kondaz*X(q,i,3) - kondaz*X(q,j,3))

 termo2 = (Di(q,j,1)*kondax)+(Di(q,j,2)*konday)+(Di(q,j,3)*kondaz)

 lambda_local = lambda_torque

 termo1=(Di(q,i,2)*kondaz)-(Di(q,i,3)*konday)
 tx_recip_local =  tx_recip_local + lambda_local*(coeficiente7*(termo1*termo2)*cos(kr2))
 termo1=(Di(q,i,3)*kondax)-(Di(q,i,1)*kondaz)
 ty_recip_local =  ty_recip_local +lambda_local*(coeficiente7*(termo1*termo2)*cos(kr2))
 termo1=(Di(q,i,1)*konday)-(Di(q,i,2)*kondax)
 tz_recip_local =  tz_recip_local +lambda_local*(coeficiente7*(termo1*termo2)*cos(kr2))
end if ! End of the conditional ( .not. cutoff .or. modk <= kcut_m )
end if ! End of the conditional (tmagper)

end subroutine periodic_magnetic_torques_reciprocal

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_magnetic_torques_reciprocal_ !
!             contrib                               !
! Last update: 06/07/2026                           !
!***************************************************!
! OPENACC EXPERIMENTAL: elementary (q,i,s,j)         !
! reciprocal-space torque contribution dtx,dty,dtz.  !
! Wraps periodic_magnetic_torques_reciprocal         !
! unchanged (see periodic_hydrodynamic_real_contrib  !
! for rationale).                                    !
!***************************************************!

subroutine periodic_magnetic_torques_reciprocal_contrib(q, i, j, cutoff, modk, kcut_m, &
                                                        kondax, konday, kondaz, coeficiente7, &
                                                        dtx, dty, dtz)
 implicit none
 !$acc routine seq
 integer, intent(in) :: q, i, j
 logical, intent(in) :: cutoff
 real, intent(in) :: modk, kcut_m
 real, intent(in) :: kondax, konday, kondaz, coeficiente7
 real, intent(out) :: dtx, dty, dtz

 dtx = 0.0
 dty = 0.0
 dtz = 0.0

 call periodic_magnetic_torques_reciprocal(q, i, j, cutoff, modk, kcut_m, &
                                           kondax, konday, kondaz, coeficiente7, &
                                           dtx, dty, dtz)

end subroutine periodic_magnetic_torques_reciprocal_contrib

!====================================================
! Reciprocal-space magnetic forces.                 !
!====================================================

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_magnetic_forces_reciprocal   !
! Last update: 25/06/2026                           !
!***************************************************!

subroutine periodic_magnetic_forces_reciprocal(q, i, j, cutoff, modk, kcut_m, &
                                               kondax, konday, kondaz, coeficiente8, &
                                               fx_recip_local, fy_recip_local, fz_recip_local)
 implicit none
 !$acc routine seq
 integer, intent(in) :: q, i, j
 logical, intent(in) :: cutoff
 real, intent(in) :: modk, kcut_m
 real, intent(in) :: kondax, konday, kondaz, coeficiente8
 real, intent(inout) :: fx_recip_local, fy_recip_local, fz_recip_local

 real :: kr, termo1, termo2, lambda_local

if (fmagper) then ! Beginning of the conditional (fmagper)
if ( .not. cutoff .or. modk <= kcut_m ) then ! Beginning of the conditional ( .not. cutoff .or. modk <= kcut_m )

 kr     = (kondax*X(q,i,1)-kondax*X(q,j,1)) + &
          (konday*X(q,i,2)-konday*X(q,j,2)) + &
          (kondaz*X(q,i,3)-kondaz*X(q,j,3))
 termo1 = (Di(q,i,1)*kondax)+(Di(q,i,2)*konday)+(Di(q,i,3)*kondaz)
 termo2 = (Di(q,j,1)*kondax)+(Di(q,j,2)*konday)+(Di(q,j,3)*kondaz)

! same scaling as the real-space part (periodic_real_force_accumulation)
 lambda_local = lambda_force/3.0

 fx_recip_local =  fx_recip_local + lambda_local*(coeficiente8*termo1*termo2*sin(kr))*kondax
 fy_recip_local =  fy_recip_local + lambda_local*(coeficiente8*termo1*termo2*sin(kr))*konday
 fz_recip_local =  fz_recip_local + lambda_local*(coeficiente8*termo1*termo2*sin(kr))*kondaz
end if ! End of the conditional ( .not. cutoff .or. modk <= kcut_m )
end if ! End of the conditional (fmagper)

end subroutine periodic_magnetic_forces_reciprocal

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_magnetic_forces_reciprocal_c !
!             ontrib                                !
! Last update: 06/07/2026                           !
!***************************************************!
! OPENACC EXPERIMENTAL: elementary (q,i,s,j)         !
! reciprocal-space force contribution dfx,dfy,dfz.   !
! Wraps periodic_magnetic_forces_reciprocal          !
! unchanged (see periodic_hydrodynamic_real_contrib  !
! for rationale).                                    !
!***************************************************!

subroutine periodic_magnetic_forces_reciprocal_contrib(q, i, j, cutoff, modk, kcut_m, &
                                                       kondax, konday, kondaz, coeficiente8, &
                                                       dfx, dfy, dfz)
 implicit none
 !$acc routine seq
 integer, intent(in) :: q, i, j
 logical, intent(in) :: cutoff
 real, intent(in) :: modk, kcut_m
 real, intent(in) :: kondax, konday, kondaz, coeficiente8
 real, intent(out) :: dfx, dfy, dfz

 dfx = 0.0
 dfy = 0.0
 dfz = 0.0

 call periodic_magnetic_forces_reciprocal(q, i, j, cutoff, modk, kcut_m, &
                                          kondax, konday, kondaz, coeficiente8, &
                                          dfx, dfy, dfz)

end subroutine periodic_magnetic_forces_reciprocal_contrib

!====================================================
! Reciprocal-space contribution.                    !
!====================================================

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_reciprocal_space_kernel      !
! Last update: 25/06/2026                           !
!***************************************************!
subroutine periodic_reciprocal_space_kernel(cutoff, kcut_h, kcut_m, kcut_max, &
                                            konda_x_s, konda_y_s, konda_z_s, &
                                            knormal_x_s, knormal_y_s, knormal_z_s, &
                                            modk_s, coef3_s, coef7_s, coef8_s, &
                                            aux_periodico_s)
 implicit none
 logical, intent(in) :: cutoff
 real, intent(in) :: kcut_h, kcut_m, kcut_max
 real, intent(in) :: konda_x_s(nbr), konda_y_s(nbr), konda_z_s(nbr)
 real, intent(in) :: knormal_x_s(nbr), knormal_y_s(nbr), knormal_z_s(nbr)
 real, intent(in) :: modk_s(nbr)
 real, intent(in) :: coef3_s(nbr), coef7_s(nbr), coef8_s(nbr)
 integer, intent(in) :: aux_periodico_s(nbr)

! local variables                                   !
 integer :: q, i

 select case (trim(adjustl(parallel_mode)))

 case ("SERIAL")

do q=1,rea ! Beginning of the loop in "q"
do i=1,N ! Beginning of the loop in "i"

 call periodic_reciprocal_space_qi(q, i, cutoff, kcut_h, kcut_m, kcut_max, &
                                   konda_x_s, konda_y_s, konda_z_s, &
                                   knormal_x_s, knormal_y_s, knormal_z_s, &
                                   modk_s, coef3_s, coef7_s, coef8_s, &
                                   aux_periodico_s)

end do ! End of the loop in "i"
end do ! End of the loop in "q"

 case ("OPENMP")

!$omp parallel do collapse(2) private(q,i)
do q=1,rea ! Beginning of the loop in "q"
do i=1,N ! Beginning of the loop in "i"

 call periodic_reciprocal_space_qi(q, i, cutoff, kcut_h, kcut_m, kcut_max, &
                                   konda_x_s, konda_y_s, konda_z_s, &
                                   knormal_x_s, knormal_y_s, knormal_z_s, &
                                   modk_s, coef3_s, coef7_s, coef8_s, &
                                   aux_periodico_s)

end do ! End of the loop in "i"
end do ! End of the loop in "q"
!$omp end parallel do

 case ("OPENACC")

!$acc update device(ligaih, fmagper, tmagper, gravidade)
!$acc update device(n, nbr, alpha2, Pe, pi, qsi, lambda_force, lambda_torque)
!$acc update device(X, Di)
!$acc update device(U, FORCAS, TORQUES)

! OPENACC EXPERIMENTAL: (q,i) gang + (s,j) vector    !
! reduction. Replaces the previous (q,i)-only         !
! parallelization, which left the (s,j) loops         !
! sequential inside each GPU thread.                  !
 call periodic_reciprocal_space_kernel_openacc(cutoff, kcut_h, kcut_m, kcut_max, &
                                   konda_x_s, konda_y_s, konda_z_s, &
                                   knormal_x_s, knormal_y_s, knormal_z_s, &
                                   modk_s, coef3_s, coef7_s, coef8_s, &
                                   aux_periodico_s)

! --- Previous OpenACC implementation (fallback) -----
! kept commented for reference / rollback. It relied  !
! on periodic_reciprocal_space_qi running the (s,j)   !
! loops sequentially per (q,i) GPU thread.             !
!
!!$acc parallel loop collapse(2)
!do q=1,rea ! Beginning of the loop in "q"
!do i=1,N ! Beginning of the loop in "i"
!
! call periodic_reciprocal_space_qi(q, i, cutoff, kcut_h, kcut_m, kcut_max, &
!                                   konda_x_s, konda_y_s, konda_z_s, &
!                                   knormal_x_s, knormal_y_s, knormal_z_s, &
!                                   modk_s, coef3_s, coef7_s, coef8_s, &
!                                   aux_periodico_s)
!
!end do ! End of the loop in "i"
!end do ! End of the loop in "q"
!!$acc end parallel loop

 case default

  print *, "Error: invalid parallel_mode in periodic_reciprocal_space_kernel: ", trim(parallel_mode)
  stop

 end select

end subroutine periodic_reciprocal_space_kernel

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_reciprocal_space_kernel_open !
!             acc                                   !
! Last update: 06/07/2026                           !
!***************************************************!
! OPENACC EXPERIMENTAL: (q,i) gang + (s,j) vector    !
! reduction kernel.                                  !
!                                                    !
! Physics is identical to periodic_reciprocal_space_ !
! qi; only the parallelization strategy changes: the !
! (s,j) loops are collapsed and exposed to the GPU    !
! vector lanes instead of running sequentially inside !
! each (q,i) gang. Elementary per-(s,j) contributions !
! are computed by the *_contrib routines and summed   !
! explicitly via "reduction(+:...)".                  !
!                                                    !
! U, FORCAS and TORQUES are written exactly once per  !
! (q,i), after the (s,j) reduction completes, so there !
! is no race condition on those arrays.               !
!***************************************************!

subroutine periodic_reciprocal_space_kernel_openacc(cutoff, kcut_h, kcut_m, kcut_max, &
                                            konda_x_s, konda_y_s, konda_z_s, &
                                            knormal_x_s, knormal_y_s, knormal_z_s, &
                                            modk_s, coef3_s, coef7_s, coef8_s, &
                                            aux_periodico_s)
 implicit none
 logical, intent(in) :: cutoff
 real, intent(in) :: kcut_h, kcut_m, kcut_max
 real, intent(in) :: konda_x_s(nbr), konda_y_s(nbr), konda_z_s(nbr)
 real, intent(in) :: knormal_x_s(nbr), knormal_y_s(nbr), knormal_z_s(nbr)
 real, intent(in) :: modk_s(nbr)
 real, intent(in) :: coef3_s(nbr), coef7_s(nbr), coef8_s(nbr)
 integer, intent(in) :: aux_periodico_s(nbr)

! local variables                                   !
 integer :: q, i, s, j
 real    :: rn(3)
 integer :: aux_periodico
 real    :: rijx, rijy, rijz
 real    :: modrij, modk
 real :: kondax, konday, kondaz
 real :: knormalx, knormaly, knormalz
 real :: coeficiente3, coeficiente7, coeficiente8

! per-(q,i) accumulators: private to the gang,       !
! reduced across the (s,j) vector loop               !
 real :: ux_recip_local, uy_recip_local, uz_recip_local
 real :: fx_recip_local, fy_recip_local, fz_recip_local
 real :: tx_recip_local, ty_recip_local, tz_recip_local

! per-(s,j) elementary contributions                 !
 real :: dux, duy, duz
 real :: dfx, dfy, dfz
 real :: dtx, dty, dtz

!$acc parallel loop gang collapse(2) &
!$acc private(ux_recip_local,uy_recip_local,uz_recip_local) &
!$acc private(fx_recip_local,fy_recip_local,fz_recip_local) &
!$acc private(tx_recip_local,ty_recip_local,tz_recip_local)
do q=1,rea ! Beginning of the loop in "q"
do i=1,N ! Beginning of the loop in "i"

ux_recip_local = 0.0
uy_recip_local = 0.0
uz_recip_local = 0.0

fx_recip_local = 0.0
fy_recip_local = 0.0
fz_recip_local = 0.0

tx_recip_local = 0.0
ty_recip_local = 0.0
tz_recip_local = 0.0

!$acc loop vector collapse(2) &
!$acc private(s,j,aux_periodico,rijx,rijy,rijz,modrij,rn) &
!$acc private(kondax,konday,kondaz,modk,knormalx,knormaly,knormalz) &
!$acc private(coeficiente3,coeficiente7,coeficiente8) &
!$acc private(dux,duy,duz,dfx,dfy,dfz,dtx,dty,dtz) &
!$acc reduction(+:ux_recip_local,uy_recip_local,uz_recip_local) &
!$acc reduction(+:fx_recip_local,fy_recip_local,fz_recip_local) &
!$acc reduction(+:tx_recip_local,ty_recip_local,tz_recip_local)
do s=1,nbr ! Beginning of the loop in "s"
do j=1,N ! Beginning of the loop in "j"

aux_periodico = aux_periodico_s(s)
if (aux_periodico.eq.0) cycle

dux = 0.0; duy = 0.0; duz = 0.0
dfx = 0.0; dfy = 0.0; dfz = 0.0
dtx = 0.0; dty = 0.0; dtz = 0.0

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

!--------- HIDRODYNAMICS (reciprocal space) ---------
 call periodic_hydrodynamic_reciprocal_contrib(q, j, cutoff, modk, kcut_h, &
                                               rijx, rijy, rijz, rn, &
                                               kondax, konday, kondaz, &
                                               knormalx, knormaly, knormalz, &
                                               coeficiente3, &
                                               dux, duy, duz)

!------- MAGNETIC TORQUES  (reciprocal space) -------
 call periodic_magnetic_torques_reciprocal_contrib(q, i, j, cutoff, modk, kcut_m, &
                                                   kondax, konday, kondaz, coeficiente7, &
                                                   dtx, dty, dtz)

!------- MAGNETIC FORCES  (reciprocal space) --------
 call periodic_magnetic_forces_reciprocal_contrib(q, i, j, cutoff, modk, kcut_m, &
                                                  kondax, konday, kondaz, coeficiente8, &
                                                  dfx, dfy, dfz)

ux_recip_local = ux_recip_local + dux
uy_recip_local = uy_recip_local + duy
uz_recip_local = uz_recip_local + duz

fx_recip_local = fx_recip_local + dfx
fy_recip_local = fy_recip_local + dfy
fz_recip_local = fz_recip_local + dfz

tx_recip_local = tx_recip_local + dtx
ty_recip_local = ty_recip_local + dty
tz_recip_local = tz_recip_local + dtz

end do ! End of the loop in "j"
end do ! End of the loop in "s"

! Reciprocal contributions -- written once per (q,i) -
if (ligaih) then ! Beginning of the conditional (ligaih)
 U(q,i,1)= U(q,i,1) + ux_recip_local
 U(q,i,2)= U(q,i,2) + uy_recip_local
 U(q,i,3)= U(q,i,3) + uz_recip_local
end if ! End of the conditional (ligaih)

if (fmagper) then ! Beginning of the conditional (fmagper)
 FORCAS(F_DIPOLAR,q,i,1)=FORCAS(F_DIPOLAR,q,i,1) + fx_recip_local
 FORCAS(F_DIPOLAR,q,i,2)=FORCAS(F_DIPOLAR,q,i,2) + fy_recip_local
 FORCAS(F_DIPOLAR,q,i,3)=FORCAS(F_DIPOLAR,q,i,3) + fz_recip_local
end if ! End of the conditional (fmagper)
if (tmagper) then ! Beginning of the conditional (tmagper)
 TORQUES(T_DIPOLAR,q,i,1)=TORQUES(T_DIPOLAR,q,i,1) + tx_recip_local
 TORQUES(T_DIPOLAR,q,i,2)=TORQUES(T_DIPOLAR,q,i,2) + ty_recip_local
 TORQUES(T_DIPOLAR,q,i,3)=TORQUES(T_DIPOLAR,q,i,3) + tz_recip_local
end if ! End of the conditional (tmagper)

end do ! End of the loop in "i"
end do ! End of the loop in "q"
!$acc end parallel loop

end subroutine periodic_reciprocal_space_kernel_openacc

!====================================================
! Brownian motion with hydrodynamic interactions.   !
!====================================================

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_brownian_hydrodynamics       !
!***************************************************!
! Velocities of the particles with hydrodynamic     !
! interactions and Brownian motion:                 !
!                                                   !
!   U = M.F + M^(1/2).fb                            !
!                                                   !
! F  = sum of all the forces except the Brownian one!
! fb = Brownian force of isolated particles (slot   !
!      F_BROWNIAN), with variance 2/(Pe* dt)        !
! M  = mobility matrix of the periodic suspension   !
!                                                   !
! The covariance of the Brownian displacements is   !
! then 2 M dt/Pe*, as required by the fluctuation-  !
! dissipation theorem (M.fb would give 2 M.M dt/Pe*)!
! Since div(M) = 0 for the Rotne-Prager mobility,   !
! the Euler scheme needs no drift correction.       !
!                                                   !
! The matrix is assembled once per step and used in !
! every product.                                    !
!***************************************************!

subroutine periodic_brownian_hydrodynamics
 implicit none
 real, allocatable :: f(:,:,:), v(:,:,:), vb(:,:,:)
 integer :: q, i, c

 allocate(f(3,N,rea), v(3,N,rea), vb(3,N,rea))

 call periodic_mobility_matrix

 do q=1,rea
 do i=1,N
 do c=1,3
  f(c,i,q) = FT(q,i,c) - FORCAS(F_BROWNIAN,q,i,c)
 end do
 end do
 end do
 call periodic_mobility_product(f, v)

 do q=1,rea
 do i=1,N
 do c=1,3
  f(c,i,q) = FORCAS(F_BROWNIAN,q,i,c)
 end do
 end do
 end do
 call periodic_mobility_square_root(f, vb)

 do q=1,rea
 do i=1,N
 do c=1,3
  U(q,i,c) = v(c,i,q) + vb(c,i,q)
 end do
 end do
 end do

 ! Recorded velocity: without the Brownian part
 if (allocated(UR)) then
  do q=1,rea
  do i=1,N
  do c=1,3
   UR(q,i,c) = v(c,i,q)
  end do
  end do
  end do
 end if

end subroutine periodic_brownian_hydrodynamics

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_mobility_matrix              !
!***************************************************!
! Mobility matrix of every realization, with the    !
! tables, cutoffs and images of the kernels above:  !
! the product with the forces gives the velocities  !
! of periodic_hydrodynamics.                        !
!                                                   !
! The block of each pair (i,j) is symmetric and is  !
! stored as xx, xy, xz, yy, yz, zz in               !
! mobility(1:6,j,i,q). Blocks (i,j) and (j,i) are   !
! equal.                                            !
!***************************************************!

subroutine periodic_mobility_matrix
 implicit none
 logical :: cutoff, gpu, openmp
 real    :: rcut_h, rcut_h2, kcut_h, rcut_m, rcut_m2, kcut_m
 real    :: rcut_max, kcut_max, diag_caixa
 real    :: konda_x_s(nbr), konda_y_s(nbr), konda_z_s(nbr)
 real    :: knormal_x_s(nbr), knormal_y_s(nbr), knormal_z_s(nbr)
 real    :: modk_s(nbr), coef3_s(nbr), coef7_s(nbr), coef8_s(nbr)
 integer :: aux_periodico_s(nbr)
 integer :: q, i, j, s, d, m
 real    :: dx, dy, dz, rijx, rijy, rijz, r2, modrij, t, c1, c2, self
 real    :: mxx, mxy, mxz, myy, myz, mzz

 gpu    = trim(adjustl(parallel_mode)) == 'OPENACC'
 openmp = trim(adjustl(parallel_mode)) == 'OPENMP'

 if (allocated(mobility)) then
  if (any(shape(mobility) /= (/ 6, N, N, rea /))) deallocate(mobility)
 end if
 if (.not. allocated(mobility)) allocate(mobility(6,N,N,rea))

 call periodic_setup_cutoffs(cutoff, rcut_h, rcut_h2, kcut_h, &
                             rcut_m, rcut_m2, kcut_m, &
                             rcut_max, kcut_max, diag_caixa)
 call periodic_precompute_reciprocal(konda_x_s, konda_y_s, konda_z_s, &
                                     knormal_x_s, knormal_y_s, knormal_z_s, &
                                     modk_s, coef3_s, coef7_s, coef8_s, &
                                     aux_periodico_s)

 self = 1.0 - (6.0*(pi**(-0.5))*qsi) + ((40.0/3.0)*(pi**(-0.5))*(qsi**3.0))

!$acc update device(X, ILF, cof1, cof2, cofov, N, nb, nbr) if(gpu)
!$acc update device(shear, l, h, shear_offset) if(gpu)
!$acc parallel loop gang vector collapse(3) if(gpu) &
!$acc private(dx,dy,dz,rijx,rijy,rijz,r2,modrij,t,c1,c2,d,m) &
!$acc private(mxx,mxy,mxz,myy,myz,mzz)
!$omp parallel do collapse(2) if(openmp) schedule(dynamic,8) &
!$omp private(s,dx,dy,dz,rijx,rijy,rijz,r2,modrij,t,c1,c2,d,m,mxx,mxy,mxz,myy,myz,mzz)
 do q=1,rea
 do i=1,N
 do j=1,N
  if (j < i) cycle

  mxx = 0.0; mxy = 0.0; mxz = 0.0
  myy = 0.0; myz = 0.0; mzz = 0.0
  if (j == i) then
   mxx = self; myy = self; mzz = self
  end if

  dx = X(q,i,1) - X(q,j,1)
  dy = X(q,i,2) - X(q,j,2)
  dz = X(q,i,3) - X(q,j,3)

! Real space
!$acc loop seq
  do s=1,nb
   if (j == i .and. ILF(s,1) == 0.0 .and. ILF(s,2) == 0.0 .and. ILF(s,3) == 0.0) cycle
   rijx = dx - ILF(s,1)*l
   rijy = dy - ILF(s,2)*l
   rijz = dz - ILF(s,3)*h
   ! Lees-Edwards cells, as in periodic_real_space_qi
   if (shear) then
    rijy = dy - ILF(s,3)*shear_offset
    rijy = rijy - l*nint(rijy/l) - ILF(s,2)*l
   end if
   r2 = rijx*rijx + rijy*rijy + rijz*rijz
   if (cutoff .and. r2 > rcut_h2) cycle
   modrij = sqrt(r2)

   if (r2 <= 4.0) then  ! overlapping pair
    t = 0.5*modrij*(nov - 1)
    m = min(int(t) + 1, nov - 1)
    t = t - (m - 1)
    c1 = cofov(1,m) + t*(cofov(1,m+1) - cofov(1,m))
    c2 = cofov(2,m) + t*(cofov(2,m+1) - cofov(2,m))
   else
    d = 1 + int(9999.0*(modrij-2.0)/((3.0**0.5)*l*(nb**(1.0/3.0))))
    d = min(max(d, 2), 9999)
    call periodic_real_hydrodynamic_coefficients(d, modrij, modrij - cof1(1,d), c1, c2)
   end if

   if (r2 > 0.0) c2 = c2/r2
   mxx = mxx + c1 + c2*rijx*rijx
   mxy = mxy + c2*rijx*rijy
   mxz = mxz + c2*rijx*rijz
   myy = myy + c1 + c2*rijy*rijy
   myz = myz + c2*rijy*rijz
   mzz = mzz + c1 + c2*rijz*rijz
  end do

! Reciprocal space
!$acc loop seq
  do s=1,nbr
   if (modk_s(s) == 0.0) cycle
   if (cutoff .and. modk_s(s) > kcut_h) cycle
   t = coef3_s(s)*cos(konda_x_s(s)*dx + konda_y_s(s)*dy + konda_z_s(s)*dz)
   mxx = mxx + t*(1.0 - knormal_x_s(s)*knormal_x_s(s))
   mxy = mxy - t*knormal_x_s(s)*knormal_y_s(s)
   mxz = mxz - t*knormal_x_s(s)*knormal_z_s(s)
   myy = myy + t*(1.0 - knormal_y_s(s)*knormal_y_s(s))
   myz = myz - t*knormal_y_s(s)*knormal_z_s(s)
   mzz = mzz + t*(1.0 - knormal_z_s(s)*knormal_z_s(s))
  end do

  mobility(1,j,i,q) = mxx;  mobility(1,i,j,q) = mxx
  mobility(2,j,i,q) = mxy;  mobility(2,i,j,q) = mxy
  mobility(3,j,i,q) = mxz;  mobility(3,i,j,q) = mxz
  mobility(4,j,i,q) = myy;  mobility(4,i,j,q) = myy
  mobility(5,j,i,q) = myz;  mobility(5,i,j,q) = myz
  mobility(6,j,i,q) = mzz;  mobility(6,i,j,q) = mzz
 end do
 end do
 end do
!$omp end parallel do

end subroutine periodic_mobility_matrix

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_mobility_product             !
!***************************************************!
! v = M.f for every realization, with the matrix of !
! periodic_mobility_matrix                          !
!***************************************************!

subroutine periodic_mobility_product(f, v)
 implicit none
 real, intent(in)  :: f(3,N,rea)
 real, intent(out) :: v(3,N,rea)
 logical :: gpu, openmp
 integer :: q, i, j
 real    :: vx, vy, vz

 gpu    = trim(adjustl(parallel_mode)) == 'OPENACC'
 openmp = trim(adjustl(parallel_mode)) == 'OPENMP'

!$acc parallel loop gang collapse(2) if(gpu) copyin(f) copyout(v) private(vx,vy,vz)
!$omp parallel do collapse(2) if(openmp) private(j,vx,vy,vz)
 do q=1,rea
 do i=1,N
  vx = 0.0; vy = 0.0; vz = 0.0
!$acc loop vector reduction(+:vx,vy,vz)
  do j=1,N
   vx = vx + mobility(1,j,i,q)*f(1,j,q) + mobility(2,j,i,q)*f(2,j,q) + mobility(3,j,i,q)*f(3,j,q)
   vy = vy + mobility(2,j,i,q)*f(1,j,q) + mobility(4,j,i,q)*f(2,j,q) + mobility(5,j,i,q)*f(3,j,q)
   vz = vz + mobility(3,j,i,q)*f(1,j,q) + mobility(5,j,i,q)*f(2,j,q) + mobility(6,j,i,q)*f(3,j,q)
  end do
  v(1,i,q) = vx
  v(2,i,q) = vy
  v(3,i,q) = vz
 end do
 end do
!$omp end parallel do

end subroutine periodic_mobility_product

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: periodic_mobility_square_root         !
!***************************************************!
! v = M^(1/2).z for every realization, by the       !
! Lanczos method (Ando, Chow, Saad and Skolnick,    !
! J. Chem. Phys. 137, 064106, 2012).                !
!                                                   !
! After m products with M there is an orthonormal   !
! basis V = (v1,...,vm), with v1 = z/|z|, in which M!
! is the tridiagonal matrix T = (a,b), and          !
!                                                   !
!   M^(1/2).z ~ |z| V.T^(1/2).e1                    !
!                                                   !
! The iterations stop when the result of all the    !
! realizations changes by less than lanczos_tol.    !
! Since V is orthonormal, this change is computed   !
! from the coefficients c = T^(1/2).e1 alone.       !
!                                                   !
! The iterations are made in groups (lanczos_first, !
! then lanczos_more at a time), each one in a single!
! parallel region: many short ones are slow on GPUs !
!***************************************************!

subroutine periodic_mobility_square_root(z, v)
 implicit none
 real, intent(in)  :: z(3,N,rea)
 real, intent(out) :: v(3,N,rea)
 real, allocatable :: basis(:,:,:,:)
 real(8) :: a(lanczos_max,rea), b(lanczos_max,rea), c(lanczos_max,rea)
 real(8) :: previous(lanczos_max), norm(rea)
 real(8) :: x, scale, change
 real    :: vx, vy, vz
 integer :: q, i, j, k, m1, m2
 logical :: gpu, openmp

 gpu    = trim(adjustl(parallel_mode)) == 'OPENACC'
 openmp = trim(adjustl(parallel_mode)) == 'OPENMP'
 allocate(basis(3,N,0:lanczos_max+1,rea))
 a = 0.0d0; b = 0.0d0; c = 0.0d0

 m1 = 1
 m2 = lanczos_first
 do ! groups of iterations, until convergence

!$acc parallel loop gang if(gpu) copyin(z) copy(a, b, norm) private(x,scale)
!$omp parallel do if(openmp) private(i,j,k,x,scale,vx,vy,vz)
  do q=1,rea

   if (m1 == 1) then
    x = 0.0d0
!$acc loop vector reduction(+:x)
    do i=1,N
     x = x + dble(z(1,i,q))**2 + dble(z(2,i,q))**2 + dble(z(3,i,q))**2
    end do
    norm(q) = sqrt(x)
    scale = 0.0d0
    if (x > 0.0d0) scale = 1.0d0/norm(q)
!$acc loop vector
    do i=1,N
     basis(1:3,i,0,q) = 0.0
     basis(1:3,i,1,q) = real(scale*z(1:3,i,q))
    end do
   end if

!$acc loop seq
   do k=m1,m2

    ! v(k+1) = M.v(k);  a = v(k).M.v(k)
    x = 0.0d0
!$acc loop vector private(vx,vy,vz) reduction(+:x)
    do i=1,N
     vx = 0.0; vy = 0.0; vz = 0.0
!$acc loop seq
     do j=1,N
      vx = vx + mobility(1,j,i,q)*basis(1,j,k,q) + mobility(2,j,i,q)*basis(2,j,k,q) &
              + mobility(3,j,i,q)*basis(3,j,k,q)
      vy = vy + mobility(2,j,i,q)*basis(1,j,k,q) + mobility(4,j,i,q)*basis(2,j,k,q) &
              + mobility(5,j,i,q)*basis(3,j,k,q)
      vz = vz + mobility(3,j,i,q)*basis(1,j,k,q) + mobility(5,j,i,q)*basis(2,j,k,q) &
              + mobility(6,j,i,q)*basis(3,j,k,q)
     end do
     basis(1,i,k+1,q) = vx
     basis(2,i,k+1,q) = vy
     basis(3,i,k+1,q) = vz
     x = x + dble(vx)*basis(1,i,k,q) + dble(vy)*basis(2,i,k,q) + dble(vz)*basis(3,i,k,q)
    end do
    a(k,q) = x

    ! v(k+1) = v(k+1) - a*v(k) - b(k-1)*v(k-1);  b = |v(k+1)|
    scale = 0.0d0
    if (k > 1) scale = b(k-1,q)
    x = 0.0d0
!$acc loop vector reduction(+:x)
    do i=1,N
     basis(1:3,i,k+1,q) = basis(1:3,i,k+1,q) - real(a(k,q))*basis(1:3,i,k,q) &
                                             - real(scale)*basis(1:3,i,k-1,q)
     x = x + dble(basis(1,i,k+1,q))**2 + dble(basis(2,i,k+1,q))**2 + dble(basis(3,i,k+1,q))**2
    end do

    ! The basis is complete when b vanishes (a single particle, for example):
    ! the next vectors are zero and do not contribute
    b(k,q) = sqrt(x)
    if (b(k,q) <= 1.0d-5*abs(a(k,q))) b(k,q) = 0.0d0
    scale = 0.0d0
    if (b(k,q) > 0.0d0) scale = 1.0d0/b(k,q)
!$acc loop vector
    do i=1,N
     basis(1:3,i,k+1,q) = real(scale)*basis(1:3,i,k+1,q)
    end do
   end do
  end do
!$omp end parallel do

  ! Change of the result in the last iteration
  change = 0.0d0
  do q=1,rea
   previous = 0.0d0
   call tridiagonal_square_root(m2-1, a(1:m2-1,q), b(1:m2-1,q), previous(1:m2-1))
   call tridiagonal_square_root(m2, a(1:m2,q), b(1:m2,q), c(1:m2,q))
   x = sum((c(1:m2,q) - previous(1:m2))**2)/max(sum(c(1:m2,q)**2), tiny(1.0d0))
   change = max(change, sqrt(x))
  end do
  if (change < lanczos_tol .or. m2 + lanczos_more > lanczos_max) exit
  m1 = m2 + 1
  m2 = m2 + lanczos_more
 end do
 lanczos_iterations = m2

 if (change >= lanczos_tol) then
  write(*,*) 'WARNING: Brownian velocities not converged, relative change =', real(change)
 end if

!$acc parallel loop collapse(2) if(gpu) copyin(c, norm) copyout(v)
 do q=1,rea
 do i=1,N
  v(1:3,i,q) = 0.0
!$acc loop seq
  do k=1,m2
   v(1:3,i,q) = v(1:3,i,q) + real(norm(q)*c(k,q))*basis(1:3,i,k,q)
  end do
 end do
 end do

end subroutine periodic_mobility_square_root

!***************************************************!
! SIMMSUS                                           !
! SUBROUTINE: tridiagonal_square_root               !
!***************************************************!
! First column of T^(1/2), T = symmetric tridiagonal!
! matrix with diagonal a and off-diagonal b, from   !
! its eigenvalues and eigenvectors (Jacobi          !
! rotations: the matrix is very small)              !
!***************************************************!

pure subroutine tridiagonal_square_root(m, a, b, c)
 implicit none
 integer, intent(in)  :: m
 real(8), intent(in)  :: a(m), b(m)
 real(8), intent(out) :: c(m)
 real(8) :: T(m,m), Q(m,m), x, y, theta, cs, sn
 integer :: i, j, sweep

 T = 0.0d0
 Q = 0.0d0
 do i=1,m
  T(i,i) = a(i)
  Q(i,i) = 1.0d0
  if (i < m) then
   T(i,i+1) = b(i)
   T(i+1,i) = b(i)
  end if
 end do

 do sweep=1,30
  x = 0.0d0
  do i=1,m-1
   x = x + sum(T(i,i+1:m)**2)
  end do
  if (x <= 1.0d-24*sum(a**2)) exit
  do i=1,m-1
  do j=i+1,m
   if (T(i,j) == 0.0d0) cycle
   theta = 0.5d0*atan2(2.0d0*T(i,j), T(j,j) - T(i,i))
   cs = cos(theta); sn = sin(theta)
   call rotate(T(:,i), T(:,j), cs, sn)
   call rotate(T(i,:), T(j,:), cs, sn)
   call rotate(Q(:,i), Q(:,j), cs, sn)
  end do
  end do
 end do

 c = 0.0d0
 do i=1,m
  x = sqrt(max(T(i,i), 0.0d0))
  y = Q(1,i)
  c = c + x*y*Q(:,i)
 end do

contains

 pure subroutine rotate(p, r, cs, sn)
  real(8), intent(inout) :: p(m), r(m)
  real(8), intent(in)    :: cs, sn
  real(8) :: old(m)
  old = p
  p = cs*old - sn*r
  r = sn*old + cs*r
 end subroutine rotate

end subroutine tridiagonal_square_root

end module periodic_interactions_module
