!*************************************************!
!                      SIMMSUS                    !
! MODULE: forces_module                           !
!*************************************************!
! short-range, gravitational and direct dipolar forces
! (routines moved unchanged from subroutines.f90)
!*************************************************!

module forces_module
use variables
use iso_fortran_env, only: error_unit
implicit none
contains

!*************************************************!
! 		     SIMMSUS			  ! 
!SUBROUTINE: gravity				  !					         
!Last update: 16/07/2023			  !
!*************************************************!

!*************************************************!
! Subroutine responsible for implementing gravita-!
! tional forces					  !
!*************************************************!
subroutine gravity
  implicit none
  integer :: i, j

  !$OMP PARALLEL DO
  do j = 1, rea
    do i = 1, N
      if (gravidade) then
        ! Gravitational forces
        FORCAS(F_GRAVITY,j,i,1) = 0.0
        FORCAS(F_GRAVITY,j,i,2) = 0.0
        FORCAS(F_GRAVITY,j,i,3) = -beta(j,i)**3.0
      else
        ! Gravitational forces
        FORCAS(F_GRAVITY,j,i,1) = 0.0
        FORCAS(F_GRAVITY,j,i,2) = 0.0
        FORCAS(F_GRAVITY,j,i,3) = 0.0
      end if
    end do
  end do
  !$OMP END PARALLEL DO
end subroutine gravity


!*************************************************!
! 		     SIMMSUS			  ! 
!SUBROUTINE: repulsion				  !					         
!Last update: 16/07/2023			  !
!*************************************************!

!*************************************************!
! Subroutine responsible for computing repulsive  !
! forces (lubrication) and contact forces for  	  !
! overlapped particles using the Hertz model	  !
!*************************************************!
subroutine repulsion
  implicit none
  integer :: i, j, q
  real    :: dx, dy, dz, r, rc, gap, fmag
  real    :: srep(3), scont(3)

  ! Short-range forces between particle i and each neighbor q, acting
  ! along (X_i - X_q)/r, with rc = (D_i + D_q)/2 the contact distance:
  !  - exponential repulsion for rc <= r <= rc + 0.2:
  !      F = 10 exp(-(r - rc)/0.01)          -> FORCAS(F_REPULSION,...)
  !  - Hertz contact for overlapping particles (eps = rc - r > 0):
  !      F = hertz_constant eps^(3/2)        -> FORCAS(F_CONTACT,...)
  !    (hertz_constant from set_contact_stiffness, time_step.f90)
  ! The contributions of all neighbors are added and distances use the
  ! minimum image convention.

  !$OMP PARALLEL DO private(i, q, dx, dy, dz, r, rc, gap, fmag, srep, scont)
  do j = 1, rea
    do i = 1, N
      srep  = 0.0
      scont = 0.0
      do q = 1, N
        if (q .eq. i) cycle

        dx = X(j,i,1) - X(j,q,1)
        dy = X(j,i,2) - X(j,q,2)
        dz = X(j,i,3) - X(j,q,3)
        dy = dy - shear_offset*nint(dz/h)   ! Lees-Edwards (0 without shear)
        dx = dx - l*nint(dx/l)
        dy = dy - l*nint(dy/l)
        dz = dz - h*nint(dz/h)
        r  = sqrt(dx*dx + dy*dy + dz*dz)
        if (r .lt. 1.0e-6) cycle

        rc  = 0.5*(DIAM(j,i) + DIAM(j,q))
        gap = r - rc

        if (gap .ge. 0.0) then
          ! short-range repulsion
          if (gap .le. 0.2) then
            fmag = 10.0*exp(-gap/0.01)
            srep(1) = srep(1) + fmag*dx/r
            srep(2) = srep(2) + fmag*dy/r
            srep(3) = srep(3) + fmag*dz/r
          end if
        else
          ! contact (Hertz) for overlapped particles
          fmag = hertz_constant*(-gap)**1.5
          scont(1) = scont(1) + fmag*dx/r
          scont(2) = scont(2) + fmag*dy/r
          scont(3) = scont(3) + fmag*dz/r
        end if
      end do

      FORCAS(F_REPULSION,j,i,:) = srep
      FORCAS(F_CONTACT,j,i,:) = scont
    end do
  end do
  !$OMP END PARALLEL DO
end subroutine repulsion


!*************************************************!
! 		     SIMMSUS			  ! 
!SUBROUTINE: forca_magnetica			  !					         
!Last update: 16/07/2023			  !
!*************************************************!

!*************************************************!
! Subroutine responsible for computing long-range !
! non-periodic dipolar interactions between the	  !
! particles					  !
!*************************************************!

subroutine forca_magnetica
  implicit none
  integer :: auxiliary
  integer :: i, j, q
  real    :: r, termo1, termo2, termo3, termo4
  real    :: rij(3), modrij

  if (mistura) then
    auxiliary = (percentual*N) + 1
  else
    auxiliary = 1
  end if

  do j = 1, rea
    do i = auxiliary, N
      do q = auxiliary, N
        if (i .ne. q) then
          ! distância entre partículas (convenção de imagem mínima)
          rij(1) = X(j,i,1) - X(j,q,1)
          rij(2) = X(j,i,2) - X(j,q,2)
          rij(3) = X(j,i,3) - X(j,q,3)
          rij(2) = rij(2) - shear_offset*nint(rij(3)/h)   ! Lees-Edwards (0 without shear)
          rij(1) = rij(1) - l*nint(rij(1)/l)
          rij(2) = rij(2) - l*nint(rij(2)/l)
          rij(3) = rij(3) - h*nint(rij(3)/h)
          r = sqrt( rij(1)**2.0 + rij(2)**2.0 + rij(3)**2.0 )

          ! partículas coincidentes: direção indefinida
          if (r .lt. 1.0e-6) then
            aux1(j,q) = 0.0
            aux2(j,q) = 0.0
            aux3(j,q) = 0.0
          else
            ! normalização do vetor R_ij
            modrij = sqrt(rij(1)**2.0 + rij(2)**2.0 + rij(3)**2.0)
            rij(1) = rij(1)/modrij
            rij(2) = rij(2)/modrij
            rij(3) = rij(3)/modrij

            ! pares sobrepostos: interação saturada no valor de contato
            r = max(r, rsat)

            termo1 = (Di(j,i,1)*Di(j,q,1) + Di(j,i,2)*Di(j,q,2) + Di(j,i,3)*Di(j,q,3)) * rij(1)
            termo2 = (Di(j,i,1)*rij(1) + Di(j,i,2)*rij(2) + Di(j,i,3)*rij(3)) * Di(j,q,1)
            termo3 = (Di(j,q,1)*rij(1) + Di(j,q,2)*rij(2) + Di(j,q,3)*rij(3)) * Di(j,i,1)
            termo4 = ((Di(j,i,1)*rij(1) + Di(j,i,2)*rij(2) + Di(j,i,3)*rij(3)) * &
                      (Di(j,q,1)*rij(1) + Di(j,q,2)*rij(2) + Di(j,q,3)*rij(3))) * rij(1)
            aux1(j,q) = (lambda_force/(r**4.0)) * (termo1 + termo2 + termo3 - 5.0*termo4)

            termo1 = (Di(j,i,1)*Di(j,q,1) + Di(j,i,2)*Di(j,q,2) + Di(j,i,3)*Di(j,q,3)) * rij(2)
            termo2 = (Di(j,i,1)*rij(1) + Di(j,i,2)*rij(2) + Di(j,i,3)*rij(3)) * Di(j,q,2)
            termo3 = (Di(j,q,1)*rij(1) + Di(j,q,2)*rij(2) + Di(j,q,3)*rij(3)) * Di(j,i,2)
            termo4 = ((Di(j,i,1)*rij(1) + Di(j,i,2)*rij(2) + Di(j,i,3)*rij(3)) * &
                      (Di(j,q,1)*rij(1) + Di(j,q,2)*rij(2) + Di(j,q,3)*rij(3))) * rij(2)
            aux2(j,q) = (lambda_force/(r**4.0)) * (termo1 + termo2 + termo3 - 5.0*termo4)

            termo1 = (Di(j,i,1)*Di(j,q,1) + Di(j,i,2)*Di(j,q,2) + Di(j,i,3)*Di(j,q,3)) * rij(3)
            termo2 = (Di(j,i,1)*rij(1) + Di(j,i,2)*rij(2) + Di(j,i,3)*rij(3)) * Di(j,q,3)
            termo3 = (Di(j,q,1)*rij(1) + Di(j,q,2)*rij(2) + Di(j,q,3)*rij(3)) * Di(j,i,3)
            termo4 = ((Di(j,i,1)*rij(1) + Di(j,i,2)*rij(2) + Di(j,i,3)*rij(3)) * &
                      (Di(j,q,1)*rij(1) + Di(j,q,2)*rij(2) + Di(j,q,3)*rij(3))) * rij(3)
            aux3(j,q) = (lambda_force/(r**4.0)) * (termo1 + termo2 + termo3 - 5.0*termo4)
          end if
        end if
      end do

      FORCAS(F_DIPOLAR,j,i,1) = sum(aux1(j,:))
      FORCAS(F_DIPOLAR,j,i,2) = sum(aux2(j,:))
      FORCAS(F_DIPOLAR,j,i,3) = sum(aux3(j,:))

      aux1 = 0.0
      aux2 = 0.0
      aux3 = 0.0
    end do
  end do

end subroutine forca_magnetica

!*************************************************!
!                      SIMMSUS                    !
! SUBROUTINE: sum_forces                          !
!*************************************************!
! Total force on each particle: sum of the slots  !
! of the force ledger FORCAS                      !
!*************************************************!

subroutine sum_forces
  implicit none
  integer :: i, j, m, c

!$OMP PARALLEL DO private(i, m, c)
  do j = 1, rea
    do i = 1, N
      do c = 1, 3
        FT(j,i,c) = FORCAS(1,j,i,c)
        do m = 2, N_FORCE_SLOTS
          FT(j,i,c) = FT(j,i,c) + FORCAS(m,j,i,c)
        end do
      end do
    end do
  end do
!$OMP END PARALLEL DO
end subroutine sum_forces

end module forces_module
