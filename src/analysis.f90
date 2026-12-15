!*************************************************!
!                      SIMMSUS                    !
! MODULE: analysis_module                         !
!*************************************************!
! magnetization, nematic order, eigenvalues and time scales
! (routines moved unchanged from subroutines.f90)
!*************************************************!

module analysis_module
use variables
use iso_fortran_env, only: error_unit
implicit none
contains



!*************************************************!
! 		     SIMMSUS			  ! 
!SUBROUTINE: media_dipolo			  !					         
!Last update: 16/07/2023			  !
!*************************************************!

!*************************************************!
! Subroutine resposible for calculating an ensem- !
! ble average of the particles orientation to cal-!
! culate the suspension's magnetization		  !
!*************************************************!

subroutine media_dipolo(U,N,rea,media,direcao)
  implicit none
  integer :: N, rea
  integer :: i, j, k
  integer :: direcao
  real    :: U(rea,N,3)
  real    :: Di(rea,N,3)
  real    :: media

  Di = U

  media = sum(Di(:,:,direcao)) / (N*rea)
end subroutine media_dipolo


!*************************************************!
! 		     SIMMSUS			  ! 
!function: select_time_scale			  !					         
!Last update: 29/10/2025			  !
!*************************************************!

! Identify what timescale is being used to turn the
! governing equations into their nondimensional form

pure function select_time_scale(ligaih, browniano, shear, gravidade, inertia) result(mode)
    ! Retorna um inteiro com o "modo" de escala temporal:
    ! 1: a^2/D ; 2: a/Us ; 3: 1/gamma_dot ; 4: m/(6*pi*eta*a)
    logical, intent(in) :: ligaih, browniano, shear, gravidade, inertia
    integer :: mode
    if (shear) then
      mode = 3                   ! 1/gamma_dot
    else if (gravidade) then
      mode = 2                   ! a/Us
    else if (browniano) then
      mode = 1                   ! a^2/D
    else if (ligaih) then
      mode = 2                   ! a/Us
    else if (inertia) then
      mode = 4                   ! m/(6*pi*eta*a)
    else
      mode = 2                   ! fallback razoável: a/Us
    end if
  end function select_time_scale

!*************************************************!
! 		     SIMMSUS			  ! 
!subrotine: print_time_scale			  !					         
!Last update: 29/10/2025			  !
!*************************************************!

! Print a log in the terminal to inform the user
! what timescale was used to turn the equations into
! their nondimensional form

  subroutine print_time_scale(ligaih, browniano, shear, gravidade, inertia)
    implicit none
    ! Flags
    logical, intent(in) :: ligaih, browniano, shear, gravidade, inertia
    ! Locals
    integer :: mode
   
    mode = select_time_scale(ligaih, browniano, shear, gravidade, inertia)

    select case (mode)
    case (3)   ! 1/gamma_dot
    write(*,*) 'Reference timescale: t_ref = 1/γ̇'

    case (2)   ! a/Us
    write(*,*) 'Reference timescale: t_ref = a/Us'
    
    case (1)   ! a^2/D
    write(*,*) 'Reference timescale: t_ref = a²/D'
    
    case (4)   ! m/(6*pi*eta*a)
    write(*,*) 'Reference timescale: t_ref = m/(6πηa)'
    end select

  end subroutine print_time_scale

!************************************************
subroutine nematic_order(rea, N, Di, Hhat, S_medio, S_std, n_dir, nH_align, Q_out)
    !---------------------------------------------------------------------------
    ! Calcula:
    !  - Ordem nemática média S_medio
    !  - Desvio-padrão S_std (entre realizações)
    !  - Diretor nemático médio n_dir
    !  - Alinhamento nemático-campo: nH_align = |n_dir · Hhat|
    !  - (opcional) Q_out(j,:) = componentes Q11,Q12,Q13,Q22,Q23,Q33 de cada
    !    realização, usadas na autocorrelação de Q (nematic_autocorrelation)
    !
    ! Assume:
    !  - Di(j,i,:) já normalizado
    !  - Hhat(:) normalizado
    !---------------------------------------------------------------------------
    implicit none

    integer, intent(in) :: rea, N
    real,    intent(in) :: Di(rea, N, 3)
    real,    intent(in) :: Hhat(3)

    real, intent(out) :: S_medio
    real, intent(out) :: S_std
    real, intent(out) :: n_dir(3)
    real, intent(out) :: nH_align
    real, intent(out), optional :: Q_out(rea, 6)

    integer :: j, i, a, b
    real(8) :: Q(3,3), I3(3,3)
    real(8) :: u(3), normu, eps
    real(8) :: eigval(3), eigvec(3,3)
    real(8) :: vmax(3), smax
    real(8) :: vacc(3), signfix
    real(8) :: sumS, sumS2, meanS, varS
    real(8) :: dotnH

    eps = 1.0d-14

    ! Identidade 3x3
    I3 = 0.0d0
    do a = 1, 3
        I3(a,a) = 1.0d0
    end do

    vacc  = 0.0d0
    sumS  = 0.0d0
    sumS2 = 0.0d0

    do j = 1, rea

        Q = 0.0d0

        do i = 1, N
            u(1) = dble(Di(j,i,1))
            u(2) = dble(Di(j,i,2))
            u(3) = dble(Di(j,i,3))

            do a = 1, 3
                do b = 1, 3
                    Q(a,b) = Q(a,b) + 1.5d0*u(a)*u(b) - 0.5d0*I3(a,b)
                end do
            end do
        end do

        Q = Q / dble(N)

        if (present(Q_out)) then
            Q_out(j,1) = real(Q(1,1))
            Q_out(j,2) = real(Q(1,2))
            Q_out(j,3) = real(Q(1,3))
            Q_out(j,4) = real(Q(2,2))
            Q_out(j,5) = real(Q(2,3))
            Q_out(j,6) = real(Q(3,3))
        end if

        call eig_sym_3x3(Q, eigval, eigvec)
        call max_eig_3(eigval, eigvec, smax, vmax)

        sumS  = sumS  + smax
        sumS2 = sumS2 + smax*smax

        if (j == 1) then
            vacc = vmax
        else
            signfix = 1.0d0
            if ( (vacc(1)*vmax(1) + vacc(2)*vmax(2) + vacc(3)*vmax(3)) < 0.0d0 ) then
                signfix = -1.0d0
            end if
            vacc = vacc + signfix*vmax
        end if

    end do

    meanS = sumS / dble(rea)

    if (rea > 1) then
        varS = (sumS2 - dble(rea)*meanS*meanS) / dble(rea - 1)
        if (varS < 0.0d0) varS = 0.0d0
    else
        varS = 0.0d0
    end if

    S_medio = real(meanS)
    S_std   = real(sqrt(varS))

    ! Diretor médio
    normu = sqrt(vacc(1)*vacc(1) + vacc(2)*vacc(2) + vacc(3)*vacc(3))
    if (normu > eps) then
        n_dir(1) = real(vacc(1) / normu)
        n_dir(2) = real(vacc(2) / normu)
        n_dir(3) = real(vacc(3) / normu)
    else
        n_dir = 0.0
    end if

    ! Alinhamento nemático-campo (escalar)
    dotnH = n_dir(1)*Hhat(1) + n_dir(2)*Hhat(2) + n_dir(3)*Hhat(3)
    nH_align = abs( real(dotnH) )

end subroutine nematic_order

!===============================================================================
! Return the highest eigenvalue and the corresponding eigenvector
! Important to estimate the nematic order of the suspension
!===============================================================================
subroutine max_eig_3(eigval, eigvec, smax, vmax)
    implicit none
    real(8), intent(in)  :: eigval(3), eigvec(3,3)
    real(8), intent(out) :: smax, vmax(3)
    integer :: imax

    imax = 1
    if (eigval(2) > eigval(imax)) imax = 2
    if (eigval(3) > eigval(imax)) imax = 3

    smax = eigval(imax)
    vmax(1) = eigvec(1,imax)
    vmax(2) = eigvec(2,imax)
    vmax(3) = eigvec(3,imax)
end subroutine max_eig_3


!===============================================================================
! Eigenvalues and eigenvector of a symmetric 3x3 matrix through Jacobi
! Important to estimate the nematic order of the suspension
!===============================================================================
subroutine eig_sym_3x3(Ain, eigval, eigvec)
    implicit none
    real(8), intent(in)  :: Ain(3,3)
    real(8), intent(out) :: eigval(3)
    real(8), intent(out) :: eigvec(3,3)

    real(8) :: A(3,3), V(3,3)
    real(8) :: tol, apq, app, aqq, phi, c, s
    real(8) :: tmp
    integer :: p, q, it, i, j
    real(8) :: off

    A = Ain

    ! V = identidade
    V = 0.0d0
    do i = 1, 3
        V(i,i) = 1.0d0
    end do

    tol = 1.0d-14

    do it = 1, 50

        ! Soma dos termos fora da diagonal (medida de convergência)
        off = abs(A(1,2)) + abs(A(1,3)) + abs(A(2,3))
        if (off < tol) exit

        ! Escolhe maior termo fora da diagonal em módulo
        p = 1; q = 2
        if (abs(A(1,3)) > abs(A(p,q))) then
            p = 1; q = 3
        end if
        if (abs(A(2,3)) > abs(A(p,q))) then
            p = 2; q = 3
        end if

        apq = A(p,q)
        app = A(p,p)
        aqq = A(q,q)

        if (abs(apq) < tol) cycle

        phi = 0.5d0 * atan2(2.0d0*apq, (aqq - app))
        c = cos(phi)
        s = sin(phi)

        ! Atualiza A = J^T A J (rotação de Jacobi em (p,q))
        do j = 1, 3
            tmp     = c*A(p,j) - s*A(q,j)
            A(q,j)  = s*A(p,j) + c*A(q,j)
            A(p,j)  = tmp
        end do

        do i = 1, 3
            tmp     = c*A(i,p) - s*A(i,q)
            A(i,q)  = s*A(i,p) + c*A(i,q)
            A(i,p)  = tmp
        end do

        ! Zera numericamente o termo p,q (simetria)
        A(p,q) = 0.0d0
        A(q,p) = 0.0d0

        ! Atualiza V = V J
        do i = 1, 3
            tmp    = c*V(i,p) - s*V(i,q)
            V(i,q) = s*V(i,p) + c*V(i,q)
            V(i,p) = tmp
        end do

    end do

    eigval(1) = A(1,1)
    eigval(2) = A(2,2)
    eigval(3) = A(3,3)

    eigvec = V

end subroutine eig_sym_3x3

end module analysis_module
