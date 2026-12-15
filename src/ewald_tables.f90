!*************************************************!
!                      SIMMSUS                    !
! MODULE: ewald_tables_module                     !
!*************************************************!
! Green function tables and periodic lattices for the Ewald sums
! (routines moved unchanged from subroutines.f90)
!*************************************************!

module ewald_tables_module
use variables
use iso_fortran_env, only: error_unit
implicit none
contains

!*************************************************!
! 		     SIMMSUS			  ! 
!SUBROUTINE: tabelagreen			  !					         
!Last update: 16/07/2023			  !
!*************************************************!

!************************************************!
! Subroutine resposible for pre-calculating the  !
! Green functions used in the calculation of pe- !
! riodic interactions, due to hydrodynamic for-  !
! ces and magnetic forces and torques.           ! 
! This procedure is done to decrease the compu-  !
! tational cost, since theses functions are pre- !
! calculated only once and are simply called any-!
! time a force or torque on a particle is calcu- !
! lated through the code in future loops.        !
!************************************************!

subroutine tabelagreen(a,e,f,g,y)
  implicit none
  ! arguments
  real     a        ! qsi (parâmetro de convergência)
  real     e, y     ! e = l, y = h
  integer  f, g     ! f = nb, g = nbr

  ! local variables
  integer i
  real RR1, RR2, RR3, RR4, RR5, RR7
  real SIG, SIG2, SIG3, SIG4, SIG5, SIG7
  real b(2,10000), c(2,10000), d(2,10000)
  real tb(2,10000), tc(2,10000), td(2,10000), tf(2,10000)
  real te(2,10000)

  ! Making a table with all the coefficients
  do i = 1, 10000

    b(1,i) = 2.0 + (i-1)*(((3.0**0.5)*e*(f**(1.0/3.0)))/9999.0)
    c(1,i) = b(1,i)

    if (tmagper) then
      tb(1,i) = b(1,i)
      tc(1,i) = b(1,i)
    end if
    if (fmagper) then
      td(1,i) = b(1,i)
    end if

    ! Calculating the powers of all the possible distances between the particles
    RR1 = b(1,i)
    RR2 = b(1,i)**2.0
    RR3 = b(1,i)**3.0
    RR4 = b(1,i)**4.0
    RR5 = b(1,i)**5.0
    RR7 = b(1,i)**7.0

    SIG  = qsi
    SIG2 = qsi**2.0
    SIG3 = qsi**3.0
    SIG4 = qsi**4.0
    SIG5 = qsi**5.0
    SIG7 = qsi**7.0

    ! Computing the functions used to calculate hydrodynamic interactions (in real space)
    if (ligaih) then
      b(2,i) = (0.75/RR1 + 0.5/RR3)*ERFC(SIG*RR1) + (4.0*SIG7*RR4 + 3.0*SIG3*RR2 - &
               & 20.0*SIG5*RR2 - 4.50*SIG + 14.0*SIG3 + SIG/RR2)*EXP(-SIG2*RR2)/SQRT(pi)
      c(2,i) = (0.75/RR1 - 1.5/RR3)*ERFC(SIG*RR1) + (-4.0*SIG7*RR4 - 3.0*SIG3*RR2 + &
               & 16.0*SIG5*RR2 + 1.50*SIG - 2.0*SIG3 - 3.0*SIG/RR2)*EXP(-SIG2*RR2)/SQRT(pi)
    end if

    ! Computing the functions used to calculate periodic magnetic torques (in real space)
    if (tmagper) then
      tb(2,i) = (ERFC(SIG*RR1) + ((2.0*SIG*RR1)/SQRT(pi))*EXP(-SIG2*RR2))/RR3
      tc(2,i) = (3.0*ERFC(SIG*RR1) + ((2.0*SIG*RR1)/SQRT(pi))*(3.0 + 2.0*SIG2*RR2)*EXP(-SIG2*RR2))/RR5
    end if

    ! Computing the functions used to calculate periodic magnetic forces (in real space)
    if (fmagper) then
      td(2,i) = (15.0*ERFC(SIG*RR1) + ((2.0*SIG*RR1)/SQRT(pi))*(15.0 + (10.0*SIG2*RR2 + 4.0*SIG4*RR4)) &
                 *EXP(-SIG2*RR2))/RR7
    end if

    ! Same procedure done now for the reciprocal space
    ! Calculating all possible wave numbers
    if (nint(g**(1.0/3.0)) .eq. 5) then
      d(1,i) = (2.0*pi/e) + (i-1)*(((4.0*(3.0**0.5)*pi/e) - (2.0*pi/e))/9999.0)
    end if
    if (nint(g**(1.0/3.0)) .eq. 3) then
      d(1,i) = (2.0*pi/e) + (i-1)*(((2.0*(3.0**0.5)*pi/e) - (2.0*pi/e))/9999.0)
    end if

    ! Determining the 2th and 4th powers of these possible wave numbers
    RR2 = d(1,i)**2.0
    RR4 = d(1,i)**4.0

    ! Computing the functions used to calculate hydrodynamic interactions (in reciprocal space)
    if (ligaih) then
      d(2,i) = (1.0/(e*e*y))*(1.0 - RR2/3.0)*(1.0 + 0.25*RR2/SIG2 + 0.125*RR4/SIG4) * &
               6.0*pi*EXP(-0.25*RR2/SIG2)/RR2
    end if

    ! Computing the functions used to calculate periodic magnetic torques (in reciprocal space)
    if (tmagper) then
      te(1,i) = d(1,i)
      te(2,i) = -(1.0/(e*e*y))*(4.0*pi*EXP(-((pi/e)**2.0)*RR2/SIG2))
    end if

    ! Computing the functions used to calculate periodic magnetic forces (in reciprocal space)
    if (fmagper) then
      tf(1,i) = d(1,i)
      tf(2,i) = ((8.0*(pi**2.0))/((e**4.0)*RR2))*EXP(-((pi**2.0)*RR2)/(SIG2*(e**2.0)))/RR2
    end if

    cof1(1,i) = b(1,i)
    cof1(2,i) = b(2,i)
    cof2(1,i) = c(1,i)
    cof2(2,i) = c(2,i)
    cof3(1,i) = d(1,i)
    cof3(2,i) = d(2,i)

    if (tmagper) then
      cof4(1,i) = tb(1,i)
      cof4(2,i) = tb(2,i)
      cof5(1,i) = tc(1,i)
      cof5(2,i) = tc(2,i)
      cof7(1,i) = te(1,i)
      cof7(2,i) = te(2,i)
    end if

    if (fmagper) then
      cof6(1,i) = td(1,i)
      cof6(2,i) = td(2,i)
      cof8(1,i) = tf(1,i)
      cof8(2,i) = tf(2,i)
    end if

  end do

end subroutine tabelagreen


!*************************************************!
! 		     SIMMSUS			  ! 
!SUBROUTINE: estrutura_periodica		  !					         
!Last update: 16/07/2023			  !
!*************************************************!

!*************************************************!
! Suroutine responsible for creating a periodic   !
! strucutre (lattice) containing copies of a phy- !
! sical cell with the interacting particles repli-!
! cated through the real and reciprocal spaces    !
! using the Ewald summation technique (1921) des- !
! cribed in details in the works of Beenakker     !
! (1986), Abade (2002), Gontijo (2013)            !
!*************************************************!

subroutine estrutura_periodica(k)
implicit none

integer, intent(in) :: k
integer auxper(5), auxper2(5), auxper3(5)
integer aux, auxk, a, b, c, i, s

aux = nint(nb**(1.0/3.0))
auxk = nint(nbr**(1.0/3.0))

! Creating the lattices indeces in the real space

auxper=0

if(aux == 5)then
auxper(1)=1
auxper(2)=2
auxper(3)=3
auxper(4)=4
auxper(5)=5

auxper2(1)=0
auxper2(2)=5
auxper2(3)=10
auxper2(4)=15
auxper2(5)=20

auxper3(1)=0
auxper3(2)=25
auxper3(3)=50
auxper3(4)=75
auxper3(5)=100
end if

if(aux == 3)then
auxper(1)=1
auxper(2)=2
auxper(3)=3

auxper2(1)=0
auxper2(2)=3
auxper2(3)=6

auxper3(1)=0
auxper3(2)=9
auxper3(3)=18
end if

do a=1,aux
do b=1,aux
do c=1,aux

! Number of physical boxes

s=auxper3(a)+ auxper2(b) +auxper(c)

if(aux == 5) then
ILF(s,1)=a-3
ILF(s,2)=b-3
ILF(s,3)=c-3
end if

if(aux == 3) then
ILF(s,1)=a-2
ILF(s,2)=b-2
ILF(s,3)=c-2
end if

end do
end do
end do

! Creating the initial configuration of all the physical lattices

do a=1,nb
do b=1,rea
do i=1,N

XI(a,b,i,1)= X(b,i,1) + ILF(a,1)*l
XI(a,b,i,2)= X(b,i,2) + ILF(a,2)*l
XI(a,b,i,3)= X(b,i,3) + ILF(a,3)*h

end do
end do
end do

if(k.eq.0)then
open(872,file='typical_initial_lattice.plt')
write(872,*)'Variables= "X1","X2","X3"'
do a=1,nb
do b=1,N
write(872,*) XI(a,1,b,1),XI(a,1,b,2),XI(a,1,b,3)
end do
end do
end if

! Creating the lattice's indeces in the reciprocal space

if(auxk == 5)then
auxper(1)=1
auxper(2)=2
auxper(3)=3
auxper(4)=4
auxper(5)=5

auxper2(1)=0
auxper2(2)=5
auxper2(3)=10
auxper2(4)=15
auxper2(5)=20

auxper3(1)=0
auxper3(2)=25
auxper3(3)=50
auxper3(4)=75
auxper3(5)=100
end if

if(auxk == 3)then
auxper(1)=1
auxper(2)=2
auxper(3)=3

auxper2(1)=0
auxper2(2)=3
auxper2(3)=6

auxper3(1)=0
auxper3(2)=9
auxper3(3)=18
end if

do a=1,auxk
do b=1,auxk
do c=1,auxk

! Number of reciprocal lattices

s=auxper3(a)+ auxper2(b) +auxper(c)

if(auxk == 5) then
ILR(s,1)=a-3
ILR(s,2)=b-3
ILR(s,3)=c-3
end if

if(auxk == 3) then
ILR(s,1)=a-2
ILR(s,2)=b-2
ILR(s,3)=c-2
end if

end do
end do
end do

end subroutine estrutura_periodica


!*************************************************!
! 		     SIMMSUS			  ! 
!SUBROUTINE: interpola_reciproco		  !					         
!Last update: 16/07/2023			  !
!*************************************************!

!*************************************************!
! Subroutine resposible for interpolating the va- !
! lues of the pre-calculated the Green functions  !
! used in the calculation of periodic interactions!
! due to hydrodynamic forces, magnetic forces and !
! torques (only in the reciprocal space)          !
!*************************************************!

subroutine interpola_reciproco(a,b,c,d,e,f)
  implicit none
  ! a = number of reciprocal lattices (e.g., 27 or 125)
  ! b = cof3   (grade de k de referência)   [2 x 10000]
  ! c = cofx   (tabela a interpolar)        [2 x 10000]
  ! d = coeficientex (saída: valor interpolado)
  ! e = |k| (modk)
  ! f = l (comprimento da caixa)

  integer, intent(in)  :: a
  real   , intent(in)  :: b(2,10000), c(2,10000), e, f
  real   , intent(out) :: d

  integer :: nside, g
  real    :: kmin, kmax, t, diferenca_interpol2
  real    :: two_pi_over_l, root3

  two_pi_over_l = 2.0*pi / f
  root3         = sqrt(3.0)

  ! nside = a^(1/3) arredondado: esperamos 3 (27) ou 5 (125)
  nside = nint(a**(1.0/3.0))

  ! Definição do intervalo tabulado de |k| para a malha recíproca usada
  select case (nside)
  case (5)      ! 125 = 5^3
    kmin = two_pi_over_l                                ! 1ª casca: 1*2π/L
    kmax = (4.0*two_pi_over_l)*root3                    ! casca máxima ~ 4√3 * 2π/L
  case (3)      ! 27 = 3^3
    kmin = two_pi_over_l
    kmax = (2.0*two_pi_over_l)*root3
  case default
    ! fallback conservador (evita divisão por zero e mantém funcional)
    kmin = two_pi_over_l
    kmax = (real(nside-1)*two_pi_over_l)*root3
    if (kmax <= kmin) kmax = kmin + two_pi_over_l
  end select

  ! Parametrização no intervalo [0,1] com clamp para robustez
  if (e <= kmin) then
    t = 0.0
  else if (e >= kmax) then
    t = 1.0
  else
    t = (e - kmin) / (kmax - kmin)
  end if

  ! Escolha de índice garantindo que usaremos (g-1,g) ou (g,g+1) válidos:
  ! Aqui geramos g em [2,9999] para sempre termos g-1 >= 1 e g+1 <= 10000.
  g = 2 + int( t * 9997.0 )
  if (g < 2)     g = 2
  if (g > 9999)  g = 9999

  diferenca_interpol2 = e - b(1,g)

  if (diferenca_interpol2 >= 0.0) then
    ! interpola entre g e g+1
    d = c(2,g) + ((e - c(1,g)) / (c(1,g+1) - c(1,g))) * (c(2,g+1) - c(2,g))
  else
    ! interpola entre g-1 e g
    d = c(2,g-1) + ((e - c(1,g-1)) / (c(1,g) - c(1,g-1))) * (c(2,g) - c(2,g-1))
  end if

end subroutine interpola_reciproco

end module ewald_tables_module
