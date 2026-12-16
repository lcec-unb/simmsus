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
!                      SIMMSUS                    !
! SUBROUTINE: ewald_parameters                    !
!*************************************************!
! Splitting parameter qsi and size of the         !
! reciprocal lattice for a box l x l x h, h >= l  !
! (h/l = BOX ASPECT RATIO).                       !
!                                                 !
! qsi = sqrt(pi)/l, so that the images n = -2..2  !
! are enough in real space. The reciprocal terms decay as       !
! exp(-k^2/(4 qsi^2)): the vectors kept in z      !
! (|n| <= nkz) are all those with |k| below the   !
! first one neglected in x and y, 4 pi/l. With    !
! h = l this gives nkz = 1 (27 vectors); with     !
! h = 2l and 4l, nkz = 3 and 7.                   !
!                                                 !
! With shear the lattice is tilted and the z com- !
! ponent of the vectors with n_y = +-1 is shifted !
! by up to half of 2 pi/h: one more vector is kept!
! on each side.                                   !
!*************************************************!

subroutine ewald_parameters
  implicit none

  qsi = 1.0*((pi**0.5)/((l*l*l)**(1.0/3.0)))
  nkz = max(1, ceiling(2.0*h/l - 1.0e-3) - 1)
  if (shear) nkz = nkz + 1
  nbr = 9*(2*nkz + 1)
end subroutine ewald_parameters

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
  real kmin_tab, kmax_tab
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
    end if
    if (tmagper .or. fmagper) then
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
    ! (tc, stored in cof5, is also used by the periodic forces)
    if (tmagper) then
      tb(2,i) = (ERFC(SIG*RR1) + ((2.0*SIG*RR1)/SQRT(pi))*EXP(-SIG2*RR2))/RR3
    end if
    if (tmagper .or. fmagper) then
      tc(2,i) = (3.0*ERFC(SIG*RR1) + ((2.0*SIG*RR1)/SQRT(pi))*(3.0 + 2.0*SIG2*RR2)*EXP(-SIG2*RR2))/RR5
    end if

    ! Computing the functions used to calculate periodic magnetic forces (in real space)
    if (fmagper) then
      td(2,i) = (15.0*ERFC(SIG*RR1) + ((2.0*SIG*RR1)/SQRT(pi))*(15.0 + (10.0*SIG2*RR2 + 4.0*SIG4*RR4)) &
                 *EXP(-SIG2*RR2))/RR7
    end if

    ! Same procedure done now for the reciprocal space
    ! Calculating all possible wave numbers
    ! from the smallest |k| (2pi/max(L,H)) to the largest |k| of the
    ! reciprocal lattice (n = -1..1 in x and y, -nkz..nkz in z)
    kmin_tab = 2.0*pi/max(e,y)
    kmax_tab = 2.0*pi*sqrt(2.0/(e*e) + real(nkz*nkz)/(y*y))
    ! sheared lattice: n_z shifted by up to 1/2
    if (shear) kmax_tab = 2.0*pi*sqrt(2.0/(e*e) + (nkz + 0.5)**2/(y*y))
    d(1,i) = kmin_tab + (i-1)*((kmax_tab - kmin_tab)/9999.0)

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
      ! field of a lattice of dipoles (tin-foil), k = 2 pi n / L:
      ! -(4 pi/V) exp(-k^2/(4 qsi^2))/k^2 (d.k) k cos(k.r)
      te(2,i) = -(4.0*pi/(e*e*y))*EXP(-0.25*RR2/SIG2)/RR2
    end if

    ! Computing the functions used to calculate periodic magnetic forces (in reciprocal space)
    if (fmagper) then
      tf(1,i) = d(1,i)
      ! gradient of the term above: +(4 pi/V) exp(-k^2/(4 qsi^2))/k^2 (di.k)(dj.k) k sin(k.r)
      tf(2,i) = (4.0*pi/(e*e*y))*EXP(-0.25*RR2/SIG2)/RR2
    end if

    cof1(1,i) = b(1,i)
    cof1(2,i) = b(2,i)
    cof2(1,i) = c(1,i)
    cof2(2,i) = c(2,i)
    cof3(1,i) = d(1,i)
    cof3(2,i) = d(2,i)

    if (tmagper .or. fmagper) then
      cof5(1,i) = tc(1,i)
      cof5(2,i) = tc(2,i)
    end if

    if (tmagper) then
      cof4(1,i) = tb(1,i)
      cof4(2,i) = tb(2,i)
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

  call overlap_table

end subroutine tabelagreen

!*************************************************!
!                      SIMMSUS                    !
! SUBROUTINE: overlap_table                       !
!*************************************************!
! Real-space Ewald coefficients for overlapping   !
! pairs, r < 2 (radius units).                    !
!                                                 !
! The reciprocal sum contains the smooth part of  !
! the far-field interaction of every pair. For an !
! overlapping pair the real-space part is         !
!   near(r) - [far(r) - real(r)],                 !
! where far - real is that smooth part, so that   !
! the sum of both is near(r) plus the images, for !
! any qsi. Each coefficient is continuous with    !
! the real-space tables at r = 2.                 !
!                                                 !
! Hydrodynamics: near is the Rotne-Prager tensor  !
! of overlapping spheres,                         !
!   (1 - 9r/32) I + (3r/32) rr,                   !
! which keeps the mobility positive definite.     !
!   cofov(1,:): coefficient of I                  !
!   cofov(2,:): coefficient of rr (unit vectors)  !
!                                                 !
! Dipoles: near is the point-dipole interaction   !
! with r replaced by the contact value rsat = 2   !
! (see variables.f90), with unit vectors e = r/r: !
!   cofov(3,:), cofov(4,:): torque                !
!     di x [c4 (dj.e) e - c3 dj]                  !
!   cofov(5,:), cofov(6,:): force                 !
!     c5 [(di.dj) e + (di.e) dj + (dj.e) di]      !
!     - c6 (di.e)(dj.e) e                         !
!                                                 !
! Double precision: far and real diverge as       !
! 1/r^3 and cancel for small r. Below r0 the      !
! smooth part is replaced by its value at r = 0.  !
!*************************************************!

subroutine overlap_table
  implicit none
  integer :: m
  real(8), parameter :: r0 = 0.02d0
  real(8) :: r, s, g, e, x2, sqpi, smooth1, smooth2, smooth3, smooth4, smooth5, smooth6

  cofov = 0.0
  s    = dble(qsi)
  sqpi = sqrt(acos(-1.0d0))

  do m = 1, nov
    r = 2.0d0*dble(m - 1)/dble(nov - 1)
    g = exp(-(s*r)**2)/sqpi
    e = erf(s*r)

    if (ligaih) then
      if (r > r0) then
        smooth1 = (0.75d0/r + 0.5d0/r**3)*e - (4.0d0*s**7*r**4 + 3.0d0*s**3*r**2 &
                  - 20.0d0*s**5*r**2 - 4.5d0*s + 14.0d0*s**3 + s/r**2)*g
        smooth2 = (0.75d0/r - 1.5d0/r**3)*e - (-4.0d0*s**7*r**4 - 3.0d0*s**3*r**2 &
                  + 16.0d0*s**5*r**2 + 1.5d0*s - 2.0d0*s**3 - 3.0d0*s/r**2)*g
      else
        ! limit r -> 0: the same smooth part removed from the self-mobility
        smooth1 = 6.0d0*s/sqpi - 40.0d0*s**3/(3.0d0*sqpi)
        smooth2 = 0.0d0
      end if
      cofov(1,m) = real(1.0d0 - 9.0d0*r/32.0d0 - smooth1)
      cofov(2,m) = real(3.0d0*r/32.0d0 - smooth2)
    end if

    if (tmagper .or. fmagper) then
      if (r > r0) then
        x2 = (s*r)**2
        g  = 2.0d0*s*r*g
        smooth3 = (e - g)/r**3
        smooth4 = (3.0d0*e - g*(3.0d0 + 2.0d0*x2))/r**3
        smooth5 = smooth4/r
        smooth6 = (15.0d0*e - g*(15.0d0 + 10.0d0*x2 + 4.0d0*x2**2))/r**4
      else
        smooth3 = 4.0d0*s**3/(3.0d0*sqpi)
        smooth4 = 0.0d0
        smooth5 = 0.0d0
        smooth6 = 0.0d0
      end if
      cofov(3,m) = real( 1.0d0/rsat**3 - smooth3)
      cofov(4,m) = real( 3.0d0/rsat**3 - smooth4)
      cofov(5,m) = real( 3.0d0/rsat**4 - smooth5)
      cofov(6,m) = real(15.0d0/rsat**4 - smooth6)
    end if
  end do

end subroutine overlap_table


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
integer aux, a, b, c, i, s

aux = nint(nb**(1.0/3.0))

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

! Writing the initial configuration of all the physical lattices
! (the periodic images are generated on the fly by the Ewald kernels
! from ILF, so they are not stored)

if(k.eq.0)then
open(872,file='typical_initial_lattice.plt')
write(872,'(1X,A)') 'Variables= "X1","X2","X3"'
do a=1,nb
do b=1,N
write(872,'(3(1X,ES15.8E2))') X(1,b,1) + ILF(a,1)*l, X(1,b,2) + ILF(a,2)*l, X(1,b,3) + ILF(a,3)*h
end do
end do
close(872)
end if

! Creating the lattice's indeces in the reciprocal space

if (allocated(ILR)) deallocate(ILR)
allocate(ILR(nbr,3))

s = 0
do a=-1,1
do b=-1,1
do c=-nkz,nkz
s = s + 1
ILR(s,1)=a
ILR(s,2)=b
ILR(s,3)=c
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
  ! a = number of reciprocal vectors (nbr)
  ! b = cof3   (grade de k de referência)   [2 x 10000]
  ! c = cofx   (tabela a interpolar)        [2 x 10000]
  ! d = coeficientex (saída: valor interpolado)
  ! e = |k| (modk)
  ! f = l (comprimento da caixa)

  integer, intent(in)  :: a
  real   , intent(in)  :: b(2,10000), c(2,10000), e, f
  real   , intent(out) :: d

  integer :: g
  real    :: kmin, kmax, t, diferenca_interpol2
  real    :: two_pi_over_l

  two_pi_over_l = 2.0*pi / f

  ! Tabulated |k| interval, taken from the table itself (tabelagreen fills
  ! b(1,:) from 2pi/L up to the largest |k| of the reciprocal lattice used)
  kmin = b(1,1)
  kmax = b(1,10000)
  if (kmax <= kmin) kmax = kmin + two_pi_over_l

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
