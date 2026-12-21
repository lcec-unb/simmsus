module variables
implicit none
! Declaring all global variables used in the code


! INTEGERS (NON ALLOCATABLE)
integer N, razao, iter, posicao_campo
integer nb, nbr, npast, rea, nnr
integer n2, auxiliar_continua, DeAllocateStatus
integer nfreq, contfreqinteiro1, contfreqinteiro2, multiplofreq
! Seed of the random number generator (0 = system clock), optional input
integer :: rng_seed = 0

! REAL (NON ALLOCATABLE)
real, parameter :: pi = acos(-1.0)
! Offset added to every file unit derived from rea, so that no output
! file is connected to the preconnected units 0, 5 and 6 (stderr/stdin/stdout)
integer, parameter :: uoff = 1000
! Output file units, defined once in define_units (io_output_module)
integer, allocatable :: u_pos(:), u_vel(:), u_phi(:), u_disp(:)
integer :: u_test, u_mag, u_nematic, u_qtensor, u_duffing, u_sfactor, u_bif0

! Ledger of forces FORCAS(slot,rea,N,3) and torques TORQUES(slot,rea,N,3):
! each physical mechanism writes its own slot; the total force/torque on a
! particle is the sum of the slots (sum_forces / sum_torques). A new
! mechanism enters as a new slot.
integer, parameter :: F_REPULSION = 1   ! short-range exponential repulsion
integer, parameter :: F_CONTACT   = 2   ! Hertz contact between overlapping particles
integer, parameter :: F_GRAVITY   = 3   ! gravity (sedimentation)
integer, parameter :: F_DIPOLAR   = 4   ! dipolar interactions (direct or Ewald)
integer, parameter :: F_EXTERNAL  = 5   ! external field gradient (currently off)
integer, parameter :: F_BROWNIAN  = 6   ! Brownian force
integer, parameter :: N_FORCE_SLOTS = 6
integer, parameter :: T_DIPOLAR   = 1   ! dipolar torques (direct or Ewald)
integer, parameter :: T_EXTERNAL  = 2   ! torque of the applied field
integer, parameter :: T_BROWNIAN  = 3   ! Brownian torque
integer, parameter :: N_TORQUE_SLOTS = 3
! Dipolar prefactors, set once by dipolar_prefactors (magnetic.f90) from
! lambda = alpha2 = mu0 m^2 / (4 pi d^3 kT), d = 2a, positions in radius units:
!   force  on i = lambda_force /r^4 [(di.dj)r + (di.r)dj + (dj.r)di - 5(di.r)(dj.r)r]
!   torque on i = lambda_torque/r^3  di x [3(dj.r)r - dj]
! with lambda_force = 24 lambda/Pe*, lambda_torque = 6 lambda/Pe*, where
! Pe* = Pe for the a/Us and 1/gamma_dot time scales and 1 for a^2/D (same
! convention as the external torque 3 alpha/(4 Pe*) and the Brownian terms)
real lambda_force, lambda_torque
! Distance at which the dipolar pair interaction saturates: for overlapping
! pairs (r < 2) r is replaced by the contact value 2 in 1/r^4 and 1/r^3,
! keeping the direction of r. Used by the direct and by the Ewald paths.
real, parameter :: rsat = 2.0
real bifmax, aux_real, k_real
real intervalo
real dt, percentual, qsi
real freqmax, C1, C2, C3, C4
! l, h = box sides (radius units); phi = volume fraction; Pe = Peclet number;
! Per = rotational Peclet number; ragreg = radius of the initial aggregate
real l, h, phi, Pe, Per, ragreg
! alpha2 = dipolar coupling parameter lambda = mu0 m^2/(4 pi d^3 kT) read from
!          simconfig.dat ("LAMBDA")
! alpha  = field strength parameter (Langevin parameter, "ALPHA")
real alpha2, alpha
! Constant of the Hertz contact force, F = hertz_constant*eps**1.5, set by
! set_contact_stiffness (time_step.f90)
real :: hertz_constant = 100.0
real freq, shearratei
real tempo
! Str = rotational Stokes number (set in main: 0.1 with particle inertia, 0
! without it); freqcampo/freqbeat = field
! frequencies
real Str, freqcampo, freqbeat
real n3, shearrate, St
! Lees-Edwards offset: y displacement of the periodic cell above (z + h)
! relative to the central one, h*(accumulated strain) reduced to [-l/2,l/2].
! Advanced with the positions by advance_shear_offset (integrators.f90)
real :: shear_offset = 0.0
real ILF(125,3)
! Reciprocal lattice: n = -1..1 in x and y and -nkz..nkz in z, with
! nbr = 9*(2*nkz + 1) vectors, set by ewald_parameters (27 in a cubic box)
integer :: nkz = 1
real, allocatable :: ILR(:,:)
real cof1(2,10000), cof2(2,10000)
real cof3(2,10000), cof4(2,10000)
real cof5(2,10000), cof6(2,10000)
real cof7(2,10000), cof8(2,10000)
! Real-space coefficients for overlapping pairs (r < 2), tabulated at
! r = 2(m-1)/(nov-1), m = 1..nov (see overlap_table in ewald_tables.f90)
integer, parameter :: nov = 2001
real cofov(6,nov)
real Smean, Sstd, ndir(3)
real :: nH


! REAL (ALLOCATABLES)
real, allocatable :: gpvetor(:)
real, allocatable :: campo(:)
real, allocatable :: y(:)
real, allocatable :: Di(:,:,:)
real, allocatable :: centro_massa(:,:)
real, allocatable :: aux1(:,:), aux2(:,:), aux3(:,:), aux4(:,:)
real, allocatable :: FORCAS(:,:,:,:)
real, allocatable :: TORQUES(:,:,:,:)
real, allocatable :: FT(:,:,:)
real, allocatable :: Tt(:,:,:)
real, allocatable :: X(:,:,:)
real, allocatable :: W(:,:,:)
real, allocatable :: U(:,:,:)
! Recorded velocity: velocity of the step without its Brownian part and
! without the imposed flow
real, allocatable :: UR(:,:,:)
! Displacement of every particle since the start, without the imposed flow
real(8), allocatable :: SD(:,:,:)
real, allocatable :: flutmag(:,:)
real, allocatable :: nr(:)
real, allocatable :: tempototal(:)
real, allocatable :: usistema(:,:)
real, allocatable :: DIAM(:,:)
real, allocatable :: diarand(:)
real, allocatable :: magtempo(:,:)
real, allocatable :: Qrea(:,:)
real, allocatable :: beta(:,:)

! LOGICAL
logical beating,posicao,fator,velocidade,estatistica, dipolo_ordenado
logical estatica,ordenado,torque,externo,gravidade,leito,mistura
logical gravadipolo,grafmag,browniano,tmagper,fmagper,ligaih
logical periodicidade,shear,oscillatory,agregado_inicial,continua
logical polidispersidade,printphi,oscilacampo,inertia,rotating
logical duffing,bifurcation, bifshear, ovito,magpart

! STRINGS
 character(3) rea_char
 character(23) linha1
 character(20) linha2
 character(25) linha3
 character(20) parallel_mode

! Global variables used in openacc routines

!$acc declare create(ligaih, pi, qsi, nb, N, nbr)
!$acc declare create(ilf, shear, l, h, shearrate, dt, shear_offset)
!$acc declare create(X, cof1, cof2, cof4, cof5, cof6, cofov)
!$acc declare create(U, Ft, Di)
!$acc declare create(fmagper, forcas)
!$acc declare create(tmagper, torques)
!$acc declare create(alpha2, Pe, gravidade)
!$acc declare create(lambda_force, lambda_torque)

 
end module variables
