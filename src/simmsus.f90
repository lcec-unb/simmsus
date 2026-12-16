program simmsus
use variables
use subroutines
use input_module
use time_step_module
use main_module
use statistics_module

implicit none
  real    :: tpros
  integer(8) :: ti, tf, count_rate   ! 64 bits: the count of nvfortran wraps after 36 min in 32
  
print *,"*****************************************"
print *,'*               SIMMSUS                 *'
print *,'*  SIMULATION OF MAGNETIC SUSPENSIONS   *'
print *,'*_______________________________________*'
print *,'*                                       *'
print *,'*   PROF. RAFAEL GABLER GONTIJO, PhD    *'
print *,'*_______________________________________*'
print *,'*                                       *'
print *,'*      IN DEVELOPMENT SINCE 2009        *'
print *,'*_______________________________________*'
print *,'*                                       *'
print *,'*       LAST UPDATE: 12/09/2025         *'
print *,'*                                       *'
print *,"*****************************************"
print *,''
print *,"*****************************************"
print *,'*                                       *'
print *,'*        Numerical simulation of        *'
print *,'* magnetic suspensions of hard spheres  *'  
print *,'*                                       *'
print *,'*    Langevin and Stokesian Dynamics    *'
print *,'*                                       *'
print *,"*****************************************"
print *,''

! Collecting simulation data
 call input
 
! Informing to the user the main timescale based on the input data
call print_time_scale(ligaih, browniano, shear, gravidade, inertia)

! Constant of the Hertz contact, from the forces that press the particles
call set_contact_stiffness

! Automatic time step (NUMERICAL TIME-STEP = 0) or check of the one given
call set_time_step

! Start to count the simulation time
 call system_clock(ti, count_rate)
 
! Calling the main subroutine responsible for executing the simulation
 call main
 
! Calling the statistical analysis subroutine
if(estatistica) then
 call statistics
end if

! Stops counting the simulation time
 call system_clock(tf)
 tpros=real(tf-ti)/real(count_rate)
 
print *, 'TOTAL SIMULATION TIME:',tpros,'SECONDS'
write(*,*) ''
end program simmsus
