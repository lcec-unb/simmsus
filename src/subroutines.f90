!*************************************************!
!                      SIMMSUS                    !
! MODULE: subroutines                             !
!*************************************************!
! Umbrella module: gives access to all the thematic
! modules below, so that "use subroutines" keeps
! working everywhere in the code.
!*************************************************!

module subroutines
use variables
use brownian_module
use setup_module
use ewald_tables_module
use forces_module
use magnetic_module
use integrators_module
use io_output_module
use analysis_module
end module subroutines
