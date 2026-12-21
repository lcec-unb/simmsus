#-----------------------------------------------------#
# SIMMSUS - Makefile
# Serial, OpenMP and OpenACC compilation profiles
#-----------------------------------------------------#

# Default compiler/profile. These can be overwritten
# by using the explicit targets below.
FC      ?= gfortran
FFLAGS  ?= -O2 -std=f2008 -ffree-form -ffree-line-length-none \
           -fmax-stack-var-size=1073741824 -J$(MODDIR) -I$(MODDIR)

EXEC = simmsus.ex

# Build directories
OBJDIR := build/obj
MODDIR := build/mod
BUILDDIR := build

# Source files and objects
SRC = variables.f90 \
      brownian.f90 \
      setup.f90 \
      ewald_tables.f90 \
      forces.f90 \
      magnetic.f90 \
      integrators.f90 \
      io_output.f90 \
      analysis.f90 \
      subroutines.f90 \
      input.f90 \
      time_step.f90 \
      diagnostics.f90 \
      periodic_interactions.f90 \
      main.f90 \
      statistics.f90 \
      simmsus.f90

OBJ = $(patsubst %.f90,$(OBJDIR)/%.o,$(SRC))

.PHONY: all clean gfortran ifx openmp openacc dirs test unit-tests regression \
        test-ifx test-openmp test-openacc test-all

#-----------------------------------------------------#
# Compilation profiles
#-----------------------------------------------------#

GFORTRAN_FLAGS = -O2 -std=f2008 -ffree-form -ffree-line-length-none \
                 -fmax-stack-var-size=1073741824 \
                 -J$(MODDIR) -I$(MODDIR)

IFX_FLAGS = -O2 -heap-arrays \
            -module $(MODDIR) -I$(MODDIR)

# OpenMP default compiler: ifx
# Use gfortran with: make openmp OPENMP_FC=gfortran
OPENMP_FC ?= ifx

ifeq ($(OPENMP_FC),gfortran)
OPENMP_FLAGS = -O2 -std=f2008 -ffree-form -ffree-line-length-none \
               -fopenmp -fmax-stack-var-size=1073741824 \
               -J$(MODDIR) -I$(MODDIR)
else
OPENMP_FLAGS = -O2 -qopenmp -heap-arrays \
               -module $(MODDIR) -I$(MODDIR)
endif

# OpenACC profile for NVIDIA GPUs.
# The managed-memory option is intentional here: it simplifies
# the first OpenACC implementation with module/global arrays.
OPENACC_FLAGS = -O2 -acc -gpu=ccnative,mem:managed -Minfo=accel \
                -Mfree -module $(MODDIR) -I$(MODDIR)

gfortran:
	$(MAKE) all FC=gfortran FFLAGS='$(GFORTRAN_FLAGS)'

ifx:
	$(MAKE) all FC=ifx FFLAGS='$(IFX_FLAGS)'

openmp:
	$(MAKE) all FC=$(OPENMP_FC) FFLAGS='$(OPENMP_FLAGS)'

openacc:
	$(MAKE) all FC=nvfortran FFLAGS='$(OPENACC_FLAGS)'

#-----------------------------------------------------#
# Main target
#-----------------------------------------------------#

all: dirs $(EXEC)

$(EXEC): $(OBJ)
	$(FC) $(FFLAGS) -o $@ $(OBJ)

dirs: $(OBJDIR) $(MODDIR)

$(OBJDIR) $(MODDIR):
	mkdir -p $@

$(OBJDIR)/%.o: %.f90 | dirs
	$(FC) $(FFLAGS) -c $< -o $@

#-----------------------------------------------------#
# Module dependencies
#-----------------------------------------------------#

THEMATIC = $(OBJDIR)/brownian.o $(OBJDIR)/setup.o $(OBJDIR)/ewald_tables.o \
           $(OBJDIR)/forces.o $(OBJDIR)/magnetic.o $(OBJDIR)/integrators.o \
           $(OBJDIR)/io_output.o $(OBJDIR)/analysis.o

$(THEMATIC):                       $(OBJDIR)/variables.o
$(OBJDIR)/setup.o:                 $(OBJDIR)/brownian.o
$(OBJDIR)/subroutines.o:           $(OBJDIR)/variables.o $(THEMATIC)
$(OBJDIR)/input.o:                 $(OBJDIR)/variables.o $(OBJDIR)/subroutines.o
$(OBJDIR)/periodic_interactions.o: $(OBJDIR)/variables.o $(OBJDIR)/subroutines.o
$(OBJDIR)/statistics.o:            $(OBJDIR)/variables.o $(OBJDIR)/subroutines.o
$(OBJDIR)/time_step.o:             $(OBJDIR)/variables.o
$(OBJDIR)/simmsus.o:               $(OBJDIR)/variables.o $(OBJDIR)/subroutines.o $(OBJDIR)/input.o $(OBJDIR)/time_step.o $(OBJDIR)/main.o $(OBJDIR)/statistics.o
$(OBJDIR)/diagnostics.o:           $(OBJDIR)/variables.o
$(OBJDIR)/main.o:                  $(OBJDIR)/variables.o $(OBJDIR)/subroutines.o $(OBJDIR)/periodic_interactions.o $(OBJDIR)/diagnostics.o

#-----------------------------------------------------#
# Tests (see ../tests)
#   make unit-tests  -> unit tests of single routines
#   make regression  -> short runs compared with references
#   make test        -> both (gfortran, byte-identical)
# Other compilers and parallel modes, compared with the same references
# within REGTOL. These targets rebuild the code from scratch:
#   make test-ifx | test-openmp | test-openacc
#   make test-all    -> every one of them, and make test at the end
#-----------------------------------------------------#

TESTDIR   := ../tests
UNITTESTS := test_pbc test_contact test_dipolar_image test_rng test_prefactors \
             test_parallel_modes test_hydro_ewald test_dipolar_contact \
             test_elongated_box test_shear_flow test_lees_edwards \
             test_force_order test_free_dipoles test_dipoles_in_shear \
             test_time_step test_initial_arrangement \
             test_brownian_hydrodynamics test_velocity_statistics
TEST_OBJ   = $(filter-out $(OBJDIR)/simmsus.o,$(OBJ))

unit-tests: all
	@mkdir -p $(BUILDDIR)/tests
	@fail=0; for t in $(UNITTESTS); do \
	  $(FC) $(FFLAGS) -o $(BUILDDIR)/tests/$$t $(TESTDIR)/unit/$$t.f90 $(TEST_OBJ) || exit 1; \
	  (cd $(BUILDDIR)/tests && ./$$t) || fail=1; \
	done; exit $$fail

regression: all
	$(TESTDIR)/regression/run_regression.sh --exe $(EXEC)

test:
	@fail=0; $(MAKE) --no-print-directory unit-tests || fail=1; \
	$(MAKE) --no-print-directory regression || fail=1; exit $$fail

REGTOL  ?= 1e-3
REGTEST  = $(TESTDIR)/regression/run_regression.sh --exe $(EXEC) --tol $(REGTOL)

test-ifx:
	$(MAKE) clean
	$(MAKE) unit-tests FC=ifx FFLAGS='$(IFX_FLAGS)'
	$(REGTEST) --mode SERIAL

test-openmp:
	$(MAKE) clean
	$(MAKE) unit-tests FC=$(OPENMP_FC) FFLAGS='$(OPENMP_FLAGS)'
	$(REGTEST) --mode OPENMP

# The OPENACC kernels run on the GPU: this target needs one
test-openacc:
	$(MAKE) clean
	$(MAKE) unit-tests FC=nvfortran FFLAGS='$(OPENACC_FLAGS)'
	$(REGTEST) --mode SERIAL
	$(REGTEST) --mode OPENACC

test-all:
	$(MAKE) test-ifx
	$(MAKE) test-openmp
	$(MAKE) test-openacc
	$(MAKE) clean
	$(MAKE) gfortran
	$(MAKE) test

#-----------------------------------------------------#
# Cleaning
#-----------------------------------------------------#

clean:
	rm -rf $(BUILDDIR) $(EXEC)
