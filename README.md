![Fortran](https://img.shields.io/badge/Fortran-734F96?style=for-the-badge&logo=fortran&logoColor=white)
![Make](https://img.shields.io/badge/Make-4479A1?style=for-the-badge&logo=cmake&logoColor=white)
![OpenMP](https://img.shields.io/badge/OpenMP-CPU_parallelism-blue?style=for-the-badge)
![OpenACC](https://img.shields.io/badge/OpenACC-GPU_acceleration-green?style=for-the-badge)
![Shell Script](https://img.shields.io/badge/Shell_Script-121011?style=for-the-badge&logo=gnu-bash&logoColor=white)

![License](https://img.shields.io/badge/license-MIT-blue.svg)
![Build](https://img.shields.io/badge/build-passing-brightgreen)
![Platform](https://img.shields.io/badge/platform-Linux-orange)

# SIMMSUS

**SIMMSUS** — *Simulation of Magnetic Suspensions* — is a research Fortran code for numerical simulations of suspensions of interacting spherical particles. The code was originally developed to study magnetic suspensions and ferrofluids, including Brownian motion, hydrodynamic interactions, long-range dipolar interactions, periodic Ewald-like summations, sedimentation, magnetic-field-driven dynamics, and microstructural evolution.

The current version of the code includes a major HPC-oriented refactoring:

- source files are now organized under `src/`;
- long-range periodic interactions were moved to a dedicated module, `periodic_interactions.f90`;
- CPU parallelism through **OpenMP** is supported;
- GPU acceleration through **OpenACC** is supported;
- validation cases are organized under `validation/`;
- reproducible HPC benchmarks are organized under `benchmarks_hpc/`.

The validated OpenACC implementation preserves the physical behavior of the OpenMP implementation for hydrodynamic and dipolar periodic interactions while exposing additional GPU parallelism in the real-space and reciprocal-space periodic summations.

---

## Table of Contents

- [SIMMSUS](#simmsus)
  - [Table of Contents](#table-of-contents)
- [Overview](#overview)
- [Repository Structure](#repository-structure)
- [Compilation](#compilation)
  - [Serial / CPU Compilation](#serial--cpu-compilation)
  - [OpenMP Compilation](#openmp-compilation)
  - [OpenACC Compilation](#openacc-compilation)
- [Running a Simulation](#running-a-simulation)
- [Source-Code Organization](#source-code-organization)
  - [`simmsus.f90`](#simmsusf90)
  - [`input.f90`](#inputf90)
  - [`time_step.f90`](#time_stepf90)
  - [`main.f90`](#mainf90)
  - [`subroutines.f90`](#subroutinesf90)
  - [`periodic_interactions.f90`](#periodic_interactionsf90)
  - [`statistics.f90`](#statisticsf90)
  - [`variables.f90`](#variablesf90)
- [Periodic Interactions](#periodic-interactions)
  - [OpenMP Strategy](#openmp-strategy)
  - [OpenACC Strategy](#openacc-strategy)
- [Validation](#validation)
- [Tests](#tests)
- [HPC Benchmarks](#hpc-benchmarks)
  - [OpenMP Benchmark](#openmp-benchmark)
  - [OpenACC Benchmark](#openacc-benchmark)
- [Physics and Numerics](#physics-and-numerics)
  - [Periodic Calculations](#periodic-calculations)
  - [Brownian Motion and Random Numbers](#brownian-motion-and-random-numbers)
  - [Forces and Torques](#forces-and-torques)
  - [Particle Inertia](#particle-inertia)
  - [Initial Conditions](#initial-conditions)
  - [Field Excitations](#field-excitations)
- [Gallery](#gallery)
- [References](#references)

---

# Overview

SIMMSUS simulates systems of interacting particles in suspension. The original motivation was the study of magnetic spherical particles in ferrofluids, but the code has evolved to support several physical mechanisms and numerical scenarios.

The code can simulate Brownian and non-Brownian suspensions, magnetic and non-magnetic particles, sedimentation, hydrodynamic interactions, dipole-dipole magnetic interactions, periodic long-range interactions, steady and oscillatory magnetic fields, rotating magnetic fields, shear flows, ordered and random initial conditions, and mono- or polydisperse particle distributions.

The project has been used in studies published in journals such as *Physics of Fluids*, *Journal of Magnetism and Magnetic Materials*, *Powder Technology*, and *Mechanics Research Communications*.

---

# Repository Structure

The repository is organized as follows:

```text
.
├── src/
│   ├── simmsus.f90                 main program
│   ├── variables.f90               global state, force/torque ledger slots
│   ├── input.f90                   reading of simconfig.dat
│   ├── time_step.f90               automatic time step
│   ├── main.f90                    time loop
│   ├── subroutines.f90             umbrella module (uses the modules below)
│   ├── setup.f90                   allocation, box, initial conditions
│   ├── ewald_tables.f90            Green function tables, periodic lattices
│   ├── forces.f90                  short-range, gravity, direct dipolar forces
│   ├── magnetic.f90                applied field, magnetic torques
│   ├── brownian.f90                Brownian forces/torques, random numbers
│   ├── integrators.f90             time integration, periodic boundary
│   ├── io_output.f90               output files
│   ├── analysis.f90                magnetization, nematic order, eigenvalues
│   ├── diagnostics.f90             contacts, g(r), per-realization magnetization
│   ├── periodic_interactions.f90   Ewald sums (serial / OpenMP / OpenACC)
│   └── statistics.f90              statistical post-processing
│
├── tests/
│   ├── unit/                       unit tests of single routines
│   ├── regression/                 short seeded runs vs reference outputs
│   └── ablation/                   effect of each physics fix on mean properties
│
├── campaigns/                      production parameter sweeps
│
├── validation/
│   ├── dipolar_interactions/
│   │   └── README.md
│   └── hydrodynamic_interactions/
│       └── README.md
│
├── benchmarks_hpc/
│   ├── openmp/
│   │   ├── README.md
│   │   ├── simconfig.dat
│   │   └── scripts / results
│   └── openacc/
│       ├── README.md
│       ├── simconfig.dat
│       ├── run_openacc_benchmark.sh
│       └── Allclean.sh
│
├── gallery/
├── makefile
└── README.md
```

The source code is now concentrated in `src/`, while validation and performance tests are kept separate from the main implementation. This organization is intended to make the repository easier to maintain, validate, benchmark, and extend.

---

# Compilation

The build system is based on `make`. The current makefile supports different compilation targets for CPU and GPU execution.

## Serial / CPU Compilation

Depending on the available compiler, SIMMSUS can be compiled with a standard Fortran compiler such as `gfortran` or Intel Fortran.

Typical examples:

```bash
make gfortran
```

or:

```bash
make ifx
```

## OpenMP Compilation

To compile the OpenMP version:

```bash
make openmp
```

The OpenMP implementation is intended for shared-memory CPU execution. It preserves the historical parallelization strategy of SIMMSUS, especially for the outer loops over realizations and particles.

A typical OpenMP execution uses:

```bash
export OMP_NUM_THREADS=32
./simmsus.ex
```

The OpenMP benchmark suite in `benchmarks_hpc/openmp/` provides scripts to run the code with different thread counts and compare performance.

## OpenACC Compilation

To compile the OpenACC GPU version:

```bash
make openacc
```

The OpenACC version is intended for NVIDIA GPUs and has been tested with:

- NVIDIA HPC SDK 26.3
- CUDA 13.2
- NVIDIA GeForce RTX 5070

The OpenACC target uses NVIDIA Fortran (`nvfortran`) and flags consistent with GPU offloading, managed memory, and relocatable device code. A typical flag set is:

```bash
-acc -gpu=ccnative,mem:managed,rdc -Minfo=accel,ccff -Mfree
```

The OpenACC benchmark suite in `benchmarks_hpc/openacc/` provides a reference case and an execution script.

---

# Running a Simulation

To run a simulation, the user needs:

```text
simmsus.ex
simconfig.dat
```

A typical execution is:

```bash
./simmsus.ex
```

The physical and numerical configuration is controlled through `simconfig.dat`.

This file defines, among several other options:

- number of particles;
- number of realizations;
- volume fraction;
- Brownian effects;
- hydrodynamic interactions;
- periodic magnetic torques;
- periodic magnetic forces;
- external magnetic field;
- shear flow;
- statistical post-processing options;
- execution paradigm, such as serial, OpenMP, or OpenACC;
- the time step, which can be chosen automatically (see below);
- optionally, the seed of the random number generator.

The seed is given by an optional last entry of `simconfig.dat`:

```text
- RANDOM NUMBER GENERATOR

 RANDOM SEED (0 = SYSTEM CLOCK).........: 00000
```

With a positive seed the run is exactly reproducible; with 0 (or without this entry, as in older `simconfig.dat` files) the generator is seeded from the clock.

### Automatic time step

With

```text
 NUMERICAL TIME-STEP....................: 0.0000E+00
```

the time step is computed from the physical parameters of the simulation (`time_step.f90`). It resolves the fastest of the active mechanisms: relaxation of the overlaps between particles in contact, relaxation of the dipoles, strain of the shear flow, period of the field or of an oscillatory shear, and particle inertia. The value and the limit of each mechanism are printed at the beginning of the run. Since `STEP FOR STORING THE RESULTS` is a number of steps, the corresponding time interval is printed too.

A positive time step is always respected, but a warning is printed if it is above the recommended one, or if the forces are so strong that the soft (Hertz) contact allows large overlaps.

Besides the classical outputs, every run writes the diagnostic files `magnetization_realizations.plt` (magnetization of each realization, for error bars among independent realizations), `contacts.plt` (fraction of overlapping pairs, minimum gap, mean overlap) and `pair_distribution.plt` (g(r) over the last 30% of the run).

---

# Source-Code Organization

## `simmsus.f90`

Main program. It controls the high-level execution flow:

1. reads the input file;
2. calls the main simulation routine;
3. optionally calls statistical analysis routines;
4. prints basic execution information.

## `input.f90`

Reads `simconfig.dat` and stores the selected physical and numerical parameters in global variables defined in `variables.f90`.

## `time_step.f90`

Chooses the time step from the physical parameters (`NUMERICAL TIME-STEP = 0`) or checks the one given by the user. Each mechanism that limits the time step has its own entry in `time_step_limits`.

## `main.f90`

Controls the main simulation workflow. It allocates arrays, initializes the system, computes initial conditions, evaluates interactions, advances the simulation in time, writes output files, and deallocates memory.

The main loop includes:

1. force calculation;
2. velocity solution;
3. position update;
4. torque calculation;
5. angular velocity solution;
6. dipole orientation update.

## `subroutines.f90` and the thematic modules

The general-purpose physical and numerical routines are grouped by subject in the modules below. `subroutines.f90` is an umbrella module that uses all of them, so `use subroutines` gives access to every routine.

| File | Module | Routines |
|---|---|---|
| `setup.f90` | `setup_module` | allocation, particle sizes, box size, initial positions and dipoles |
| `ewald_tables.f90` | `ewald_tables_module` | Green function tables, periodic lattices, interpolation |
| `forces.f90` | `forces_module` | repulsion and contact, gravity, direct dipolar force, `sum_forces` |
| `magnetic.f90` | `magnetic_module` | field excitations, dipolar and applied-field torques, `dipolar_prefactors`, `sum_torques` |
| `brownian.f90` | `brownian_module` | Brownian forces and torques, random number generator |
| `integrators.f90` | `integrators_module` | velocities, positions, angular velocities, dipoles, periodic boundary |
| `io_output.f90` | `io_output_module` | output files and their units (`define_units`) |
| `analysis.f90` | `analysis_module` | magnetization, nematic order, eigenvalues, time scales |

## `diagnostics.f90`

Read-only diagnostics written during the run (magnetization of each realization, contacts between particles, pair distribution function).

## `periodic_interactions.f90`

Dedicated module for long-range periodic interactions.

This module computes real-space and reciprocal-space contributions associated with:

- hydrodynamic interactions;
- periodic magnetic torques;
- periodic magnetic forces;
- Ewald-type periodic sums.

It contains separate execution paths for serial, OpenMP, and OpenACC execution.

## `statistics.f90`

Performs statistical post-processing when enabled in `simconfig.dat`. This includes quantities such as average velocities, velocity fluctuations, Reynolds-stress-like quantities, time correlations, and correlation times.

## `variables.f90`

Defines the global variables used throughout SIMMSUS. It also contains OpenACC `declare create` directives for variables that must be available on the device during GPU execution.

Forces and torques are kept in a ledger with one slot per physical mechanism, `FORCAS(slot,rea,N,3)` and `TORQUES(slot,rea,N,3)`, with named slots (`F_REPULSION`, `F_CONTACT`, `F_GRAVITY`, `F_DIPOLAR`, `F_EXTERNAL`, `F_BROWNIAN`; `T_DIPOLAR`, `T_EXTERNAL`, `T_BROWNIAN`). The total force and torque on each particle are computed by `sum_forces` and `sum_torques`; a new mechanism enters as a new slot.

`main.f90`, `input.f90` and `statistics.f90` contain the modules `main_module`, `input_module` and `statistics_module`.

---

# Periodic Interactions 

The most computationally expensive part of SIMMSUS is the calculation of long-range periodic interactions. These interactions are computed through real-space and reciprocal-space summations.

The current version of SIMMSUS introduces a dedicated module:

```text
src/periodic_interactions.f90
```

This separation improves maintainability and allows different parallelization strategies for different hardware backends.

## OpenMP Strategy

The OpenMP implementation preserves the efficient CPU-oriented strategy based on the outer loops:

```text
(q, i)
```

where:

- `q` is the realization index;
- `i` is the particle index.

This strategy works well on multicore CPUs because each thread receives a relatively large amount of work.

## OpenACC Strategy

The initial OpenACC implementation also parallelized the outer `(q,i)` loops. Although physically correct, this approach left the inner periodic sums over `(s,j)` mostly sequential inside each GPU thread, limiting performance.

The current OpenACC refactoring introduces GPU-specific kernels that expose more parallelism by distributing work over the inner periodic interaction loops:

```text
(s, j)
```

where:

- `s` is the periodic image / reciprocal vector index;
- `j` is the interacting particle index.

The OpenACC implementation uses reductions to accumulate local hydrodynamic, force, and torque contributions safely before writing final results to:

```text
U(q,i,:)
FORCAS(...)
TORQUES(...)
```

This design keeps the OpenMP path intact while enabling a GPU-oriented execution model.

---

# Validation

Validation cases are organized under:

```text
validation/
```

The repository currently includes validation material for:

```text
validation/dipolar_interactions/
validation/hydrodynamic_interactions/
```

Each validation folder contains its own README with specific instructions, physical context, expected behavior, and reference results.

The validation suite is intended to verify that SIMMSUS correctly captures:

- long-range hydrodynamic effects;
- dipolar magnetic interactions;
- equilibrium magnetization;
- sedimentation velocity behavior;
- real-space and reciprocal-space periodic contributions.

The OpenACC implementation was validated against the OpenMP implementation for the periodic hydrodynamic and dipolar interaction cases.

---

# Tests

```bash
cd src
make test          # unit tests + regression (gfortran, byte-identical)
make unit-tests    # only the unit tests
make regression    # only the regression

# other compilers and parallel modes (each target rebuilds the code)
make test-ifx
make test-openmp   # OPENMP_FC=gfortran to use gfortran
make test-openacc  # nvfortran, needs a GPU
make test-all      # all of them
```

- `tests/unit/`: small programs that call a single SIMMSUS routine on a known configuration (periodic boundary, repulsion/contact, minimum image of the dipolar interactions, random number generator, consistency of the dipolar prefactors between the direct and the Ewald paths, agreement of the SERIAL, OPENMP and OPENACC kernels, periodic hydrodynamic interactions against the Hasimoto lattice and converged reference sums, dipolar interactions of overlapping pairs, elongated boxes, sheared lattices and Lees-Edwards boundary conditions, free particles in shear, order of the force evaluation, free Brownian dipoles in a field and in shear, automatic time step).
- `tests/regression/`: four short runs with a fixed seed (Brownian + dipolar Ewald torques, sedimentation + hydrodynamic interactions, rotating field + hydrodynamic interactions, shear + hydrodynamic interactions + dipolar Ewald forces and torques) compared with stored reference outputs. Byte-identical comparison by default; `run_regression.sh --mode <SERIAL|OPENMP|OPENACC> --tol <tol>` runs the same cases in another parallel mode and compares the first half of the time records within a tolerance (other compilers and OpenACC builds). `--update` regenerates the references after a deliberate change of the physics.
- `tests/ablation/`: campaign measuring the effect of each physics correction on mean properties of the suspension (see its README).

---

# HPC Benchmarks

Performance benchmarks are organized under:

```text
benchmarks_hpc/
```

## OpenMP Benchmark

```text
benchmarks_hpc/openmp/
```

The OpenMP benchmark evaluates CPU scaling by varying the number of OpenMP threads, typically using values such as:

```text
1, 2, 4, 8, 16, 32
```

The benchmark scripts collect execution logs and may generate performance plots using tools such as `gnuplot`.

## OpenACC Benchmark

```text
benchmarks_hpc/openacc/
```

The OpenACC benchmark provides a reproducible GPU execution case using the same physical configuration adopted in the OpenMP benchmark.

The folder includes:

```text
simconfig.dat
run_openacc_benchmark.sh
Allclean.sh
README.md
```

The script:

```bash
./run_openacc_benchmark.sh
```

prints GPU information using `nvidia-smi`, runs the OpenACC executable, and stores detailed execution logs including OpenACC timing information.

The benchmark is useful for evaluating GPU execution of the refactored periodic interaction module.

---

# Physics and Numerics

## Periodic Calculations

Long-range particle interactions can decay slowly with distance. For interactions with slow decay, finite simulation boxes may lead to strong size effects. SIMMSUS uses a periodic lattice representation and Ewald-like summations to emulate an effectively infinite suspension.

Periodic calculations are activated when the user enables mechanisms such as:

```text
ACCOUNT HYDRODYNAMIC INTERACTIONS
PERIODIC MAGNETIC TORQUES
PERIODIC MAGNETIC FORCES
```

The periodic calculation workflow includes:

- Green-function table construction;
- periodic lattice structure construction;
- real-space summation;
- reciprocal-space summation;
- accumulation of velocities, forces, and torques.

## Brownian Motion and Random Numbers

SIMMSUS includes Brownian effects through random forcing and random torques. Brownian motion is essential for magnetic suspensions at the microscale and is required for recovering equilibrium magnetization behavior consistent with Langevin theory in dilute conditions.

Random numbers are generated by a built-in xoshiro128** generator (routine `randomica`), which gives the same sequence with gfortran, ifx and nvfortran. It is seeded once at the first call (from the optional `RANDOM SEED` entry of `simconfig.dat` or from the clock). The Brownian force and torque on each particle have a random unit direction and the magnitude prescribed by the fluctuation-dissipation balance.

## Forces and Torques

SIMMSUS can account for several force contributions:

- long-range dipolar forces;
- short-range repulsive forces;
- contact forces;
- Brownian forces;
- gravitational forces;
- hydrodynamic mobility effects.

It also includes several torque contributions:

- dipole-dipole magnetic torques;
- external-field torques;
- Brownian torques.

Periodic magnetic torques and forces are computed inside `periodic_interactions.f90`.

For overlapping particles (r < 2a) the interactions stay continuous at contact: the hydrodynamic mobility is the Rotne-Prager tensor of overlapping spheres, and the dipolar force and torque are those of point dipoles with the distance saturated at the contact value. The direct and the Ewald paths follow the same rule.

With shear flow ($u_y = \dot\gamma z$) the periodic images follow Lees-Edwards boundary conditions: the accumulated strain tilts both the real and the reciprocal lattices of the Ewald sums, and particles that cross the z faces are shifted in position and velocity.

### Dipolar coupling parameter

The `LAMBDA` entry of `simconfig.dat` (variable `alpha2`) is the standard dipolar coupling parameter

$$\lambda = \frac{\mu_0 m^2}{4\pi d^3 k_B T}, \qquad d = 2a,$$

and `ALPHA` is the Langevin parameter $\alpha = \mu_0 m H/(k_B T)$. With positions in units of the particle radius $a$, the dimensionless pair force and torque on particle $i$ due to $j$ are

$$\mathbf{F}_{ij} = \frac{24\lambda}{Pe^*\,r^4}\left[(\mathbf{d}_i\cdot\mathbf{d}_j)\hat{\mathbf{r}} + (\mathbf{d}_i\cdot\hat{\mathbf{r}})\mathbf{d}_j + (\mathbf{d}_j\cdot\hat{\mathbf{r}})\mathbf{d}_i - 5(\mathbf{d}_i\cdot\hat{\mathbf{r}})(\mathbf{d}_j\cdot\hat{\mathbf{r}})\hat{\mathbf{r}}\right],
\qquad
\mathbf{T}_{ij} = \frac{6\lambda}{Pe^*\,r^3}\,\mathbf{d}_i\times\left[3(\mathbf{d}_j\cdot\hat{\mathbf{r}})\hat{\mathbf{r}} - \mathbf{d}_j\right],$$

where $Pe^* = Pe$ for the sedimentation ($a/U_s$) and shear ($1/\dot\gamma$) time scales and $Pe^* = 1$ for the Brownian time scale $a^2/D$. This is the same convention as the applied-field torque $3\alpha/(4Pe^*)$. The coefficients are set in a single routine, `dipolar_prefactors` (`magnetic.f90`), and are used by both the direct (minimum image) and the Ewald paths; `tests/unit/test_prefactors` checks both against the analytic pair result and an independent Ewald reference.

Note that the direct minimum-image sums lack the Lorentz (reaction-field) contribution of the far dipoles, so bulk properties such as the equilibrium magnetization must be computed with the periodic (Ewald) torques.

> Versions before December 2026 used different, path-dependent coefficients: the direct routines used 1/4 of the values above and the Ewald routines $\pi$ times them (with an additional error in the reciprocal-space magnetic sums). Results obtained with Ewald torques and a given `LAMBDA` correspond approximately to a coupling $\pi\lambda$ in the convention above.

## Particle Inertia

When hydrodynamic interactions are neglected, SIMMSUS can solve particle motion either with or without translational inertia.

When hydrodynamic interactions are enabled, the code assumes a mobility formulation appropriate for creeping-flow suspensions and neglects translational particle inertia. Rotational dynamics may still include a small rotational inertia for numerical regularization.

## Initial Conditions

SIMMSUS supports different initial configurations, including:

- random particle distributions;
- ordered distributions;
- spherical aggregate distributions.

Dipole orientations may also be initialized in different ways depending on the physical scenario.

## Field Excitations

SIMMSUS supports several external magnetic field configurations, including:

- steady magnetic field;
- oscillatory magnetic field;
- double-frequency oscillatory field;
- rotating magnetic field;
- nonlinear Duffing-like excitation;
- frequency sweep excitations.

These excitations can be combined with shear flow in selected configurations.

---

# Gallery

<center><img src="gallery/periodic_lattice.png" width="340" height="320"></center>

<center><img src="gallery/particle_ic.png" width="500" height="200"></center>

<center><img src="gallery/dipole_ic.png" width="500" height="220"></center>

<center><img src="gallery/random_walk.png" width="340" height="320"></center>

<center><img src="gallery/openmp_scaling.png" width="340" height="300"></center>

<center><img src="gallery/validation1.png" width="560" height="220"></center>

<center><img src="gallery/validation2.png" width="560" height="220"></center>

<center><img src="gallery/example1.png" width="560" height="470"></center>

<center><img src="gallery/example2.png" width="560" height="220"></center>

<center><img src="gallery/example3.png" width="560" height="270"></center>

<center><img src="gallery/example4.png" width="560" height="690"></center>

---

# References


[1] Ivanov, Alexey O., and Olga B. Kuznetsova. "Magnetic properties of dense ferrofluids: an influence of interparticle correlations." *Physical Review E* 64.4 (2001): 041405. [![DOI](https://img.shields.io/badge/DOI-10.1103/PhysRevE.64.041405-blue)](https://doi.org/10.1103/PhysRevE.64.041405)  

[2] Gontijo, R. G., and F. R. Cunha. "Numerical simulations of magnetic suspensions with hydrodynamic and dipole-dipole magnetic interactions." *Physics of Fluids* 29.6 (2017). [![DOI](https://img.shields.io/badge/DOI-10.1063/1.4986083-blue)](https://doi.org/10.1063/1.4986083)  

[3] Guimarães, A. B., F. R. Cunha, and R. G. Gontijo. "The influence of hydrodynamic effects on the complex susceptibility response of magnetic fluids undergoing oscillatory fields: New insights for magnetic hyperthermia." *Physics of Fluids* 32.1 (2020). [![DOI](https://img.shields.io/badge/DOI-10.1063/1.5128411-blue)](https://doi.org/10.1063/1.5128411)  

[4] de Carvalho, Douglas Daniel, and Rafael Gabler Gontijo. "Reconstructing a continuous magnetization field based on local vorticity cells, CFD and Langevin dynamics: A new numerical scheme." *Journal of Magnetism and Magnetic Materials* 514 (2020): 167135. [![DOI](https://img.shields.io/badge/DOI-10.1016/j.jmmm.2020.167135-blue)](https://doi.org/10.1016/j.jmmm.2020.167135)  

[5] Gontijo, R. G. "A numerical perspective on the relation between particle rotational inertia and the equilibrium magnetization of a ferrofluid." *Journal of Magnetism and Magnetic Materials* 434 (2017): 91-99. [![DOI](https://img.shields.io/badge/DOI-10.1016/j.jmmm.2017.03.051-blue)](https://doi.org/10.1016/j.jmmm.2017.03.051)  

[6] Gontijo, Rafael Gabler, and Andrey Barbosa Guimarães. "Langevin dynamic simulations of magnetic hyperthermia in rotating fields." *Journal of Magnetism and Magnetic Materials* 565 (2023): 170171. [![DOI](https://img.shields.io/badge/DOI-10.1016/j.jmmm.2022.170171-blue)](https://doi.org/10.1016/j.jmmm.2022.170171)  

[7] Gontijo, R. G., and F. R. Cunha. "Dynamic numerical simulations of magnetically interacting suspensions in creeping flow." *Powder Technology* 279 (2015): 146-165. [![DOI](https://img.shields.io/badge/DOI-10.1016/j.powtec.2015.03.033-blue)](https://doi.org/10.1016/j.powtec.2015.03.033)  

[8] Gontijo, R. G., S. Malvar, and F. R. Cunha. "Magnetic particulate suspensions from the perspective of a dynamical system." *Powder Technology* 297 (2016): 165-182. [![DOI](https://img.shields.io/badge/DOI-10.1016/j.powtec.2016.04.010-blue)](https://doi.org/10.1016/j.powtec.2016.04.010)  

[9] Gontijo, R. G., and S. Malvar. "Microstructural transition in an ordered set of magnetic spheres immersed in a carrier liquid." *Mechanics Research Communications* 83 (2017): 12-17. [![DOI](https://img.shields.io/badge/DOI-10.1016/j.mechrescom.2017.03.001-blue)](https://doi.org/10.1016/j.mechrescom.2017.03.001)  

[10] Gontijo, R. G. "Heat transfer increase for a laminar pipe flow of a magnetic fluid subjected to constant heat flux: An initial theoretical approach." *Mechanics Research Communications* 91 (2018): 27-32. [![DOI](https://img.shields.io/badge/DOI-10.1016/j.mechrescom.2018.05.005-blue)](https://doi.org/10.1016/j.mechrescom.2018.05.005)  

[11] Berkov, D. V., L. Yu Iskakova, and A. Yu Zubarev. "Theoretical study of the magnetization dynamics of nondilute ferrofluids." *Physical Review E — Statistical, Nonlinear, and Soft Matter Physics* 79.2 (2009): 021407. [![DOI](https://img.shields.io/badge/DOI-10.1103/PhysRevE.79.021407-blue)](https://doi.org/10.1103/PhysRevE.79.021407)  

[12] Ewald, P. "Die Berechnung optischer und elektrostatischer Gitterpotentiale". *Annalen der Physik* 369 (3): 253–287. [![DOI](https://img.shields.io/badge/DOI-10.1002/andp.19213690304-blue)](https://doi.org/10.1002/andp.19213690304)  

[13] Gontijo, R. G. "Micromechanics and microhydrodynamics of magnetic suspensions (in Portuguese)". PhD Thesis, Graduate Program in Mechanical Sciences, University of Brasília. [![DOI](https://img.shields.io/badge/DOI-10.13140/RG.2.1.1181.2563-blue)](https://doi.org/10.13140/RG.2.1.1181.2563)  
