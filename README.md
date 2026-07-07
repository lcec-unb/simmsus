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
  - [`main.f90`](#mainf90)
  - [`subroutines.f90`](#subroutinesf90)
  - [`periodic_interactions.f90`](#periodic_interactionsf90)
  - [`statistics.f90`](#statisticsf90)
  - [`variables.f90`](#variablesf90)
- [Periodic Interactions](#periodic-interactions)
  - [OpenMP Strategy](#openmp-strategy)
  - [OpenACC Strategy](#openacc-strategy)
- [Validation](#validation)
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
│   ├── simmsus.f90
│   ├── input.f90
│   ├── main.f90
│   ├── subroutines.f90
│   ├── periodic_interactions.f90
│   ├── statistics.f90
│   └── variables.f90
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
- execution paradigm, such as serial, OpenMP, or OpenACC.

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

## `main.f90`

Controls the main simulation workflow. It allocates arrays, initializes the system, computes initial conditions, evaluates interactions, advances the simulation in time, writes output files, and deallocates memory.

The main loop includes:

1. force calculation;
2. velocity solution;
3. position update;
4. torque calculation;
5. angular velocity solution;
6. dipole orientation update.

## `subroutines.f90`

Contains the general-purpose physical and numerical routines used by SIMMSUS. Historically, this module contained most of the computational logic. Long-range periodic interactions have now been moved to the dedicated `periodic_interactions.f90` module.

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

Random numbers are generated through a custom routine historically validated against Brownian diffusion benchmarks, including mean-square displacement behavior.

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
