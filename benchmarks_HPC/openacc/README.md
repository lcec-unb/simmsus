# SIMMSUS OpenACC Benchmark

This benchmark case is intended to validate and evaluate the OpenACC implementation of the periodic interaction module in SIMMSUS.

The benchmark uses the same physical configuration adopted in the OpenMP benchmark suite, allowing direct comparisons between CPU and GPU executions while preserving the underlying physics.

---

## Requirements

### Hardware

- NVIDIA GPU with CUDA support

### Software

- NVIDIA HPC SDK (tested with version 26.3)
- CUDA Driver (tested with version 595.xx)
- GNU/Linux environment

---

## Compilation

From the root directory of SIMMSUS:

```bash
make openacc
```

This command compiles SIMMSUS using NVIDIA Fortran (`nvfortran`) and enables OpenACC acceleration.

---

## Benchmark Case

The benchmark configuration is defined in:

```text
simconfig.dat
```

This file contains the reference simulation setup used to validate:

- Hydrodynamic periodic interactions
- Magnetic periodic interactions
- Long-range Ewald summation
- OpenACC GPU execution

---

## Running the Benchmark

Execute:

```bash
./run_openacc_benchmark.sh
```

The script:

1. Prints GPU information using `nvidia-smi`
2. Executes the simulation
3. Collects detailed timing information
4. Stores the execution log

---

## Cleaning the Case

To remove generated files:

```bash
./Allclean.sh
```

---

## Validation

The OpenACC implementation has been validated against the OpenMP version of SIMMSUS.

The following physical quantities were verified:

- Mean sedimentation velocity
- Equilibrium magnetization
- Hydrodynamic interactions
- Dipolar magnetic interactions
- Real-space and reciprocal-space Ewald contributions

The OpenACC implementation reproduces the same physical results obtained with the reference OpenMP implementation.

---

## OpenACC Strategy

The original OpenMP implementation parallelizes the outer loops associated with particle realizations and particle indices.

For GPU execution, the periodic interaction module was designed to expose a larger amount of parallel work by distributing the Ewald summation loops over:

```text
(s,j)
```

where:

- `s` = periodic image index
- `j` = particle index

This strategy provides significantly higher GPU occupancy and improves overall performance while preserving the original numerical formulation.

---

## Reference Hardware

Validation and performance tests were performed on:

- GPU: NVIDIA GeForce RTX 5070
- CUDA: 13.2
- NVIDIA HPC SDK: 26.3

---

## Notes

This benchmark is intended as a reproducible reference case for future OpenACC development and optimization within SIMMSUS.
