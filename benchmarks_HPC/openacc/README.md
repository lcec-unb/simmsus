# Performance on a graphics card

This case measures the time SIMMSUS takes to simulate a suspension with hydrodynamic interactions on an NVIDIA graphics card: 250 particles, 10 realizations and 500 time steps. The physical problem is the same as in the [OpenMP case](../openmp/), so that the two can be compared; there the simulation has 3000 time steps.

## Requirements

- NVIDIA graphics card with CUDA support
- NVIDIA HPC SDK, which includes the `nvfortran` compiler (version 26.3 was used here)

## Running

```bash
cd src && make clean && make openacc && cd ..
cp src/simmsus.ex benchmarks_HPC/openacc/
cd benchmarks_HPC/openacc
./run_openacc_benchmark.sh
```

The script shows the graphics card found, runs the simulation and stores everything in `logs/openacc_benchmark.log`. The last lines give the total time. `./Allclean.sh` removes the files created.

## How the work is divided

The graphics card needs a very large number of small independent tasks. The sums over the pairs of particles and over the periodic copies of the box are therefore distributed over its cores, while on a processor each core takes care of entire particles.
