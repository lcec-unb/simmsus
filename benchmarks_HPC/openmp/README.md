# Performance on several processor cores

This case measures how the computing time decreases when more processor cores are used. The same simulation, with hydrodynamic interactions, 250 particles and 10 realizations, is repeated with 1, 2, 4, 8, 16 and 32 threads.

## Running

```bash
cd src && make clean && make openmp && cd ..
cp src/simmsus.ex benchmarks_HPC/openmp/
cd benchmarks_HPC/openmp
./run_openmp_benchmark.sh
./postprocess.sh
```

The numbers of threads are in the first lines of `run_openmp_benchmark.sh` and should be adapted to the computer.

## Results

| File | Content |
|---|---|
| `results/log_openmp_*.txt` | output of each simulation |
| `results/openmp_scaling.dat` | number of threads and total time, in seconds |
| `results/openmp_scaling.png` | figure |

The time is the one measured by a clock, not the sum of the times of all the cores.
