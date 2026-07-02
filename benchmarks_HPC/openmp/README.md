# OpenMP Scaling Benchmark

This benchmark evaluates the OpenMP parallel performance of the `periodic_interactions` module in SIMMSUS.

The test runs the same simulation case using different values of `OMP_NUM_THREADS` and stores one log file for each execution. The total wall-clock simulation time is extracted from the final line of each log file and used to generate a scaling plot.

## Files

* `simconfig.dat`: input file configured for the benchmark case.
* `run_openmp_benchmark.sh`: runs the benchmark for different OpenMP thread counts.
* `postprocess.sh`: extracts simulation times from the log files and creates `openmp_scaling.dat`.
* `plot.gnu`: generates the scaling plot.
* `results/`: directory automatically created to store logs, data and figures.

## Running the benchmark

Compile SIMMSUS with OpenMP support:

```bash
make clean
make openmp
```

Then run:

```bash
./run_openmp_benchmark.sh
```

The script will execute the simulation for different thread counts, for example:

```bash
OMP_NUM_THREADS=1
OMP_NUM_THREADS=2
OMP_NUM_THREADS=4
OMP_NUM_THREADS=8
OMP_NUM_THREADS=16
OMP_NUM_THREADS=32
```

Each execution produces a log file inside `results/`.

## Post-processing

After the benchmark finishes, run:

```bash
./postprocess.sh
```

This creates:

```text
results/openmp_scaling.dat
results/openmp_scaling.png
```

The data file contains:

```text
OpenMP_threads   Total_simulation_time_seconds
```

## Notes

The benchmark uses wall-clock time, not accumulated CPU time. This is important because CPU time increases with the number of OpenMP threads and is not appropriate for parallel speedup measurements.

The physical consistency of the benchmark should be checked by comparing relevant simulation outputs, such as the average sedimentation velocity, across different thread counts.
