# Comparison of SIMMSUS with theory

The cases of this folder compare SIMMSUS with well-known results for suspensions of spheres. Each one tests one of the interactions between the particles:

| Folder | Quantity | Interaction tested | Compared with |
|---|---|---|---|
| [`equilibrium_magnetization/`](equilibrium_magnetization/) | magnetization of a ferrofluid in a steady field | magnetic | Langevin; Ivanov and Kuznetsova (2001) |
| [`sedimentation_velocity/`](sedimentation_velocity/) | mean velocity of particles that settle | hydrodynamic | Hasimoto (1959); Batchelor (1972); Brady and Durlofsky (1988); Richardson and Zaki (1954) |
| [`velocity_fluctuations/`](velocity_fluctuations/) | velocity fluctuations and dispersion of the particles | contact; hydrodynamic | Hanna, Hess and Klein (1982); Caflisch and Luke (1985); Cunha et al. (2002) |
| [`complex_susceptibility/`](complex_susceptibility/) | complex susceptibility in an oscillating field | magnetic; Brownian rotation | Debye (1929); Brown (1963); Berkov et al. (2009) |

## How to run

1. Compile SIMMSUS in `src/`. The graphics card is recommended, because some cases are long:

   ```bash
   cd src && make clean && make openacc
   ```

2. Run the script of the case. It creates one folder for each simulation inside `cases/`, computes the averages and draws the figures:

   ```bash
   cd validation/sedimentation_velocity
   MODE=OPENACC ./run.sh
   ```

The scripts need `bash`, `awk` and `gnuplot`. They accept the following options, written before the command:

| Option | Meaning | Default |
|---|---|---|
| `MODE` | `SERIAL`, `OPENMP` or `OPENACC`; must match the compiled version | `OPENMP` |
| `JOBS` | number of simulations that run at the same time | `1` |
| `SIMMSUS_EXE` | another executable | `src/simmsus.ex` |

If a script is interrupted, run it again: simulations that have already finished are not repeated. The scripts `postprocess.sh` compute the averages and draw the figures again without new simulations, and `clean.sh` removes the simulations.

The averages are stored in `results/`, as text files, so the figures can be drawn with any other program.
