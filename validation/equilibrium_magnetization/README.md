# Equilibrium magnetization

In a steady magnetic field, the magnetic moments of the particles tend to align with the field, and Brownian motion disturbs this alignment. In a very dilute ferrofluid each particle responds only to the applied field. In a more concentrated one, each particle also feels the field of the others, and the magnetization becomes higher. The increase depends on the magnetic interactions over long distances, so it tests the way SIMMSUS sums these interactions over the periodic copies of the box.

Two parameters define the suspension:

- α, the ratio between the energy of a particle in the applied field and the thermal energy. All simulations use α = 1.
- λ, the ratio between the magnetic energy of two particles in contact and the thermal energy. The simulations use λ = 0.5, 1 and 2, with volume fractions φ from 0.04 to 0.20.

Each simulation has 128 particles and 50 realizations, with Brownian motion and magnetic forces and torques between the particles. Hydrodynamic interactions are turned off, because they do not change the equilibrium.

```bash
MODE=OPENACC JOBS=3 ./run.sh             # all the cases
LAMBDAS="1" PHIS="0.05 0.10" ./run.sh    # only some of them
```

On a recent graphics card, the 15 simulations take about two and a half hours.

## Theory

The magnetization *M* is divided by its saturation value *M*ₛ, which corresponds to all particles aligned.

**Langevin** describes particles that do not interact:

$$\frac{M}{M_s} = L(\alpha) = \coth\alpha - \frac{1}{\alpha}$$

For α = 1 this gives 0.313, whatever the volume fraction.

**Ivanov and Kuznetsova (2001)** include the interactions through an effective field, stronger than the applied one:

$$\frac{M}{M_s} = L(\alpha_e), \qquad \alpha_e = \alpha + \chi\,L(\alpha) + \frac{\chi^2}{16}\,L(\alpha)\,L'(\alpha), \qquad \chi = 8\lambda\phi$$

The theory assumes that the interactions are not strong enough to form chains of particles, which limits it to λ up to about 2. It is an expansion in χ, and is therefore more accurate for small values of λφ.

## Results

<center><img src="magnetization.png" width="600"></center>

| φ | λ = 0.5: SIMMSUS | theory | λ = 1: SIMMSUS | theory | λ = 2: SIMMSUS | theory |
|---|---|---|---|---|---|---|
| 0.04 | 0.325 | 0.327 | 0.341 | 0.340 | 0.374 | 0.367 |
| 0.08 | 0.341 | 0.340 | 0.368 | 0.367 | 0.425 | 0.417 |
| 0.12 | 0.356 | 0.354 | 0.390 | 0.393 | 0.460 | 0.464 |
| 0.16 | 0.364 | 0.367 | 0.409 | 0.417 | 0.492 | 0.508 |
| 0.20 | 0.377 | 0.380 | 0.432 | 0.441 | 0.522 | 0.547 |

The statistical uncertainty of the simulations is about 0.003, smaller than the symbols of the figure. The theory is that of Ivanov and Kuznetsova.

- For λ = 0.5, the simulations and the theory agree within 1% in the whole range.
- For λ = 1, they agree within 1% up to φ = 0.12, and the simulations are 2% lower at φ = 0.20.
- For λ = 2, the simulations are 2% higher in the dilute cases, and 5% lower at φ = 0.20, where the interactions increase the magnetization by two thirds in relation to Langevin.

The difference at λ = 2 and φ = 0.20 does not come from the size of the box: simulations with 32, 128 and 400 particles give 0.514, 0.522 and 0.518, all with an uncertainty of 0.003. In this case χ = 3.2, and the terms that the expansion of the theory leaves out are no longer small.

## Averages

The particles start from a random arrangement with random orientations. The magnetization is averaged from *t* = 4 to *t* = 12 *a*²/*D*, where *a* is the radius and *D* the diffusion coefficient of an isolated particle; before that, it is still increasing. The error bars are the standard errors among the 50 realizations, which are independent.

## Files

| File | Content |
|---|---|
| `simconfig.dat` | configuration common to all the simulations |
| `run.sh`, `postprocess.sh`, `clean.sh` | run, compute the averages, remove the simulations |
| `plot.gnu` | figure |
| `results/*.dat` | averages and standard errors |

## Reference

- Ivanov, A. O., and Kuznetsova, O. B. Magnetic properties of dense ferrofluids: an influence of interparticle correlations. *Physical Review E* 64, 041405 (2001).
