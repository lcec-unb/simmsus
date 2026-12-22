# Velocity fluctuations and dispersion

The velocity of each particle in a suspension fluctuates around the mean, because its neighbours are never arranged in the same way. These fluctuations make the particles wander, and they spread like molecules in a gas, with a dispersion (or self-diffusion) coefficient. The cases of this folder test how SIMMSUS computes the variance of the velocities, their autocorrelation in time and the dispersion. They are described in Section 8.2 of the formulation (`docs/formulation/`).

```bash
./run.sh                        # all the cases
./run.sh self_diffusion         # only some of them
JOBS=3 ./run.sh                 # three simulations at a time
```

| Case | Simulations |
|---|---|
| `self_diffusion` | 100 Brownian hard spheres, without hydrodynamic interactions, 16 realizations, φ = 0.05, 0.10 and 0.15; and φ = 0.10 with half the time step and with records four times closer |
| `box_size` | random arrangements of hard spheres that settle, with hydrodynamic interactions; 64 to 1728 particles, 80 to 400 arrangements |
| `settling` | 64, 128 and 256 of those particles free to move, φ = 0.05, followed for 300 *a*/*U*ₛ |

The first two take a few minutes each. The last one takes from a few hours (64 particles) to a day (256 particles) on the processor.

## Self-diffusion of Brownian hard spheres

Without hydrodynamic interactions, a Brownian particle alone diffuses with the coefficient *D*₀. In a suspension, the collisions with the neighbours slow it down. Hanna, Hess and Klein (1982) obtained, for hard spheres at small volume fractions,

$$D_s = D_0\,(1 - 2\phi).$$

SIMMSUS measures the dispersion from the displacements of the particles relative to the mean displacement of their realization. Without hydrodynamic interactions this mean diffuses with *D*₀/*N*, so the value to compare with is *D*ₛ − *D*₀/*N*.

<center><img src="self_diffusion.png" width="600"></center>

| φ | *D*/*D*₀ | Theory | Theory, contact diameter 1.91 *a* |
|---|---|---|---|
| 0.05 | 0.916 ± 0.021 | 0.890 | 0.903 |
| 0.10 | 0.844 ± 0.022 | 0.790 | 0.816 |
| 0.15 | 0.759 ± 0.015 | 0.690 | 0.729 |

The dispersion decreases linearly with φ, but with a slope of about 1.5 instead of 2. The difference comes from the contact between the particles. It is a stiff elastic force, not a hard wall, and with Pe* = 1 the Brownian steps push the particles into each other: the pair distribution function shows pairs at distances down to 1.8 *a*. The distance at which the particles effectively collide, estimated from the pair distribution function, is 1.91 *a*, so the suspension behaves as one of hard spheres with a volume fraction 13% smaller. With this correction the simulations are within two standard errors of the theory, and the difference that remains grows with φ, as expected from the terms in φ² that the theory does not include.

The results do not depend on the numerical parameters. With half the time step, the dispersion at φ = 0.10 is 0.849 ± 0.022, and with records four times closer it is 0.844 ± 0.022. The variance of the velocities does not change either. The correlation time of the velocities, on the other hand, decreases from 0.031 to 0.018 when the records are four times closer: the velocity produced by the contacts loses its memory in less than the interval between records, and the records must be close enough to follow it.

## Velocity fluctuations of random arrangements

Consider particles distributed at random in a periodic box of side *l*, all falling under gravity. Each particle is a point force, and the velocity it produces at a distance *r* decays only as 1/*r*. A region of the box that happens to have more particles than the average is heavier and falls faster, and the others rise to compensate. Because the excess of particles in a region of size *l* grows as √*N*, the variance of the velocities grows with the size of the box (Caflisch and Luke, 1985). Summing the velocity fields of the Fourier modes of the periodic box,

$$\langle U_z'^2\rangle = 0.5165\,\phi\,S_0\,\frac{l}{a}\,U_s^2, \qquad \langle U_x'^2\rangle = 0.04167\,\phi\,S_0\,\frac{l}{a}\,U_s^2,$$

where *z* is the direction of gravity and *S*₀ = (1 − φ)⁴/(1 + 2φ)² is the structure factor of hard spheres at zero wave number: the hard spheres are more evenly spread than independent points. The vertical fluctuations are √(0.5165/0.04167) = 3.52 times larger than the horizontal ones.

The finite size of the particles and the way they are distributed at short distances add terms that do not grow with *l*, and that matter for the boxes that can be simulated. Divided by the values above, the variances tend to 1 as *a*/*l* → 0:

<center><img src="box_size_variance.png" width="600"></center>

The dashed lines are fits *c*₀ + *c*₁ *a*/*l* + *c*₂ (*a*/*l*)² to the points with φ = 0.05. They give *c*₀ = 0.991 ± 0.040 for the vertical fluctuations and 0.979 ± 0.073 for the horizontal ones (`results/box_size_fit.dat`). The ratio between the vertical and horizontal fluctuations goes from 3.1 with 64 particles to 3.4 with 1728. The values for φ = 0.02 and 0.10 are in `results/box_size.dat`.

Cunha, Abade, Sousa and Hinch (2002) found the same growth, √⟨*U*′²⟩ ∝ (φ *l*/*a*)^½, in boxes three times taller than wide with an impenetrable bottom. They obtained 0.79 and 0.20 for the coefficients of the vertical and horizontal fluctuations, and a ratio of about 4. The ratio of 3.5 of the periodic box agrees with the theory of Koch (1994) and with the simulations of Ladd (1997). In experiments, the fluctuations do not depend on the size of the container (Nicolai and Guazzelli, 1995), and the ratio is about 2.5. This difference between periodic models and experiments is still an open question.

## Files

| File | Content |
|---|---|
| `simconfig_brownian.dat`, `simconfig_settling.dat` | configurations of the Brownian and of the settling cases |
| `run.sh`, `postprocess.sh`, `clean.sh` | run, compute the averages, remove the simulations |
| `plot_*.gnu` | figures |
| `results/*.dat` | averages, standard errors and time series |

## References

- Caflisch, R. E., and Luke, J. H. C. Variance in the sedimentation speed of a suspension. *Physics of Fluids* 28, 759 (1985).
- Cunha, F. R., Abade, G. C., Sousa, A. J., and Hinch, E. J. Modeling and direct simulation of velocity fluctuations and particle-velocity correlations in sedimentation. *Journal of Fluids Engineering* 124, 957 (2002).
- Hanna, S., Hess, W., and Klein, R. Self-diffusion of spherical Brownian particles with hard-core interaction. *Physica A* 111, 181 (1982).
- Koch, D. L. Hydrodynamic diffusion in a suspension of sedimenting point particles with periodic boundary conditions. *Physics of Fluids* 6, 2894 (1994).
- Ladd, A. J. C. Sedimentation of homogeneous suspensions of non-Brownian spheres. *Physics of Fluids* 9, 491 (1997).
- Nicolai, H., and Guazzelli, E. Effect of the vessel size on the hydrodynamic diffusion of sedimenting spheres. *Physics of Fluids* 7, 3 (1995).
