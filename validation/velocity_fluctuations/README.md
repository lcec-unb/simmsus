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
| `settling` | 64, 128 and 256 of those particles free to move, φ = 0.05, followed for 600 *a*/*U*ₛ |

The first two take a few minutes each. The last one takes from six hours (64 particles) to seventeen hours (256 particles), with 8 threads for each simulation.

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

## Particles free to settle

When the particles are free to move, the arrangement changes as they fall, and the fluctuations are no longer those of a random arrangement. In the `settling` case, 64, 128 and 256 particles with φ = 0.05 start from random positions and settle for 600 *a*/*U*ₛ, with 40, 20 and 10 realizations. The averages are taken over the last 30% of the run, 180 *a*/*U*ₛ.

<center><img src="settling_variance.png" width="600"></center>

The variance of the vertical velocity starts at the value of the random arrangements and decreases during the first 50 to 100 *a*/*U*ₛ. It then fluctuates around a level about a third lower, which still grows with the size of the box. The reason is seen in the density fluctuation of the lowest horizontal Fourier mode, ⟨*n*⊥²⟩/*N* (Cunha et al., 2002), which measures the excess of particles in one half of the box over the other:

<center><img src="settling_density.png" width="600"></center>

It starts at 0.67, the value *S*₀ of hard spheres, and falls to between 0.30 and 0.36 in 50 to 100 *a*/*U*ₛ. Afterwards it fluctuates around this value, which is about the same for the three boxes. The settling removes part of the large-scale density fluctuations that drive the velocity fluctuations, but not all of them, and what remains does not depend on the size of the box. The fluctuations are therefore not screened, and they keep growing with the size of the box. Cunha et al. (2002) followed their simulations up to 20 *a*/*U*ₛ and saw no decrease of ⟨*n*⊥²⟩/*N*. Here, at that time, it has already decreased by 15% to 30%, and it goes on decreasing until 50 to 100 *a*/*U*ₛ.

<center><img src="settling_autocorrelation.png" width="600"></center>

| *N* | *l*/*a* | ⟨*U*′*z*²⟩/*U*ₛ² | ⟨*U*′*x*²⟩/*U*ₛ² | Ratio of the standard deviations | *T*z *U*ₛ/*a* | *T*x *U*ₛ/*a* | *D*zz/(*a U*ₛ) | *D*xx/(*a U*ₛ) |
|---|---|---|---|---|---|---|---|---|
| 64 | 17.5 | 0.090 | 0.0124 | 2.70 | 24.7 | 7.3 | 2.05 ± 0.14 | 0.084 ± 0.002 |
| 128 | 22.0 | 0.139 | 0.0182 | 2.76 | 25.3 | 7.3 | 3.45 ± 0.36 | 0.127 ± 0.004 |
| 256 | 27.8 | 0.189 | 0.0264 | 2.68 | 28.7 | 7.6 | 5.32 ± 0.59 | 0.195 ± 0.010 |

The horizontal velocity loses its memory in about 20 *a*/*U*ₛ, with a correlation time of 7.3 to 7.6 *a*/*U*ₛ. The vertical velocity keeps it much longer: its autocorrelation is still between 0.01 and 0.07 at the longest delay, 90 *a*/*U*ₛ, so the correlation times *T*z, from 25 to 29 *a*/*U*ₛ, are slightly too small. Cunha et al. (2002) argued that the correlation time is of the order of the time a velocity fluctuation takes to cross the box, *l*/*U*′. Here *T*z *U*′/*l* is 0.42, 0.43 and 0.45 for the three boxes. The dispersion coefficients in the table are obtained from the displacements (Section 8.2 of the formulation), and agree with the product of the variance and the correlation time within 8%.

The vertical dispersion is 24 to 27 times the horizontal one, as in the simulations of Ladd (1997), who found 24; Cunha et al. (2002) found about 10. Since the velocity fluctuations grow as (*l*/*a*)^½ and the correlation time as *l*/*U*′, the dispersion should grow as *U*′*l*, that is, as φ^½ (*l*/*a*)^(3/2). Cunha et al. (2002) obtained *D*zz = 0.19 *a U*ₛ φ^½ (*l*/*a*)^(3/2). Divided by φ^½ (*l*/*a*)^(3/2), the vertical dispersions of SIMMSUS are 0.125, 0.149 and 0.162 for the three boxes, and they grow with *l*, as the variances of the random arrangements do:

<center><img src="settling_dispersion.png" width="600"></center>

A straight line in *a*/*l* extrapolates them to 0.23 ± 0.05 for an infinite box (`results/settling_fit.dat`), in agreement with the coefficient of Cunha et al. (2002).

The ratio between the vertical and horizontal fluctuations falls from 3.1–3.2 in the random arrangements to 2.7–2.8, closer to the 2.5 of the experiments of Nicolai and Guazzelli (1995). The free particles also fluctuate less than the random arrangements of the same box: √⟨*U*′*z*²⟩ is 0.32 to 0.37 (φ *l*/*a*)^½ *U*ₛ, against 0.41 to 0.47 (φ *l*/*a*)^½ *U*ₛ in the `box_size` case. The coefficient 0.79 of Cunha et al. (2002), quoted in the previous section, refers to random arrangements in boxes three times taller than wide.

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
