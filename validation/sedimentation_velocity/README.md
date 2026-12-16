# Sedimentation velocity

Particles that settle together fall more slowly than an isolated one. The liquid displaced by each particle has to flow upwards between the others, and this slows them down. The effect depends on the interactions through the liquid, which reach very far. It is therefore a demanding test of the way SIMMSUS sums the hydrodynamic interactions over the periodic copies of the box.

The particles are identical spheres, without magnetism and without Brownian motion. All velocities are divided by the velocity of an isolated particle, *U*ₛ, and φ is the volume fraction.

```bash
MODE=OPENACC ./run.sh                        # all the cases
MODE=OPENACC ./run.sh ordered homogeneous    # only some of them
```

| Case | Simulations |
|---|---|
| `ordered` | 64 particles in a cubic lattice |
| `homogeneous` | 500 particles, average over 200 random arrangements |
| `box_size` | 27 to 1000 particles, φ = 0.10, average over 100 to 800 random arrangements |
| `settling` | 128 particles free to move, 50 realizations, followed for 60 *a*/*U*ₛ |

The first three need only the velocities of given arrangements and take a few minutes. The last one takes a few hours.

## Ordered arrangement

For a cubic lattice, Hasimoto (1959) obtained

$$\frac{U}{U_s} = 1 - 1.7601\,\phi^{1/3} + \phi - 1.5593\,\phi^2 + \dots$$

<center><img src="ordered_arrangement.png" width="600"></center>

SIMMSUS reproduces the first three terms, to the fourth decimal place. They come from the force on each particle and from its finite size, which are described by the Rotne–Prager tensor used in the code. The term in φ² comes from the additional stresses on the surface of the particles, which that tensor does not include. It is noticeable only above φ ≈ 0.05.

## Random suspension

| Reference | Expression | Comment |
|---|---|---|
| Batchelor (1972) | 1 − 6.55 φ | very dilute suspensions; includes the liquid film between close particles |
| Brady and Durlofsky (1988) | (1 − φ)³/(1 + 2φ) | same hydrodynamic interactions as SIMMSUS |
| Richardson and Zaki (1954) | (1 − φ)ⁿ, n = 5.1 | fit to experiments |

<center><img src="random_suspension.png" width="600"></center>

The most direct comparison is with Brady and Durlofsky, whose theory uses the Rotne–Prager tensor and particles distributed as hard spheres, as in the simulations. The difference is below 1% up to φ = 0.18, and 2% at φ = 0.20. Compared with the law of Richardson and Zaki, the simulations are within 1% up to φ = 0.06 and give higher velocities in more concentrated suspensions (3% at φ = 0.10 and 16% at φ = 0.20), because the liquid film between close particles is not described. For the same reason the slope at small φ is close to −5, and not to the −6.55 of Batchelor.

## Size of the box

The periodic copies of the box also slow down the particles. For a random arrangement of *N* particles, the velocity is smaller than that of an infinite suspension by

$$1.7601\,S_0\left(\frac{\phi}{N}\right)^{1/3}, \qquad S_0 = \frac{(1-\phi)^4}{(1+2\phi)^2},$$

where *S*₀ measures how much the number of particles varies from one region of the suspension to another.

<center><img src="box_size.png" width="600"></center>

The velocities computed with 27 to 1000 particles follow this line, and after the correction all of them give the velocity of the infinite suspension within 0.5%. The points of the previous figure include the correction.

## Particles free to move

In the case `settling` the particles start from random arrangements and move with the velocities computed at each step. The mean velocity decreases a little and becomes steady after about 20 *a*/*U*ₛ. The triangles of the second figure are averages from that time on.

The velocities are the same as those of the random arrangements in the most dilute cases, and from 3% to 6% lower for φ between 0.05 and 0.20, because the motion changes the way the particles are distributed. They agree with the law of Richardson and Zaki within 2% up to φ = 0.14, and are 8% above it at φ = 0.20.

The correction for the size of the box was obtained for random arrangements, and is used here as an approximation.

## Files

| File | Content |
|---|---|
| `simconfig.dat` | configuration common to all the simulations |
| `run.sh`, `postprocess.sh`, `clean.sh` | run, compute the averages, remove the simulations |
| `plot_*.gnu` | figures |
| `results/*.dat` | averages and standard errors |

## References

- Batchelor, G. K. Sedimentation in a dilute dispersion of spheres. *Journal of Fluid Mechanics* 52, 245 (1972).
- Brady, J. F., and Durlofsky, L. J. The sedimentation rate of disordered suspensions. *Physics of Fluids* 31, 717 (1988).
- Hasimoto, H. On the periodic fundamental solutions of the Stokes equations and their application to viscous flow past a cubic array of spheres. *Journal of Fluid Mechanics* 5, 317 (1959).
- Richardson, J. F., and Zaki, W. N. Sedimentation and fluidisation: Part I. *Transactions of the Institution of Chemical Engineers* 32, 35 (1954).
