# Structure relaxation time against λ: effect of the hydrodynamic interactions

Brownian magnetic suspension in a rotating field. All the parameters are those of `../simconfig.dat` and only λ changes, from 1 to 5. The relaxation time τ is the integral of the autocorrelation of the fluctuations of the nematic tensor up to its first zero, in the frame that turns with the field (`../analyze_relaxation.py`, formulation §8.1). Times are in units of *a*²/*D*.

There are three scenarios, with the same seeds:

| Scenario | Sweep | Hydrodynamic interactions | Brownian noise with HI |
|---|---|---|---|
| without HI | `sweep_lambda_B16_nohi` | no | – |
| HI, old noise | `sweep_lambda_B16_hi` | yes | does not satisfy the fluctuation-dissipation theorem |
| HI, consistent noise | `sweep_lambda_B17_hi` | yes | B·Bᵀ = M (Lanczos) |

`./compare_scenarios.sh` copies the tables of the three sweeps to this folder and draws the figures.

## Total relaxation time

<center><img src="tau_lambda_scenarios.png" width="600"></center>

| λ | without HI | HI, old noise | HI, consistent noise |
|---|---|---|---|
| 1.00 | 0.228 ± 0.008 | 0.227 ± 0.006 | 0.235 ± 0.008 |
| 1.89 | 0.263 ± 0.019 | 0.295 ± 0.012 | 0.275 ± 0.008 |
| 2.33 | 0.309 ± 0.016 | 0.356 ± 0.011 | 0.338 ± 0.017 |
| 2.78 | 0.354 ± 0.014 | 0.450 ± 0.012 | 0.377 ± 0.010 |
| 3.22 | 0.420 ± 0.014 | 0.526 ± 0.018 | 0.476 ± 0.020 |
| 3.67 | 0.525 ± 0.031 | 0.605 ± 0.019 | 0.557 ± 0.037 |
| 4.11 | 0.78 ± 0.07 | 0.74 ± 0.05 | 0.82 ± 0.07 |
| 4.56 | 1.01 ± 0.08 | 1.02 ± 0.06 | 1.08 ± 0.06 |
| 5.00 | 1.74 ± 0.15 | 1.17 ± 0.06 | 1.59 ± 0.10 |

- For λ ≤ 2 the three scenarios agree.
- For λ between 2.3 and 3.7, the hydrodynamic interactions slow the relaxation by 6% to 13% with the consistent noise. With the old noise the effect seemed to be 15% to 27%: about half of it came from the noise.
- For λ ≥ 4.1 the autocorrelation does not reach zero without HI and with the consistent noise, nor with the old noise from λ = 4.56 on (open symbols), because the structure still drifts over the run. The times are then lower bounds. The faster relaxation of the old noise at λ = 5 (1.17 against 1.74) is not confirmed by the consistent noise (1.59 ± 0.10).

## Relaxation time of each type of fluctuation

<center><img src="modes_lambda_scenarios.png" width="900"></center>

- **Director out of the plane of the field.** This is where the hydrodynamic interactions act most clearly. With the consistent noise, τ is 5% to 38% longer than without HI for λ ≥ 3.2, 20% on average (0.65 against 0.52 at λ = 3.22; 1.68 against 1.22 at λ = 5). The old noise exaggerated the effect (1.92 at λ = 5).
- **Director in the plane of the field.** With the consistent noise it relaxes as without HI up to λ = 4.6. The old noise made it saturate near 0.7 for λ ≥ 4, which explains most of the difference of the total time at λ = 5.
- **Biaxial director.** Up to 20% slower with HI for λ ≥ 3, about 10% on average.
- **Degree of order and degree of biaxiality.** The same as without HI within about two standard errors.
- **Angle of the director behind the field.** It grows with λ in all the scenarios. The hydrodynamic interactions increase it by a few degrees (50° against 46° at λ = 5); the old noise gave 58°.

## Limits

The hydrodynamic interactions of SIMMSUS act on the translation of the particles (Rotne–Prager mobility). The rotation of the particles, and therefore of the dipoles, is not coupled to the liquid. The effect measured here is that of the hydrodynamic interactions on the way the particles rearrange, which then changes the dipolar torques.

The next sweeps vary φ at λ = 3, with and without HI and with the consistent noise, to see how this effect grows with the concentration. A box of 500 particles at λ = 5 checks the effect of the size of the box.
