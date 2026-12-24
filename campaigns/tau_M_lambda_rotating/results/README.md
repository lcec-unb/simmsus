# Structure relaxation time: effect of the hydrodynamic interactions

Brownian magnetic suspension in a rotating field. All the parameters are those of `../simconfig.dat` (N = 128, φ = 0.15) and, in the first part, only λ changes, from 1 to 5. The relaxation time τ is the integral of the autocorrelation of the fluctuations of the nematic tensor up to its first zero, in the frame that turns with the field (`../analyze_relaxation.py`, formulation §8.1). Times are in units of *a*²/*D*.

There are three scenarios, with the same seeds:

| Scenario | Sweep | Hydrodynamic interactions | Brownian noise with HI |
|---|---|---|---|
| without HI | `sweep_lambda_B16_nohi` | no | – |
| HI, old noise | `sweep_lambda_B16_hi` | yes | does not satisfy the fluctuation-dissipation theorem |
| HI, consistent noise | `sweep_lambda_B17_hi` | yes | B·Bᵀ = M (Lanczos) |

`./compare_scenarios.sh` copies the tables of the sweeps to this folder and draws the figures.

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

- **Director out of the plane of the field.** This is where the hydrodynamic interactions act most clearly. With the consistent noise, τ is 5% to 38% longer than without HI for λ ≥ 3.2, 20% on average (0.65 against 0.52 at λ = 3.22; 1.68 against 1.22 at λ = 5). The old noise exaggerated the effect (1.92 at λ = 5). At λ = 5 the difference is not confirmed with 500 particles (see *Size of the box at λ = 5*).
- **Director in the plane of the field.** With the consistent noise it relaxes as without HI up to λ = 4.6. The old noise made it saturate near 0.7 for λ ≥ 4, which explains most of the difference of the total time at λ = 5.
- **Biaxial director.** Up to 20% slower with HI for λ ≥ 3, about 10% on average.
- **Degree of order and degree of biaxiality.** The same as without HI within about two standard errors.
- **Angle of the director behind the field.** It grows with λ in all the scenarios. The hydrodynamic interactions increase it by a few degrees (50° against 46° at λ = 5); the old noise gave 58°.

## Effect of the volume fraction at λ = 3

The sweeps `sweep_phi_B17_nohi` and `sweep_phi_B17_hi` vary φ from 0.05 to 0.30 at λ = 3, without and with hydrodynamic interactions (consistent noise), with the same seeds.

<center><img src="tau_phi.png" width="600"></center>

| φ | without HI | with HI | ratio |
|---|---|---|---|
| 0.05 | 0.373 ± 0.010 | 0.402 ± 0.011 | 1.08 ± 0.04 |
| 0.10 | 0.432 ± 0.021 | 0.437 ± 0.013 | 1.01 ± 0.06 |
| 0.15 | 0.401 ± 0.017 | 0.427 ± 0.013 | 1.07 ± 0.06 |
| 0.20 | 0.345 ± 0.014 | 0.413 ± 0.022 | 1.20 ± 0.08 |
| 0.25 | 0.344 ± 0.031 | 0.411 ± 0.036 | 1.19 ± 0.15 |
| 0.30 | 0.338 ± 0.014 | 0.376 ± 0.015 | 1.11 ± 0.07 |

The total time hardly changes with φ: it has a maximum near φ = 0.10 and decreases by about 20% up to φ = 0.30 without HI, and by 10% with HI. With HI the relaxation is slower at all the volume fractions, by 1% to 8% up to φ = 0.15 and by 11% to 20% above. At φ = 0.25 with HI the autocorrelation does not reach zero (open symbol), and that time is a lower bound.

<center><img src="modes_phi.png" width="900"></center>

The nearly constant total time hides two opposite trends:

- **Each type of fluctuation relaxes faster as φ grows.** Without HI, from φ = 0.05 to 0.30, the time of the degree of order falls from 0.28 to 0.16, those of the degree of biaxiality and of the biaxial director from 0.15–0.16 to 0.11, and that of the director out of the plane from 0.51 to 0.40. The director in the plane of the field stays near 0.4. At fixed λ, a denser suspension has more neighbours around each particle, and their dipolar field pulls the structure back faster.
- **The slow types gain weight.** The two director fluctuations, the slowest, carry 68% of the fluctuations at φ = 0.05 and 80% at φ = 0.30; the degree of order goes from 18% to 11%. The suspension becomes more ordered (the norm of the mean nematic tensor goes from 0.65 to 0.82), and what remains to fluctuate is mostly the orientation of the director.

The hydrodynamic interactions slow every type of fluctuation except the director in the plane of the field (ratios with and without HI, mean over the six volume fractions):

| Type | Ratio | Range |
|---|---|---|
| degree of order | 1.23 | 1.10 to 1.37 |
| director out of the plane | 1.18 | 1.09 to 1.13 for φ ≤ 0.15, 1.22 to 1.25 above |
| degree of biaxiality | 1.15 | 1.03 to 1.21 |
| biaxial director | 1.12 | 1.04 to 1.23 |
| director in the plane | 1.04 | 0.85 to 1.23, no trend |

The effect on the degree of order, which in the λ sweep was within about two standard errors at each λ, is systematic here: it appears at all six volume fractions. The effect on the director out of the plane grows with φ. The hydrodynamic interactions also reduce the order slightly (norm of the mean nematic tensor 0.62 against 0.65 at φ = 0.05, 0.80 against 0.82 at φ = 0.30) and increase the angle of the director behind the field by 1° to 2° at all the volume fractions.

## Size of the box at λ = 5

The runs `sweep_lambda_B17_nohi_N500` and `sweep_lambda_B17_hi_N500` repeat λ = 5, without and with HI (consistent noise), with 500 particles (10 realizations) instead of 128 (50 realizations). The side of the box goes from 7.6 to 12 particle diameters. The N = 128 columns are those of `sweep_lambda_B16_nohi` and `sweep_lambda_B17_hi`.

| | N = 128, without HI | N = 128, with HI | N = 500, without HI | N = 500, with HI |
|---|---|---|---|---|
| total time (lower bound) | 1.74 ± 0.15 | 1.59 ± 0.10 | 1.24 ± 0.09 | 1.05 ± 0.12 |
| degree of order | 2.08 ± 0.21 | 1.86 ± 0.15 | 1.33 ± 0.24 | 1.26 ± 0.34 |
| degree of biaxiality | 0.57 ± 0.11 | 0.56 ± 0.06 | 0.60 ± 0.09 | 0.45 ± 0.09 |
| biaxial director | 0.31 ± 0.02 | 0.36 ± 0.01 | 0.31 ± 0.02 | 0.37 ± 0.04 |
| director in the plane | 2.13 ± 0.22 | 1.71 ± 0.16 | 1.34 ± 0.20 | 0.73 ± 0.05 |
| director out of the plane | 1.22 ± 0.09 | 1.68 ± 0.13 | 1.37 ± 0.15 | 1.47 ± 0.20 |
| norm of the mean nematic tensor | 0.632 | 0.552 | 0.619 | 0.542 |
| angle behind the field | 45.6° | 49.8° | 47.2° | 51.4° |
| drift of the structure | 0.031 | 0.033 | 0.015 | 0.014 |

The ratios of the times with and without HI are:

| Type | N = 128 | N = 500 |
|---|---|---|
| total time | 0.92 ± 0.10 | 0.85 ± 0.11 |
| degree of order | 0.89 ± 0.12 | 0.95 ± 0.31 |
| degree of biaxiality | 0.98 ± 0.22 | 0.74 ± 0.19 |
| biaxial director | 1.14 ± 0.08 | 1.19 ± 0.13 |
| director in the plane | 0.80 ± 0.11 | 0.55 ± 0.09 |
| director out of the plane | 1.38 ± 0.15 | 1.07 ± 0.19 |

- **Mean structure.** It does not depend on the size of the box. The hydrodynamic interactions reduce the norm of the mean nematic tensor by 0.08 and increase the angle behind the field by 4° at both sizes.
- **Effect of the box on the relaxation.** In the larger box the structure drifts half as much, and the degree of order and the director in the plane relax faster, with and without HI. A likely reason, still to be checked on the structure, is that in the smaller box the chains formed at λ = 5 are long compared with the side of the box, and their periodic images make the rotation of the structure slower.
- **Director out of the plane.** The slower relaxation with HI seen with 128 particles (ratio 1.38, about 3 standard errors) is not confirmed with 500 particles (1.07 ± 0.19). At λ = 5 that effect came, at least in part, from the size of the box.
- **Director in the plane.** With 500 particles the hydrodynamic interactions make it relax almost twice as fast (0.73 against 1.34, 3 standard errors). With 128 particles the same trend was within 1.5 standard errors.
- **Biaxial director.** About 15% slower with HI at both sizes, within 1.5 to 2 standard errors.
- With 10 realizations the errors at N = 500 are large for the degree of order and of biaxiality, and the times stay lower bounds, because the autocorrelation does not reach zero.

## Limits

The hydrodynamic interactions of SIMMSUS act on the translation of the particles (Rotne–Prager mobility). The rotation of the particles, and therefore of the dipoles, is not coupled to the liquid. The effect measured here is that of the hydrodynamic interactions on the way the particles rearrange, which then changes the dipolar torques.
