# Complex susceptibility in an oscillating field

In an oscillating magnetic field the magnetic moments of the particles try to follow the field, but their rotation is resisted by the liquid and disturbed by Brownian motion. The magnetization oscillates with the frequency of the field, with a smaller amplitude and behind it. At low frequencies the particles follow the field; at high frequencies they cannot, and the response vanishes. In between, the delay between the field and the magnetization makes the suspension absorb energy from the field. The interactions between the particles change both how strongly and how fast they respond. This case tests the rotational Brownian motion of SIMMSUS, the torque of the field and the dipolar torques between the particles, summed over the periodic copies of the box.

The field is *H*(*t*) = *H*₀ sin ω*t*, along *z*. The response is described by the complex susceptibility χ = χ′ − iχ″:

$$\frac{M_z(t)}{M_s} = \alpha\,\left[\chi'(\omega)\sin\omega t - \chi''(\omega)\cos\omega t\right],$$

where *M*ₛ is the saturation magnetization, α the ratio between the energy of a particle in the field of amplitude *H*₀ and the thermal energy, χ′ the part of the response in phase with the field and χ″ the part a quarter of a period behind it, which dissipates energy. With this definition, particles that do not interact have χ = 1/3 in a weak static field. The usual susceptibility of the suspension, *M*/*H*, is 24λφ χ.

The simulations have 128 particles and 50 realizations, with Brownian motion and α = 1, at ten frequencies between ω = 0.5 and 25 *D*/*a*², where *a* is the radius and *D* the diffusion coefficient of an isolated particle. There are three groups:

| Group | Particles | Hydrodynamic interactions |
|---|---|---|
| `debye` | without magnetic interactions (λ = 0) | no |
| `dipolar` | λ = 1, φ = 0.05, magnetic torques and forces summed by Ewald | no |
| `dipolar_hi` | the same | yes |

```bash
MODE=OPENACC JOBS=3 ./run.sh dipolar dipolar_hi    # graphics card
JOBS=3 ./run.sh debye                              # processor (no Ewald sums)
```

Each simulation starts from random positions and orientations, waits 10 *a*²/*D* for the transient to disappear, and then follows the field for at least 5 periods and at least 20 *a*²/*D*. The lowest frequency takes the longest, 73 *a*²/*D*.

## Theory

An isolated particle turns by Brownian motion with the rotational diffusion coefficient *D*ᵣ = 3*D*/(4*a*²), and its orientation relaxes in the Brownian time τ_B = 1/(2*D*ᵣ) = 2*a*²/(3*D*). In a weak field, particles that do not interact follow the law of Debye:

$$\chi(\omega) = \frac{1/3}{1 + \mathrm{i}\,\omega\tau_B}.$$

χ″ has its maximum, 1/6, at ωτ_B = 1. With α = 1 the field is not weak, and the exact response of particles that do not interact comes from the equations of Brown (1963) for the moments *a*ₙ = ⟨*P*ₙ(cos θ)⟩ of the distribution of orientations:

$$\frac{2\tau_B}{n(n+1)}\frac{da_n}{dt} + a_n = \frac{\alpha\sin\omega t}{2n+1}\,(a_{n-1} - a_{n+1}),\qquad a_0 = 1,$$

solved with 24 moments. At α = 1 they give values from 1% to 3% below those of Debye.

**Berkov, Iskakova and Zubarev (2009)** extended the effective-field method of Martsenyuk, Raikher and Shliomis (1974) to include the magnetic interactions between pairs of particles, for interactions not strong enough to form chains. The orientations of the particles are those of equilibrium in an effective field κₑ, which follows the applied field with a delay:

$$\frac{d\kappa_e}{dt} = -D_r\,\frac{2L(\kappa_e)/\kappa_e}{J(\kappa_e)}\,(\kappa_e - \alpha\sin\omega t),\qquad
\frac{M_z}{M_s} = L(\kappa_e) + \chi_L\,L(\kappa_e)\,L'(\kappa_e),$$

$$J(\kappa) = L'(\kappa) + \chi_L\left[L'(\kappa)^2 + L(\kappa)\,L''(\kappa)\right],\qquad \chi_L = 8\lambda\phi,$$

where *L* is the Langevin function. In a weak field this becomes Debye's law with the static value and the relaxation time both multiplied by 1 + χ_L/3:

$$\chi(\omega) = \frac{(1 + \chi_L/3)/3}{1 + \mathrm{i}\,\omega\tau_B\,(1 + \chi_L/3)}.$$

For λ = 1 and φ = 0.05 the factor is 1.133: the interactions make the suspension respond more strongly and more slowly, and the maximum of χ″ moves to lower frequencies. Berkov et al. found agreement with their simulations up to φ ≈ 5%. The theory does not include the hydrodynamic interactions.

The theoretical curves of the figure are obtained by integrating these equations from random orientations, and averaging them over the same periods as the simulations (`theory.awk`).

## Results

<center><img src="susceptibility.png" width="600"></center>

Real (a) and imaginary (b) parts. Symbols: SIMMSUS without magnetic interactions (gray circles), with λ = 1 and φ = 0.05 (blue triangles), and the same with hydrodynamic interactions (orange squares). Lines: equations of Brown (gray), theory of Berkov et al. for λ = 1 and φ = 0.05 (blue) and its weak-field limit (blue, dashed). The error bars are smaller than the symbols.

| ωτ_B | χ′, λ = 0 | Brown | χ′, λ = 1 | Berkov | χ′, λ = 1 with HI |
|---|---|---|---|---|---|
| 0.33 | 0.2909 ± 0.0013 | 0.2885 | 0.3161 ± 0.0016 | 0.3156 | 0.3105 ± 0.0017 |
| 0.53 | 0.2559 ± 0.0015 | 0.2521 | 0.2663 ± 0.0017 | 0.2687 | 0.2630 ± 0.0017 |
| 0.80 | 0.2009 ± 0.0017 | 0.2000 | 0.1936 ± 0.0021 | 0.2048 | 0.1980 ± 0.0017 |
| 1.20 | 0.1339 ± 0.0015 | 0.1361 | 0.1300 ± 0.0019 | 0.1325 | 0.1271 ± 0.0017 |
| 1.80 | 0.0797 ± 0.0013 | 0.0788 | 0.0700 ± 0.0011 | 0.0734 | 0.0679 ± 0.0012 |
| 2.67 | 0.0429 ± 0.0009 | 0.0412 | 0.0379 ± 0.0010 | 0.0374 | 0.0376 ± 0.0008 |
| 4.00 | 0.0206 ± 0.0005 | 0.0197 | 0.0170 ± 0.0006 | 0.0176 | 0.0176 ± 0.0006 |
| 6.67 | 0.0079 ± 0.0004 | 0.0073 | 0.0064 ± 0.0004 | 0.0065 | 0.0067 ± 0.0004 |
| 10.00 | 0.0029 ± 0.0002 | 0.0033 | 0.0028 ± 0.0003 | 0.0029 | 0.0029 ± 0.0003 |
| 16.67 | 0.0012 ± 0.0001 | 0.0012 | 0.0011 ± 0.0002 | 0.0011 | 0.0010 ± 0.0002 |

| ωτ_B | χ″, λ = 0 | Brown | χ″, λ = 1 | Berkov | χ″, λ = 1 with HI |
|---|---|---|---|---|---|
| 0.33 | 0.0932 ± 0.0013 | 0.0938 | 0.1149 ± 0.0017 | 0.1143 | 0.1156 ± 0.0019 |
| 0.53 | 0.1278 ± 0.0020 | 0.1313 | 0.1534 ± 0.0018 | 0.1566 | 0.1567 ± 0.0017 |
| 0.80 | 0.1591 ± 0.0021 | 0.1566 | 0.1817 ± 0.0016 | 0.1806 | 0.1817 ± 0.0017 |
| 1.20 | 0.1609 ± 0.0016 | 0.1606 | 0.1728 ± 0.0020 | 0.1770 | 0.1713 ± 0.0018 |
| 1.80 | 0.1389 ± 0.0013 | 0.1403 | 0.1433 ± 0.0012 | 0.1482 | 0.1430 ± 0.0014 |
| 2.67 | 0.1095 ± 0.0009 | 0.1092 | 0.1090 ± 0.0008 | 0.1124 | 0.1084 ± 0.0009 |
| 4.00 | 0.0775 ± 0.0007 | 0.0784 | 0.0772 ± 0.0007 | 0.0794 | 0.0778 ± 0.0006 |
| 6.67 | 0.0491 ± 0.0004 | 0.0489 | 0.0484 ± 0.0004 | 0.0491 | 0.0487 ± 0.0004 |
| 10.00 | 0.0326 ± 0.0002 | 0.0330 | 0.0327 ± 0.0003 | 0.0331 | 0.0327 ± 0.0003 |
| 16.67 | 0.0196 ± 0.0002 | 0.0199 | 0.0195 ± 0.0002 | 0.0199 | 0.0193 ± 0.0002 |

- **Without magnetic interactions.** The twenty values of χ′ and χ″ are within 2.5 standard errors of the equations of Brown, with standard errors of about 0.002. χ′ is about 1% above the theory at low frequencies. This tests the rotational Brownian motion, the torque of the field and the analysis.
- **Effect of the magnetic interactions.** At the lowest frequency they raise χ′ from 0.291 to 0.316, against 0.289 and 0.316 in the theories. They move the maximum of χ″ from 0.161 at ωτ_B = 1.2 to 0.182 at ωτ_B = 0.8, against 0.181 in the theory of Berkov et al. Up to ωτ_B = 0.8 the increase of χ″ caused by the interactions agrees with the theory within two standard errors.
- **Higher frequencies.** The simulations increase χ″ less than the theory: 0.004 against 0.008 at ωτ_B = 1.8, and nothing against 0.003 at 2.7. There, χ″ with λ = 1 is 1% to 3.5% below the theory of Berkov et al., and χ′ differs by up to 5.5%. Berkov et al. found agreement with their own simulations up to φ ≈ 5% at λ = 0.8; this case is at that limit, with a larger λ.
- **Hydrodynamic interactions.** They do not change the susceptibility: the differences with and without them are within 2.4 standard errors, and below 1.6 above ωτ_B = 0.5. In SIMMSUS they act on the translation of the particles only, and they change the rotation only through the positions, which at λ = 1 and φ = 0.05 probably have little effect on the dipolar torques.

Running three simulations at a time, each group took 6 to 8 hours: `debye` on the processor, `dipolar` and `dipolar_hi` on the graphics card.

## Files

| File | Content |
|---|---|
| `simconfig.dat` | configuration, changed by `run.sh` for each group and frequency |
| `run.sh`, `postprocess.sh`, `clean.sh` | run, compute the susceptibilities, remove the simulations |
| `susceptibility.awk` | χ′ and χ″ of a simulation, with standard errors among the realizations |
| `theory.awk` | equations of Brown and of Berkov et al., and their weak-field limits |
| `plot.gnu` | figure |
| `results/susceptibility_*.dat`, `results/theory.dat` | χ′ and χ″ of the simulations and of the theory |

## References

- Berkov, D. V., Iskakova, L. Yu., and Zubarev, A. Yu. Theoretical study of the magnetization dynamics of nondilute ferrofluids. *Physical Review E* 79, 021407 (2009).
- Brown, W. F. Thermal fluctuations of a single-domain particle. *Physical Review* 130, 1677 (1963).
- Debye, P. *Polar Molecules*. Chemical Catalog Company, New York (1929).
- Martsenyuk, M. A., Raikher, Yu. L., and Shliomis, M. I. On the kinetics of magnetization of suspensions of ferromagnetic particles. *Soviet Physics JETP* 38, 413 (1974).
