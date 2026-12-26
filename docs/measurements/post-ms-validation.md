# Stage 9 measurements: physics after the ZAMS

Plan: [`docs/execution-plan.md`](../execution-plan.md#stage-9-physics-after-the-zams). The first section is the
validation set of 2026-12-24, computed from the ZAMS with one version of the code, with the additions of the next
day (convergence, pulses, extensions). The sections after it are
the earlier measurements, in the order they were made; their runs were superseded by this set.

## Validation set, 2026-12-24

`examples/post_ms_validation.rs`: X = 0.70, Z = 0.02, α_MLT = 2.02, 400 base points, the post-main-sequence
physics (`PhysicsOptions::post_main_sequence`) and options (`EvolutionOptions::post_main_sequence`), CF88
¹²C(α,γ), no mass loss below 15 M☉. "ov": step overshoot α_ov = 0.2 of the convective core. 6-core laptop
(Ryzen 5 PRO 4650U) with 10 runs at a time.

```sh
cargo build --release -p stellar-core --example post_ms_validation
target/release/examples/post_ms_validation 1.0 400 tp m1.csv ckpt=m1.json
target/release/examples/post_ms_validation 3.0 400 tp m3.csv ckpt=m3.json ov=0.2
target/release/examples/post_ms_validation 15.0 400 c-ign wind m15.csv ckpt=m15.json ov=0.2
```

*References.* (1) MIST v1.2 (Choi et al. 2016; Dotter 2016), non-rotating, read from the EEP tracks at
Z = 0.0143 and 0.0254 and interpolated in log Z to 0.02 (`tools/mist_reference/extract.py`; 15 M☉: Z = 0.0143, the
other track ends early). MIST has overshoot (f = 0.016 in the core, 0.0174 below the envelope), mass loss,
α_MLT = 1.82 with model atmospheres, and a REACLIB ¹²C(α,γ) rate 1.3–1.5 times CF88 at 1.2–2.0 × 10⁸ K.
(2) The SSE fits of the next section. The spread between the two is a measure of how well the quantity is
known.

### Results

Ours / MIST / SSE. "Ignition": first model with L_He = 10 L☉. Helium-burning lifetime: from the first model with
a non-degenerate core (after the flash, if any) to Y_c = 10⁻³. SSE lifetimes and L are those of core helium burning
in the fits.

| | 1 M☉ | 1.5 M☉ | 2 M☉ | 2 M☉ ov | 3 M☉ ov | 5 M☉ ov | 15 M☉ ov, wind |
|---|---|---|---|---|---|---|---|
| Main-sequence lifetime [Myr] | 9860 / 9467 / 11003 | 2182 / 2631 / 2729 | 929 / 1156 / 1164 | 1183 / 1156 / 1164 | 377.3 / 380.4 / 377.5 | 100.4 / 101.7 / 104.0 | 12.18 / 12.34 / 12.60 |
| T_eff on the giant branch, log L = 1.5 [K] | 4503 / 4379 / 4538 | 4695 / 4599 / 4780 | 4853 / 4801 / 4959 | 4886 / 4801 / 4959 | – | – | – |
| … log L = 2.0 | 4210 / 4046 / 4240 | 4402 / 4264 / 4466 | 4550 / 4440 / 4633 | 4575 / 4440 / 4633 | – | – | – |
| … log L = 2.5 | 3871 / 3670 / 3887 | 4062 / 3880 / 4094 | 4204 / 4050 / 4248 | – | – | – | – |
| Core mass at ignition [M☉] | 0.4705 / 0.4693 / 0.4767 | 0.4691 / 0.4660 / 0.4750 | 0.457 / 0.392 / 0.319 | 0.3235 / 0.3915 / 0.3185 | 0.414 / 0.408 / 0.451 | 0.721 / 0.706 / 0.864 | 3.47 / 3.22 / 3.80 |
| log L at ignition | 3.404 / 3.382 / 3.440 | 3.396 / 3.370 / 3.430 | 3.326 / 2.870 / 2.388 | 1.984 / 2.870 / 2.388 | 2.709 / 2.672 / 2.800 | 3.337 / 3.309 / 3.496 | 4.707 / 4.739 / 4.844 |
| Surface C/N after the first dredge-up (initially 3.26; MIST 3.39) | 1.84 / 1.36 | 1.06 / 0.87 | 0.85 / 0.79 | 0.75 / 0.79 | 0.62 / 0.67 | 0.67 / 0.71 | – |
| log L, minimum in core He burning | 1.670 / 1.619 / 1.763 | 1.725 / 1.697 / 1.813 | 1.743 / 1.581 / 1.602 | 1.489 / 1.581 / 1.602 | 2.006 / 1.967 / 2.114 | 2.989 / 2.931 / 3.059 | 4.39 / 4.64 / 4.91 |
| Helium-burning lifetime [Myr] | 104.5 / 116.6 / 131.5 | 104.4 / 114.0 / 131.6 | 104.3 / 190.1 / 292.9 | 299.6 / 190.1 / 292.9 | 85.5 / 94.2 / 91.2 | 13.25 / 14.74 / 15.43 | 1.13 / 1.33 / 1.38 |
| X(¹²C) at Y_c = 10⁻³ (MIST: other rate) | 0.478 / 0.303 | 0.466 / 0.332 | 0.493 / 0.279 | 0.318 / 0.279 | 0.419 / 0.342 | 0.499 / 0.417 | 0.409 / 0.281 |
| Helium core at Y_c = 10⁻³ [M☉] | 0.501 / 0.496 | 0.509 / 0.506 | 0.507 / 0.473 | 0.452 / 0.473 | 0.588 / 0.575 | 1.131 / 1.094 | 4.75 / 4.58 |
| Largest log T_eff with Y_c < 0.9 | 3.668 / 3.659 | 3.675 / 3.666 | 3.684 / 3.682 | 3.692 / 3.682 | 3.694 / 3.689 | 3.709 / 3.718 | 4.15 / 3.56 |
| Helium core at the first thermal pulse [M☉] | not run | not run | not run | not reached | 0.608 / 0.584 | 0.904 / 0.880 | – |
| At carbon ignition: core, final mass [M☉], log L | – | – | – | – | – | – | 4.72, 13.6, 5.00 / 4.60, 11.9, 4.99 |
| Models, CPU hours | 6452, 4.9 | 5830, 4.5 | 4279, 3.6 | 7314, 3.6 | 3923, 2.2 | 6902, 2.9 | 4932, 2.5 |
| Energy residual at the end | 1.2 × 10⁻³ | 1.1 × 10⁻³ | 9.3 × 10⁻⁴ | 4.0 × 10⁻⁴ | 2.4 × 10⁻⁴ | 2.0 × 10⁻⁴ | 1.3 × 10⁻⁴ |

5 M☉ ov with ¹²C(α,γ) × 1.43 (`fca=1.43`), the ratio of MIST's rate to CF88 at 1.75 × 10⁸ K: X(¹²C) 0.419, X(¹⁶O) 0.553
(MIST 0.417, 0.555), lifetime 13.6 Myr. 1 M☉ from the end of the flash with the same factor: X(¹²C) 0.355, X(¹⁶O)
0.618 (MIST 0.303, 0.669), lifetime 111 Myr. Most of the difference in carbon from MIST is the rate.

Correction from the [ignition scan](post-ms-follow-up.md). For 2 M☉ ov, log L = 2.335
is the earlier RGB maximum. At L_He ≥ 10 the run has log L = 1.984 and η_c = 5.05,
which triggers the flash label even on this low-core-mass branch. The interpolated
MIST maximum is 2.872 and its threshold value is 2.870.

Notes. 2 M☉ is near the transition (SSE gives 1.995 M☉). With overshoot the core
ignites at 0.32 M☉ as in SSE, without it at 0.46 M☉ in a full flash, and MIST lies between. The masses without
overshoot below 2 M☉ have a small convective core on the main sequence, so their lifetimes are short. The 15 M☉ model
makes a blue loop, the MIST track does not; the wind schemes differ. It loses 0.45 M☉ on the main sequence, 0.01
before helium ignition, 0.32 in core helium burning and 0.61 after it.

### Against the acceptance table of the plan

Tolerances as proposed in the plan before the runs; against MIST unless noted.

| Quantity | Tolerance | Result |
|---|---|---|
| Helium-core mass at the tip, 1 and 1.5 M☉ | ±0.010 M☉ | **passed**: +0.001, +0.003 (SSE −0.006, −0.006) |
| log L at the tip, 1 and 1.5 M☉ | ±0.05 dex | **passed**: +0.022, +0.026 (SSE −0.036, −0.034) |
| log L of the red-giant bump, 1 M☉ | ±0.1 dex | **passed** with settling and overshoot below the envelope, as in MIST: 1.35–1.41, MIST 1.36–1.40 (*Extensions* below). At the limit without them: 1.43–1.49 |
| T_eff of the giant branch at log L = 1.5, 2.5; 1 and 2 M☉ | ±100 K | Within 35 K of SSE at 1 M☉, 44 and 106 K cooler at 2 M☉; **failed against MIST** (+124, +200 K at 1 M☉; +52, +154 K at 2 M☉). Suspect: α_MLT and the atmosphere (ours solar-calibrated with a Krishna Swamy T(τ), MIST α = 1.82 with model atmospheres); SSE and MIST themselves differ by 160–220 K |
| L of the horizontal branch / clump, 1 and 2 M☉ | ±10% | **1 M☉ passed** with the settling MIST has: +5 to +7% at equal Y_c, +10% in the minimum of L. Without settling +12% in the minimum (failed), +8 to +10% at equal Y_c. **2 M☉ failed**: −19% in the minimum with overshoot; L follows the ignition core mass (0.32 against 0.39 M☉) at the transition mass. At 2.5 M☉, away from it: +7% |
| Core-helium-burning lifetime, 1, 2, 5 M☉ | ±15% | **passed** at 1 M☉ (−10%; −5% with MIST's ¹²C(α,γ) rate) and 5 M☉ (−10%, −8%); 2 M☉ with overshoot +58% against MIST but +2% against SSE (transition mass again); 3 M☉ −9% |
| Central C/O at the end of core helium burning, 1 and 5 M☉ (same rate) | ±0.1 in X_C | **passed** at 5 M☉: +0.002 (the numerical scatter is about 0.03, see below); **passed** at 1 M☉: +0.05 |
| Bluest T_eff of the blue loop, 5 M☉ | ±0.05 dex | **passed**: −0.009 dex; 6, 7, 8 M☉: +0.018, +0.001, −0.014. The strip is crossed from 6 M☉ up, as in MIST (*Extensions*) |
| Helium-core mass at the first pulse, 2 M☉ | ±0.02 M☉ | **passed**: 0.497, MIST 0.500; 3 M☉ +0.024, 5 M☉ +0.024 |
| Energy residual | 10⁻³ | **passed** from 2 M☉ up; 1 and 1.5 M☉ 1.1–1.3 × 10⁻³ (3.8 × 10⁻⁴ with half steps: first order in the step) |

### Convergence (plans P.3, P.4)

1 M☉ on the red-giant branch with 800 base points, and with every step limit halved (`dx=0.005 dlog=0.01
dxs=0.25`):

| log L | | default | 800 points | half steps |
|---|---|---|---|---|
| 1.0 | M_c [M☉], T_eff [K] | 0.19097, 4715.1 | 0.19093, 4715.2 | 0.19126, 4714.8 |
| 2.0 | | 0.28471, 4210.0 | 0.28467, 4210.6 | 0.28462, 4209.6 |
| 3.0 | | 0.39539, 3482.1 | 0.39537, 3482.2 | 0.39509, 3481.7 |
| 3.2 | | 0.42855, 3313.5 | 0.42850, 3313.4 | 0.42825, 3313.1 |
| ignition | M_c, log L | 0.47050, 3.404 | 0.47040, 3.404 | 0.47118, 3.408 |
| | main-sequence lifetime [Gyr] | 9.860 | – | 9.789 |
| 3.2 | energy residual | 9.8 × 10⁻⁴ | 9.9 × 10⁻⁴ | 3.0 × 10⁻⁴ |

(The giant-branch rows are from a first set, identical in the physics of the shell; the lifetimes from the final
code.) Core mass and T_eff at a given L are converged to 5 × 10⁻⁴ M☉ and 1–2 K, the main-sequence lifetime to about
1%. How the lifetime was 6% too long before the rates changed through the step: `physics/04`.

1 M☉ from the ZAMS through the flash to the end of core helium burning, final code, 2026-12-25 (at most 985, 1310 and
2064 points with the refinement):

| | 400 | 800 | 1600 base points | order |
|---|---|---|---|---|
| Main-sequence lifetime [Gyr] | 9.860 | 9.843 | 9.843 | – |
| Bump, log L maximum, minimum | 1.4919, 1.4353 | 1.4892, 1.4331 | 1.4883, 1.4307 | 1.6, – |
| M_c [M☉], T_eff [K] at log L = 1 | 0.19125, 4714.4 | 0.19119, 4714.6 | 0.19117, 4714.6 | 1.6 |
| … log L = 2 | 0.28475, 4209.6 | 0.28471, 4210.2 | 0.28470, 4210.3 | 2 |
| … log L = 3 | 0.39543, 3481.7 | 0.39541, 3481.9 | 0.39539, 3482.4 | – |
| Tip: M_c, log L | 0.4705, 3.404 | 0.4704, 3.404 | 0.4705, 3.404 | – |
| Flash: peak L_He [10⁹ L☉] | 3.061 | 3.049 | 3.059 | – |
| Sub-flashes, core quiet after [Myr] | 6, 1.71 | 6, 1.71 | not finished | – |
| Clump, log L at Y_c = 0.9, 0.5, 0.1 | 1.688, 1.674, 1.715 | 1.687, 1.674, 1.716 | – | – |
| Helium-burning lifetime [Myr], final X(¹²C) | 106.1, 0.465 | 107.6, 0.450 | – | – |

"Order": log₂ of the ratio of the two differences, where they are large enough to tell (second order is expected). The
rest is below the noise from the time steps, which follow the mesh.

3 M☉ ov to the first thermal pulse, final mixing rule (`physics/05`), 2026-12-25; "criteria": every refinement limit
halved (`mdl=0.01 mdt=0.025 mdy=0.025 mdrho=0.1`):

| | 400 | 800 | 1600 | criteria | half steps |
|---|---|---|---|---|---|
| Main-sequence lifetime [Myr] | 377.3 | 377.0 | 376.9 | 377.3 | 376.7 |
| Core mass at ignition [M☉] | 0.4136 | 0.4131 | 0.4133 | 0.4136 | 0.4127 |
| log L, minimum in core He burning | 2.005 | 2.004 | 2.003 | 2.005 | 2.004 |
| Helium-burning lifetime [Myr] | 85.2 | 84.3 | 85.1 | 83.2 | 86.0 |
| X(¹²C) at Y_c = 10⁻³ | 0.414 | 0.431 | 0.410 | 0.454 | 0.390 |
| Helium core at Y_c = 10⁻³ [M☉] | 0.587 | 0.586 | 0.587 | 0.585 | 0.589 |
| Helium core at the first pulse [M☉] | 0.608 | 0.606 | 0.607 | 0.606 | 0.611 |

L and the core masses are converged to 0.5% and 0.003 M☉, the lifetime to 2%. The final carbon is only good to ±0.03:
the runs agree to 0.008 down to Y_c = 0.05 and part in the last per cent of helium, when any helium that is mixed in turns
carbon into oxygen. Closer agreement with MIST than that is chance.

### Helium flash (plan P.10)

Followed from ignition to quiet burning without any special treatment: every sub-flash, and the last one reaching the
centre.

| | 1 M☉ | 1.5 M☉ | 2 M☉ (no overshoot) | Bildsten et al. 2012, 1 M☉ |
|---|---|---|---|---|
| Ignition layer [M☉], η_c | 0.178, 20 | 0.168, 20 | 0.099, 18 | off-centre |
| Peak L_He [L☉] | 3.08 × 10⁹ | 3.03 × 10⁹ | 2.11 × 10⁹ | ≈ 10^9.3 |
| Sub-flashes | 6 | 5 | 3 | 5 |
| … at m [M☉] | 0.158, 0.126, 0.095, 0.063, 0.033, 0.005 | 0.148, 0.116, 0.084, 0.052, 0.022 | 0.079, 0.045, 0.014 | moving inward |
| … after the main flash [Myr] | 0.16, 0.34, 0.59, 0.89, 1.27, 1.65 | 0.17, 0.38, 0.64, 0.98, 1.39 | 0.37, 0.78, 1.25 | |
| … peak L_He [L☉] | 2.1 × 10⁴ … 73 | 1.6 × 10⁴ … 270 | 2.4 × 10³ … 200 | |
| Core quiet (η_c < 3) after [Myr] | 1.71 | 1.65 | 1.43 | ≈ 2 |
| Central ¹²C 1 Myr later | 0.055 | 0.053 | 0.048 | (0.043, Serenelli & Weiss 2005) |
| Largest neglected acceleration, r̈ r²/(Gm) | 1.1 × 10⁻⁶ | 8.8 × 10⁻⁷ | 2.0 × 10⁻⁷ | – |

At the peak the convective shell reaches from the ignition layer almost to the hydrogen shell (m/M 0.178 to 0.444 at
1 M☉) and the steps are a few hours. L at the surface falls from 2500 to about 60 L☉ within 10⁵ yr. The acceleration is far below the
plan's limit of 10⁻³, so the hydrostatic treatment is justified. The fallback of the plan (a horizontal-branch model
constructed from the pre-flash one) was not needed and not built.

### Thermal pulses (plan P.16)

Continued from the first pulse with the evolved-star wind. Main pulses only: from the fourth on each is followed after
about 1400 yr by a weak second flash (5 × 10³ L☉). λ: mass dredged up over the growth of the core since the last
pulse.

3 M☉ ov, overshoot f = 0.016 below the envelope and 0.008 below the convective zone of the pulse (`fenv=0.016
fpdcz=0.008`):

| Pulse | Interval [yr] | Peak L_He [L☉] | Core before [M☉] | Largest T [K] | λ | Surface C/O after |
|---|---|---|---|---|---|---|
| 1 | – | 9.9 × 10⁵ | 0.6079 | 2.16 × 10⁸ | – | 0.319 |
| 2 | 3.9 × 10⁴ | 4.9 × 10⁵ | 0.6095 | 2.26 × 10⁸ | 0.04 | 0.319 |
| 3 | 4.7 × 10⁴ | 1.5 × 10⁶ | 0.6122 | 2.43 × 10⁸ | 0.01 | 0.319 |
| 4 | 5.1 × 10⁴ | 2.2 × 10⁶ | 0.6157 | 2.55 × 10⁸ | 0.01 | 0.319 |
| 5 | 5.3 × 10⁴ | 2.6 × 10⁶ | 0.6197 | 2.64 × 10⁸ | 0.01 | 0.319 |
| 6 | 5.3 × 10⁴ | 3.3 × 10⁶ | 0.6241 | 2.71 × 10⁸ | 0.08 | 0.319 |
| 7 | 5.2 × 10⁴ | 1.0 × 10⁷ | 0.6286 | 2.73 × 10⁸ | 0.09 | 0.323 |
| 8 | 5.1 × 10⁴ | 1.5 × 10⁷ | 0.6332 | 2.77 × 10⁸ | 0.26 | 0.354 |
| 9 | 5.0 × 10⁴ | 2.1 × 10⁷ | 0.6372 | 2.81 × 10⁸ | 0.17 | 0.373 |
| 10 | 4.7 × 10⁴ | 2.0 × 10⁷ | 0.6411 | 2.78 × 10⁸ | 0.24 | 0.399 |

*The third dredge-up depends on the overshoot.* Without any (seven pulses, core up to 0.633 M☉), and with f = 0.016 below
the envelope alone (six pulses, 0.628 M☉), none occurs. With 0.126 below the envelope, the value of the NuGrid models
during dredge-up, it starts one pulse earlier (λ = 0.08 and 0.14 at pulses 5 and 6). (An earlier version of this page
said that `fenv=0.016` gave the same as no overshoot through five pulses; that comparison was void, the example ignored
the option.)

2 M☉ ov: nine pulses without wind and overshoot, then six with both (0.126, 0.008); L_He 4 × 10⁴ to 1.3 × 10⁶ L☉, core
0.497 to 0.533 M☉, no dredge-up yet (λ ≤ 0.08). 5 M☉ ov with wind, no overshoot at the pulses: six pulses, T = 4 to 7 × 10⁷ K at the base of the envelope:
*hot-bottom burning*, surface C/O falls from 0.322 to 0.298 and N/O rises from 0.581 to 0.606, without dredge-up.

Against the NuGrid models at Z = 0.02 (Pignatari et al. 2016, arXiv:1307.6961, Table 1, read 2026-12-25; f = 0.126 and
0.008):

| | 2 M☉ | 3 M☉ | 5 M☉ |
|---|---|---|---|
| Helium core at the first pulse [M☉], ours / NuGrid / MIST | 0.497 / 0.510 / 0.500 | 0.608 / 0.596 / 0.584 | 0.904 / 0.865 / 0.880 |
| Interpulse period [yr], ours / NuGrid (mean) | 0.9–1.5 × 10⁵ / 1.17 × 10⁵ | 3.9–5.3 × 10⁴ / 5.8 × 10⁴ | 2.6–3.2 × 10³ / 5.7 × 10³ |
| Pulses with dredge-up | 0 of 15 / 13 of 24 | from the 6th (5th with 0.126) / 20 of 23 | 0 of 6 / 24 of 25 |

The periods agree at 2 and 3 M☉. At 5 M☉ ours is half as long; the core is 0.04 M☉ heavier, and heavier cores pulse faster.
The dredge-up comes later than in NuGrid and is weaker: the calibration of f is open.

### Extensions of 2026-12-25 (plan P.11)

*1 M☉ with settling and overshoot below the envelope* (`settling fenv=0.0174`), which MIST includes: main-sequence lifetime
9.33 Gyr (MIST 9.47; 9.86 without), bump at log L = 1.35–1.41 (MIST 1.36–1.40), surface helium after the first dredge-up
0.293 (0.294; 0.302 without), tip 0.4727 M☉ and log L = 3.409 (0.4693, 3.382).

*Luminosity of the clump at equal Y_c.* The acceptance table compares minima of L. The minimum of the MIST track at
Z = 0.025 falls into the recovery from the flash (Y_c = 0.95), so L at the same Y_c is the cleaner comparison. log L at
Y_c = 0.7, 0.5, 0.3, 0.1:

| | 0.7 | 0.5 | 0.3 | 0.1 |
|---|---|---|---|---|
| MIST, Z = 0.02 | 1.651 | 1.639 | 1.637 | 1.674 |
| 1 M☉ | 1.684 | 1.673 | 1.675 | 1.715 |
| 1 M☉, settling | 1.671 | 1.661 | 1.663 | 1.703 |

Settling lowers the helium of the envelope by 0.009 and L by 3%. (With the diffusion step the solver stopped at Y_c = 0.72;
the rest of that run used instant mixing.) The [follow-up](post-ms-follow-up.md)
isolated a settling problem at an H-free boundary. Two checkpoint continuations
now reach helium exhaustion with diffusion and settling enabled.

*2.5, 6, 7, 8 M☉ ov*, ours / MIST:

| | 2.5 M☉ | 6 M☉ | 7 M☉ | 8 M☉ |
|---|---|---|---|---|
| Main-sequence lifetime [Myr] | 624.9 / 624.0 | 65.3 / 65.8 | 46.5 / 46.6 | 35.2 / 35.1 |
| Core mass at ignition [M☉] | 0.355 / 0.350 | 0.907 / 0.883 | 1.115 / 1.065 | 1.340 / 1.276 |
| log L, minimum in core He burning | 1.717 / 1.689 | 3.314 / 3.254 | 3.580 / 3.511 | 3.799 / 3.728 |
| Helium-burning lifetime [Myr] | 165.1 / 186.2 | 7.70 / 8.63 | 5.11 / 5.71 | 3.70 / 4.10 |
| Largest log T_eff with Y_c < 0.9 | 3.696 / 3.691 | 3.821 / 3.803 | 3.888 / 3.888 | 3.931 / 3.945 |
| Helium core at Y_c = 10⁻³ [M☉] | 0.501 / 0.495 | 1.441 / 1.394 | 1.771 / 1.706 | 2.112 / 2.035 |

*Cepheids.* The loops of 6, 7 and 8 M☉ cross the instability strip twice. Fundamental periods at its red edge, going
blueward and coming back, against the theoretical period–radius relation of Bono et al. (1998), log R = 0.653 log P + 1.183
(as quoted in arXiv:1708.09851):

| | log L | R [R☉] | P₀ [d] | R from the relation |
|---|---|---|---|---|
| 6 M☉ | 3.47, 3.51 | 62.3, 65.2 | 8.78, 9.51 | 63.0, 66.4 |
| 7 M☉ | 3.73, 3.76 | 85.7, 89.5 | 13.8, 14.9 | 84.6, 88.9 |
| 8 M☉ | 3.95, 3.96 | 113.3, 115.5 | 20.6, 21.3 | 109.9, 112.4 |

*Low Z.* At Z = 0.008, X = 0.74, the original 6–8 M☉ runs stay red (log T_eff ≤ 3.66).
The [follow-up](post-ms-follow-up.md) compares them with MIST at Z = 0.00803343
and tests envelope mixing. At 6 M☉, diffusion alone gives 3.655 and adding
fenv = 0.0174 gives 3.816 (MIST 3.874). With the same envelope mixing, 7 and 8 M☉ reach
3.828 and 3.826 (MIST 3.908 and 3.942). The loop at Z = 0.0143, X = 0.7154
reaches 3.867 (MIST 3.883).

### Mixed modes (plan P.15)

`examples/mixed_modes.rs` on stored models, l = 1, full equations, ν_max ± 1 to 2 Δν; ΔΠ₁ and the coupling q from a fit of the
asymptotic mixed-mode relation:

| | ν_max [μHz] | Δν [μHz] | ΔΠ₁ fitted [s] | ΔΠ₁ asymptotic [s] | q |
|---|---|---|---|---|---|
| 1 M☉, red-giant branch, L = 13 L☉ | 113 | 10.5 | 80.6 | 81.1 | 0.09 |
| 1 M☉, core helium burning (clump), L = 49 L☉ | 29 | 3.7 | 246.6 | 248.9 | 0.29 |
| 2 M☉, core helium burning after the flash, L = 58 L☉ | 56 | 5.3 | 260.7 | 262.8 | 0.15 |

The two groups separate as observed: Bedding et al. (2011, read 2026-12-24) measure period spacings of mostly about 50 s
for hydrogen-shell-burning giants and 100–300 s for those that also burn helium (observed spacings between
neighbouring modes, smaller than ΔΠ₁). The fit uses the sequence of the modes. With Takata's labels the orders
are consecutive on the giant branch but for one mode with 104 nodes in the core; in the clump the mesh misses more
nodes and orders are skipped. q is only rough there (rms of the fit 20–35 s).

### What limits this

* *Early AGB.* At the end of core helium burning the helium shell ignites at the sharp composition step left at
  the edge of the mixed core and oscillates: L_He swings between a few and 10³ L☉ about every 3 × 10⁴ yr for
  0.5–5 Myr at 2 and 3 M☉ ("gravonuclear" loops are known from such steps). It costs most of the models of a
  run and does not change the core mass. Whether it happens depends on details of that step: at 3 M☉ with 400 and
  600 points, not with 800, 1200 and 1600. Stricter mesh criteria do not change it.
* *Clump mixing.* The rule that a core never takes in more helium than it burns excludes core breathing pulses
  by choice (`physics/05`). With the diffusion step it limits the flux through the edge of the core (since 2026-12-26;
  before, it did not act there).
* *No carbon burning, no C-rich low-temperature opacities, no mass loss calibration.*

## Reference values (plan P.13)

SSE fitting formulae (Hurley, Pols & Tout 2000) to the Pols et al. (1998) tracks, X = 0.70, Z = 0.02,
from the authors' Fortran routines (`tools/sse_reference/driver.f`, AMUSE `main`, 2026-12-12).

```
# M_hook M_HeF M_FGB    1.01850   1.99500  13.03247
# M  t_MS[Myr] t_BGB t_HeI t_He  L_BGB L_HeI L_ZAHB/L_HeB L_BAGB  Mc_HeI Mc_BAGB
  0.80  2.6518E+04  2.7914E+04  2.9015E+04  1.3202E+02  1.5703E+00  2.7752E+03  5.2283E+01  1.5094E+02   0.4774   0.5117
  1.00  1.1003E+04  1.1582E+04  1.2325E+04  1.3151E+02  2.5154E+00  2.7516E+03  5.7991E+01  1.6261E+02   0.4767   0.5122
  1.50  2.7292E+03  2.8041E+03  2.9624E+03  1.3159E+02  6.9858E+00  2.6932E+03  6.5009E+01  1.8612E+02   0.4750   0.5180
  2.00  1.1642E+03  1.1736E+03  1.1965E+03  2.9285E+02  2.0215E+01  2.4408E+02  4.0036E+01  1.4885E+02   0.3185   0.5394
  2.50  6.1937E+02  6.2360E+02  6.2898E+02  1.6620E+02  5.0863E+01  3.8781E+02  7.0007E+01  2.1709E+02   0.3732   0.5890
  3.00  3.7754E+02  3.7979E+02  3.8221E+02  9.1150E+01  1.0951E+02  6.3056E+02  1.2994E+02  3.4629E+02   0.4506   0.6711
  5.00  1.0402E+02  1.0444E+02  1.0469E+02  1.5429E+01  8.6066E+02  3.1308E+03  1.1451E+03  2.0762E+03   0.8636   1.1892
 10.00  2.4288E+01  2.4350E+01  2.4359E+01  2.7565E+00  9.5856E+03  2.5126E+04  1.4488E+04  2.5006E+04   2.1960   2.9118
 15.00  1.2600E+01  1.2625E+01  1.2625E+01  1.3823E+00  6.9862E+04  6.9862E+04  8.1305E+04  8.1305E+04   3.7969   4.9399
```

## Cost (plans 6.6, P.1)

*2026-12-25, final code:* 1 M☉ from the ZAMS to helium ignition at the tip, 400 points, one core of an otherwise idle
laptop (Ryzen 5 PRO 4650U): 1416 steps, **22 min** of CPU with `--profile release-lto`, about 6% more with the normal release
profile. The target of P.1 (30 min on a desktop) is met. Before the changes of that day (`physics/10`): 75 min, with
the same core mass and luminosity at the tip. The CPU hours in the table of results are from the older, slower code with up to ten runs
at a time. Older measurements:

`examples/physics_cost.rs`, `examples/evolve_cost.rs` (calibrated Sun, red-giant physics, 400 points):

| | quadrature | table | table + Jacobian reuse |
|---|---|---|---|
| EOS call (red-giant physics) | 880 µs | ~125 µs | – |
| ZAMS solve from the analytic model (CPU) | 139 s | 31 s | 29 s |
| one evolution step, 3 iterations (CPU) | 34 s | 6.8 s | 3.1 s |

Fermi–Dirac table against the quadrature: F_k to 4.8×10⁻⁸; EOS (518 states, log T 3.5–8.3) ρ to
7.7×10⁻⁹, ∇_ad 5.5×10⁻⁸, Γ₁ 4.2×10⁻⁸, c_P 3.3×10⁻⁶.

## Energy form of ε_grav (plan P.5)

1 M☉, analytic physics, to 2 Gyr (`tests/evolution.rs`): energy residual −4.38×10⁻⁴ with the c_P form
(composition part −4.37×10⁻⁴), 1.80×10⁻⁶ with the energy form, 9.4×10⁻⁷ with halved steps; L −1.2×10⁻⁴,
R +5×10⁻⁵.

## Coulomb corrections (plan P.2)

`eos_fd::tests::coulomb_corrections`: Δρ/ρ at fixed (P, T) = +5.2×10⁻³ at the solar centre
(ρ = 150, T = 1.57×10⁷ K, X = 0.34) and +5.2×10⁻³ in a degenerate helium core (ρ ≈ 10⁶, T = 8×10⁷ K;
largest Γ_j = 7.9, the metal species); ∇_ad 0.4014 → 0.3923 there.

## End of core helium burning, analytic physics (plan P.11)

The 1 M☉ pure-helium star (analytic physics, default options, 400 points) stops at Y_c = 6.2×10⁻³,
11.0 Myr, after 128 models: "no convergence after 40 Newton iterations". Helium exhaustion in the core
is not passed with the analytic physics and default options; not investigated further.

## First 1 M☉ run, superseded (plans 5.V, P.10)

`examples/post_ms_validation.rs 1.0 400 he-end` (X = 0.70, Z = 0.02, α_MLT = 2.02, red-giant physics,
`EvolutionOptions::post_main_sequence`, flash followed). Started 2026-12-12; on the shared build machine
the process received roughly a tenth of a core (4–7 s CPU per step, 60–90 s wall), so the run had not
reached the tip of the red-giant branch when this was committed. State reached:

| | this run | SSE (Hurley et al. 2000) |
|---|---|---|
| end of the main sequence (X_c < 10⁻³) | 10.04 Gyr (step 94; L = 1.42 L☉, T_eff = 5705 K) | 11.00 Gyr (−8.7%; plan 7.9 found −7.7% with the same physics) |
| mesh | 524–555 points from the 400-point base (remeshing criteria of `RemeshOptions::evolved`) | |
| at step 210 (12.29 Gyr) | subgiant, L = 2.04 L☉, T_eff = 5430 K, helium core 0.069 M☉, η_c = 1.6 | |

The run then stalled at step 219 (12.303 Gyr, helium core 0.0687 M☉): the time step halved at every
step from 7×10⁶ yr to 10² yr. Cause: the core-mass limit of plan P.4 used the point-wise core mass,
which jumps by one cell (0.004 M☉ > the 10⁻³ M☉ limit) when a point crosses X = 10⁻³; fixed by
interpolating the edge (`evolve::he_core_mass_interpolated`) and restarted. The restarted run passed
that point without a step-size collapse: step 234 at 12.485 Gyr, L = 2.07 L☉, T_eff = 5302 K, helium
core 0.089 M☉, η_c = 2.5, 568 points, 4–6 s CPU per step (state at the commit; the run was still going).

Helium ignition, the flash, the ZAHB and core helium burning: not reached. To reproduce and finish:

```sh
cargo run --release -p stellar-core --example post_ms_validation -- 1.0 400 he-end m1.csv
```

(about 1500–3000 steps to the end of core helium burning; at 3–5 s CPU per step on a desktop core
that is 2–4 hours).

## pp chain with ³He out of equilibrium (plan P.6) and thermohaline mixing (plan P.14)

`tests/network.rs`, analytic physics, 400 points, Sun to 4.57 Gyr, network against the equilibrium
treatment: ³He peak X₃ = 3.34×10⁻³ at m/M = 0.502 (r/R = 0.243); central X₃ = 3.65×10⁻⁵ against its
equilibrium value 3.56×10⁻⁵ (+2.3%); L 0.51279 → 0.50933 L☉ (−0.7%), R 1.16159 → 1.16351 R☉ (+0.17%),
T_c −0.4%; energy residual −4.46×10⁻⁴ (the c_P form of ε_grav, whose composition term is the same as
without the network). Standard solar models have their ³He peak of a few 10⁻³ near r ≈ 0.25–0.3 R☉
(quoted from memory **[check source]**). Thermohaline D_th: zero without a μ inversion, positive only at
an imposed ³He step, linear in α_th.

## Giant-branch T_eff reference (plan P.7)

SSE radius fit R_GB(M, L) (`tools/sse_reference/rgb.f`), T_eff = 5772 K (L/R²)^¼:

```
#  M  log L   R_GB   T_eff
 1.00  1.50    9.097   4538.1
 1.00  2.00   18.536   4239.6
 1.00  2.50   39.217   3886.8
 1.50  1.50    8.200   4780.0
 1.50  2.00   16.708   4465.5
 1.50  2.50   35.349   4093.9
 2.00  1.50    7.617   4959.4
 2.00  2.00   15.521   4633.1
 2.00  2.50   32.838   4247.5
```

## Parallel runs of 2026-12-12/13, superseded (plans 5.V, P.2–P.4, P.7, P.11, P.12, P.15)

`examples/post_ms_validation.rs` with checkpoints, X = 0.70, Z = 0.02, α_MLT = 2.02, red-giant physics,
`EvolutionOptions::post_main_sequence` as of commit b91716f (without the ³He network). The host gave each
process about 5% of a core (load average 17–30 on 3 cores; e.g. 26 CPU minutes in 8 hours), so no run
reached helium ignition before this commit.

| Run | Options | End of MS | State at the commit |
|---|---|---|---|
| m1b | 400 points, ΔX ≤ 0.01, Δln ≤ 0.02 (defaults) | 10.04 Gyr | stopped at step 555, 13.12 Gyr, M_c = 0.165 M☉ (≈ 2800 more steps to the tip) |
| m1f | 400 points, ΔX ≤ 0.03, Δln ≤ 0.04 | 10.08 Gyr | step 277, 13.06 Gyr, L 3.13, M_c 0.148 |
| m1x | 400 points, ΔX ≤ 0.1, Δln ≤ 0.08 | – | step 171, 12.94 Gyr, M_c 0.119 |
| m1h | 800 points, ΔX ≤ 0.03, Δln ≤ 0.04 | – | step 244, 12.99 Gyr, M_c 0.140 |
| m1c | as m1f, EOS with Coulomb corrections | 9.76 Gyr | step 255, 12.61 Gyr, M_c 0.140 |
| m1g | as m1f, integrated grey atmosphere | 9.97 Gyr | step 432, 13.07 Gyr, L 5.61, M_c 0.171 |
| m2 | 2 M☉, defaults | – | step 185, 0.943 Gyr, X_c = 8×10⁻³ |
| m5 | 5 M☉, defaults | 83.98 Myr (SSE 104.0) | Hertzsprung gap, M_c 0.229 M☉ |
| m15 | 15 M☉, evolved-star wind | – | stalled at X_c = 10⁻³ (10.77 Myr, M = 14.749 M☉); see below |

**Base of the red-giant branch, log L = 0.4** (interpolated in log L), against the SSE giant-branch fit:

| Run | age [Gyr] | T_eff [K] | M_c [M☉] | η_c |
|---|---|---|---|---|
| m1b (defaults) | 12.875 | 4891 | 0.1350 | 6.65 |
| m1f (3× coarser steps) | 12.949 | 4891 | 0.1350 | 6.66 |
| m1h (800 points) | 12.946 | 4891 | 0.1348 | 6.66 |
| m1c (Coulomb) | 12.556 | 4880 | 0.1338 | 6.94 |
| m1g (grey atmosphere) | – | 5080 | 0.1316 | – |
| SSE R_GB fit | – | 4899 | – | – |

* P.3 (mesh): 400 against 800 points: M_c to 2×10⁻⁴ M☉, T_eff identical. P.4 (time steps): default
  against 3× coarser steps: M_c and T_eff identical, age 0.6% (from the main sequence); at log L = 0.3
  the coarsest run (m1x) has M_c 0.0608 against 0.0587 (default), 3.6%.
* P.7 (atmosphere): the Krishna Swamy T(τ) agrees with the SSE giant branch to 8 K at log L = 0.4; the
  integrated grey atmosphere is 181 K hotter there, 119 K and 105 K at log L = 0.5 and 0.6 (SSE 4885,
  4868 K). Decision: keep Krishna Swamy for giants (option (b), tabulated model-atmosphere boundary
  conditions, not needed at this accuracy on the lower branch).
* P.2 (Coulomb): main sequence 3.1% shorter (9.76 against 10.08 Gyr), at log L = 0.4 M_c −0.9% and
  T_eff −11 K.
* P.11 (5 M☉): end of the main sequence at 83.98 Myr, 19% shorter than SSE (104.0 Myr; the SSE grid has
  overshoot, ours none), the size found in plan 7.9.

**Two more time-step stalls (P.4).** (1) 5 M☉ at X_c = 10⁻³: the whole uniform convective core crosses the
helium-core threshold at once and the core-mass limit rejected it at every step size; fixed (the limit
applies only while a core exists in both models), the run passed. (2) 15 M☉ at X_c = 10⁻³ still stalls with
the fix (step 1.3 → 0.6 yr, 12 Newton iterations). Not diagnosed: three resumed variants (as is, without
predictive mixing, with the c_P form of ε_grav) had not completed a step after an hour at ~5% of a core.
Suspects: instant mixing of a receding core with predictive mixing, or the energy form of ε_grav turning
each mixing jump into a heat term ∝ 1/Δt. (2026-12-24: the stall did not come back on another machine; the
runs with overshoot hit the second suspect at helium exhaustion, see `physics/05` and `07`.)

**Mixed modes (P.15).** On the m1f checkpoint at L = 2.79 L☉ (ν_max = 607 μHz, Δν = 37.4 μHz, asymptotic
ΔΠ₁ = 130 s) the full solver finds 11 dipole modes in ν_max ± 3Δν with 6 orders missing, and the
Eckart–Scuflaire–Osaki labels are ambiguous for the mixed modes (p₁ twice; Takata's labelling not done),
so no ΔΠ₁ can be read from the spectrum yet. The RGB/clump comparison needs later models.
