# Stage 9 measurements: physics after the ZAMS

Measured on the build machine (3 shared cores, load average ~17; times are CPU seconds where stated).
Plan: [`docs/execution-plan.md`](../execution-plan.md#stage-9-physics-after-the-zams).

## Reference values (plan P.13)

SSE fitting formulae (Hurley, Pols & Tout 2000) to the Pols et al. (1998) tracks, X = 0.70, Z = 0.02,
from the authors' Fortran routines (`tools/sse_reference/driver.f`, AMUSE `main`, 2026-12-12). MIST
could not be downloaded (mist.science refuses connections from the build machine).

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

## 1 M☉ with the red-giant physics and the post-main-sequence options (plans 5.V, P.10)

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

## Parallel runs, 2026-12-12/13 (plans 5.V, P.2–P.4, P.7, P.11, P.12, P.15)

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
each mixing jump into a heat term ∝ 1/Δt.

**Mixed modes (P.15).** On the m1f checkpoint at L = 2.79 L☉ (ν_max = 607 μHz, Δν = 37.4 μHz, asymptotic
ΔΠ₁ = 130 s) the full solver finds 11 dipole modes in ν_max ± 3Δν with 6 orders missing, and the
Eckart–Scuflaire–Osaki labels are ambiguous for the mixed modes (p₁ twice; Takata's labelling not done),
so no ΔΠ₁ can be read from the spectrum yet. The RGB/clump comparison needs later models.
