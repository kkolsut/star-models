# Post-main-sequence models: what does not match

See the [follow-up analysis, new measurements and fixes](post-ms-follow-up.md). This page preserves the original questions and baseline.

State of 2026-12-26, branch `post-ms-physics`, commit `2b9e386`. All numbers are from
[`post-ms-validation.md`](post-ms-validation.md) or the logs of the runs behind it. This page is self-contained, so
that it can be given to someone (or a language model) who cannot see the code.

## What is asked

You are an expert in 1D stellar evolution (MESA, Henyey codes, convective boundary mixing, AGB stars). Below are the
results of an independent code that disagree with published models. For each numbered problem please give:

1. the likely causes, ranked, with the size and sign of the effect each would have;
2. the cheapest test that would tell them apart, using the options listed under *Reproducing* where possible;
3. the change to make, as equations or pseudocode;
4. whether the reference itself could be the reason, or whether the difference is within the spread between codes.

Please say which statements come from a paper (with the reference) and which are your inference, and say so when you
are not sure. Do not suggest tuning a parameter only to hit the reference. If something you need is missing here, name it.

**Start with problem 1 (loops at Z = 0.008) and problem 2 (2 M☉).** They are the largest unexplained and the largest
numerical difference.

## The code

1D, hydrostatic Henyey solver in Rust, Newton on (r, P, T, L) with mass as the coordinate; structure first, then mixing and
burning for the step (operator splitting).

| Part | Choice |
|---|---|
| Composition | X = 0.70, Z = 0.02 unless stated, GN93 mixture |
| EOS | Fermi–Dirac electrons (tabulated integrals), H/He ionisation with pressure ionisation (Pols et al. 1995), H₂, radiation, Coulomb corrections of the ions |
| Opacity | OPAL GN93 type 1; Ferguson et al. (2005) at low T; OPAL type 2 (C/O-rich) only where X < 0.01; Potekhin conduction. No C-rich low-temperature opacities |
| Nuclear network | pp with ³He, CNO out of equilibrium, 3α, ¹²C(α,γ) CF88, ¹⁴N → ²²Ne, ¹⁶O(α,γ). Chugunov–DeWitt screening, thermal neutrinos. No carbon burning |
| Convection | MLT, α = 2.02 (calibrated to the Sun), Schwarzschild criterion |
| Atmosphere | integrated Krishna Swamy T(τ), matched at τ = 3.1 |
| Core overshoot, runs marked "ov" | step: r_ov = r_cc + 0.2 min(H_P, r_cc), fully mixed, on in core H and core He burning. ∇ in the overshoot region is not changed |
| Mixing | instant in convective zones; an implicit diffusion step is used instead when settling or any exponential overshoot is on |
| Mass loss | none below 15 M☉ up to the first pulse; Blöcker-type AGB wind in the pulse runs |
| Rotation | none |
| Mesh | 400 base points, refined to about 700–1300; energy equation staggered; energy form of ε_grav |

*Edge of the helium-burning core.* Predictive mixing after Paxton et al. (2018): the next point outward is mixed in on
trial and kept if ∇_rad > ∇_ad there with the mixed composition. The extension stops where it would push
∇_rad/∇_ad − 1 below 0.005 anywhere in the core (which would split it), or where it would bring in more helium than the core burns
in the step. The second rule is imposed on overshoot and merging zones too, as partial mixing:

```text
f   = min(1, ΔY_burnt / (<Y>_core+extension − Y_core))
X_i → X_i + f (<X_i> − X_i)      for core and extension
```

So Y_c never rises and breathing pulses are suppressed by choice. Below Y_c = 0.1 the growth of the convective core itself is
limited in the same way. This partial mixing does **not** act with the diffusion step.

*Exponential overshoot* (Herwig 2000), at each boundary separately: D(z) = D₀ exp(−2z / (f H_P)), D₀ and H_P taken
f₀ H_P = 0.005 H_P inside the boundary, z counted from that point, cut off below D = 10⁻² cm² s⁻¹.

### References compared with

* **MIST v1.2**, non-rotating, tracks at Z = 0.0143 and 0.0254 interpolated in log Z to 0.02. Exponential core overshoot
  f = 0.016, below the envelope 0.0174, settling, mass loss, α = 1.82 with model atmospheres. Its ¹²C(α,γ) rate is 1.3–1.5 times CF88 at
  1.2–2.0 × 10⁸ K.
* **SSE**: fits of Hurley, Pols & Tout (2000), Z = 0.02.
* **NuGrid**: Pignatari et al. (2016, arXiv:1307.6961), Table 1, Z = 0.02.

### What does match, as constraints on any explanation

* 1 M☉ and 1.5 M☉ helium core at the tip of the giant branch within 0.003 M☉ of MIST, log L within 0.03.
* Main-sequence lifetimes of 2.5–15 M☉ ov within 1.3% of MIST.
* 5–8 M☉ at Z = 0.02: bluest log T_eff of the loop within 0.02 of MIST; 6 M☉ at Z = 0.0143 also (3.867, MIST 3.883).
* 400, 800 and 1600 points give the same giant branch and tip (10⁻⁴ M☉, 1 K), and the first pulse of 3 M☉ to
  0.003 M☉. The problems below are therefore probably not mesh errors, except where noted. Loops were **not** tested for convergence.

## 1. No blue loops at Z = 0.008

X = 0.74, Z = 0.008, ov, 6–8 M☉. Loops should get bluer with lower Z; ours do from 0.02 to 0.0143, then vanish.
Largest log T_eff in core helium burning (Y_c < 0.9):

| | Z = 0.0254 MIST | Z = 0.02 ours | Z = 0.0143 MIST | Z = 0.0143 ours | Z = 0.008 ours |
|---|---|---|---|---|---|
| 6 M☉ | 3.747 | 3.821 | 3.883 | 3.867 | **3.655** |
| 7 M☉ | 3.846 | 3.888 | 3.946 | not run | **3.641** |
| 8 M☉ | 3.909 | 3.931 | 3.995 | not run | **3.630** |

We have no reference track at Z = 0.008 itself; the expectation is extrapolated from the trend and from the existence of LMC Cepheids.

6 M☉ along core helium burning, log T_eff / log L / helium core [M☉] / L_He/L (the last not at ignition):

| Y_c | Z = 0.02, X = 0.70 | Z = 0.0143, X = 0.7154 | Z = 0.008, X = 0.74 |
|---|---|---|---|
| ignition | 3.605 / 3.588 / 0.907 | 3.613 / 3.594 / 0.907 | 3.627 / 3.597 / 0.910 |
| 0.8 | 3.623 / 3.413 / 1.237 / 0.25 | 3.624 / 3.500 / 1.252 / 0.22 | 3.632 / 3.568 / 1.259 / 0.19 |
| 0.6 | 3.642 / 3.316 / 1.306 / 0.43 | 3.639 / 3.383 / 1.335 / 0.40 | 3.641 / 3.494 / 1.364 / 0.34 |
| 0.5 | 3.668 / 3.420 / 1.328 / 0.37 | 3.646 / 3.383 / 1.361 / 0.45 | 3.645 / 3.477 / 1.393 / 0.41 |
| 0.4 | 3.821 / 3.519 / 1.364 / 0.33 | 3.673 / 3.478 / 1.383 / 0.40 | 3.648 / 3.473 / 1.423 / 0.46 |
| 0.3 | 3.788 / 3.516 / 1.386 / 0.38 | 3.829 / 3.563 / 1.415 / 0.37 | 3.652 / 3.482 / 1.445 / 0.51 |
| 0.2 | 3.755 / 3.513 / 1.404 / 0.42 | 3.859 / 3.585 / 1.448 / 0.40 | 3.655 / 3.495 / 1.466 / 0.55 |
| 0.1 | 3.665 / 3.464 / 1.426 / 0.54 | 3.774 / 3.567 / 1.470 / 0.47 | 3.650 / 3.494 / 1.485 / 0.61 |

The departure to the blue comes later as Z falls (Y_c about 0.5, 0.4, never), whereas in MIST the 6 M☉ track is in the strip from
Y_c = 0.57 at Z = 0.0254 and 0.48 at Z = 0.0143. L falls less from ignition at lower Z.

Not yet tried: overshoot below the envelope (MIST has it, these runs do not), other α_ov, no predictive mixing, a finer mesh, MIST's
¹²C(α,γ) rate, Z between 0.008 and 0.0143. The hydrogen profile above the core (depth of the first dredge-up against the
shell) was not compared with a reference.

*Questions.* Is the missing envelope overshoot enough to explain it? Can the full mixing by step overshoot, or
the treatment of the helium core, remove the loop only at low Z? Which profile quantity should be compared first?

## 2. Core helium burning at 2 M☉

| | ours, no overshoot | ours, ov | MIST | SSE |
|---|---|---|---|---|
| Main-sequence lifetime [Myr] | 929 | 1183 | 1156 | 1164 |
| Helium core at ignition [M☉] | 0.457 | 0.3235 | 0.3915 | 0.3185 |
| log L at ignition | 3.326 | 2.335 | 2.872 | 2.388 |
| Ignition | full flash | quiet | between | quiet |
| log L, minimum in core He burning | 1.743 | 1.489 (−19% against MIST) | 1.581 | 1.602 |
| Helium-burning lifetime [Myr] | 104.3 | 299.6 (+58%) | 190.1 | 292.9 |
| Helium core at Y_c = 10⁻³ [M☉] | 0.507 | 0.452 | 0.473 | – |

At 2.5 M☉ ov ignition is at 0.355 M☉ (MIST 0.350), log L 1.717 (1.689) and the lifetime 165 Myr (186). The limit between
degenerate and quiet ignition is at 1.995 M☉ in SSE. The working explanation is that 2 M☉ sits on this limit and that our limit is
slightly below MIST's, but it has not been measured: no masses between 1.5 and 2 or between 2 and 2.5 M☉ were run.

*Questions.* Is a comparison at fixed mass meaningful here, or should M_HeF and the quantities at M/M_HeF be compared? Which
α_ov corresponds to MIST's f = 0.016 at this mass, given the limit min(H_P, r_cc)? SSE and ours agree on
core mass and lifetime but not on L (−23%): what does that point to?

## 3. Third dredge-up late and weak

| | 2 M☉ | 3 M☉ | 5 M☉ |
|---|---|---|---|
| Core at the first pulse [M☉], ours / NuGrid / MIST | 0.497 / 0.510 / 0.500 | 0.608 / 0.596 / 0.584 | 0.904 / 0.865 / 0.880 |
| Pulses with dredge-up, ours / NuGrid | 0 of 15 / 13 of 24 | from the 6th / 20 of 23 | 0 of 6 / 24 of 25 |

The 5 M☉ run has no overshoot at the pulses, so its zero is expected; the first nine pulses of 2 M☉ also had none, the other six had
0.126 and 0.008.

3 M☉, by overshoot f below the envelope / below the convective zone of the pulse:

| f | Pulses run | Result |
|---|---|---|
| 0 / 0 | 7 | none |
| 0.016 / 0 | 6 | none |
| 0.016 / 0.008 | 10 | from pulse 6; λ = 0.08, 0.09, 0.26, 0.17, 0.24 at pulses 6–10; surface C/O 0.32 → 0.40 |
| 0.126 / 0.008 (NuGrid's) | 6 | λ = 0.08, 0.14 at pulses 5, 6 |

Peak L_He grows from 10⁶ to 2 × 10⁷ L☉, the core from 0.608 to 0.641 M☉. The C-rich molecular opacities are missing, but
C/O stays below 1.

*Questions.* With NuGrid's own values of f the start is still later: is the f₀ convention, the time step or mesh at the dredge-up, the
Schwarzschild boundary at the hydrogen discontinuity, or the heavier core the first suspect? What resolution (in mass and time) does
dredge-up need? What published λ(M_c) should be the target at Z = 0.02?

## 4. Interpulse period at 5 M☉

Ours 2.6–3.2 × 10³ yr, NuGrid mean 5.7 × 10³ yr. At 2 and 3 M☉ they agree better (0.9–1.5 × 10⁵ against 1.17 × 10⁵;
3.9–5.3 × 10⁴ against 5.8 × 10⁴). Our core is 0.04 M☉ heavier than NuGrid's and 0.024 M☉ heavier than MIST's. The classical
core mass–interpulse relation (log t ≈ 3.05 − 4.5 (M_c − 1), quoted from memory, to be checked) gives 3.0 × 10³ yr at 0.904 M☉ and 4.5 × 10³ yr
at 0.865 M☉, so the core mass would explain most of it. We compare six early pulses with a mean over 25.

*Questions.* Is anything left once core mass and dredge-up (none here, strong there) are allowed for? Why is our core heavier: too little second
dredge-up, or a larger core at the end of helium burning (1.131, MIST 1.094 M☉)?

## 5. Final central carbon only good to ±0.03

3 M☉ ov, X(¹²C) at Y_c = 10⁻³: 0.414, 0.431, 0.410 with 400, 800, 1600 points, 0.454 with the mesh limits halved, 0.390 with half time steps. The
runs agree to 0.008 down to Y_c = 0.05 and part in the last per cent of helium, when any helium mixed in turns carbon into oxygen.

*Question.* Is there a better-posed treatment of the core edge at the end of helium burning than the ingestion limit above (which depends on the
step), for example interpolating the boundary, or maximal overshoot (Constantino et al. 2015)?

## 6. Solver stops with the diffusion step in core helium burning

1 M☉ with settling and f = 0.0174 below the envelope stops at Y_c = 0.72 ("no convergence after 40 Newton iterations"), at any time
step tried from 3 × 10⁵ to 400 yr. The same model continues to the end with instant mixing. Exponential overshoot is affected too. In this mode the
core extension gets the mean D of the core, and the helium-ingestion limit does not act. Mixing and structure are not solved together.

*Questions.* Does the failure point to the structure following a composition step that a shorter Δt does not make smaller (D so large that mixing
is instant at any Δt)? How should the ingestion limit be written for a diffusion equation?

## 7. Giant branch hotter than MIST

T_eff at 1 M☉, log L = 1.5, 2.0, 2.5: ours 4503, 4210, 3871 K; MIST 4379, 4046, 3670 K; SSE 4538, 4240, 3887 K. We
are within 35 K of SSE and 124–200 K hotter than MIST, more so at higher L. At 2 M☉ (no overshoot): +52 to +154 K.

*Question.* MIST uses a different α, atmosphere and solar mixture. How much does each contribute, and is this difference worth pursuing?

## 8. Smaller differences

| | Ours | Reference | Note |
|---|---|---|---|
| 1 M☉, surface C/N after the first dredge-up | 1.84 (from 3.26) | MIST 1.36 (from 3.39) | without settling or envelope overshoot; 1.06 against 0.87 at 1.5 M☉ |
| 15 M☉ with wind, log T_eff in core He burning | 4.15 (blue loop) | MIST 3.56 (stays red) | MIST track at Z = 0.0143; wind schemes differ |
| 15 M☉, minimum log L in core He burning | 4.39 | 4.64 | same run |
| Helium-burning lifetimes, 1, 3, 5, 6–8 M☉ | −10, −9, −10, −10% | MIST | same sign everywhere; MIST's ¹²C(α,γ) rate recovers about half at 1 M☉, a quarter at 5 M☉ |
| Helium core at ignition, 7 and 8 M☉ | 1.115, 1.340 M☉ | 1.065, 1.276 M☉ | +5%; core at the end of He burning +4% |
| Early AGB of 2–3 M☉ | L_He swings from a few to 10³ L☉ every 3 × 10⁴ yr | – | at 400 and 600 points, not at 800–1600; no effect on the core mass |
| 60 M☉ with MLT++ | alternates between two envelope structures | – | option, off by default |

*Question.* Do the short lifetimes and the heavy cores of the intermediate masses have one common cause (more overshoot than MIST, the
suppressed growth of the helium-burning core, the rate)?

## Reproducing

```sh
cargo build --release -p stellar-core --example post_ms_validation
B=target/release/examples/post_ms_validation     # <mass> <points> <stop> [options] out.csv

$B 6.0 400 he-end ov=0.2 z=0.008 x=0.74 m6z008.csv                    # problem 1
$B 2.0 400 he-end ov=0.2 m2.csv                                       # problem 2
$B 3.0 400 max ov=0.2 wind fenv=0.016 fpdcz=0.008 m3tp.csv            # problem 3, but see below
$B 1.0 400 he-end settling fenv=0.0174 m1s.csv                        # problem 6
```

The pulse runs of problem 3 were made from a checkpoint (`ckpt=<file.json>`) at the first pulse, computed **without** `fenv` and `fpdcz`. With
these options from the ZAMS on, the diffusion step is used throughout and problem 6 can stop the run.

Options: `x= z=` composition; `ov=` step overshoot; `fenv= fpdcz=` exponential overshoot below the envelope and below pulse convection;
`fca=` factor on ¹²C(α,γ); `settling`; `nopred` no predictive mixing; `wind`, `vw` winds; `grey` atmosphere; `dx= dlog= dxs=` time-step limits;
`mdl= mdt= mdy= mdrho=` mesh limits; `keep=<dir>` stores a checkpoint at every phase. Stops: `tip`, `he-end`, `tp` (first pulse), `c-ign`, `max`.
A 6 M☉ run to the end of core helium burning takes about 20 minutes, 1 M☉ to the tip 22 minutes.

Code: `crates/stellar-core/src/structure/evolve.rs` (`core_overshoot`, `predictive_core_end`, `helium_ingestion_limit`, `mixed_runs`),
`structure/mixing.rs` (`coefficients`, `diffuse`).
