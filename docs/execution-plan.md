# Execution plan for the physics upgrades

The plan to work from. It turns every "Planned" block of [`physics/`](physics/README.md) into an
ordered task with files, tests and a ticket. Written 2026-11-11 against `main` at `53e86ec`.

* Equations: [`physics/`](physics/README.md). Page numbers below (p. 1 … p. 12) refer to it.
* Reasons and sizes of the effects: [`physics-review.md`](physics-review.md) (IDs B1 … F11).
* Earlier, longer plan with the history of decisions: [`implementation-plan.md`](implementation-plan.md).
  Task numbers are the same there and in `physics/` ("plan 1.6"); tasks that are new here are
  marked *new*.
* Tickets: Vikunja project "Star Models", one sub-project per stage. A ticket title starts with the
  task number in brackets, for example `[1.6]`.

Effort: **S** under a day, **M** a few days, **L** a week or more.

## Where the code stands

* `quick-wins` and the physics documents are merged; nothing of the planned physics is coded.
* `tests/regression.rs` pins 0.5, 1, 3 and 10 M☉ ZAMS models, the Sun at 4.57 Gyr and the 3 M☉
  main-sequence lifetime to 10⁻⁴.
* Baseline, 1 M☉ ZAMS: 0.4207 L☉, 1.1133 R☉, 4406 K, envelope base at 0.968 R.
* Two places where `physics/` is ahead of the code and must be corrected by the tasks named:
  * p. 9 says the pulsation solver reports ω/ω_ac. It does not. Task 1.3.
  * the README branch note still describes `main` at `3d48f6e` with `quick-wins` unmerged.
    Task 0.1.

## Stages

| Stage | Content | Tasks | Changes default results | Effort | Needs |
|---|---|---|---|---|---|
| 0 | Baseline, text fixes, source checks | 0.1–0.3 | no | S | – |
| 1 | Small corrections and consistency checks | 1.1–1.11 | slightly | M | 0 |
| 2 | Convective boundaries, seismic diagnostics | 2.1, 2.2 | no (overshoot off) | M | 1 |
| 3 | Mass loss, rotating-star display | 4.1–4.3, 5.1 | no (wind off) | M | 1 |
| 4 | Cool-star block: atmosphere, EOS, opacity, calibration | 3.1–3.3, 6.1–6.5, 7.1–7.4, 7.7–7.9 | yes, strongly | L | 1 |
| 5 | Red-giant physics | 5.R, 7.5, 9.6, 9.7, 9.5 | slightly on the main sequence (9.7, 5.R); past it | L | 4 |
| 6 | Rotation in the structure, mixing by diffusion | 5.2, 8.1–8.6 | no (off by default) | L | 4; 2.1 |
| 7 | New modes and phases | 9.1–9.4, 9.8 | no | L | 2.2, 4 |
| 8 | Light curves, observations, model grids | O.1–O.5 | no | L | – (parallel; radial modes exist) |
| 9 | Physics after the ZAMS: speed, network, flash, helium burning, AGB, validation | 6.6, 5.V, P.1–P.18 | no (off until P.18) | L | 4–7 |
| V | Verification with identical physics | V.1–V.3 | no | M | – (parallel) |

Order: 0 → 1 → {2, 3} → 4 → 5 → 6 → 7 → 9. Stages 2 and 3 are independent of each other. Stage 8 builds on the
existing radial modes and evolution runs and can go in parallel with stage 7. V.2 should
be finished before stage 4, so that later changes are not confused with mesh effects.

Inside stage 4 the order is 3.x → 6.x → 7.x. The three pieces each change the envelope and none
can be validated alone: no task before 7.7 has an acceptance range on solar L, R or the depth of
the convection zone.

## Rules for every task

1. **Physics lives in `stellar-core`**, behind the traits `Eos`, `Opacity`, `Nuclear`
   (`physics/mod.rs`). No file or thread access in the core (web build): tables are embedded with
   `include_bytes!`.
2. **New inputs are optional and default to the present behaviour.** A new `StarParams` field
   needs: `#[serde(default)]`, `validate`, `interpolate` (`structure/model.rs`); a CLI flag
   (`stellar-cli/src/main.rs`); a control in `stellar-app/src/app.rs`, `ZamsKey` in `worker.rs` if
   the ZAMS line depends on it, a row in `views/compare.rs`; the parameter tables in
   `views/about.rs` and `docs/about/03-parameters.md`.
3. **The Jacobian is built by finite differences with h = 10⁻⁶.** Any iteration inside the physics
   converges to about 10⁻¹²; any interpolation has continuous first derivatives; no adaptive step
   control inside a function the solver differentiates.
4. **Documentation moves with the code.** Move the block from "Planned" to "Implemented" in
   `physics/`; edit `views/about.rs` and the matching `docs/about/` page; change
   `stellar-app/equations/equations.json` and run `npm run render` in `tools/equations`.
5. **Every change of default results** updates `tests/regression.rs` in the same commit, with the
   reason in the commit message, and the quoted numbers (list in 1.9).
6. **Source gate.** Nothing marked **[check source]** in `physics/` is coded before it is compared
   with its source. Record the equation or page number in `physics/` and in the code comment,
   remove the marker. If the source disagrees, fix `physics/` first. Task 0.3 lists the slices.
7. **New physics is off by default** until the joint assessment 7.7 decides the defaults.
8. **Before merging:** `cargo fmt --all --check`,
   `cargo clippy --workspace --all-targets -- -D warnings`, `cargo test --workspace`.

## Stage 0: start

### 0.1 Baseline and stale statements (S)

* Add 5 and 20 M☉ ZAMS models and the 5 M☉ main-sequence lifetime to `tests/regression.rs`.
* Re-run every **[measured]** number of `physics/` on the current `main`; correct any that moved.
* Replace the branch note in `physics/README.md`.
* Done when `cargo test --workspace` passes on otherwise unchanged code.

### 0.2 About text: findings B1–B6 (S)

* Files: `views/about.rs`, `docs/about/04, 06, 07, 08, 10, 12, 13, 15, 18`, `equations.json`
  (`nuc_pp`, `nuc_psi`), `physics/nuclear.rs` (module comment, the name `psi_pp`).
* Rename ψ to g₁₁ and state ψ = 1; cite Kippenhahn & Weigert (1990) for the rates; limit "no
  burning history" to ZAMS models; say Schwarzschild is used throughout; reword the solar period;
  document the 40-iteration limit, the burning-limit floor and Q_H used for CNO; qualify "exactly
  1" for the virial check; opacity as the leading suspect only for 0.42 L☉.
* Done when the equations are re-rendered, `cargo test -p stellar-app` passes, no result changes.

### 0.3 Source verification gate (standing)

Worked in slices; the slice for a task is done before that task starts (rule 6).

| For task | To verify | Status (2026-11-12) |
|---|---|---|
| 1.4 | bounded scale height | done: formula is Paxton et al. 2011 §5.1, not in Eggleton (1971) |
| 1.6 | Kippenhahn–Weigert(–Weiss) pp and CNO fits; Solar Fusion III thermal rates and S factors; attribution of the old C_α | done: implemented KW1990 fits agree with Harris et al. 1983 / Fowler et al. 1975; SF III agrees. Decided: KWW 2012 fits not adopted, rates built from SF III; Clayton attribution dropped. Rough estimate: implemented CNO rate about 2× too high |
| 1.7 | Y_p, ΔY/ΔZ | done: corrected to MIST 0.249 / 1.5 |
| 3.3 | Krishna Swamy coefficients in the original; its optical-depth scale (τ₅₀₀₀ or Rosseland) | done: eq. 33 agrees; Rosseland depth |
| 4.1 | de Jager et al. and Reimers fits; metallicity exponent | done: de Jager agrees; exponent corrected to (Z/0.019)^0.69. Decided: η default 0.477 (McDonald & Zijlstra 2015) |
| 5.1 | gravity-darkening exponents | done: 0.25 von Zeipel, 0.08 Lucy (1967) |
| 6.3, 6.4 | ionisation energies and weights; Pols et al. (1995) potential and constants in the original | done: agree (NIST; Pols eqs. 14–18, 26–29) |
| 6.5 | Paczyński formulas, including the energy expression | done: K₁, K₂ corrected to the published m_H values |
| 7.1–7.5 | table formats, mixture, type 2 (C/O) tables, conduction fit | done: OPAL and Ferguson formats, type 2 agree; mixture corrected to GN93. Decided: OP dropped; conduction from Potekhin's table (Cassisi et al. 2007, 2021). Table licences unclear (7.1) |
| 9.6, 9.7 | Itoh et al. fits; Chugunov & DeWitt coefficients; the unpublished electron-response extension; the triple-α product form | done: Itoh reference, units, ranges; C&D t_ij agree. Decided: Potekhin & Chabrier 2012 form replaces the electron-response extension; triple-α product form kept (as in MESA) |
| 9.5 | ¹²C(α,γ)¹⁶O rate and energies | done: Q values agree (AME2020). Decided: CF88 as reproduced (ORNL and MESA agree), with a multiplier |
| 8.2, 8.5 | overshoot f₀; Thoul et al. diffusion velocities | done: f₀ = 0.005 withdrawn; Thoul agrees; solar size of settling checked (Vinyoles et al. 2017) |
| 9.1 | Cowling equations as printed in Unno et al. | done: agree with Christensen-Dalsgaard (2014), adopted as the reference (Unno not obtained) |
| all | journal volume and page numbers in p. 12 | done |

Details and source locations: the table "Source comparisons recorded" in
[`physics/12-constants-and-references.md`](physics/12-constants-and-references.md).

## Stage 1: small corrections and consistency checks

| Task | ID | Page | Change | Files | Test | Effort |
|---|---|---|---|---|---|---|
| 1.1 | C7 | 7 | Average the burning rate over a mixed zone, then burn and clip; same for helium | `structure/evolve.rs` (`advance_composition`, `hydrogen_rates`, `convective_runs`) | fuel accounting for 3 M☉ to the end of the main sequence within 0.5% | S |
| 1.2 | C8 | 7 | Helium time-step limit where ε₃α > 0 | `evolve.rs` (`burn_limit_s`) | a model with ε₃α > 0 gets a finite limit | S |
| 1.3 | C10 | 9 | Geometric means in the pulsation solver; report ω/ω_ac and flag above 0.5; verification of the mode | `pulsation.rs` (`Lawe::interval`), `RadialMode`, results panel | uniform-sphere test passes; solar period changes less between 800 and 1600 points; first overtones have the right node counts; polytrope periods (n = 1.5, 3) | S–M |
| 1.4 | C9 | 5 | Bounded scale height in the mixing length | `physics/convection.rs` (`mlt`) | unit test at g → 0; ZAMS L, R unchanged to 10⁻⁴ | S |
| 1.5 | D12 | 4 | Separate Q_pp and Q_CNO | `evolve.rs` | fuel accounting with per-channel energies | S |
| 1.10 | – | 7 | Total-energy check: ∫L dt, ∫∫ε_nuc dm dt, Δ(E_int + E_grav); rename the old check "fuel accounting" | `evolve.rs`, `structure/model.rs` (`Globals`), `output.rs`, results panel, CLI | residual below 1% for 1 and 5 M☉ on the main sequence; on halving the time step it converges to a limit, reported separately from the part that shrinks | S–M |
| 1.6 | D11 | 4 | pp branching (φ, ψ) with Q_pp^eff = Q_pp,I ψ/φ; pp and ¹⁴N(p,γ) rates from Solar Fusion III (tabulated quadrature) | `physics/nuclear.rs`, `physics/mod.rs` (`NuclearRates`), `evolve.rs` | φ → 1 at low T, φ ≤ 2; stable form for large α; fuel accounting closes; pp II share at the solar centre reported | S–M |
| 1.7 | F5 | 10 | Optional "helium follows metallicity" mode | `app.rs`, CLI flag | UI check; no core change | S |
| 1.8 | E2 | 10 | Gravitational redshift output; relativity under "Not modelled" | `structure/model.rs` (`Globals`), `output.rs`, results panel, CLI | 1 M☉ at 1 R☉ gives 636 m/s | S |
| 1.11 *new* | – | 4 | Screening diagnostic: largest exponent of a model and of a run; warn above 0.3 and at the cap | `physics/nuclear.rs`, `Globals`, results panel | exponent at the solar centre reported; a dense test state triggers each warning | S |
| 1.9 | – | all | Re-measure quoted numbers, re-pin the baseline | `docs/about/12, 13, 15`, `views/about.rs`, `physics/`, `tests/regression.rs` | – | S |

Order: 1.1, 1.2, 1.5 → 1.10 → 1.4, 1.3, 1.8, 1.11, 1.7 → 1.6 → 1.9.

*Status (2026-11-12, branch `agent/small-corrections`).* Done: 1.1–1.11. For 1.6 the S′(0), S″(0)
of Solar Fusion III Table I were checked against the source on 2026-11-12 (recorded in `physics/04`
and `12`); the pp and ¹⁴N(p,γ) rates and α are built from them by quadrature of eq. 3, tabulated
with C¹ interpolation, so no hybrid remains (¹⁴N(p,γ): Table I gives S(0) only). The measured
changes of default results are in `physics/04`, `07`, `11` and in the commit messages.

* **1.10 comes early on purpose.** Every later stage is judged with it. Conventions as on p. 7: u
  is thermal only, ε_nuc already excludes reaction neutrinos, ε_ν is thermal neutrinos only (zero
  for now). Its converged residual measures the neglected composition term of ε_grav (D17), for
  which no equation is planned.
* **1.6:** α is computed from its definition with consistently defined ⟨σv⟩; the leading-order
  C_α ≃ 1.49×10¹⁷ is a check value only. `Nuclear` must return φ or the hydrogen-consumption rate,
  not only ε_pp. Keeping the 1990 fit for the baseline with a modern α is allowed if it is called
  a hybrid and the 8% difference is stated.
* **1.5, 1.6 and 1.1 change default results** (a few % in CNO lifetimes, slightly lower T_c).
  The ¹⁴N(p,γ) rate from Solar Fusion III is roughly half the implemented one (0.3 estimate), so
  for CNO-burning stars 1.6 is expected to change T_c and lifetimes more than that; measure it.
* **1.9 list:** 0.42 L☉, 1.11 R☉, 4400 K, 0.97 R, 17 Gyr, 1.43 Gyr (1.8 M☉), 76 Myr (5 M☉),
  0.99 h, fuel ratio 0.995, the step counts quoted in About §12.

## Stage 2: convective boundaries and seismic diagnostics

### 2.1 Step overshoot of convective cores, D16 (S–M), p. 5

* Needs 1.1, 1.4.
* Input `alpha_ov` in `StarParams`, default 0, range 0–0.5 (rule 2).
* In `evolve.rs`, extend a convective run that starts at the centre to
  r_ov = r_cc + α_ov·min(H_P(r_cc), r_cc) before averaging rates and composition. Mixing only;
  the gradient stays radiative.
* Output: mixed-core mass next to the convective-core mass.
* Tests: `alpha_ov = 0` reproduces the baseline; main-sequence lifetime of 3 and 5 M☉ grows
  monotonically with α_ov; 1.1 M☉ without a convective core is unaffected; both energy checks
  close.

### 2.2 Buoyancy and Lamb frequencies, asymptotic spacings, E4 stage 1 (S–M), p. 9

* `Profile` gets `cs`, `n2`; `Globals` gets Δν_asym and one ΔΠ₁ per connected radiative region.
* N² from the production formula with φ∇_μ (exact for the present EOS); from 6.2 on with the
  general term B of p. 5. The definition g(Γ₁⁻¹ dlnP/dr − dlnρ/dr) is the cross-check only.
* Disconnected N² > 0 regions are not summed; values are labelled candidate cavities and
  asymptotic estimates.
* App: propagation diagram (N, S₁, S₂) as a profile panel; the spacings next to the scaling
  values. Columns in `output.rs`.
* Tests: in ZAMS models N² < 0 where `convective` is set, with a tolerance around zero in nearly
  adiabatic layers; in evolved models the formula agrees with the definition away from
  composition jumps, and Schwarzschild and Ledoux instability are reported separately; Δν_asym of
  the ZAMS Sun within 10% of the scaling value.

## Stage 3: mass loss and rotating-star display

### 4.1 Current mass and wind rates (S), p. 7

* `StarModel` carries a current mass distinct from `params.mass`; `solve_structure`,
  `pulsation::fundamental_mode`, `build_model` and the exports use it. No behaviour change.
* New `physics/mass_loss.rs`: de Jager et al. (hot), Reimers (cool, parameter η), switch near
  8000 K, factor (Z/0.019)^0.69 (Vink et al. 2001, eqs. 21–22). Unit tests against the table in
  `physics-review.md` §5.

### 4.2 Evolution with a wind (M), p. 7

* Needs 4.1, 1.10.
* In `Evolution::step`: M ← M + Ṁ Δt; m_k = q_k M; interpolate composition **and** the previous
  model's ln T, ln P at fixed m onto the new mesh (helper in `structure/mesh.rs`, next to
  `remap`). Comparing at fixed q is not an acceptable first version: the missing term is a rate.
* New limit |ΔM|/M ≤ 10⁻³ per step.
* Tests: wind off reproduces the baseline; M(t) equals the integrated rate to rounding; a
  constant-rate run converges on halving the step; fuel accounting with the X_s|Ṁ| term closes to
  1% for 60 M☉; 60 M☉ ends the main sequence 5–15% lighter; 5 M☉ loses less than 0.1%.
* Expect trouble in the outermost layers, where advection nearly cancels the time derivative.

### 4.3 Wind: inputs, outputs, energy check (S)

* Wind on/off and an efficiency factor in `EvolutionOptions`, app and CLI; M and Ṁ in the track
  CSV, history panels and timeline.
* Total-energy check extended by the energy carried off by the wind; closes to 1% for 60 M☉.

### 5.1 Rotation, display only: Roche shape and gravity darkening, E3 stage 1 (S–M), p. 8

* A pure function in `stellar-core` (testable): x(θ) for ω = Ω/Ω_crit in 0–0.95, g_eff(θ),
  T_eff(θ) ∝ g_eff^β with β = 0.25 (radiative envelope, von Zeipel) or about 0.08 (convective,
  Lucy 1967), normalised by L. Used by `views/model3d.rs` for the mesh and its colour.
* Label: "shape only, interior not recomputed".
* Tests: ω = 0 gives a sphere; ω = 1 gives R_eq/R_pole = 1.5; ∮σT_eff⁴ dA = L.

*Status (2026-11-16, branch `agent/mass-loss`).* Done: 4.1–4.3, 5.1, wind off by default, no
change of default results (regression tests unchanged). Measured numbers are in `physics/07` and
`08`. Departures from the plan, also noted on the tickets:

* 5 M☉ loses 0.102% on the main sequence, not < 0.1%: the plan's figure used the ZAMS rate; the
  test bound is 0.15%.
* The current mass is `Globals::mass` (it already existed and was serialised); `params.mass` is the
  initial mass. `solve_structure` takes the current mass as an argument.
* The 8000 K switch is a step; the efficiency factor multiplies both rates; `Wind::Constant` was
  added for the convergence test.
* 5.1: $`R_{\mathrm{pole}}`$ is the model radius; $`\beta`$ "auto" means 0.08 for a convective
  envelope reaching below 0.99 R.
* The app (`stellar-app`) changes were not compiled when this was written (no egui in the build
  environment); `stellar-core` and `stellar-cli` were built and tested.

## Stage 4: cool-star block

*Status (2026-11-17, branch `agent/cool-start`).* V.2 was finished first (`physics/10`). Then
3.1–3.3, 6.1–6.5 and 7.1–7.4 are coded and selectable (`PhysicsOptions`: `--eos`, `--opacity`,
`--atmosphere`, app *Physics*), 7.5 (conduction) was brought forward with the tables, and the joint
assessment 7.7 is measured (`physics/11`). New defaults (7.7): the analytic physics stays the
default for cost; the full set is the preset "All upgrades". Departures from the plan, also noted
on the tickets:

* **7.1 decided:** tables embedded unchanged with attribution (`crates/stellar-core/data/README.md`);
  authors' permission is an open item. OPAL from the CITA mirror, Ferguson from the Internet
  Archive copy (LLNL and Wichita not reachable from the build environment); checksums match the
  mirror's lists.
* **3.1:** $`\tau_0 = 10^{-6}`$ and 100 steps, not $`10^{-4}`$ and 60 (the $`\tau_0`$ dependence at
  $`10^{-4}`$ was 2×10⁻⁴). **3.2:** the accepted first version (uncorrected interior, $`\tau_{\mathrm{fit}} = 3.1`$),
  with $`U_e`$ on both sides of the fitting point. **3.3:** the Krishna Swamy $`q(\tau)`$ is blended
  into the grey one over $`3.9 \le \log T_{\mathrm{eff}} \le 4.0`$ (hot stars stay grey without a
  switch); $`\Delta r`$ is computed, not set to 0.
* **6.2–6.5:** derivatives by differences of the explicit $`(\eta, T)`$ map, not of $`(P, T)`$ (one
  root search per call). Metal electrons: one pool ionising like hydrogen (stated). H₂ in the
  "full" EOS with rotational and vibrational partition functions (the plan's "same structure as
  ionisation" with ground-state weights only would be wrong by a factor ≈ 20 at 3000 K). The
  Fermi–Dirac EOS is ~10⁴ times slower than the ideal gas; not tabulated (open).
* **N²** uses the general term $`B`$ for every EOS (identical to $`\varphi\nabla_\mu`$ for the ideal gas).
* **Tests** that need many Fermi–Dirac models (0.1 M☉ sequence, degenerate helium core, full
  convection at low mass) are in `tests/cool_star.rs`, `#[ignore]`d for their cost.

### 3.1 Integrated grey atmosphere, D13 (M), p. 6

* `physics/atmosphere.rs`: integrate dP/dτ = g/κ(ρ(P,T), T) in ln τ with a fixed number of RK4
  steps (about 60) from τ₀ ≈ 10⁻⁴ to τ_fit; `TTau` enum with `Eddington`.
* Start: P(τ₀) = P(0) + gτ₀/κ₀ with P(0) = aT⁴(0)/3, **not** aT⁴(τ₀)/3; κ₀ by iteration to 10⁻¹².
* `structure/equations.rs` (`outer_bc`) and `structure/initial.rs` (`solve_photosphere`) use it.
* Tests: constant κ with q = 2/3 equals the present formula to 10⁻⁶; result independent of τ₀;
  boundary derivatives match finite differences; ZAMS sequence 0.4–20 M☉ converges; hot stars
  change by less than 0.1%.

### 3.2 Convection in the atmosphere: Hopf-corrected transport, thin elements (M), p. 6

* Needs 3.1.
* Integrate the pair (P, T) with ∇_rad,atm = A∇_rad, A = 1 + q′(τ). Where it exceeds ∇_ad solve
  η³ + (8U/9A)(η² + 2U_e η − W_A) = 0. `mlt` in `physics/convection.rs` gets A (default 1) and
  U_e. Changing W alone is wrong.
* U_e = 3acT³κ / [c_P(3 + τ_e²)] · √(8H_P/gδ), τ_e = κρℓ (the form that does not multiply a
  diverging U by a vanishing factor). U_e replaces U only in the two element-loss places.
* The same corrected gradient in the interior down to where |q′| is negligible (needs τ along the
  outer mesh points). Accepted first version, labelled approximate: uncorrected interior with
  τ_fit deep enough that |q′| < 10⁻³.
* Tests: A = 1 and τ_e → ∞ reproduce the present cubic; U_e → U for τ_e ≫ 1 and → Uτ_e²/3 for
  τ_e ≪ 1; ∇ continuous at the onset of convection and across the fitting point; a radiative
  atmosphere reproduces T(τ).

### 3.3 Non-grey T(τ) and surface conditions with a general q(τ), F3 (S–M), p. 6

* Needs 3.2 and the 0.3 slice (coefficients, optical-depth scale).
* `TTau::KrishnaSwamy`, selectable, default Eddington. State with it: a fit to the observed Sun
  (convection partly inside it), range 0.02 ≤ τ ≤ 10, extrapolated to τ = 0 for the start.
* T_eff is derived from L and R, not read from the last mesh point (`build_model` uses
  `pr.t[n - 1]` for `teff` and `nu_max_uhz`). The photosphere is located from the integrated
  T(τ). Photospheric radius and radius of the last mesh point stay distinct in the code even if
  Δr = 0 in the first version.
* Hot stars keep the grey Eddington atmosphere (range of the P_rad approximation, p. 6).
* No acceptance range on solar L or R; the change is reported.

### 6.1 EOS derivative layer and consistency test (S), p. 2

* `physics/eos.rs`: helper turning any ρ(P,T), h(P,T) into `EosState` by central differences in
  ln P, ln T. `EosState.beta` defined as 1 − P_rad/P.
* Reusable scan of an `Eos` over its (P,T) range: largest
  ℛ = ρ(∂h/∂P)_T − (1 − δ) against ε_abs + ε_rel|1 − δ|; c_V > 0; α > 0.
* Tests: the present EOS reproduces its analytic c_P, ∇_ad, Γ₁ to 10⁻⁶ and gives ℛ = 0 to
  round-off.

### 6.2 Fermi–Dirac electrons, D15b (M–L), p. 2

* Needs 6.1.
* New `physics/fermi_dirac.rs`: F₁/₂, F₃/₂, F₅/₂ by segmented Gauss quadrature with break points
  that move smoothly with η; 10⁻¹² on a stated (η, ϑ) domain against a high-precision reference;
  classical series below the lower η bound; errors outside the domain.
* New `Eos`: ideal ions + Fermi–Dirac electrons + radiation; bracketed root search in η to 10⁻¹³;
  P ≤ P_rad is an error, not a clamp. Add h, ħ, m_e, e to `constants.rs`.
* Selector: second `Physics` constructor, `--eos <ideal|degenerate>`, app selector; `ideal` stays
  the default.
* Local diagnostics of p. 11 in `Profile`: degeneracy, Coulomb coupling Γ_C, 1 − β.
* Composition derivatives (∂lnρ/∂X_i)_{P,T} for the buoyancy term B; 2.2 switches to B.
* Tests: ideal EOS recovered to 10⁻⁶ where y = n_eλ_e³/2 ≪ 1 and ϑ ≪ 1 (not at the solar centre:
  there compare with an independent reference and report the departure); limits ρ^{5/3} and
  ρ^{4/3}; ℛ to quadrature accuracy; ZAMS sequence converges down to 0.1 M☉; 1 M☉ past hydrogen
  exhaustion develops an isothermal, partly degenerate core.
* Measure the time per ZAMS model before and after; tabulate F_k on a C¹ grid only if needed.
* Until stage 5 is done: "as far as possible" runs stop when the core becomes degenerate, with a
  message.

### 6.3 Ionisation of H and He, D15a (L), p. 2

* Needs 6.2.
* Equilibrium from μ_j = μ_{j+1} + μ_e with the Fermi–Dirac η, solved together with η and n_e;
  ground-state weights; u_ion in h. Classical Saha is the test limit, not the implementation.
  Add eV to `constants.rs`.
* Everything reads `EosState.mu`; `Composition::mu` is no longer the molecular weight of the gas.
* Diagnostics: 1 − x_H, 1 − x_He2, x(1 − x) per stage in `Profile`.
* Tests: Saha limit; full ionisation at high T reproduces 6.2; ∇_ad minimum between 0.1 and 0.2
  near 10⁴ K at photospheric densities; neutral and ionised limits of μ; ℛ and stability across
  the ionisation zones.
* Not the default, and not complete, without 6.4: ideal equilibrium recombines in dense interiors.
* Risk: Newton convergence where Γ₁ → 4/3; the mesh may need more points in log P there.

### 6.4 Pressure ionisation: Pols-type free-energy term (M–L), p. 2

* Needs 6.3 and the 0.3 slice (original paper).
* F_PI with the four published constants; μ_e,PI, P_PI, u_PI all derived from it; ionisation
  energies shifted by μ_e,PI. No threshold switch.
* Part of the task: scan of the declared (P,T) domain for a unique stable branch. If it fails,
  restrict the domain and report; no branch switching or pressure floors. Fallback: an embedded
  free-energy table.
* Tests: dilute gas recovers 6.3; n = n₀ gives F_PI = P_PI = u_PI = 0; no recombination in a
  dense interior; equilibrium residuals, c_V > 0, α > 0 and ℛ over the domain.

### 6.5 Molecular hydrogen; Paczyński comparison model (M, optional pieces), p. 2

* H₂ (F2) as a further species with a dissociation equilibrium of the same structure. Decides
  full convection at 0.1–0.5 M☉.
* Paczyński interpolation as a second selectable `Eos`, comparison only: run the 6.1 scan on it
  and record ρ, ∇_ad, Γ₁ against 6.2 along a model in `physics/02`.
* Coulomb corrections are not planned.

### 7.1 Opacity data: source, licence, mixture (S, blocking), p. 3

* High-temperature set: OPAL (decided in 0.3; OP dropped). Low-temperature set: Ferguson et al.
  (2005). Conduction: Potekhin's table of Cassisi et al. (2007, 2021). Check that the files may be redistributed in the repository and the binary.
* Record the heavy-element mixture; the same mixture defines f_CNO in the rates and ⟨A⟩ in the
  EOS.
* If the data may not be embedded, a run-time "load tables" path is needed, which conflicts with
  rule 1 for the web build: decide before coding.

### 7.2 Table reader and C¹ interpolation, D14 (M), p. 3

* Needs 7.1.
* New `physics/opacity_table.rs` behind `Opacity`: embedded bytes; log κ in (log T, log R),
  R = ρ/T₆³, with continuous first derivatives; interpolation in X and Z.
* Tests: nodes reproduced exactly; derivatives continuous across cell edges and equal to finite
  differences.

### 7.3 Blending, edges, comparison at identical state (S–M), p. 3

* Needs 7.2.
* Blend the two temperature ranges over 3.75 ≤ log T ≤ 4.0; smooth fallback to the analytic
  formulas outside the tables; `AnalyticOpacity` stays selectable and the default.
* Table against analytic formula at identical (ρ, T, X, Z) along the present ZAMS solar model:
  record the ratio (`examples/opacity_map.rs`). No pass value. Record the resulting L of the ZAMS
  Sun.
* ZAMS sequence converges for the baseline masses with tables on.

### 7.4 Opacity for evolved compositions (M), p. 3

* Needs 7.2.
* Hydrogen-free tables; type 2 (excess C and O) tables once 9.5 exists. Until then clamp to the
  nearest composition and say so in the app; results after helium ignition stay qualitative.

### 7.7 Joint assessment of atmosphere, EOS and opacity (M), p. 11

* Needs 3.x, 6.1–6.4, 7.1–7.3, V.2.
* On the 1 M☉ ZAMS model, swap one ingredient at a time (opacity, EOS, atmosphere, rates) and all
  together. Table of L, R, T_eff, envelope base, T_c, ρ_c, central κ, ∇_ad in the ionisation
  zones, photospheric pressure.
* The table replaces the "suspected contributors" column of p. 11. Decide the new defaults from
  it (rule 7). Re-pin `tests/regression.rs`.

### 7.8 Provisional solar calibration (S–M), p. 11

* Needs 7.7.
* Adjust Y₀ and α_MLT so that 1 M☉ at 4.57 Gyr has L☉ and R☉ (without settling the surface Z/X
  equals the initial one). State the mixture and "no diffusion" with the result. Add it as a
  test; rewrite About §15 and the validity table of p. 11.

### 7.9 Validation against published models (M)

* Needs 7.8.
* Reference set, cited: a standard solar model; ZAMS values and main-sequence lifetimes for
  0.5–20 M☉ from a published grid.
* Table of relative differences in L, R, T_eff, T_c, ρ_c, envelope base, lifetimes. Each
  difference above a stated tolerance gets a named suspect or an open item. The validity ranges in
  the app follow from this table.

## Stage 5: red-giant physics

*Status (2026-11-21, branch `agent/check`).* Done: 5.R, 9.7, 9.5 (7.5 was done in stage 4).
Measured numbers are in `physics/04` and `07`. Default results changed on the main sequence, against
the plan's "only past the main sequence"; regression values re-pinned:

* 9.7: the all-regime screening moves ZAMS L, R, T_c by 0.05–0.15% (0.5–3 M☉) and ρ_c by up to
  0.5%. At the solar centre the pp rate changes by −0.8% and the CNO rate by −12% against the
  weak-screening (Salpeter) factor: the f₀ fit at Γ ≈ 0.1–1 is below its Debye–Hückel limit. This
  is larger than SF III §X.B suggests for the Sun and is an open item; the test tolerance is 15%.
  Cost: ZAMS solves about 1.6× slower.
* 5.R: remeshing is on by default (`EvolutionOptions::remesh`, CLI `--no-remesh`); together with
  9.7 it moves the 3 M☉ main-sequence lifetime by 7×10⁻⁴, within the V.2 mesh error for
  convective cores.
* 9.5: no default result changes (helium burning is not reached by the default runs).
* 9.5 test of the C/O ratio: on a 1 M☉ pure-helium star (red giants do not reach helium ignition
  with the default physics). Its ZAMS model is reached by continuation in X; see `physics/04`.
  The gate on helium ignition in red giants is not lifted.

*Status (2026-11-22, branch `agent/red-giant`).* Done: 9.6 thermal neutrinos (off by default;
`PhysicsOptions::neutrinos`, CLI `--neutrinos`; coefficients from Timmes' code as in MESA, tested
against it), the "Red giants" preset (`PhysicsOptions::red_giant()`, CLI `--red-giant`), the
helium-ignition gate (decided: lifted for runs with the full stage-5 physics, stop at
L_He ≥ 10 L☉ with η_c > 1; `physics/07`), 9.7b (weak screening below Γ_ij = 0.3, blended to the
all-regime exponent by 0.8, as `screen5`; the solar CNO rate is back within 1% of Salpeter;
regression values re-pinned) and 7.4b (OPAL type 2 tables at X = 0 for helium-burning cores).
Open: 5.V, the full 1 M☉ run to the tip (test `tests/red_giant.rs::one_solar_mass_to_the_helium_flash`,
ignored; hours with the Fermi–Dirac EOS).

### 5.R Remeshing during evolution (M) *not in `physics/`; prerequisite*

* The mesh is fixed in q (p. 7, "Limits"); a hydrogen-burning shell is far thinner than the
  interior spacing. Reuses the fixed-m interpolation of 4.2.
* Refinement criteria on gradients of ln P, ln T, X, ε; conservative remapping of composition.
* Tests: remeshing a converged model changes L and R by less than the solver tolerance; species
  mass conserved to rounding; shell luminosity converges with the point count.

### 7.5 Electron conduction (S), p. 3

* Needs 6.2, 7.2. 1/κ = 1/κ_rad + 1/κ_cond with a published fit chosen with the tables.
* Tests: negligible at the solar centre; dominant in a degenerate helium core.

### 9.6 Thermal-neutrino losses, F7 (S), p. 1

* Needs 6.2. −ε_ν in `interval` and `inner_bc` (`structure/equations.rs`) and in the total-energy
  check; Itoh et al. (1996) fits, applied wherever they are valid, no temperature threshold. Kept
  separate from the reaction neutrinos in the Q values.
* Tests: negligible on the main sequence; the temperature maximum moves off-centre in a
  degenerate core; the energy residual closes.

### 9.7 Screening for all regimes (M), p. 4

* Needs 6.2 (∂n_e/∂μ_e). Settled in 0.3: code the electron screening factor of Potekhin &
  Chabrier (2012, eqs. 20–21), not the review's extension; keep the triple-α product of pair
  factors (as MESA's `eval_screen_triple`).
* Chugunov & DeWitt (2009) for pp and p + ¹⁴N with the actual mixture; static two-stage form for
  triple-α (t_ij = 1); H kept as a logarithm; the cap of 2 removed.
* Tests: weak limit equals the present Salpeter factor; triple-α weak limit 12e²/(kTD); strong
  limit 0.9Γ_e[Z_c^{5/3} − Z_i^{5/3} − Z_j^{5/3}]; continuous derivatives through intermediate
  coupling; solar-centre rates change by less than a stated tolerance.
* The gate on helium ignition is lifted only after these pass, and by a separate decision.

### 9.5 Composition vector, carbon and oxygen, D18 (M–L), p. 4

* Needs 6.2; 7.4 for the opacity.
* First fix the definitions of the table on p. 4: Z₀, X_CNO, produced X_C and X_O, μ/μ_e/μ_i from
  all species, screening ζ. One state used by EOS, opacity and rates.
* ¹²C(α,γ)¹⁶O with the abundance equations and Q_Cα of p. 4; time-step limit on C.
* Tests: mass fractions sum to 1 to rounding; fuel accounting per channel; C/O ratio of a
  helium-burning core reported.
* F4 (³He, ¹²C, ¹⁴N out of equilibrium) becomes possible; not scheduled.

Out of reach after this stage, and stated in the app: helium flash, thermal pulses.

## Stage 6: rotation in the structure, mixing by diffusion

*Status (2026-12-02, branch `agent/rotation`).* Done: 5.2, 8.1–8.6 (5.2 validity measured 2026-12-03).
All off by default: no default result changes, the regression values are untouched. New inputs:
`StarParams::omega` (CLI `--omega`) and `StarParams::mixing` (`MixingParams`: `--diffusion`,
`--f-ov`, `--f0-ov`, `--d-ov-min`, `--ledoux`, `--alpha-sc`, `--rotational-mixing`, `--f-c`,
`--f-mu`, `--settling`); any mixing option switches the evolution to the diffusion step
(`structure/mixing.rs`). Measured numbers are in `physics/05` and `physics/08`; tests in
`tests/rotation.rs` and `tests/mixing.rs`.

* 5.2: validity measured against the MIST v1.2 rotating tracks (Choi et al. 2016; the Geneva tables
  on VizieR were unreachable): 1.5–20 M☉ at ω = 0.40–0.78, ΔR within 0.9 percentage points, ΔL 1.2–1.9
  times MIST's (the f_T = 1 bias), ΔT_c within 0.1 points (`examples/rotation_mist.rs`, `physics/08`).
* 8.3: the Ledoux criterion acts on the mixing only; the structure keeps the Schwarzschild ∇.
* 8.4: coefficients decided: Heger, Langer & Woosley (2000) (Eddington–Sweet, secular and dynamical
  shear). Default f_c = 0.01, f_μ = 0 (their second set): 5 M☉ at ω = 0.5 lives 27% longer; their
  "B" set (1/30, 0.05) gives +1.3% because the μ-gradient above the core stops the mixing.
* 8.5: full Burgers system of Thoul et al. (1994), not the fits; Coulomb logarithm with the exponent
  1.2 (typo in the paper). The analytic Sun's envelope is too thin for the solar target; the target
  needs the full physics (test `sun_with_full_physics`, ignored).
* 8.6 (done 2026-12-03): Y₀ = 0.2929, Z₀ = 0.01967, α_MLT = 2.225 with settling and the full
  physics give L☉, R☉ and (Z/X)_s = 0.0245 at 4.57 Gyr; envelope base 0.717 R (was 0.733 R without
  settling). `StarParams::sun_calibrated()` now has these values and settling on; the provisional
  set is `sun_calibrated_no_diffusion()`. Y₀ stays 0.02 above B16 (open). 7.9 re-run for the ZAMS
  table (only stars with convective envelopes change); lifetimes not re-run.

### 5.2 Rotation in the structure equations, E3 stage 2 (M), p. 8

* After 7.8. Spherical approximation (f_T = 1), not the Kippenhahn–Thomas method.
* Input: initial ω on the ZAMS in `StarParams`, default 0.
* `StructureProblem` gets j_k; `interval` multiplies `dlnp_dm` by f_P = 1 − 3j²/(2Gmr);
  `local.rs` divides ∇_rad by f_P; convection uses g·f_P.
* ZAMS: solid rotation, iterate j = ⅔Ωr² with the solve until R changes by less than 10⁻⁶.
  Evolution: j conserved in radiative layers, solid rotation in convective zones (zones of the
  previous model). With a wind, removed shells take their j.
* Outputs: Ω in `Profile`; v_eq, Ω/Ω_crit, J in `Globals`; rotating virial check; E_rot in the
  total-energy check.
* Tests: ω = 0 reproduces the baseline; J conserved to 10⁻⁶ with the wind off and changing by the
  integrated loss with it on; the temperature equation is the diffusion law at any ω; L falls
  monotonically with ω; rotating virial check within 10⁻³.
* Validity is measured: compare L, R, T_c with published rotating models at two or three rates,
  record in `physics/08`; labelled illustrative until then.

### 8.1 Composition-diffusion step (M–L), p. 5

* Needs 2.1 (as the reference for overshoot), 1.4.
* New `structure/mixing.rs`: implicit solve of ∂X_i/∂t = ∂/∂m[(4πr²ρ)² D ∂X_i/∂m] per species,
  zero-flux boundaries, exact conservation; tridiagonal solver next to `solver/banded.rs`. Called
  from `advance_composition`; D_conv = ⅓ v_conv ℓ.
* Test first: very large D in convective zones and zero elsewhere reproduces instant mixing to
  10⁻⁶; species mass conserved to round-off.

### 8.2 Exponential overshoot (S–M), p. 5

* Needs 8.1. D₀ and H_P,0 at r₀, a distance f₀H_P inside the boundary; f, f₀ and the cut-off are
  separate stated parameters; bounded H_P for small cores. Option next to the step overshoot.
* Tests: f = 0 reproduces 8.1; lifetime grows monotonically with f; smooth profile edge.

### 8.3 Ledoux criterion and semiconvection, D17 (M), p. 5

* Needs 8.1; 6.2 for the general term B. ∇_L = ∇_ad + B/δ; semiconvective layers get a slow
  diffusion coefficient. Schwarzschild and Ledoux flags reported separately (shared with 2.2).

### 8.4 Rotational mixing, E3 stage 3 (M), p. 8

* Needs 8.1, 5.2. Circulation and shear as terms in D; the coefficients are chosen when the task
  starts (none are specified in `physics/`).

### 8.5 Gravitational settling, F1 (M), p. 5

* Needs 8.1 and the 0.3 slice. Advection term with the diffusion velocities of Thoul, Bahcall &
  Loeb (1994).
* Test: Sun over 4.6 Gyr, surface Y falls by about 0.03 and Z by about 10%.

### 8.6 Final solar calibration (S–M), p. 11

* Needs 8.5, 7.8. Three parameters (Y₀, Z₀, α_MLT) against L☉, R☉ and the surface (Z/X)☉ of the
  adopted mixture. Replaces the provisional values; re-run 7.9.

## Stage 7: new modes and phases

*Status (2026-12-05, branch `agent/non-radial-pulsation`).* Done: 9.1, 9.2, 9.3, 9.8 (and 9.4, see
its own note). Nothing changes default results. New module `nonradial.rs`: Cowling and full
equations in Dziembowski variables, Magnus propagators, continuous two-sided discriminant, Brent
refinement, inverse iteration for the eigenfunctions with the banded solver, Eckart–Scuflaire–Osaki
labels with gap detection. Benchmarks: Robe (1968) n = 2 Cowling to 5×10⁻⁴; n = 3 full to 8×10⁻⁵;
l = 0 full against the radial solver to 1.4×10⁻⁶; solar spacings within 1.5% (Δν) and 4% (ΔΠ₁);
numbers in `physics/09` and `physics/08`. App: Oscillations tab (échelle diagram, mode table,
splitting, CSV), Y_l^m pattern in the 3D view. CLI: `--modes`, `--full-modes`, `--modes-csv`.
Not done: Takata's labelling for low-order dipole modes of the full problem (ESO is used, a label
only there); the "later" ticket (non-adiabatic modes) stays unscheduled.

| Task | ID | Page | Needs | Content | Effort |
|---|---|---|---|---|---|
| 9.1 | E4 stage 2 | 9 | 2.2 | Non-radial modes in the Cowling approximation, l ≥ 1: new `BvpProblem`; frequency scan with the two-sided matching determinant, poles told from roots; labels by node count. Tests: polytrope eigenfrequencies from the literature; spacings approach the asymptotic values of 2.2 at high order | M |
| 9.2 | E4 stage 3 | 9 | 9.1 | Full fourth-order problem from Christensen-Dalsgaard (2014), eqs. 4.61–4.68 (Unno et al. not available); validate against 9.1 at high order and against the radial solver at l = 0 | M–L |
| 9.3 | E4 | 9 | 9.1 | Échelle diagram; Y_l^m surface patterns in the 3D view | S |
| 9.8 *new* | E3 | 8 | 9.1; 5.2 for Ω | Rotational splitting: Ledoux constant C_nl from the eigenfunctions, δν = m(1 − C_nl)Ω/2π. Tests: C_nl → 0 for high-order p modes, → 1/[l(l+1)] for high-order g modes | S |
| 9.4 | F8 | 7 | 3.x, 7.x for accuracy | Pre-main-sequence contraction: n = 1.5 start in `structure/initial.rs`; ε_grav only until hydrogen ignites; first step from t_KH; new phase labels. Tests: L = −d(E_int + E_grav)/dt; the track ends on the ZAMS model of the same mass | M |

*Status of 9.4 (2026-12-05).* Done, off by default (`--pre-ms`,
app checkbox; `StopCondition::Zams`, `Phase::PreMainSequence`); no default result changes. The starting
model is the n = 1.5 polytrope at T_c = 10⁶ K solved with homologous-contraction ε_grav; nuclear burning
is not switched off but negligible until T_c ≈ 10⁷ K; ZAMS when L_nuc/L ≥ 0.99. Deuterium neglected.
1 M☉ (analytic physics) arrives after 86 Myr with L, R, T_eff within 1.0%, 0.09%, 0.2% of the ZAMS
model; the energy residual (2.3 × 10⁻³) is first order in the step. The analytic Hayashi line is near
1850 K, so the track is qualitative; numbers in `physics/07`, tests in `tests/pre_main_sequence.rs`.

Limits to document with 9.1–9.3: no excitation; composition steps from instant mixing exaggerate
mode trapping (better after 8.1); g modes need more points in the core.

## Stage 8: light curves, observations, model grids

*New*, not from `physics/` or the review: tools to find the model that fits observed photometry of
a radial pulsator. Task numbers carry the prefix O. Uses the radial modes of `pulsation.rs`
(fundamental and overtones) and the evolution history of the app.

*Status (2026-12-07, branch `agent/light-curve`).* Done: O.1–O.5. Nothing changes default results
(the track CSV gains the columns `P_1O_days`, `P_2O_days` at the end, and the first model of a run
now carries its fundamental mode). New core modules: `lightcurve.rs` (surface response, curves),
`photometry.rs` (import, folding, harmonic least squares, generalised Lomb–Scargle, prewhitening),
`fitting.rs` (χ² per model, ranking, degeneracy), `grid.rs` (JSON spec, expansion, `run_point`, index
and track formats; no file or thread access); `EvolutionOptions::overtones` (off by default). CLI:
`--light-curve`, `--obs` (static model or along `--evolve`), `--fit-*` constraints, `--grid --out`
(parallel workers limited by memory, resume, failures recorded) in `stellar-cli/src/grid.rs`,
`--fit-grid`. App: tabs *Light curve* and *Model grid*; "store overtone periods" in the evolution
settings. Tests: analytic surface relation for polytropes, curve period, recovery of a noisy
sinusoid, track and grid fits selecting the generating model, 2×2 grid identical byte for byte to
single runs, interrupted grid resumed. Decisions: observations are kept for the app session (no
persistence across restarts, the app has none); the app runs grids in memory and reads CLI grid
directories but does not write them; "open a grid model" re-evolves the point to the model's age;
Δχ² of the degeneracy report is the 1σ value for the varied parameters plus age, scaled by χ²_ν > 1.

| Task | Needs | Content | Effort |
|---|---|---|---|
| O.1 | – | Synthetic light curve of the model at the evolution-slider position, phased to its own period: Δm(φ) from the surface eigenfunctions (ξ, δP/P → δT_eff/T_eff, δL/L = 2ξ + 4δT_eff/T_eff, bolometric), radial-velocity curve from ξ; mode selector (fundamental, overtones, sum of two); amplitude and zero phase free (linear theory fixes neither). Plot over phase 0–2, updates as the slider moves. Code: `StarModel.pulsation` holds the fundamental only and `RadialMode.dp` is `#[serde(skip)]`, so the slider model's modes are recomputed on demand with `radial_modes` (worker thread). Tests: δL/L of a uniform sphere / polytrope against the analytic surface relation; period of the curve equals the mode period | S–M |
| O.2 | O.1 | Observed photometry: import of time series (CSV or whitespace text: time HJD/BJD, magnitude or flux, error; band label), stored with the session. Fold at the period of the current model, φ = frac((t − T₀)/P); fit mean, amplitude and phase (linear least squares, optional harmonics) and report χ²_ν and residuals; overlay on the O.1 curve. Lomb–Scargle periodogram of the data gives P_obs, shown against P_model. Tests: synthetic sinusoid with noise recovers P, A, φ | M |
| O.3 | O.2 | Fit along the track: χ² of the folded data at the period of every model of the evolution history (optional constraints T_eff, L or log g with errors); χ² against age, best model marked, button moves the slider there. `TrackPoint` keeps only the fundamental `period_days`; a new `EvolveOptions` flag stores the first overtone periods per model (off by default, costs one solve per mode and model). Petersen diagram (P₁/P₀ against P₀) for double-mode data. Tests: data generated from one model of a track select that model | S–M |
| O.4 | – | Batch model grids: a grid spec with fixed parameters and varied ones (min, max, step, linear or log) over `StarParams`, `MixingParams` and `PhysicsOptions`; ZAMS only or evolution with the usual stop criteria. Grid point values include both ends; a varied parameter may instead be an explicit list. Generalises the mass-only `--sweep`. CLI first (`--grid spec.json --out dir`; JSON because `serde_json` is already a dependency, TOML would add one): one track CSV per point plus an index of parameters and status; resume skips finished points; failed points are recorded, not fatal; parallel workers within the memory limit. App: grid dialog with point count before start, progress, cancel; open a grid point in the evolution view. Tests: 2×2 grid reproduces single runs bit for bit; interrupted run resumes | M |
| O.5 | O.3, O.4 | Fit observations across a grid: rank all models of all grid points by the O.3 χ²; table of the best, HR diagram coloured by χ², click to open the model. Report how degenerate the fit is (spread of mass, age, Z among models within Δχ² of the best) | S–M |

Limits to document with O.1–O.3: adiabatic, linear modes, so the light curve is a sinusoid with
free amplitude and the phase lag between luminosity and radius is not reproduced (the outer layers
are strongly non-adiabatic); a fit therefore constrains mainly the period(s), and T_eff, L or log g
must be added to pin the model. Bolometric magnitudes only until bolometric corrections for bands
are added. Excitation (which modes are unstable) is not predicted, see "Not planned".

## Stage 9: physics after the ZAMS

*New* (planned 2026-12-11 against `main` at `7dcdb11`). Goal: evolution past the main sequence
that is backed by physics and checked against published tracks, so that results after the main
sequence can be quoted as numbers with a stated accuracy instead of "qualitative". Task numbers carry
the prefix P. Equations: the "Planned" blocks of `physics/02`, `04`, `05`, `06`, `07`, `09`, `10`;
targets and order on page 11 ("After the main sequence").

**Where it starts.** The physics needed for giants exists but is selectable only and not validated:

* With the default (analytic) physics a run after the main sequence has no degeneracy, ionisation or
  molecular opacity: low-mass stars do not climb the red-giant branch, they cool towards 2600 K and
  stop. This stays so; stage 9 makes the *full* set usable, it does not rescue the analytic one.
* With *Physics › Red giants* (Fermi–Dirac EOS, tables + conduction, neutrinos, all-regime screening)
  runs climb the red-giant branch and stop at helium ignition. A 1 M☉ run had not finished after
  3 days (5.V, #158): the Fermi–Dirac EOS costs about 10⁴ ideal-gas calls (6.6, #160).
* Missing for any later phase: the helium flash (runs stop), the composition term of ε_grav (D17;
  4.5×10⁻⁴ of the radiated energy on the main sequence, large at moving composition steps), a
  network (³He, CNO out of equilibrium, α captures beyond ¹²C), a mesh that can follow a
  degenerate core and two shells (remeshing stops at 8 bisections and doubles the base mesh at most),
  convective-boundary handling for growing helium-burning cores, AGB winds, phase labels and stops
  past core helium burning.

**Scope.** 0.8–3 M☉: main sequence, subgiant, red-giant branch, helium flash, core helium burning
(horizontal branch / red clump), early AGB, the first thermal pulses. 3–8 M☉: blue loops, early AGB,
first thermal pulses. 8–25 M☉: core helium burning, red supergiants, stop at carbon ignition. Not
in scope: the full TP-AGB to the end, post-AGB and white-dwarf cooling, carbon and later burning,
super-AGB stars (table "Not planned").

**Acceptance of the stage** (P.13; tolerances stated before the runs, refined in P.13 from the
reference set): with the post-main-sequence physics set (P.18) and a reference set chosen to match
our inputs (MIST v1.2 tracks, or MESA runs with matched options):

| Quantity | Stars | Tolerance (proposed) |
|---|---|---|
| Helium-core mass at the tip of the red-giant branch | 1, 1.5 M☉ | ±0.010 M☉ |
| log L at the tip | 1, 1.5 M☉ | ±0.05 dex |
| log L of the red-giant bump | 1 M☉ | ±0.1 dex |
| T_eff of the red-giant branch at log L = 1.5 and 2.5 | 1, 2 M☉ | ±100 K |
| L of the zero-age horizontal branch / red clump | 1, 2 M☉ | ±10% |
| Core-helium-burning lifetime | 1, 2, 5 M☉ | ±15% |
| Central C/O at the end of core helium burning | 1, 5 M☉ | ±0.1 in X_C (with the same ¹²C(α,γ) rate) |
| Bluest T_eff of the blue loop | 5 M☉ | ±0.05 dex (loops are sensitive; reported, not gated, if the reference uses other mixing) |
| Helium-core mass at the first thermal pulse | 2 M☉ | ±0.02 M☉ |
| Energy residual R_num of the run | all | below 10⁻³ |

Every failure is reported with the named suspect, as in 7.9; no acceptance on the analytic default.

**Rules for this stage** in addition to those above: everything is off by default (rule 7) until
P.18 decides; each task that changes a run quotes the run's cost (minutes per model on the build
machine) next to its numbers; reference values quoted from memory in `physics/` stay
**[check source]** until P.13 reads them.

*Status (2026-12-25, branch `post-ms-physics`).* Nothing changes default results (the regression tests pass
unchanged). Results against MIST v1.2 and SSE, tolerance by tolerance:
[`docs/measurements/post-ms-validation.md`](measurements/post-ms-validation.md); equations and numerics:
`physics/04`, `05`, `07`, `09`, `10`.

| Task | State |
|---|---|
| 6.6 | **done**, differently from the decision above: the Fermi–Dirac *integrals* are tabulated (bicubic Hermite with exact node derivatives in (asinh(η/2), ln ϑ), rows built on demand); everything built on them is unchanged. F_k to 4.8×10⁻⁸, EOS ρ to 8×10⁻⁹, c_P to 3×10⁻⁶ |
| P.1 | **done**: memo, modified Newton, midpoint Jacobian, a staggered Jacobian from 9 instead of 32 states per interval, atmosphere derivatives kept from step to step, η root started from its slopes, fewer steps (P.4). 1 M☉ from the ZAMS to the tip takes 22 min on one laptop core (75 before the last changes; target 30). The coloured Jacobian was not done: the Jacobian is already local |
| P.2 | **done** as the EOS choice *full + Coulomb* (Potekhin & Chabrier 2000, eq. 16, Table I); part of the post-main-sequence physics |
| P.3 | **done**: criteria on Y, ln ρ and on each burning shell separately, 3000 points at most with a flag. 400/800/1600 points: 1 M☉ giant branch, bump and tip to 10⁻⁴ M☉, 1 K and 0.004 dex, order 1.6–2 where measurable; clump (400/800) to 0.001 dex; 3 M☉ first pulse to 0.003 M☉, also with the criteria halved. Central carbon only to 0.03 |
| P.4 | **done**: limits on ln L_He, core mass, η_c; the hydrogen shell burnt in its own frame, which allows steps six times longer at the same accuracy. Default against half steps: M_c at the tip 7×10⁻⁴ M☉, main-sequence lifetime 0.7% |
| P.5 | **done** (option; on in the post-MS options); the heat of mixing is shared over the mixed zone |
| P.6 | **done** (`physics/network.rs`, `--network`): pp with ³He, CNO out of equilibrium, 3α, ¹²C(α,γ), ¹⁴N → ²²Ne, ¹⁶O(α,γ)²⁰Ne; REACLIB rates read from the library; rates change through the burning step. Surface C/N after the first dredge-up 1.84 (1 M☉), MIST 1.36. ¹³C and ¹⁸O are not species |
| P.7 | **done**: Krishna Swamy kept. T_eff of the giant branch within 35 K of SSE at 1 M☉, 120–200 K hotter than MIST |
| P.8 | **done**: phases, core masses, stops. The bump is read from the track, not labelled |
| P.9 | **done**: predictive mixing after Paxton et al. (2018) with its splitting and reversal safeguards; the reversal rule also limits step overshoot (partial mixing) and, below Y_c = 0.1, the growth of the core itself (breathing pulses, by choice). Core helium burning of 3 M☉ converges to 2% in lifetime and 0.03 in carbon. The boundary is not interpolated between points. With the diffusion step the limit acts on the flux through the core edge, and settling is off in hydrogen-free layers ([follow-up](measurements/post-ms-follow-up.md)) |
| P.10 | **done without the fallback**: the flash followed hydrostatically through every sub-flash to quiet burning at 1, 1.5 and 2 M☉ (peak 2–3×10⁹ L☉, 6, 5 and 3 sub-flashes, 1.4–1.7 Myr; acceleration below 2×10⁻⁶ of gravity). Needed a staggered energy equation. The ZAHB fallback was not needed and not built, so the 5% cross-check against it was not made |
| P.11 | **done**: core helium burning of 1–8 M☉ and the early AGB. Against MIST, away from the transition mass at 2 M☉: lifetimes −8 to −11%, clump luminosity of 1 M☉ +5 to +7% with settling, 2.5 M☉ +7%; blue loops of 5–8 M☉ within 0.02 dex; Cepheid periods of 6–8 M☉ (8.8–21 d) on the theoretical period–radius relation to 3%. 2 M☉ itself stays outside the tolerances: our ignition transition lies 0.04–0.10 M☉ below MIST's. Loops at Z = 0.008 need overshoot below the envelope, and stay 0.05–0.12 dex cooler than MIST's ([follow-up](measurements/post-ms-follow-up.md)) |
| P.12 | **done**: 15 M☉ to carbon ignition, core 4.72 M☉, log L 5.00 (MIST 4.60, 4.99). Rates transcribed from MESA, papers not read |
| P.13 | **done**: SSE fits and MIST v1.2 (`tools/mist_reference`); MESA not set up |
| P.14 | **done** (option, `--thermohaline`): not yet run past the bump of a low-mass star with it |
| P.15 | **done**: Takata labels; ΔΠ₁ of 1 M☉ 81 s on the giant branch, 247 s in the clump, equal to the asymptotic values to 1% |
| P.16 | **done**: ten pulses of 3 M☉ with third dredge-up from the sixth (λ up to 0.26, C/O 0.32 → 0.40; overshoot 0.016 below the envelope, 0.008 below the pulse), 15 of 2 M☉ (no dredge-up yet), six of 5 M☉ with hot-bottom burning; interpulse periods as in the NuGrid models at 2 and 3 M☉, half as long at 5 M☉. Dredge-up is later and weaker than in NuGrid: f not calibrated |
| P.17 | **done** (option `mlt_plus_plus`). A 60 M☉ test alternates between two envelope structures: not fit for quantitative use |
| P.18 | **done**: `PhysicsOptions::post_main_sequence` with app preset and CLI `--post-ms-physics`, options `--post-ms`; regression pins (ignored tests, `tests/post_ms.rs`); accuracy by phase in About §15. **Decided:** not the default for runs past the main sequence, a preset only (hours per low-mass run) |
| 5.V | **done**: core mass at the tip +0.001 M☉ and log L +0.022 against MIST at 1 M☉ |

### Group A: cost and numerics (first; nothing later can be validated without them)

| Task | Page | Content | Needs | Effort |
|---|---|---|---|---|
| 6.6 (#160) | 2 | Tabulate the Fermi–Dirac EOS (existing ticket). Decided here: a Helmholtz-type table of the electron–positron free energy F_e(ρY_e, T), biquintic Hermite interpolation (Timmes & Swesty 2000), thermodynamically consistent by construction, used where ionisation is complete; the direct EOS where H, He are partly ionised or molecular, with a C¹ blend between. Tests: ρ, ∇_ad, Γ₁, c_P within 10⁻⁵ of the direct EOS over the table; consistency test 6.1; ZAMS L, R within 10⁻⁵; speed-up measured | – | M–L |
| P.1 | 10 | Solver cost: profile a giant step (EOS, opacity, rates, Jacobian, LU). Cache per-point physics states between the residual and its derivatives; colour the finite-difference Jacobian (one residual sweep per variable for every third point, the system is block-tridiagonal); keep the factorised Jacobian for later iterations while convergence is fast (modified Newton, refactorise when the residual falls by less than ×10 per iteration). No threads in the core (rule 1). Tests: bit-identical converged models within the solver tolerance; same iteration counts ±1 on the regression set; time per model reported for the regression set and for a 1 M☉ giant step | – | M |
| P.2 | 2 | Coulomb (non-ideal) corrections in the EOS: one-component-plasma free energy of the ions (Potekhin & Chabrier 2000 fit for the liquid) with the linear mixing rule, electron screening term neglected or added from the same source; added to the tabulated EOS (part of the free energy, so consistent). Was "not planned" (≈1% in the Sun); needed now because Γ ≈ 0.5–1 in red-giant cores at the tip. Tests: OCP limits (Debye–Hückel at Γ → 0, −0.9Γ at large Γ); consistency test 6.1; size at the solar centre (~1% in P_ion) and the change of the tip core mass reported | 6.6 | M |
| P.3 | 7 | Adaptive mesh for evolved stars: remeshing (5.R) that also merges intervals, with no fixed cap of added points (a maximum, default 3000, with a warning), extra criteria on ln ρ and on the mass of a shell's burning region (Δm per interval ≤ 1/20 of the width of the ε_nuc peak), and a resolution floor in the degenerate core. Tests: V.2-type convergence (400/800/1600 base points, criteria halved) at the red-giant bump, the tip, the clump and the first thermal pulse: L, T_eff, core mass converge, observed order reported | 5.R | M |
| P.4 | 7 | Time-step control after the main sequence: limits on Δln L_He, Δln L_H, the change of the helium-core mass, of η_c, of T_max and its location, and the largest change of Y in any cell; retry with a smaller step on rejection (exists) and a minimum step for flashes and pulses (seconds). Tests: `examples/timestep_study.rs` on the red-giant branch and the clump; core mass at the tip and clump L converge to first order | – | S–M |
| P.5 | 7 | Composition term in ε_grav (D17): the energy (dE/dt) form ε_grav = −(u − u_old)/Δt − P (1/ρ − 1/ρ_old)/Δt at fixed m, with u, ρ from the EOS at the new composition, P at the end of the step (or time-centred, decided by the test). Off by default for the main sequence (changes results by ~10⁻³), on in the post-main-sequence set. Tests: the composition part of the 1.10 residual vanishes (R_comp → 0, R_num first order); main-sequence L, R change by less than 10⁻³; red-giant branch with the energy residual below 10⁻³ | 6.1 | M |
| 5.V (#158) | 11 | Validate the red-giant branch on 1 M☉ (existing ticket), now with 6.6, P.1–P.5: core mass and L at helium ignition against the reference of P.13 | 6.6, P.1–P.5, P.13 (reference) | M |

### Group B: microphysics

| Task | Page | Content | Needs | Effort |
|---|---|---|---|---|
| P.6 | 4 | Reaction network replacing the equilibrium pp and CNO and the five-species vector: ¹H, ³He, ⁴He, ¹²C, ¹⁴N, ¹⁶O, ²⁰Ne, ²²Ne (plus the inert rest of Z₀), with pp-I/II/III through ³He, the CN cycle through ¹⁴N(p,γ) as bottleneck and the ON branch folded into ¹⁶O, 3α, ¹²C(α,γ)¹⁶O, ¹⁴N(α,γ)¹⁸F(β⁺)¹⁸O(α,γ)²²Ne collapsed to ¹⁴N + 2α → ²²Ne, ¹⁶O(α,γ)²⁰Ne. Implicit (backward Euler with Newton, or Bader–Deuflhard) per cell, operator-split with the mixing step and sub-stepped where a cell's time scale is shorter than Δt; ε_nuc = Σ Q_r r_r with reaction neutrinos removed per reaction. Rates: SF III for pp and ¹⁴N(p,γ) (exist), JINA REACLIB for the rest, CF88 ¹²C(α,γ) kept with its multiplier. Fixes F4. Tests: in equilibrium the present ε_pp, ε_CNO within 1%; ³He peak in the Sun at 4.57 Gyr; surface C/N after the first dredge-up of 1 M☉; ²²Ne = initial CNO after He ignition; fuel accounting per channel; time per model | 9.5, P.1 | L |
| P.7 | 6 | Surface boundary for giants: the Krishna Swamy T(τ) is a solar fit. Choose for log g < 3.5: (a) the integrated grey atmosphere with the opacity tables (exists), or (b) boundary pressures P(τ = 100 or τ_ph) tabulated from published model atmospheres (as MIST: ATLAS/PHOENIX), if data and licence allow. Decide on the measured spread: T_eff of a 1 M☉ red-giant branch at log L = 2 with each option against the reference set | 3.1–3.3, P.13 | S–M |

### Group C: mixing and convection

| Task | Page | Content | Needs | Effort |
|---|---|---|---|---|
| P.8 | 7 | Phases, core masses and stops: core masses by abundance (helium core where X < 0.01, C/O core where Y < 0.01, as MESA's `he_core_boundary_h1_fraction` with a stated value); phases subgiant, red-giant branch, red-giant bump, helium flash, core helium burning (horizontal branch / clump, or blue loop above the clump mass), early AGB, thermally pulsing AGB, carbon ignition, from those masses and the luminosities (page 7 table). Remove the safety stops at 2600 K and T_c > 3×10⁸ K for the full set (tables reach 500 K; 3α stops at C ignition), keep them for the analytic set. Stop conditions: helium ignition, end of core helium burning, first thermal pulse, carbon ignition. Tests: phase sequence of 1, 2, 5, 15 M☉; time-evolution plot and CSV carry the new masses | – | S–M |
| P.9 | 5 | Convective boundaries of growing cores: locate ∇_rad = ∇_ad (or Ledoux) between points by linear interpolation of the sign change, then "predictive mixing" (extend the mixed region while the boundary cell would be convective after mixing; Paxton et al. 2018 §2) so that a helium-burning core grows as in published models instead of splitting; optional suppression of core breathing pulses (stated as a choice). Tests: clump lifetime and C/O converge with mesh and step; no split cores on the reference runs; 2.1/8.2 overshoot unchanged on the main sequence | 8.1–8.3, P.3 | M |
| P.14 | 5 | Thermohaline mixing below the hydrogen shell after the bump: D_th = α_th (3K/2ρc_P) (−∇_μ)/(∇_ad − ∇) where ∇_μ < 0 (Kippenhahn et al. 1980; α_th from Charbonnel & Zahn 2007), in the existing diffusion step; off by default. Tests: zero before the bump; surface ³He and C/N drop after the bump of 1 M☉ | P.6, 8.1 | S |
| P.17 | 5 | Radiation-dominated envelopes near the Eddington limit (massive supergiants): MLT++ (Paxton et al. 2013 §7.2) as an option that reduces the superadiabaticity where L_rad/L_Edd → 1; the density inversions it avoids are reported first. Optional, last | P.12 | M |

### Group D: phases

| Task | Page | Content | Needs | Effort |
|---|---|---|---|---|
| P.10 | 7 | Helium flash, followed hydrostatically: with P.3–P.5 the run continues past ignition with steps down to hours, the off-centre convective zone above the ignition point mixes burning products, sub-flashes move inward, until the centre burns quiescently (zero-age horizontal branch). Corrects "needs a hydrodynamic term" (Not planned): hydrostatic codes follow the flash (Serenelli & Weiss 2005; Bildsten et al. 2012 with MESA); the acceleration term is reported as a check (r̈ against Gm/r², below 10⁻³). Fallback, with a stated label: build the zero-age horizontal-branch model from the pre-flash one (same M, core mass, envelope profile; core He → C by the flash's ~3–5%) by continuation from the helium-star model of the core mass (as `tests/helium_burning.rs`) plus accretion of the envelope through the wind machinery (4.2). Tests: ignition off-centre, number and spacing of sub-flashes, duration of the flash phase and the ZAHB luminosity against Bildsten et al. (2012) and the reference set; fallback and full flash agree on the ZAHB L within 5% | P.1–P.5, P.8, 6.6 | L |
| P.11 | 7 | Core helium burning and the early AGB: horizontal branch / red clump for 1–2 M☉, blue loops for 4–8 M☉, the second dredge-up; C/O and core mass at the end; Cepheid crossings with the existing pulsation code (periods on the blue loop). Mostly runs and measurement, fixes on the way. Tests: the acceptance rows above; the C/O ratio's dependence on the ¹²C(α,γ) multiplier reported | P.9, P.10 | M |
| P.12 | 7 | Massive stars to carbon ignition: core helium burning of 10–25 M☉, red supergiants, hot-star winds of Vink et al. (2001) in full (the bi-stability jump) replacing the de Jager branch above 10⁴ K as an option, Wolf–Rayet rates (Nugis & Lamers 2000) where X_s < 0.4, stop at carbon ignition (T_c ≥ 6×10⁸ K, or ε_C > ε_ν in the centre once a C rate exists). Tests: 15 M☉ helium-core mass and L at carbon ignition against the reference set; mass lost per phase reported | P.8, P.9 | M |
| P.16 | 7 | Thermally pulsing AGB, first pulses: double-shell burning, pulse detection (L_He peaks), time steps through pulses (P.4), third dredge-up with exponential overshoot below the envelope (8.2, f from the literature, a stated choice), AGB winds of Blöcker (1995) and Vassiliadis & Wood (1993) in `mass_loss.rs`, hot-bottom burning through P.6 for 4–6 M☉. Scope: the first 5–10 pulses of 2 and 3 M☉; core mass at the first pulse, interpulse period, dredge-up efficiency λ reported against the reference set. Carbon-star (C/O > 1) low-temperature opacities are not planned, so results stop being valid at C/O ≈ 1 (stated in the app) | P.6, P.11 | L |

### Group E: validation, outputs, defaults

| Task | Page | Content | Needs | Effort |
|---|---|---|---|---|
| P.13 | 11 | Reference set, started first and run in parallel: MIST v1.2 EEP tracks (Choi et al. 2016; Dotter 2016) for 1, 1.5, 2, 3, 5, 15 M☉ at the metallicity of our calibrated Sun, read at the equivalent evolutionary points; and, if it can be set up in a container (Docker exists in the sandbox), MESA runs with options matched to ours (GN93 mixture, OPAL + Ferguson, the same rates where possible), stored as reference data like V.1. Reads and records the literature values marked [check source] in `physics/07` and `11`; fixes the tolerances of the acceptance table before the runs. Script `examples/post_ms_validation.rs`, output in `docs/measurements/post-ms-validation.md` | – | M |
| P.15 | 9 | Mixed modes of red giants: period spacing ΔΠ₁ of dipole modes from the non-radial solver (9.1–9.2) on the red-giant branch and in the clump; check that the two separate as observed (Bedding et al. 2011: about 50–100 s against 250–350 s **[check source]**); the existing asymptotic ΔΠ₁ as cross-check. Needs core resolution (P.3) | P.3, P.11 | S |
| P.18 | 11 | Physics set and defaults, last: `PhysicsOptions::post_main_sequence()` (red-giant set + tabulated EOS + Coulomb + network + ε_grav energy form + predictive mixing + giant atmosphere) with an app preset and a CLI flag; decision whether evolution runs past the main sequence default to it (cost measured after P.1); regression pins for two short post-MS runs (3 M☉ to the end of core helium burning and 1 M☉ from a stored red-giant model through the flash, at 400 points); the wording "qualitative after the main sequence" replaced by the measured accuracy in About §12 and §15, `views/about.rs`, the README and `physics/11`, for the set and the phases that passed | all | S–M |

**Order.** P.13 (reference data) from the start, in parallel. Then 6.6 → P.1 → {P.3, P.4, P.5} → 5.V
(the red-giant branch is the first check of group A) → P.2 → P.6 → P.7 → P.8 → P.9 → P.10 → P.11 →
{P.12, P.14, P.15} → P.16 → P.17 → P.18. P.10 (the flash) is the riskiest task; if it stalls, the
ZAHB fallback lets P.11 and later proceed, labelled as such.

**Measured before planning** (from the existing docs): the 1 M☉ red-giant run with the full set
reached 8.65 Gyr (X_c = 0.005) after 2 h at about 1 min per model at 400 points (5.V); the
composition term of ε_grav is 4.5×10⁻⁴ (1 M☉, 4.57 Gyr) to 1.1×10⁻³ (5 M☉, end of the main
sequence) of the radiated energy.

## Track V: verification with identical physics

Independent of the physics upgrades; from the scientific review of 2026-11-05.

| Task | Content | Effort |
|---|---|---|
| V.1 | Independent solver (shooting to a fitting point) with the same analytic EOS, opacity, rates, convection and atmosphere; compare 1 and 3 M☉ ZAMS globals and profiles; store as reference data for CI | M |
| V.2 | Mesh and central-cut-off convergence: 400/800/1600/3200 points for ZAMS, mid-main-sequence and end-of-main-sequence models; local profiles, not only globals; observed order; m₀ from 10⁻⁸ to 10⁻⁴ M. Before stage 4 | S–M |
| V.3 | Solver robustness: finite-difference Jacobian against directional derivatives; effect of the kink at ∇_rad = ∇_ad on Newton convergence; positivity guards in trial steps; independence of the starting model | S–M |

## Open decisions

| Decision | Needed before | Options |
|---|---|---|
| ~~Opacity data source and licence~~ | 7.2 | **decided 2026-11-17:** embedded unchanged with attribution (`crates/stellar-core/data/README.md`); no licence is stated by any source, permission not yet asked (open item below) |
| ~~One physics set or a selector~~ | 6.2 | **decided 2026-11-17:** a selector (`PhysicsOptions`), analytic stays the default (see 7.7) |
| Permission of the table authors (OPAL/LLNL, Ferguson, Potekhin) | before a public release of the binary | ask; if refused, the run-time "load tables" path (no web build) |
| Where new controls go | 2.1 | main panel; or the Advanced group |
| ~~Conduction fit~~ | 7.5 | **decided:** Potekhin's table (coded with the tables, stage 4) |
| ~~Rotational-mixing coefficients~~ | 8.4 | **decided 2026-12-02:** Heger, Langer & Woosley (2000), default f_c = 0.01, f_μ = 0 (their second set; the "B" set 1/30, 0.05 hardly mixes across the μ-gradient), user parameters |
| ~~Helium flash: followed or skipped~~ | P.10 | **decided 2026-12-25:** followed hydrostatically; no fallback needed |
| ~~Default physics past the main sequence~~ | P.18 | **decided 2026-12-25:** a preset only |
| ~~Reference for validation~~ | P.13 | **decided 2026-12-25:** MIST v1.2 tracks and the SSE fits |
| ~~Lifting the helium-ignition gate~~ | after 9.7 | **decided 2026-11-22:** lifted for the full stage-5 physics; stop at L_He ≥ 10 L☉ with η_c > 1 (`physics/07`) |

Decided 2026-11-11 and not reopened here: Fermi–Dirac electrons with ideal ions and radiation;
Pols-type pressure-ionisation term, conditional on the stability scan; Chugunov & DeWitt screening
with a static two-stage triple-α; thin-element term U_e in the atmosphere cubic; structural
rotation after the cool-star block.

## Not planned

| Item | Reason |
|---|---|
| General relativity in the structure (E2) | 10⁻⁶ to 10⁻⁵, below the discretisation error; redshift output only (1.8) |
| Other convection theories, turbulent pressure | change only the thin superadiabatic layer |
| Non-adiabatic pulsations (excitation) | needs the iron opacity peak and all of stages 4 and 7; ticket kept as "later" |
| Full TP-AGB, post-AGB, white-dwarf cooling | tens of thousands of models per star; white dwarfs need crystallisation and envelope physics. Thermal pulses up to the first few are P.16; the helium flash is P.10 (hydrostatic codes follow it, no hydrodynamic term needed) |
| Carbon and later burning, super-AGB stars | beyond the network of P.6; runs stop at carbon ignition (P.12) |
| Low-temperature opacities for C/O > 1 (carbon stars) | needed only past the first pulses |
| Magnetic fields and spots (F6), binaries (F11) | out of scope |

## Coverage of `physics/`

| Page | Planned block | Task |
|---|---|---|
| 1 | thermal neutrinos / rotation factor / variable mass | 9.6 / 5.2 / 4.2 |
| 2 | derivative layer / Fermi–Dirac / Paczyński / ionisation / pressure ionisation / H₂ | 6.1 / 6.2 / 6.5 / 6.3 / 6.4 / 6.5 |
| 3 | tables / mixture / evolved compositions / conduction | 7.2, 7.3 / 7.1 / 7.4 / 7.5 |
| 4 | branching, newer fits / Q by channel / C and O / screening diagnostic / screening / F4 | 1.6 / 1.5 / 9.5 / 1.11 / 9.7 / not planned |
| 5 | bounded H_P / step overshoot / Ledoux / diffusion, exponential overshoot / settling / atmosphere cubic | 1.4 / 2.1 / 8.3 / 8.1, 8.2 / 8.5 / 3.2 |
| 6 | integrated atmosphere / Hopf transport, U_e / non-grey T(τ), surface conditions | 3.1 / 3.2 / 3.3 |
| 7 | zone burning / helium limit / total energy / mass loss / pre-main sequence | 1.1 / 1.2 / 1.10 / 4.1–4.3 / 9.4 |
| 8 | shape / structure / mixing / splitting | 5.1 / 5.2 / 8.4 / 9.8 |
| 9 | geometric means, cut-off / frequencies, spacings / Cowling / full / mode finding | 1.3 / 2.2 / 9.1 / 9.2 / 9.1 |
| 10 | redshift / rotating virial / helium tied to Z | 1.8 / 5.2 / 1.7 |
| 11 | local diagnostics / swap experiment / calibration | 6.2, 6.3, 1.11 / 7.7 / 7.8, 8.6 |
| 12 | new constants / unverified sources | 6.2, 6.3 / 0.3 |
| 2, 4–7, 9–11 | after the main sequence: tabulated EOS, Coulomb / network / boundaries, thermohaline, MLT++ / giant atmosphere / ε_grav energy form, mesh, time steps, phases, flash, helium burning, AGB, massive stars / mixed modes / solver cost / targets and order | 6.6, P.2 / P.6 / P.9, P.14, P.17 / P.7 / P.5, P.3, P.4, P.8, P.10, P.11, P.16, P.12 / P.15 / P.1 / P.13, P.18 |
