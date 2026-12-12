# Star Models

Interactive **stellar structure and evolution** models, written in Rust.

You choose the mass, composition (X, Y = 1 − X − Z, Z) and the mixing-length parameter. The app
solves the four stellar structure equations, with both **radiative and convective energy transport**,
and shows pressure, temperature and density as functions of radius. It also shows a cross-section of
the star, an HR diagram and side-by-side comparisons. Defaults are the Sun (M = 1 M☉, X = 0.70,
Z = 0.02, α_MLT = 1.8).

Runs natively on **Linux and macOS**, and builds on Windows too (egui/eframe).

## Quick start

```sh
# Rust toolchain (if needed)
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh

cargo run --release                 # the GUI (default member)
cargo run --release -p stellar-cli  # headless: prints a solar model summary
cargo test --workspace              # unit + integration tests
```

Tests come in two kinds:

* **Physical sanity checks** (`crates/stellar-core/tests/{solar_zams,mass_sequence,evolution,lane_emden}.rs`):
  qualitative structure, loose bands around real stars, analytic solutions and global consistency.
* **Regression tests** (`crates/stellar-core/tests/regression.rs`): exact current results of the
  analytic physics, pinned to 10⁻⁴. They catch unintended changes. They are *not* validation against
  real stars; when a change is intended, update the reference values deliberately.

`cargo run --release -p stellar-core --example timestep_study` checks the time-step convergence of
evolution runs (see [Evolution in time](docs/about/12-evolution.md#time-step-convergence)).

Linux system packages for the GUI (Debian/Ubuntu):

```sh
sudo apt-get install -y libxkbcommon-dev libxcb-render0-dev libxcb-shape0-dev libxcb-xfixes0-dev libwayland-dev
```

File dialogs on Linux use the XDG desktop portal (`xdg-desktop-portal` must be running, which it is
on standard GNOME/KDE desktops).

## The app

| Tab | What it shows |
|---|---|
| **Profiles (P, T, ρ)** | log P, log T, log ρ against r/R or m/M, with linked axes and a shared cursor. Convective zones are shaded. Pinned models are overlaid. |
| **More profiles** | L/L_s and m/M, opacity κ, ε split into pp, CNO and 3α, ∇_rad vs ∇_ad vs ∇ (shows *why* a layer is convective), convective velocity, F_conv/F and β = P_gas/P, the propagation diagram (N, S₁, S₂) with the candidate g-mode cavities, and the sound speed. The x axis can be r/R, m/M or **log P**; log P spreads out the thin outer envelope. |
| **Cross-section** | Split disc with temperature on the left and density on the right (log color scales). Convective zones are outlined and carry animated convection cells. Hover to read the local state. |
| **3D model** | A cut-away sphere: one octant removed, cut faces coloured by T or ρ, and the energy-generating (or convective) core as a ball in the corner. The surface has the black-body colour at T_eff. Animated transport: photon sparks random-walk outward through radiative zones, convection cells carry rising hot (amber) and sinking cool (blue) gas, the surface shows granulation for a convective envelope, and a convective core "boils". Drag to rotate, scroll or pinch to zoom at the cursor (up to 400×, e.g. **Zoom to surface layers** for the Sun's thin envelope), right- or shift-drag to pan, double-click to reset. Hover to read the local state. |
| **HR diagram** | The model on a ZAMS line computed for the current composition, with the **evolutionary track** of the current run (hover for age, phase, X_c and pulsation), the approximate **classical instability strip**, the present-day Sun and the pinned models. |
| **Time evolution** | After an evolution run: linked plots of L, R, T_eff, log g, central T and ρ, central composition, core masses, energy sources (pp/CNO/3α/gravitational), pulsation period and ν_max/Δν against age or model number. Phase changes are marked; click a plot to show that age in every view. Exports every step as CSV. |
| **Oscillations** | Adiabatic radial and non-radial modes (l = 0–3, Cowling or full equations) of the shown model: échelle diagram, table of modes with radial order, Ledoux constant and rotational splitting, CSV export; any mode's Y_l^m surface pattern can be shown in the 3D model. |
| **Light curve** | Synthetic bolometric light and radial-velocity curve of the radial mode(s) of the shown model (fundamental, overtones, two modes; amplitude and phase free in linear theory). Import observed photometry (time, magnitude or flux, error): fold at the model period, harmonic fit with χ², Lomb–Scargle periodogram. With an evolution run: χ² of the data (plus optional T_eff, L, log g) against age, the best model, and the Petersen diagram. |
| **Model grid** | Batch grids: any parameters of the left panel varied over a range (min, max, step; linear or log) or a list, ZAMS or evolution, on worker threads; or a grid directory from the CLI. Fit of the observations across every model: best models, HR diagram coloured by χ², spread of mass, age and Z among acceptable models; open any grid model in the evolution view. |
| **Compare** | Table of global properties for the current and pinned models, plus an overlay of any profile quantity. |
| **About** | In-app documentation: the model and its assumptions, every formula and coefficient used (typeset from LaTeX; right-click an equation to copy its source), the numerical algorithm, every input parameter (with its live current value), every output quantity and CSV column, how each view is made, CLI usage, limitations and references. A contents list on the left jumps to each section. The same documentation is in [`docs/about/`](docs/about/README.md) for reading on GitHub. |

The left panel holds the parameters (auto-solve while you edit), the global results next to
present-day solar values, **Pin current model**, and export buttons: **profile CSV** (25 columns),
**summary JSON** and a **PNG screenshot**.

When you change a parameter, the solver warm-starts from the model on screen, so a new solution
usually takes 20–100 ms.

### Evolution and pulsation

**Evolve** (left panel) follows the star in time from the ZAMS:

* hydrogen burns to helium (and helium to carbon);
* convective zones mix;
* the structure is re-solved each step with the gravitational energy term ε_grav = −T ds/dt, using adaptive time steps;
* optionally (off by default), the star loses mass by a stellar wind: de Jager et al. (1988) above 8000 K, Reimers below.

Optionally (off by default) the run starts on the **pre-main sequence**: a large, fully convective
star contracting from T_c = 10⁶ K (an n = 1.5 polytrope) down to the ZAMS, which it reaches when nuclear
burning supplies 99% of the luminosity (deuterium burning is neglected).

Stop at the end of the main sequence, at a given age, "as far as possible", or (with a pre-main-sequence
start) on arrival at the ZAMS. A **timeline** above the views lets you scrub, step or play through the computed ages; every tab shows the selected model. **Continue** resumes a stopped or finished run.

The **Scale** switch (Evolution section of the left panel, also repeated in the timeline; it can be set before a run starts) controls what moves during playback:

* **fixed for run** (default): axes and colour scales span every model of the run, so only the star changes;
* **adapt to model**: each view fits the model on screen, and the HR diagram zooms in on the track.

**True size** (Cross-section and 3D model) draws the star to scale relative to its largest radius in the run, with a faint outline of that maximum.

The **3D model** can also show the star rotating (slider ω = Ω/Ω_crit): the Roche shape with gravity darkening of the surface. This is display only; the interior is not recomputed.

For every model the **fundamental radial pulsation mode** is computed from the linear adiabatic wave equation (period, mode shape). When the star lies in the instability strip it is flagged as a **δ Scuti-type** (near the main sequence) or **Cepheid-type** pulsator, and the 3D model pulsates with the computed mode shape. Solar-like oscillation frequencies (ν_max, Δν) come from the asteroseismic scaling relations; Δν is also computed from the interior (sound travel time), and the asymptotic g-mode period spacing ΔΠ₁ for every candidate cavity (connected N² > 0 region). Evolution runs can include step overshoot of a convective core (α_ov, off by default).

Examples:

| Run | Result |
|---|---|
| Sun to 4.57 Gyr | 27 steps, 0.3 s; L 0.42 → 0.52 L☉, X_c 0.70 → 0.51 |
| 1.8 M☉ | δ Scuti on the main sequence (P ≈ 0.05–0.15 d); the convective-core "hook" at 1.4 Gyr |
| 5 M☉ | main sequence to 72 Myr, then crosses the Cepheid strip (P ≈ 1.5–2.6 d at ~1000 L☉) |
| 10 M☉ | reaches core helium burning as a red supergiant |

Every evolution run carries a total-energy check: energy radiated against nuclear energy released and the change of thermal and gravitational energy. For the Sun at 4.57 Gyr it closes to 5 × 10⁻⁴, almost all of it the composition term that ε_grav omits; the numerical part is 10⁻⁶. The fuel accounting (hydrogen burnt × Q_H against the energy radiated) closes to 1%. After the main sequence the analytic physics is only qualitative: there is no degeneracy, ionisation or molecular opacity, so low-mass stars do not climb the red giant branch.

### CLI

```sh
stellar-cli --mass 1 --x 0.70 --z 0.02 -o sun.csv --json sun.json
stellar-cli --sweep 0.5,1,2,5,10,20      # a ZAMS sequence by continuation
stellar-cli --mass 3 -v                  # print every Newton iteration
stellar-cli --mass 1 --evolve --until age --max-age 4.57      # evolve the Sun to its present age
stellar-cli --mass 5 --evolve --until max --track track.csv   # full track as CSV
stellar-cli --mass 1 --z 0.0142 --helium-from-z               # Y = 0.249 + 1.5 Z
stellar-cli --mass 1.8 --light-curve lc.csv                   # synthetic light and RV curve
stellar-cli --mass 1.8 --evolve --overtones 1 --obs star.txt  # best model of the track for photometry
stellar-cli --grid spec.json --out grid/                      # batch grid (JSON spec), resumable
stellar-cli --fit-grid grid/ --obs star.txt --fit-teff 7200:150   # best models across the grid
```

Grid specs, light curves and fits: [docs/about/17-cli.md](docs/about/17-cli.md#model-grids) and
[docs/about/13-pulsations.md](docs/about/13-pulsations.md#light-curves-and-observations).

## Physics and numerics

Code layout: `crates/stellar-core` holds the physics and solver (no GUI dependencies),
`crates/stellar-app` the egui app, and `crates/stellar-cli` the command-line tool.

* **Structure equations** in mass coordinates, with unknowns (ln r, ln P, ln T, L) per mesh point:
  mass continuity, hydrostatic equilibrium, energy generation, and energy transport with
  d ln T / d ln P = ∇.
* **Energy transport:** ∇ = ∇_rad in radiative layers. Where the Schwarzschild criterion
  ∇_rad > ∇_ad holds, ∇ comes from **mixing-length theory** (Kippenhahn, Weigert & Weiss cubic,
  l = α_MLT min(H_P, √(P/Gρ²))). It is ≈ ∇_ad deep inside and superadiabatic near the surface.
* **EOS:** fully ionized ideal gas plus radiation pressure (β, ∇_ad, c_P, δ) by default.
  Selectable: Fermi–Dirac electrons (partial degeneracy and relativity), with H/He ionisation,
  the Pols et al. (1995) pressure-ionisation term and H₂; Paczyński's interpolation for comparison.
* **Opacity:** analytic by default. Electron scattering + Kramers free–free and bound–free (with
  guillotine factor) + H⁻ + a molecular floor. Selectable: OPAL (Iglesias & Rogers 1996) and
  Ferguson et al. (2005) tables for the Grevesse & Noels (1993) mixture with Potekhin's electron
  conduction, embedded in the binary with attribution
  ([`crates/stellar-core/data/README.md`](crates/stellar-core/data/README.md)).
* **Nuclear:** pp chain (with the pp II branching factor ψ) and CNO cycle from the Solar Fusion III
  reaction rates (S(0), S′, S″ integrated over the Gamow peak), analytic triple-α, Caughlan &
  Fowler (1988) ¹²C(α,γ)¹⁶O with carbon and oxygen tracked; screening for all regimes (Chugunov &
  DeWitt 2009 with the electron factor of Potekhin & Chabrier 2012); separate energies per gram of
  hydrogen for pp and CNO.
* **Boundary conditions:** central expansions at m₀ = 10⁻⁶ M, and a grey Eddington photosphere at
  τ = ⅔ at the surface. Selectable: an integrated atmosphere (grey or the Krishna Swamy 1966 solar
  T(τ)) with convection and optically thin elements.
* **Solver:** Henyey relaxation, i.e. Newton–Raphson on the full discretized system.
  * The Jacobian is built from local finite differences and solved with a hand-written banded LU.
  * Corrections are damped.
  * Continuation in (log M, X, Z, α) is used for robustness.
  * The initial model is an n = 3 polytrope scaled by homology.
  * The mesh has 800 points, logarithmic in q near the centre and logarithmic in 1 − q down to
    ~10⁻¹³ near the surface.
* **Self-checks** reported for every model: virial theorem ∫3P/ρ dm / ∫Gm/r dm ≈ 1 and energy
  conservation ∫ε dm / L ≈ 1. Both hold to better than 10⁻³, typically ~10⁻⁵ to 10⁻⁴.

### Accuracy: what to expect

The analytic microphysics gets the **qualitative** structure right:

* radiative core and convective envelope in the Sun
* convective cores above ~1.2 M☉
* CNO dominance above ~1.5 M☉
* fully convective stars at low mass
* massive stars (where electron scattering dominates the opacity) close to detailed ZAMS models

It is **not quantitatively solar**. With X = 0.70 and Z = 0.02 the 1 M☉ model has L ≈ 0.42 L☉,
R ≈ 1.12 R☉ and a thin convective envelope (base at 0.97 R). A detailed ZAMS Sun has L ≈ 0.7 L☉,
R ≈ 0.89 R☉ and its envelope base near 0.71 R. Two things cause this:

* The textbook Kramers opacity is too high in the core and far too low at 10⁵–10⁶ K.
* The EOS has no H/He ionization zones.

With Z = 0.008 the same code reproduces the classic Carroll & Ostlie "StatStar" Sun
(L ≈ 0.83 L☉, T_eff ≈ 5500 K), which confirms the implementation matches the textbook physics.
Also, a ZAMS model is the *young* Sun; the present Sun has evolved for 4.6 Gyr.

## Roadmap

* **Cool-star physics** (stage 4 of [docs/execution-plan.md](docs/execution-plan.md)): tables,
  Fermi–Dirac EOS with ionisation and the integrated atmosphere are in, selectable in the app
  (*Physics*) and the CLI (`--eos`, `--opacity`, `--atmosphere`); the measured effect of each is in
  [docs/physics/11](docs/physics/11-validity-and-roadmap.md).
* **Red-giant physics** (stage 5): remeshing, all-regime screening (weak below Γ = 0.3), C and O
  tracked with ¹²C(α,γ)¹⁶O, electron conduction, thermal neutrinos (`--neutrinos`) and the OPAL
  C/O-rich tables. The *Red giants* preset (CLI `--red-giant`) switches all of it on; "as far as
  possible" runs then climb the red-giant branch and stop at helium ignition in the degenerate core
  (the flash is not modelled). A full 1 M☉ run takes hours with the Fermi–Dirac EOS and has not yet
  been compared with published tracks (plan 5.V).
* **Rotation and mixing by diffusion** (stage 6): rotation in the structure in a spherical
  approximation (`--omega`, checked against the MIST rotating models), and an implicit diffusion step for the composition with
  exponential overshoot (`--f-ov`), the Ledoux criterion with semiconvection (`--ledoux`), rotational
  mixing (`--rotational-mixing`) and gravitational settling (`--settling`); all off by default (app:
  *Rotation Ω/Ω_crit*, *Mixing (evolution)*). Equations and measured effects in
  [docs/physics/05](docs/physics/05-convection-and-mixing.md) and [08](docs/physics/08-rotation.md).
* **Light curves, observations, model grids** (stage 8): synthetic light and radial-velocity curves
  of the radial modes, import and fit of observed photometry, the best model along a track or across
  a batch grid (CLI `--grid`, `--fit-grid`; app tabs *Light curve* and *Model grid*). Linear and
  adiabatic, so the fits constrain mainly the periods; bolometric magnitudes only.
* **Physics after the ZAMS** (stage 9, in progress;
  [docs/execution-plan.md](docs/execution-plan.md#stage-9-physics-after-the-zams)): the Fermi–Dirac
  integrals are tabulated and the solver reuses its Jacobian, so an evolution step with the red-giant
  physics takes about 3 s instead of 34 s (400 points). New options, all off by default: Coulomb
  corrections (`--eos full-coulomb`), the energy form of ε_grav (`--eps-grav-energy`), and
  `--post-ms` (remeshing on Y and ln ρ, time-step limits on L_He, core mass and η_c, predictive
  mixing of growing convective cores, the helium flash followed instead of stopping there), stops at
  the end of core helium burning, the first thermal pulse and carbon ignition (`--until he-end|tp|c-ign`),
  and an evolved-star wind (`--wind-evolved`: Vink et al. 2001, Nugis & Lamers 2000, Blöcker 1995).
  Validation against the SSE fits of Hurley, Pols & Tout (2000) is under way; until it passes, results
  after the main sequence are not quoted as quantitative. Not done yet: the reaction network,
  thermohaline mixing, giant atmospheres, mixed modes of red giants.
* **Web build:** a browser version, with all computation running client side in WebAssembly.
  [docs/web-version.md](docs/web-version.md) covers what blocks it today, the two ways to schedule
  the solver in a browser, the effort and the hosting plan.

## Development notes

* `STAR_MODELS_CAPTURE=<dir>` runs the app non-interactively. It visits every tab, saves a PNG of
  each, then exits. Optional settings for this mode:
  * `STAR_MODELS_THEME=light|dark`
  * `STAR_MODELS_MASS=<M☉>`
  * `STAR_MODELS_PIN=0.5,3` (pre-pinned models)
  * `STAR_MODELS_AXIS=radius|mass|pressure`
  * `STAR_MODELS_TABS=model3d,hr` (only capture these tabs)
  * `STAR_MODELS_3D_ZOOM=surface` (start the 3D view zoomed on the envelope)
  * `STAR_MODELS_ABOUT_SECTION=<n>` (open the About page at section n)
* Equations on the About page are written in LaTeX in `crates/stellar-app/equations/equations.json`. They are
  pre-rendered to SVG with MathJax (glyphs as paths, so no fonts are needed), embedded in the binary, and
  tinted with the theme's text colour at run time (egui_extras SVG loader). After editing the LaTeX, regenerate:
  `cd tools/equations && npm install && npm run render`. This writes `crates/stellar-app/assets/equations/*.svg`
  and the registry `crates/stellar-app/src/equations.rs`. Node.js is only needed for this step, not to build or
  run the app.
* The 3D view is rendered on the CPU: rotation, shading and a depth sort (painter's algorithm) of about
  40k triangles per frame (~2 ms), handed to egui as one mesh with 4× MSAA. Overlays use an exact
  ray test against the cut-away geometry for occlusion. It needs no GPU-specific code, so it carries
  over to a WASM build.
* Chart colors use a validated colorblind-safe categorical palette (`crates/stellar-app/src/theme.rs`).
  The current model is always slot 1, and each pinned model keeps its slot. Sequential color
  scales are single-hue ramps.
