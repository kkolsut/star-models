# 15. Accuracy & limitations

The analytic microphysics gets the structure **qualitatively** right:

* a radiative core and convective envelope in Sun-like stars;
* convective cores above about 1.2 M☉, with CNO dominance above about 1.5 M☉;
* deep convective envelopes in low-mass stars;
* massive stars close to detailed models, because their opacity is mostly electron scattering.

It is **not quantitatively solar**. With $`X = 0.70`$ and $`Z = 0.02`$:

| 1 M☉ ZAMS | $`L`$ | $`R`$ | Convective envelope base |
|---|---|---|---|
| This model (analytic physics) | ≈ 0.42 L☉ | ≈ 1.12 R☉ | $`0.97\,R`$ (thin) |
| This model, *Physics › All upgrades* | ≈ 0.65 L☉ | ≈ 0.90 R☉ | $`0.73\,R`$ |
| Detailed ZAMS Sun | ≈ 0.7 L☉ | ≈ 0.89 R☉ | ≈ $`0.73\,R`$ |

This model also has $`T_{\mathrm{eff}} \approx 4380`$ K. The causes were measured by swapping one ingredient at a time (plan 7.7): the opacity tables alone raise L to 0.68 L☉ (the analytic central κ is 1.8 times the OPAL value), the EOS with ionisation alone moves the envelope base to 0.76 R, and the integrated atmosphere changes R by at most 1%. Only all of them together come close: with Physics › All upgrades the same 1 M☉ model has L = 0.648 L☉, R = 0.905 R☉, T_eff = 5444 K and its envelope base at 0.727 R, uncalibrated. That set is about 130 times slower and is not the default (see [`docs/physics/11`](../physics/11-validity-and-roadmap.md)).

*Solar calibration* (Physics › Calibrated Sun, plan 8.6): with all upgrades and gravitational settling,
$`Y_0 = 0.2929`$, $`Z_0 = 0.01967`$ and $`\alpha_{\mathrm{MLT}}`$ = 2.225 give $`L_\odot`$, $`R_\odot`$ and the
surface $`Z/X = 0.0245`$ (Grevesse & Noels 1993) at 4.57 Gyr, $`T_{\mathrm{eff}} = 5772`$ K and the envelope
base at 0.717 R (helioseismic 0.713 R). Settling lowers the surface helium by 0.032 and the metals by
10%, as in standard solar models; $`Y_0`$ is 0.02 above theirs (cause not isolated). Against the published Eggleton-code grid (Tout et al. 1996, Hurley et al. 2000; plan 7.9) the full set gives ZAMS luminosities within 7% and radii within 4% for 0.5–20 M☉, and main-sequence lifetimes 8–19% shorter (that grid includes core overshoot, which is off here by default).

With $`Z = 0.008`$ the same physics reproduces the classic StatStar Sun of Carroll & Ostlie
($`L \approx 0.83\,L_\odot`$, $`T_{\mathrm{eff}} \approx 5500`$ K). This confirms that the
implementation is consistent with the textbook formulas. This is a check of the code (verification),
not a validation against the real Sun.

The numerical checks (virial, energy, residuals, mesh refinement, time-step convergence) show that the
equations are solved accurately. They say nothing about how realistic the physics is.

## Evolution

* **Lifetimes:** main-sequence lifetimes follow the model luminosities.
  * The analytic Sun is underluminous (0.42 L☉ at the ZAMS), so it burns slowly. It leaves the main
    sequence after about 15.1 Gyr instead of about 10 Gyr.
  * Intermediate-mass and massive stars come out within about 25% of detailed models:

    | Mass | This model | Detailed models |
    |---|---|---|
    | 1.8 M☉ | 1.32 Gyr | roughly 1.2–1.5 Gyr |
    | 5 M☉ | 72 Myr | roughly 90–100 Myr |
* **After the main sequence** the results are qualitative.
  * Without electron degeneracy, hydrogen and helium ionisation or molecular opacities, low-mass stars
    do not climb the red giant branch.
  * Instead they cool towards 2600 K at roughly constant luminosity. The helium flash cannot occur, and
    runs stop there.
* **Burning shell:** the hydrogen-burning shell after the main sequence is thin in mass.
  * Global results are converged at 800 points: for the 5 M☉ crossing, $`L`$ is within 0.2% of the
    3000-point value.
  * More mesh points resolve the shell's profile better.
* **Core overshoot** (step $`\alpha_{\mathrm{ov}}`$ or exponential $`f`$) acts on the mixing only and is
  off by default; its value is a calibration, not a prediction.
* **Semiconvection, rotational mixing and settling** are options of the diffusion step (off by
  default). Their coefficients are order-of-magnitude prescriptions with calibrated efficiency factors.
  Rotation in the structure is a spherical approximation: against the MIST rotating models (ω = 0.4–0.8)
  it gets ΔR right to 0.9 percentage points but overestimates the drop in L by up to 1.6 points. Settling has no
  radiative levitation.
* **Mass loss** (off by default) uses two fitted rates: de Jager et al. (1988) in its linear form,
  times a metallicity factor taken from Vink et al. (2001), above 8000 K, and Reimers below. The
  combination, the step at 8000 K and the efficiency factor are choices, not predictions; real
  hot-star winds depend on more than $`L`$, $`T_{\mathrm{eff}}`$ and $`Z`$. Reimers' $`\eta`$ is
  calibrated on low-mass red giants, which this model does not reach. No Wolf–Rayet,
  luminous-blue-variable or dust-driven winds.
* **Pulsation:** the period is computed, but driving is not. The instability strip is an empirical band,
  so stars are flagged by position, not by a stability analysis.
* **Light curves** are linear and adiabatic: a sinusoid per mode with free amplitude and phase,
  bolometric only, without the phase lag between light and radius of real pulsators. Fits to
  photometry constrain mainly the period; $`T_{\mathrm{eff}}`$, $`L`$ or $`\log g`$ are needed to pin the model.

## Not modelled

* Partial ionisation of H and He (Saha equation), which affects the convective envelopes of cool stars.
* Electron degeneracy and Coulomb interactions, which matter below about 0.4 M☉.
* Tabulated opacities (OPAL/OP, low-temperature molecular tables) and detailed model atmospheres; a grey
  Eddington atmosphere is used instead.
* Rotation beyond the spherical approximation (distorted shells, magnetic braking, rotationally
  enhanced winds), magnetic fields, radiative levitation and non-adiabatic oscillations (mode driving and damping).
* Very massive stars (above about 50 M☉) approach the Eddington limit, where this simple treatment
  becomes crude.
* General relativity. The structure equations are Newtonian; the relativistic corrections are
  $`GM/(Rc^2) \approx 2\times10^{-6}`$ for the Sun and $`1.2\times10^{-5}`$ for 60 M☉, below the
  discretisation error. The gravitational redshift of the surface light is reported as an output
  (636 m/s for 1 M☉ at 1 R☉).
* The helium flash. With the full red-giant physics (Physics › Red giants, CLI `--red-giant`:
  Fermi–Dirac EOS, conduction, thermal neutrinos, all-regime screening) "as far as possible" runs climb
  the red-giant branch and stop at helium ignition in the degenerate core ($`L_{\mathrm{He}} \ge 10`$
  L☉ with $`\eta_c > 1`$); with any piece missing they stop when the core becomes degenerate
  ($`\eta_c > 1`$). The flash itself, and the core mass and luminosity at the tip as quantitative
  predictions, are not validated (open item 5.V: a full run takes many hours with the Fermi–Dirac EOS).

## Planned

* Physics after the main sequence (stage 9 of the [execution plan](../execution-plan.md#stage-9-physics-after-the-zams)):
  a fast tabulated Fermi–Dirac EOS with Coulomb corrections, a reaction network, the composition term
  of $`\varepsilon_{\mathrm{grav}}`$, an adaptive mesh and convective boundaries for growing cores; then
  the helium flash, core helium burning, the early AGB and massive stars to carbon ignition, each
  validated against published tracks. Until then results after the main sequence are qualitative.
* A web version (see [the web version notes](../web-version.md)).

> Use the app to understand how stars are built and how their structure depends on mass and
> composition, not for precision work.

---
← Previous: [How the views are made](14-views.md) · [Contents](README.md) · Next: [Constants & units](16-constants.md) →
