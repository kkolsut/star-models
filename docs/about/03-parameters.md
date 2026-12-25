# 3. Input parameters

These parameters define a model. The ranges are those of the sliders in the left panel; the app also
shows each current value.

| Parameter | Symbol | Default | Range |
|---|---|---|---|
| Mass | $`M`$ [M☉] | 1.0 | 0.1 – 100 (logarithmic) |
| Hydrogen mass fraction | $`X`$ | 0.70 | 0 – $`(1 - Z)`$ |
| Metallicity | $`Z`$ | 0.02 | 0.0001 – 0.1 (logarithmic) |
| Helium mass fraction | $`Y`$ | derived | $`Y = 1 - X - Z`$ |
| Helium follows metallicity (checkbox) | – | off | sets $`X`$ from $`Z`$ |
| Mixing-length parameter | $`\alpha_{\mathrm{MLT}}`$ | 1.8 | 0.3 – 3.0 |
| CNO fraction of $`Z`$ (Advanced) | $`f_{\mathrm{CNO}}`$ | 0.7 | 0 – 1 |
| Core overshoot (Advanced) | $`\alpha_{\mathrm{ov}}`$ | 0 (off) | 0 – 0.5 |
| Mesh points (Advanced) | $`N`$ | 800 | 200 – 3000 (logarithmic) |
| Equation of state (Physics) | – | ideal | ideal, degenerate, ionisation, full, full + Coulomb, Paczyński |
| Opacity (Physics) | – | analytic | analytic, tables |
| Atmosphere (Physics) | – | grey | grey, integrated, Krishna Swamy |

## Mass $`M`$

The total mass of the star; it determines almost everything else.

* Low-mass stars are cool, dim and small, with deep convective envelopes. At the lowest masses they are
  fully convective.
* Above about 1.2 M☉ a convective core appears and the CNO cycle takes over from the pp chain.
* Massive stars are hot and luminous, and partly supported by radiation pressure ($`\beta < 1`$).

Below about 0.4 M☉ electron degeneracy and non-ideal gas effects matter. They are not modelled, so
results there are qualitative only.

## Hydrogen mass fraction $`X`$

The fraction of the mass in hydrogen. More hydrogen lowers the mean molecular weight $`\mu`$, which
makes the star dimmer and cooler at a given mass. $`X`$ also enters:

* the pp-chain rate ($`\propto X^2`$);
* the CNO rate ($`\propto X`$);
* the electron-scattering opacity $`0.2\,(1 + X)`$.

## Metallicity $`Z`$

The fraction of the mass in all elements heavier than helium.

* $`Z`$ controls the bound–free and H⁻ opacities. A higher $`Z`$ makes the star more opaque: dimmer,
  cooler and larger, with a deeper convective envelope.
* $`Z`$ also sets the abundance of the CNO catalysts.

## Helium mass fraction $`Y`$

Not set directly: it is whatever mass is left after hydrogen and metals, $`Y = 1 - X - Z`$.

**Helium follows metallicity** (checkbox under the sliders; CLI `--helium-from-z`). Galaxies enrich
helium together with metals. With the box ticked, $`Y`$ follows $`Z`$ as in the MIST models (Choi et
al. 2016), and the $`X`$ slider follows $`Z`$:

```math
Y = Y_p + \frac{\Delta Y}{\Delta Z}\,Z, \qquad Y_p = 0.249, \quad \frac{\Delta Y}{\Delta Z} = 1.5, \qquad X = 1 - Y - Z
```

$`Y_p`$ is the primordial helium abundance. At $`Z = 0.0142`$ this gives the protosolar $`X = 0.7155`$
(the AGSS09 preset has 0.7154). It is an input mode only; the physics does not change. Measurements of
$`Y_p`$ are now about 0.004 lower (0.245); with the same protosolar anchor the slope would be 1.76.

## Mixing-length parameter $`\alpha_{\mathrm{MLT}}`$

In mixing-length theory a convective blob travels a distance $`\ell = \alpha_{\mathrm{MLT}}\,H_P`$
before it dissolves into its surroundings. $`H_P`$ is the pressure scale height (bounded near the
centre, see [Energy transport](08-energy-transport.md)).

* $`\alpha_{\mathrm{MLT}}`$ only matters where convection is inefficient: in the superadiabatic layers
  just below the photosphere of stars with convective envelopes.
* There, a larger $`\alpha_{\mathrm{MLT}}`$ means more efficient convection, a smaller radius and a
  higher $`T_{\mathrm{eff}}`$.
* Deep convection is almost exactly adiabatic, whatever the value of $`\alpha_{\mathrm{MLT}}`$.

Real solar models calibrate $`\alpha_{\mathrm{MLT}} \approx 1.7\text{–}2.2`$ to match the Sun.

## Rotation $`\Omega/\Omega_{\mathrm{crit}}`$

Default 0 (no rotation) · range 0–0.8 · CLI `--omega`. Solid rotation of the ZAMS model at
$`\Omega = \omega\,\Omega_{\mathrm{crit}}`$, $`\Omega_{\mathrm{crit}}^2 = 8GM/(27R^3)`$, in the spherical
approximation of [Structure equations](06-structure-equations.md#rotation-option). Rotation supports
part of the weight: the star is slightly larger and fainter. During evolution radiative shells keep
their angular momentum, mixed zones rotate as solid bodies, a wind removes the angular momentum of the
lost layers; no magnetic braking. Illustrative: not validated against detailed rotating models.

## CNO fraction of $`Z`$: $`f_{\mathrm{CNO}}`$ (Advanced)

The fraction of the metals that is carbon, nitrogen and oxygen. The CNO-cycle rate uses
$`X_{\mathrm{CNO}} = f_{\mathrm{CNO}}\,Z`$. It only matters for stars hot enough to burn hydrogen via
the CNO cycle.

## Core overshoot $`\alpha_{\mathrm{ov}}`$ (Advanced)

Step overshoot of a convective core, used by evolution runs only. Before each mixing step the
convective core is extended from its Schwarzschild boundary $`r_{\mathrm{cc}}`$ to
$`r_{\mathrm{ov}} = r_{\mathrm{cc}} + \alpha_{\mathrm{ov}}\min(H_P(r_{\mathrm{cc}}), r_{\mathrm{cc}})`$, and
the whole region is mixed (see [Evolution in time](12-evolution.md#composition)).

* Mixing only: the temperature gradient in the extension stays radiative, so a ZAMS model does not
  change.
* A larger $`\alpha_{\mathrm{ov}}`$ feeds more hydrogen into the core and lengthens the main sequence of
  stars with convective cores. Stars without one are not affected.
* Calibrations for intermediate-mass stars give $`\alpha_{\mathrm{ov}} \approx 0.2`$, with a dependence
  on mass; the value is not universal.

## Mixing (evolution)

Options of evolution runs, all off by default. Any of them replaces instant mixing by the diffusion
step of [Evolution in time](12-evolution.md#mixing-by-diffusion-options). They do not change a ZAMS
model.

| Control | CLI | Default · range | Meaning |
|---|---|---|---|
| Diffusion | `--diffusion` | off | mix by diffusion with $`D_{\mathrm{conv}} = \tfrac13 v_{\mathrm{conv}}\ell`$ |
| Exponential overshoot $`f`$ | `--f-ov` | 0 (off) · 0–0.1 | Herwig (2000) overshoot at every convective boundary; $`f \approx 0.016`$ is typical for intermediate-mass stars |
| Overshoot below the envelope $`f`$ | `--f-ov-env` | 0 (as $`f`$) · 0–0.15 | exponential overshoot at the base of the convective envelope only; the third dredge-up on the AGB depends on it |
| Overshoot at pulses $`f`$ | `--f-ov-pulse` | 0 (as $`f`$) · 0–0.1 | exponential overshoot at the base of the convective zone of a thermal pulse only; deepens the third dredge-up (NuGrid models: 0.008) |
| Overshoot $`f_0`$ | `--f0-ov` | 0.005 · 0–0.05 | reference point $`f_0 H_P`$ inside the zone (no sourced value) |
| Overshoot cut-off | `--d-ov-min` | 10⁻² cm² s⁻¹ | $`D_{\mathrm{ov}}`$ below it is set to 0 (Herwig 2000) |
| Ledoux criterion | `--ledoux` | off | convective only where $`\nabla_{\mathrm{rad}} > \nabla_{\mathrm{L}}`$; semiconvective layers mixed slowly |
| Semiconvection $`\alpha_{\mathrm{sc}}`$ | `--alpha-sc` | 0.04 · 0–1 | efficiency of Langer et al. (1983) |
| Rotational mixing | `--rotational-mixing` | off | Eddington–Sweet circulation and shear (Heger et al. 2000); needs $`\Omega/\Omega_{\mathrm{crit}} > 0`$ |
| $`f_c`$, $`f_\mu`$ | `--f-c`, `--f-mu` | 0.01, 0 · 0–1 | share of rotational mixing given to the composition; weight of composition gradients |
| Gravitational settling | `--settling` | off | helium and metals sink (Thoul et al. 1994); for stars with convective envelopes |

## Mesh points $`N`$ (Advanced)

The number of points of the mass grid (see [Numerical method](10-numerical-method.md)). More points
give a more accurate but slower solution. Doubling from 800 to 1600 changes $`L`$ and $`R`$ of the
Sun by 4×10⁻⁵ and its central values by 5×10⁻⁵ (second-order convergence, measured in track V.2;
see [Numerical method](10-numerical-method.md)).

## Physics (equation of state, opacity, atmosphere)

* **Equation of state** (default ideal · ideal / degenerate / ionisation / full / full + Coulomb / Paczyński). ideal: fully ionised ideal gas + radiation. degenerate: Fermi–Dirac electrons, fully ionised. ionisation: + H and He ionisation equilibrium (no pressure ionisation: comparison only). full: + pressure ionisation (Pols et al. 1995) and H₂, the version for cool and low-mass stars. full + Coulomb: + the Coulomb free energy of the ions (Potekhin & Chabrier 2000; plan P.2). Paczyński: interpolation formula, comparison only. The Fermi–Dirac EOSs are much slower (see Microphysics). CLI --eos.
* **Opacity** (default analytic · analytic / tables). analytic: Kramers + H⁻ + electron scattering. tables: OPAL and Ferguson et al. (2005) tables for the Grevesse & Noels (1993) mixture, with electron conduction. With the tables set the CNO fraction of Z to 0.709 (the mixture's). CLI --opacity.
* **Atmosphere** (default grey · grey / integrated / Krishna Swamy). grey: Eddington photosphere with one κ (τ = 2/3). integrated: grey T(τ), integrated with the local κ and convection. Krishna Swamy: the solar T(τ) relation, fit at τ = 3.1 (blends into grey above about 8000 K). CLI --atmosphere.

Physics presets: **Analytic (default)**, **All upgrades** (full EOS, tables, Krishna Swamy
atmosphere) and **Calibrated Sun** (all upgrades with $`X = 0.6994`$, $`Z = 0.01714`$,
$`\alpha_{\mathrm{MLT}} = 2.020`$, CNO fraction 0.709: $`L_\odot`$ and $`R_\odot`$ at 4.57 Gyr), and for later phases **Red giants** (all upgrades with
thermal neutrinos) and **Post-main sequence** (red giants with Coulomb corrections; also switches on the
[options for runs past the main sequence](12-evolution.md#after-the-main-sequence)). Changing the
physics discards the current model and evolution run.

## Presets

| Preset | Values |
|---|---|
| **Sun (X 0.70, Z 0.02)** | 1 M☉, the classic textbook solar composition, $`\alpha_{\mathrm{MLT}} = 1.8`$, $`f_{\mathrm{CNO}} = 0.7`$ |
| **Sun AGSS09** | the same, with the protosolar composition of Asplund et al. (2009): $`X = 0.7154`$, $`Z = 0.0142`$ |

## Evolution settings

**Start on the pre-main sequence** (off by default): a new run starts from a large, fully convective
star contracting homologously (an $`n = 1.5`$ polytrope with $`T_c = 10^6`$ K) instead of the ZAMS and
follows the contraction down to the ZAMS; the age counts from the start of the contraction (see
[Evolution in time](12-evolution.md#pre-main-sequence-contraction)).

**Stop at** offers four choices, five with a pre-main-sequence start:

* the ZAMS ($`L_{\mathrm{nuc}}/L \ge 0.99`$; only with a pre-main-sequence start);
* the end of the main sequence ($`X_c < 10^{-3}`$, the default);
* as far as possible;
* the end of core helium burning ($`Y_c < 10^{-3}`$; needs Physics › Red giants and, for low-mass
  stars, the post-main-sequence options);
* a given age in Gyr (default 4.57).

**Post-main-sequence options** (off by default; stage 9): remeshing also on $`Y`$ and $`\ln\rho`$ with
a larger point budget, the energy form of $`\varepsilon_{\mathrm{grav}}`$ (includes the composition
term), time-step limits on $`L_{\mathrm{He}}`$, the helium-core mass and $`\eta_c`$, predictive mixing at
the edge of convective cores, and the helium flash followed with small steps instead of stopping at
helium ignition (see [Evolution in time](12-evolution.md)). CLI `--post-ms`.

**Mass loss (wind)** is off by default. When on, the star loses mass at the de Jager et al. (1988)
rate times $`(Z/0.019)^{0.69}`$ for $`T_{\mathrm{eff}} \ge 8000`$ K and the Reimers (1975) rate below
(see [Evolution in time](12-evolution.md#mass-loss)):

| Setting | Default | Range | Meaning |
|---|---|---|---|
| **efficiency** | 1 | 0–10 | factor applied to both rates |
| **Reimers η** | 0.477 | 0–5 | McDonald & Zijlstra (2015), calibrated on low-mass red giants; an extrapolation for other stars |

They apply to the next **Evolve** or **Continue**.

The time-step controls are fixed (see [Evolution in time](12-evolution.md)). The mesh-points setting
also applies to evolution: more points resolve the thin hydrogen-burning shell after the main sequence
better.

## Display settings (they do not change the model)

| Setting | Effect |
|---|---|
| **x axis** | $`r/R`$ (fractional radius), $`m/M`$ (fractional mass, the solver's own coordinate) or $`\log P`$ (pressure, centre on the left) |
| **Overlay quantity** (Compare) | which profile is overlaid for all models |
| **3D:** cut faces, core as sphere, animate, speed, auto-rotate, zoom | see [How the views are made](14-views.md) |
| **3D:** rotation $`\omega = \Omega/\Omega_{\mathrm{crit}}`$ (0–0.95, default 0) and $`\beta`$ (auto, 0.25, 0.08) | Roche shape and gravity darkening of the surface, display only: the interior is not recomputed |
| **Cross-section:** animate convection cells | turns the cell animation on or off |

---
← Previous: [Quick start & usage](02-usage.md) · [Contents](README.md) · Next: [Results: global quantities](04-results.md) →
