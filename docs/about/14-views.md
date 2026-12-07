# 14. How the views are made

## Colour

* **Lines and points** use a colourblind-safe categorical palette, validated for colour-vision
  deficiencies.
  * The current model is always slot 1 (blue).
  * Each pinned model keeps the slot it received when pinned, so colours never move between models.
  * A legend is always shown; the Compare table lists exact values.
* **Gray bands** mark the convective zones of the current model. Gray is a neutral colour, never a
  series colour.
* **Scale:** during an evolution run, the timeline's Scale switch sets whether axes and colour scales
  stay fixed for the whole run (the default) or adapt to the shown model. See
  [Evolution in time](12-evolution.md#in-the-app).
* **Continuous fields** use single-hue, logarithmic colour scales: orange for temperature, blue for
  density.
  * In 2D views the low end fades towards the background.
  * In 3D, hotter or denser is always brighter.

## Profiles and More profiles

* Logarithmic quantities are plotted as $`\log_{10}`$, with ticks labelled $`10^n`$. When the range is
  narrow, $`2\cdot10^n`$ and $`5\cdot10^n`$ are labelled too.
* Energy generation is hidden where it falls below $`10^{-8}`$ of its peak. Convective velocity is
  drawn only in convective layers.
* The $`\log P`$ axis puts the centre on the left. It helps because the outer 10% of the radius spans
  almost half of the pressure range (46% for the Sun), and the outer 1% still spans about a fifth.
* Propagation diagram: $`N/2\pi`$ where $`N^2 > 0`$, and the Lamb frequencies $`S_1/2\pi`$ and
  $`S_2/2\pi`$, in μHz. Below the plots, the asymptotic $`\Delta\nu`$ and every candidate g-mode cavity
  with its $`\Delta\Pi_1`$.

## Cross-section

A disc split in two halves, coloured by $`\log T`$ (left) and $`\log\rho`$ (right), between the
surface and central values.

* Convective zones are outlined and carry animated rolls whose direction alternates, as in real
  convection cells.
* The hover read-out is interpolated from the profile.

## 3D model

* **Geometry:** the sphere has the octant $`x, y, z > 0`$ removed. The three exposed quarter-discs are
  coloured by $`T`$ or $`\rho`$ from the radial profile.
* **Surface:** the approximate colour of a black body at $`T_{\mathrm{eff}}`$. When the envelope is
  convective, it is mottled by an animated granulation pattern.
* **Core ball:**
  * the convective core, if the star has one smaller than the whole star;
  * otherwise, the sphere that produces 90% of the luminosity.

  It "boils" when convective.
* **Radiative zones:** 180 photon sparks random-walk outward. The number per zone is proportional to
  its face area. Short trails show the zig-zag path of radiative diffusion.
* **Convective zones:** rows of circulating cells about $`0.16\,R`$ deep, at most 40 per row and face.
  Parcels rising (moving outward) are amber; sinking parcels are blue.
* **White arcs:** boundaries between radiative and convective zones.
* **Cut-face colouring by hydrogen $`X`$** (linear scale): hydrogen-rich gas is dark and hydrogen-poor
  gas is light. During evolution the burnt core shows up as a light region (or a light core ball).
* **Pulsation** (models in the instability strip): every layer is drawn at radius
  $`r\,\bigl(1 + A\,\xi(r)\sin\varphi\bigr)`$.
  * $`\xi(r)`$ is the computed fundamental-mode shape, equal to 1 at the surface.
  * $`A = 6\%`$, and one cycle takes 1.6 s.
  * The surface brightens near maximum compression.
  * The legend gives the real period.
* **Rotation, display only** (slider $`\omega = \Omega/\Omega_{\mathrm{crit}}`$, 0–0.95, default 0): the
  star is drawn with the Roche shape of a uniformly rotating star about the vertical ($`y`$) axis, and
  the surface is coloured by the gravity-darkened local $`T_{\mathrm{eff}}`$. $`\theta`$ is measured from
  the rotation axis:

```math
\Omega_{\mathrm{crit}}^{2} = \frac{8\,G M}{27\,R_{\mathrm{pole}}^{3}}, \qquad \frac{1}{x} + \frac{4}{27}\,\omega^{2}\,x^{2}\sin^{2}\theta = 1, \qquad x(\theta) = \frac{R(\theta)}{R_{\mathrm{pole}}} = \frac{3}{\omega\sin\theta}\,\cos\!\left[\frac{\pi + \arccos(\omega\sin\theta)}{3}\right]
```

```math
g_{\mathrm{eff}} = \sqrt{\left(-\frac{G M}{R^{2}} + \Omega^{2} R \sin^{2}\theta\right)^{2} + \left(\Omega^{2} R \sin\theta\cos\theta\right)^{2}}, \qquad T_{\mathrm{eff}}(\theta) \propto g_{\mathrm{eff}}^{\beta}, \qquad \oint \sigma\, T_{\mathrm{eff}}^{4}\, dA = L
```

* Rotation details:
  * The polar radius is the model's radius, and $`M`$ and $`L`$ are the model's; the whole mass acts
    as a point mass (Roche model).
  * $`\beta = 0.25`$ for a radiative envelope (von Zeipel 1924) and 0.08 for a convective one (Lucy
    1967). **auto** uses 0.08 when the model has a convective envelope reaching below $`0.99\,R`$.
  * At $`\omega = 1`$ the equatorial radius would be 1.5 times the polar radius.
  * The surface normal used for shading is along $`-\mathbf{g}_{\mathrm{eff}}`$. Hover the surface for
    the local latitude, radius, $`T_{\mathrm{eff}}`$ and $`g_{\mathrm{eff}}`$; the legend gives
    $`v_{\mathrm{eq}}`$ and the polar and equatorial $`T_{\mathrm{eff}}`$.
  * **Shape only, interior not recomputed:** the structure stays non-rotating, and interior points
    are stretched with the surface for the picture.
* **Rendering:** orthographic projection on the CPU.
  * About 40,000 shaded triangles are depth-sorted every frame (painter's algorithm, about 2 ms).
  * They are drawn as one mesh with 4× multisampling.
  * Overlays use an exact ray test against the cut-away geometry, so they are hidden correctly behind
    the sphere and the core.

> The cross-section and the 3D view are visualisations of a **1D** model. Photon paths, convection
> cells, granulation and boiling are illustrative: their size, shape and speed are not computed, and
> this is not a 3D radiation-hydrodynamics simulation. Animation speeds are illustrative, not to scale. In the Sun a photon needs of order $`10^4`$–$`10^5`$
> years to diffuse out of the radiative zone. Convective turnover takes from minutes (granules) to about
> a month (base of the envelope).

## HR diagram

* **ZAMS line:** connects models at 0.3, 0.4, 0.5, 0.6, 0.7, 0.85, 1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6.5, 8,
  10, 13, 16, 20, 25, 30 and 40 M☉.
  * They are computed in the background with the current $`X`$, $`Z`$, $`\alpha_{\mathrm{MLT}}`$ and
    $`f_{\mathrm{CNO}}`$.
  * Each has 400 mesh points and is reached by continuation from the current model.
* **Axes:** $`T_{\mathrm{eff}}`$ increases to the left, as is conventional.
* **Sun:** the ☉ symbol marks the present-day Sun (5772 K, 1 L☉).
* **Evolutionary track:** joins every step of the current run.
  * Labels mark the ZAMS, the end of the main sequence and the latest age.
  * Hovering over the track shows age, phase, $`X_c`$, radius and pulsation.
* **Shaded band:** the approximate classical instability strip (see
  [Pulsations & oscillations](13-pulsations.md)).

## Time evolution

The plots have one point per computed step, not only the timeline models.

* **Energy-source panel:** shows shares of the surface luminosity.
  * The nuclear shares are the pp/CNO/3α fractions times $`(1 - L_{\mathrm{grav}}/L)`$.
  * The gravitational share is $`\int \varepsilon_{\mathrm{grav}}\,dm \,/\, L`$, so the four add up
    to 1. It can be negative while the star expands.
* **Legends** are drawn next to each panel title.
* **Logarithmic axes** label round values when the range is less than a decade.

## Oscillations

The modes of the shown model, recomputed on a background thread whenever the model or the settings
change (Cowling: a fraction of a second; full equations: several seconds).

* Left: the **échelle diagram**, frequency against frequency modulo $`\Delta\nu`$ (the asymptotic
  $`\Delta\nu`$, adjustable by ±10% to straighten the ridges), one colour per degree. p modes of each
  degree form near-vertical ridges.
* Right: the table of modes (order, frequency, period, Ledoux constant $`C_{nl}`$, normalised inertia
  $`E`$, splitting of the $`m = 1`$ component) and **Export modes CSV**.
* The default range runs from the g mode of order about 20 to the acoustic cut-off.
* **3D** shows the mode's surface pattern $`\mathrm{Re}[Y_l^m(\theta, \phi)\,e^{-i\omega t}]`$ in the 3D model,
  about the vertical (rotation) axis, with the azimuthal order $`m`$ chosen in the tab: outward
  displacement red, inward blue, exaggerated, one cycle per 1.6 s. **Clear** in the 3D tab removes it.

## Light curve

* **Synthetic curve** of the shown model: the radial mode (fundamental, first or second overtone) and
  an optional second mode, recomputed on a background thread when the model changes. Amplitude
  (bolometric semi-amplitude in magnitudes) and the phase of maximum radius are inputs. Left: $`\Delta m`$
  against phase 0–2 (brighter up); right: the radial velocity (receding positive) and $`\delta R/R`$.
  The line above the plots gives each mode's period, $`\delta L/L`$ and $`\delta T_{\mathrm{eff}}/T_{\mathrm{eff}}`$
  per unit $`\xi_s`$, the $`\xi_s`$ needed for the amplitude, and the full radial-velocity amplitude $`2K`$.
* **Observations:** **Import time series…** reads a text or CSV file (time, magnitude or flux,
  optional error; band label). The data are folded at the model period and overlaid on the curve
  with the harmonic fit; the tab reports the amplitude and phase with errors, $`\chi^2_\nu`$,
  $`P_{\mathrm{obs}}/P_{\mathrm{model}}`$, and the strongest period after prewhitening. **Match
  amplitude and phase to the data** sets the model curve to the fit. **Export folded CSV** writes time,
  phase, magnitude, error, fit and residual. Below: the Lomb–Scargle periodogram with the model
  frequencies as dashed lines. The observations stay loaded while models and runs change.
* **Fit along the evolution track** (with a run): optional constraints on $`T_{\mathrm{eff}}`$, $`\log L`$,
  $`\log g`$; $`\chi^2`$ against age with the best model marked; **Show best model** moves the
  timeline to the stored model closest in age. The Petersen diagram ($`P_1/P_0`$ against $`\log P_0`$)
  needs runs with "store overtone periods".

## Model grid

A grid of models with the parameters and physics of the left panel, except the varied ones: each
varied parameter is a range (min, max, step; linear or log, both ends included) or a list of values,
and the points are all combinations. The tab shows the point count before the start, computes ZAMS
models or evolution runs on several worker threads, with a progress bar and **Cancel**; failed points
are listed with the reason. **Open** sets a point's parameters and physics in the left panel and, for
an evolved model, evolves it to that age in the evolution views. **Save spec…** writes the grid as JSON
for the CLI (`--grid`), and **Load grid directory…** reads a grid computed by the CLI.

**Fit across the grid** uses the observations and constraints of the Light curve tab: the 15 best
models, an HR diagram of every model coloured by $`\chi^2`$ (click a model to open it), and the spread
of mass, age and $`Z`$ among the models within $`\Delta\chi^2`$ of the best.

## Compare

A table of global properties for the current and pinned models, plus an overlay of one chosen profile
quantity on the selected x axis.

---
← Previous: [Pulsations & oscillations](13-pulsations.md) · [Contents](README.md) · Next: [Accuracy & limitations](15-limitations.md) →
