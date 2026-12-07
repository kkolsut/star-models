# 13. Pulsations & oscillations

## Radial pulsation modes

The fundamental radial mode is computed for every model: the ZAMS model and every model of an evolution
run. It comes from the linear adiabatic wave equation, where $`\xi`$ is the relative radial
displacement and $`p`$ the relative pressure perturbation:

```math
\frac{d\xi}{dm} = -\frac{3\xi + p/\Gamma_1}{4\pi r^3\rho}, \qquad \frac{dp}{dm} = \frac{G m}{4\pi r^4 P}\left[\left(4 + \frac{\omega^2 r^3}{G m}\right)\xi + p\right], \qquad \xi = \frac{\delta r}{r},\; p = \frac{\delta P}{P}
```

```math
3\xi + \frac{p}{\Gamma_1} = 0 \;\; (\text{centre}), \qquad p + (4 + \Omega^2)\,\xi = 0,\;\; \xi = 1 \;\; (\text{surface}), \qquad \Omega^2 = \frac{\omega^2 R^3}{G M}
```

*First adiabatic exponent* (ideal gas + radiation)

```math
\Gamma_1 = \left(\frac{\partial\ln P}{\partial\ln\rho}\right)_{\!s} = \frac{32 - 24\beta - 3\beta^2}{24 - 21\beta}
```

* The dimensionless eigenvalue $`\Omega^2`$ is an extra unknown of the boundary-value problem.
* It is solved with the same Henyey method as the structure, with three unknowns per mesh point:
  $`(\xi, p, \Omega^2)`$.
* The fundamental mode is the solution without nodes in $`\xi`$.
* During evolution the previous model's mode is the starting guess, which keeps the solver on the
  fundamental branch.
* At the midpoints between mesh points $`r`$, $`P`$ and $`\rho`$ are geometric means, as in the
  structure solver.
* The surface condition treats the photosphere as a perfect reflector. That holds when the mode
  frequency is well below the acoustic cut-off of the atmosphere; the ratio is reported with every
  mode, and a warning appears above 0.5:

```math
\omega_{\mathrm{ac}} = \frac{c_s}{2 H_P} \ \ \text{at the photosphere}, \qquad \text{flagged if } \omega/\omega_{\mathrm{ac}} > 0.5
```

For the ZAMS Sun $`\omega/\omega_{\mathrm{ac}} = 0.095`$.

Period and pulsation constant:

```math
\Pi = \frac{2\pi}{\omega}, \qquad Q = \Pi\,\sqrt{\frac{\bar\rho}{\bar\rho_\odot}}
```

**Validation.** For a uniform-density sphere the solver reproduces the exact result

```math
\Omega^2 = 3\Gamma_1 - 4 \qquad \text{(uniform-density sphere, } \xi = \text{const)}
```

and its overtones (Pekeris 1938), which the library computes with a given number of nodes:

```math
\Omega_k^2 = \Gamma_1\,(k + 1)(2k + 3) - 4 \qquad \text{(uniform-density sphere, } k \text{ nodes)}
```

to $`10^{-3}`$ for $`k = 0`$–3. Polytropes of index 1.5 and 3 give fundamental $`\Omega^2 = 2.706`$ and
9.254, in agreement to $`10^{-4}`$ with an independent calculation (the same equation solved by
shooting in Lane–Emden variables). Doubling the mesh from 800 to 1600 points changes the solar period
by $`4\times10^{-5}`$. The ZAMS Sun's fundamental radial mode comes out at 1.00 hours. This mode is not observed in the
Sun; the standard solar model Model S (Christensen-Dalsgaard et al. 1996) gives 64.6 minutes
(258 μHz). The agreement is partly a coincidence, since the model Sun has $`R = 1.12\,R_\odot`$.

## Non-radial modes

The **Oscillations** tab computes the adiabatic modes of degree $`l = 0`$–3 of the shown model (plans
9.1, 9.2). The equations are written in the dimensionless variables of Dziembowski (1971), set up
from Christensen-Dalsgaard (2014, eqs. 4.61–4.68):

```math
y_1 = \frac{\xi_r}{r},\quad y_2 = \frac{1}{g r}\left(\frac{p'}{\rho} + \Phi'\right),\quad y_3 = \frac{\Phi'}{g r},\quad y_4 = \frac{1}{g}\frac{d\Phi'}{dr}, \qquad x = \frac{r}{R},\quad \bar\omega^2 = \frac{\omega^2 R^3}{G M}
```

```math
V_g = \frac{g r \rho}{\Gamma_1 P},\qquad U = \frac{4\pi r^3\rho}{m},\qquad c_1 = \frac{(r/R)^3}{m/M},\qquad A^* = \frac{r N^2}{g}
```

```math
\begin{aligned} x\frac{dy_1}{dx} &= (V_g - 3)\,y_1 + \left[\frac{l(l+1)}{c_1\bar\omega^2} - V_g\right] y_2 + V_g\,y_3 \\ x\frac{dy_2}{dx} &= (c_1\bar\omega^2 - A^*)\,y_1 + (A^* - U + 1)\,y_2 - A^* y_3 \\ x\frac{dy_3}{dx} &= (1 - U)\,y_3 + y_4 \\ x\frac{dy_4}{dx} &= U A^* y_1 + U V_g\,y_2 + \left[l(l+1) - U V_g\right] y_3 - U y_4 \end{aligned}
```

```math
c_1\bar\omega^2 y_1 - l\,y_2 = 0,\;\; y_4 - l\,y_3 = 0 \;\;(\text{centre}), \qquad y_1 - y_2 + y_3 = 0,\;\; U y_1 + (l+1)\,y_3 + y_4 = 0 \;\;(\text{surface})
```

* The **Cowling approximation** (default, fast) drops $`\Phi'`$ and keeps $`y_1`$, $`y_2`$; the **full
  problem** keeps all four.
* Radial modes ($`l = 0`$) always use the full equations with the radial central condition
  ($`3\xi + \delta P/(\Gamma_1 P) = 0`$, $`y_4 = 0`$); they agree with the radial solver to $`10^{-6}`$.
* On the model mesh the solution is carried across each interval by the matrix exponential of the
  mean coefficient matrix (second-order Magnus scheme):

```math
y_{k+1} = \exp\!\left[\tfrac12\left(\ln x_{k+1} - \ln x_k\right)\left(\mathsf{M}_k + \mathsf{M}_{k+1}\right)\right] y_k
```

* Modes are the zeros of a matching determinant at $`r \approx R/2`$ between the solutions regular at
  the centre ($`Y_c`$) and at the surface ($`Y_s`$). The starting vectors are continuous in $`\omega`$ and
  are rescaled only by positive factors, so the determinant has no poles and every sign change is a
  mode:

```math
\mathcal{D}(\bar\omega) = \det\left[\,Y_c(x_f)\;\middle|\;Y_s(x_f)\,\right], \qquad x_f \approx \tfrac12
```

* The frequency scan steps by a quarter of the local asymptotic spacing ($`\Delta\nu`$ for p modes,
  $`\Delta\Pi_l`$ for g modes); roots are refined by Brent's method. The eigenfunction is the null vector of
  the banded system of the same difference equations (inverse iteration).
* Each mode is labelled by its radial order $`n = n_p - n_g`$ from the zeros of $`\xi_r`$
  (Eckart–Scuflaire–Osaki): p modes $`n > 0`$, the f mode $`n = 0`$, g modes $`n < 0`$; radial modes are
  numbered from 1. A jump in $`n`$ between neighbouring modes triggers a finer scan; orders still
  missing are listed. In the full problem the scheme can mislabel low-order dipole modes.

**Checks.** The $`n = 2`$ polytrope (Cowling, $`l = 2`$) reproduces Robe's (1968) frequencies g₆ … p₆ to
$`5\times10^{-4}`$; the $`n = 3`$ polytrope (full) agrees with published values to $`8\times10^{-5}`$. In the
ZAMS Sun high-order p modes are spaced 1.5% closer than the asymptotic $`\Delta\nu`$ and high-order dipole
g modes 4% closer than $`\Delta\Pi_1`$, as expected at order 15–25. The Cowling approximation is several
percent off for low-order modes (14% in $`\omega^2`$ for p₁ of the $`n = 3`$ polytrope, $`l = 2`$) and
approaches the full result slowly with order.

### Rotational splitting

Rotation splits a mode into $`2l + 1`$ components ($`m = -l \dots l`$, $`m > 0`$ prograde). To first order in
$`\Omega`$ the Ledoux constant $`C_{nl}`$, computed from the eigenfunctions, sets the splitting (plan 9.8).
For a model with rotation in the structure the kernel integral over $`\Omega(r)`$ is used; otherwise a
solid rotation rate entered in the tab (the display value $`\Omega/\Omega_{\mathrm{crit}}`$) gives an
illustrative splitting.

```math
C_{nl} = \frac{\int_0^M \left(2\,\xi_r\,\xi_h + \xi_h^{2}\right) dm}{\int_0^M \left[\xi_r^{2} + l(l+1)\,\xi_h^{2}\right] dm}, \qquad \xi_h = \frac{r\,y_2}{c_1\bar\omega^2}
```

```math
\delta\nu_{nlm} = m\,(1 - C_{nl})\,\frac{\Omega}{2\pi} \;\;(\text{solid}), \qquad \delta\nu_{nlm} = \frac{m}{2\pi}\int_0^M K_{nl}(r)\,\Omega(r)\,dm \;\;(\Omega(r))
```

$`C_{nl} \to 0`$ for high-order p modes and $`\to 1/[l(l+1)]`$ for high-order g modes (0.006 and 0.494 for
$`l = 1`$ at orders 24 and 20 in the ZAMS Sun). Second-order effects (centrifugal distortion) are not
included.

## Light curves and observations

The **Light curve** tab turns the radial modes of the shown model into a light curve, compares it with
observed photometry and finds the model of an evolution run or a grid that fits best (plans O.1–O.3,
O.5).

**Synthetic curve.** A radial mode with surface displacement $`\xi_s = \delta R/R`$ changes the
surface temperature adiabatically and the luminosity through $`L = 4\pi R^2 \sigma T_{\mathrm{eff}}^4`$;
with the surface condition $`\delta P/P = -(4 + \Omega^2)\,\xi_s`$:

```math
\frac{\delta T_{\mathrm{eff}}}{T_{\mathrm{eff}}} = \nabla_{\mathrm{ad}}\,\frac{\delta P}{P}, \qquad \frac{\delta L}{L} = 2\,\xi_s + 4\,\frac{\delta T_{\mathrm{eff}}}{T_{\mathrm{eff}}} = \left[2 - 4\nabla_{\mathrm{ad}}\,(4 + \Omega^2)\right]\xi_s
```

The fundamental, an overtone, or the sum of two modes are shown over phase 0–2 of the first mode's
period, as the bolometric magnitude and the radial velocity:

```math
\xi_s(t) = a\cos 2\pi\!\left(\frac{t}{\Pi} - \varphi_0\right), \qquad \Delta m_{\mathrm{bol}} = -\frac{2.5}{\ln 10}\,\frac{\delta L}{L}, \qquad v_{\mathrm{rad}} = -\frac{1}{p}\,\frac{dR}{dt}
```

$`p`$ is the projection factor (1.36 by default, Nardetto et al. 2004). Linear theory fixes neither
the amplitude $`a`$ nor the zero phase $`\varphi_0`$; both are inputs (the amplitude is entered as
the bolometric semi-amplitude in magnitudes). For the fundamental mode of a 1.8 M☉ ZAMS model
($`\nabla_{\mathrm{ad}} \approx 0.4`$ at the surface, $`\Omega^2 \approx 11.8`$)
$`\delta L/L \approx -23\,\xi_s`$, so 0.2 mag needs $`\xi_s \approx 0.008`$: the star is
brightest when it is smallest.

**Observations.** A time series (time in HJD or BJD, magnitude or flux, optional error) is folded at
the model period and fitted by linear least squares with a harmonic series:

```math
m(t) = m_0 + \sum_{j}\sum_{k=1}^{H}\left[a_{jk}\cos\frac{2\pi k (t - T_0)}{P_j} + b_{jk}\sin\frac{2\pi k (t - T_0)}{P_j}\right], \qquad \varphi = \mathrm{frac}\!\left(\frac{t - T_0}{P}\right)
```

The fit gives the mean, amplitude and phase of each harmonic with errors from the covariance matrix,
the residuals and $`\chi^2_\nu`$. The generalised Lomb–Scargle periodogram (Zechmeister & Kürster
2009) gives the observed period $`P_{\mathrm{obs}}`$; its peak is refined by minimising $`\chi^2(P)`$, and
$`\sigma_P`$ comes from the curvature ($`\Delta\chi^2 = 1`$). After subtracting that period, the
strongest remaining period is reported (double-mode stars). Without an error column every error is set
to the rms residual at $`P_{\mathrm{obs}}`$.

**Fit along a track or a grid.** For every model the data are fitted at the model's period(s) with
free mean, amplitude and phase; optional constraints on $`T_{\mathrm{eff}}`$, $`\log L`$ and $`\log g`$
are added:

```math
\chi^2 = \sum_i \left(\frac{m_i - m(t_i;\,P_{\mathrm{model}})}{\sigma_i}\right)^{\!2} + \sum_c \left(\frac{x_c - x_{c,\mathrm{obs}}}{\sigma_c}\right)^{\!2}
```

The observed signal can be the fundamental mode, an overtone, or both (double-mode). Overtone
periods are stored per model only when asked for (Evolution › store overtone periods; CLI
`--overtones`). The best model of a run is marked on a plot of $`\chi^2`$ against age, and the
Petersen diagram ($`P_1/P_0`$ against $`P_0`$) shows the track with the observed period ratio.
Across a grid (Model grid tab, CLI `--fit-grid`) the models are ranked, the HR diagram is coloured by
$`\chi^2`$, and the spread of mass, age and $`Z`$ among the models within $`\Delta\chi^2`$ of the
best measures how degenerate the fit is ($`\Delta\chi^2`$ of 1σ for the varied parameters plus the
age, scaled by $`\chi^2_\nu`$ when that exceeds 1).

**Limits.** The modes are adiabatic and linear: the curve is a sinusoid per mode, and the phase lag
between light and radius of real Cepheids and RR Lyrae stars (from the non-adiabatic outer layers) is
not reproduced. A fit therefore constrains mainly the period(s); $`T_{\mathrm{eff}}`$, $`L`$ or $`\log g`$
must be added to pin the model. Magnitudes are bolometric; there are no bolometric corrections for
photometric bands yet. Which modes are excited is not predicted. Because $`\chi^2`$ of a long time
series changes on the scale $`P^2/T_{\mathrm{span}}`$ in period, the minimum along a track is only as
sharp as the spacing of its models (there is no interpolation between models).

## What is calculated and what is not

| | |
|---|---|
| **Calculated** | the fundamental adiabatic radial mode: period, $`\Omega^2`$, $`Q`$ and the mode shape $`\xi(r)`$ |
| **Empirical inference** | membership of the instability strip, from the model's position in the HR diagram |
| **Scaling relations** | $`\nu_{\max}`$ and $`\Delta\nu`$, estimated from $`g`$, $`T_{\mathrm{eff}}`$ and the mean density |
| **Asymptotic estimates** | $`\Delta\nu`$ from the sound travel time, and $`\Delta\Pi_1`$ for every candidate g-mode cavity, from the profiles of $`c_s`$ and $`N`$ |
| **Calculated on request** | in the Oscillations tab, the adiabatic radial and non-radial modes ($`l \le 3`$) with their order, inertia, Ledoux constant and splitting; in the Light curve tab, the linear bolometric light and radial-velocity curves of the radial modes and fits to observed photometry |
| **Not modelled** | driving and damping (growth rates), the excitation mechanism and amplitudes: which of the computed modes a star shows is not predicted |

δ Scuti stars in particular usually pulsate in several radial and non-radial modes at once; the
Oscillations tab lists the adiabatic frequencies, but not which of them are excited. Composition steps
left by instant mixing trap g modes more strongly than a smooth profile would, and high-order g modes
need more mesh points in the core.

## Which stars pulsate: the instability strip

Whether a mode is actually driven needs a non-adiabatic analysis, which is not done here. In real stars
the driving is the κ mechanism in the He II ionisation zone.

Instead, an approximate classical instability strip in the HR diagram decides it. Its edges are linear
fits to the observed strip:

* δ Scuti stars: 6300–8700 K at $`\log L \approx 0.5`$;
* classical Cepheids: about 5400–6800 K at $`\log L \approx 3.5`$.

```math
\log T_{\mathrm{blue}} = 3.94 - 0.037\,(\log L - 0.5), \qquad \log T_{\mathrm{red}} = 3.80 - 0.023\,(\log L - 0.5), \qquad \log L \ge 0.3
```

| Type | Where | Typical periods |
|---|---|---|
| **δ Scuti-type** | inside the strip with $`\log L < 1.7`$, on or near the main sequence | about 0.02–0.3 d |
| **Cepheid-type** | inside the strip with $`\log L \ge 1.7`$, for example while a 4–10 M☉ star crosses the Hertzsprung gap | days |

Inside the strip the 3D model pulsates with the computed fundamental mode:

* Each layer is displaced by $`\xi(r)`$: largest at the surface and small in the core.
* One cycle is shown per 1.6 s.
* The amplitude is exaggerated (6% of the radius).
* The surface is brightest near maximum compression.

The HR diagram shows the strip as a shaded band, and the timeline names the pulsator type and period.

## Solar-like oscillations

Stars with convective envelopes, like the Sun, oscillate in many p modes excited by turbulent
convection. Their frequency of maximum power and their large frequency separation follow the
asteroseismic scaling relations, shown in the results panel:

```math
\nu_{\max} = 3090\,\mu\mathrm{Hz}\;\frac{g}{g_\odot}\left(\frac{T_{\mathrm{eff}}}{T_{\mathrm{eff},\odot}}\right)^{-1/2}, \qquad \Delta\nu = 135.1\,\mu\mathrm{Hz}\,\sqrt{\frac{\bar\rho}{\bar\rho_\odot}}
```

## Characteristic frequencies and asymptotic spacings

Every model also carries the sound speed, the Lamb frequency and the buoyancy (Brunt–Väisälä)
frequency $`N`$:

```math
c_s^2 = \frac{\Gamma_1 P}{\rho}, \qquad S_l^2 = \frac{l(l+1)\,c_s^2}{r^2}
```

```math
N^2 = \frac{g^2 \rho}{P}\left[\delta\left(\nabla_{\mathrm{ad}} - \nabla\right) + \varphi\,\nabla_\mu\right], \qquad \nabla_\mu = \frac{d\ln\mu}{d\ln P}, \qquad \varphi = 1
```

* $`\nabla_\mu`$ is taken from the profile by differences; $`\varphi = 1`$ holds for the ideal-gas EOS.
* $`N^2 < 0`$ marks Ledoux instability. In a homogeneous model it coincides with the convective
  (Schwarzschild) flag; with a composition gradient a Schwarzschild-unstable layer can have
  $`N^2 > 0`$.
* The definition $`N^2 = g(\Gamma_1^{-1}\,d\ln P/dr - d\ln\rho/dr)`$ agrees with this formula to a
  median of $`2\times10^{-5}`$ in an evolved 3 M☉ model. It is a test only, because it differences
  nearly equal numbers.
* p modes propagate where the frequency is above both $`N`$ and $`S_l`$, g modes where it is below
  both. More profiles shows this propagation diagram.

```math
\Delta\nu = \left[2\int_0^R \frac{dr}{c_s}\right]^{-1}, \qquad \Delta\Pi_1 = \frac{2\pi^2}{\sqrt{2}}\left[\int_{r_1}^{r_2} N\,\frac{dr}{r}\right]^{-1}
```

* $`\Delta\nu`$ from the interior replaces the scaling relation by a value that depends on the
  structure. For the ZAMS Sun the two agree to 1% (114.8 against 113.7 μHz).
* $`\Delta\Pi_1`$ is computed separately for every connected $`N^2 > 0`$ region: a radiative core, the
  radiative zone between a convective core and envelope, or a radiative envelope. Regions are never
  summed. The value over the whole region is the low-frequency limit.
* Both are asymptotic estimates (high radial order), not computed spectra. $`\Delta\nu`$ carries the
  model's surface errors.

> Real Cepheids change their radius by a few percent, and δ Scuti stars by much less. Periods range from
> about half an hour to weeks. The animation is not to scale in time or amplitude.

---
← Previous: [Evolution in time](12-evolution.md) · [Contents](README.md) · Next: [How the views are made](14-views.md) →
