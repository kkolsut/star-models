# 9. Pulsations

## Implemented

Source: `crates/stellar-core/src/pulsation.rs` (radial modes), `nonradial.rs` (non-radial modes,
plans 9.1, 9.2, 9.8), `structure/model.rs` (scaling relations).

### Radial fundamental mode

Linear adiabatic wave equation in mass coordinate, for the relative displacement $`\xi`$ and the
relative Lagrangian pressure perturbation $`p`$ of a mode with angular frequency $`\omega`$:

```math
\xi = \frac{\delta r}{r}, \qquad p = \frac{\delta P}{P}
```

```math
\frac{d\xi}{dm} = -\frac{3\xi + p/\Gamma_1}{4\pi r^3\rho}, \qquad \frac{dp}{dm} = \frac{G m}{4\pi r^4 P}\left[\left(4 + \frac{\omega^2 r^3}{G m}\right)\xi + p\right]
```

*Boundary conditions and eigenvalue*

```math
3\xi + \frac{p}{\Gamma_1} = 0 \;\; (\text{centre}), \qquad p + (4 + \Omega^2)\,\xi = 0,\;\; \xi = 1 \;\; (\text{surface}), \qquad \Omega^2 = \frac{\omega^2 R^3}{G M}
```

$`\Omega^2`$ is solved as an extra unknown with the Henyey solver. The fundamental mode is the
solution without nodes in $`\xi`$, the $`n`$-th overtone the one with $`n`$ nodes
(`pulsation::radial_mode`, `radial_modes`; the app and the evolution runs compute the fundamental).
Starting guesses: homologous ones for the fundamental, and for every order
$`\xi = \pm\cos(n\pi\tau/\tau_R)`$ in the acoustic radius $`\tau = \int dr/c_s`$, with
$`p = -\Gamma_1(3\xi + r\,d\xi/dr)`$ from the first equation and $`\Omega^2`$ around the asymptotic
estimate $`\omega \approx \pi(n + 1)/\tau_R`$. A solution is accepted only with the requested number
of nodes.

*What the surface condition assumes.* It is the regularity condition of the wave equation at a
surface where the pressure goes to zero ($`dp/dm`$ stays finite only if the bracket vanishes),
applied at the photosphere with $`m = M`$, $`r = R`$. It treats the surface as a perfect reflector
and ignores the atmosphere above it. That is justified when the mode frequency is well below the
acoustic cut-off frequency of the atmosphere, $`\omega_{\mathrm{ac}} \approx c_s/(2H_P)`$, which
is usually, but not always, true of the fundamental mode. It is not assumed: the solver reports
$`\omega/\omega_{\mathrm{ac}}`$ at the photosphere (`RadialMode::omega_over_ac`, results panel, CLI,
track CSV) and flags the result when the ratio is above 0.5 (plan 1.3). The condition is not adequate
for high overtones. **[measured]** ZAMS Sun: 0.095 for the fundamental, 0.121 and 0.150 for the first
two overtones.

*What the calculation does not say.* The equations are adiabatic: they give a period for every
model, whether or not the star pulsates. Adiabaticity itself fails in the outer layers, where the
thermal time is shorter than the period; the period is little affected, the growth rate entirely.

*Period and pulsation constant*

```math
\Pi = \frac{2\pi}{\omega}, \qquad Q = \Pi\,\sqrt{\frac{\bar\rho}{\bar\rho_\odot}}
```

*Validation*: for a uniform-density sphere with constant $`\Gamma_1`$,

```math
\Omega^2 = 3\Gamma_1 - 4, \qquad \xi = \text{const}
```

*Midpoints* (C10, plan 1.3). For consistency with the structure solver, the interval midpoints use
geometric means (the mass midpoint is arithmetic):

```math
r_{k+1/2} = \sqrt{r_k\,r_{k+1}}, \qquad P_{k+1/2} = \sqrt{P_k\,P_{k+1}}, \qquad \rho_{k+1/2} = \sqrt{\rho_k\,\rho_{k+1}}
```

*Verification* (`pulsation.rs`, `tests/pulsation.rs`), **[measured]**:

* Uniform sphere, $`\Gamma_1 = 5/3`$: the overtones with 1, 2, 3 nodes give $`\Omega^2 = 12.667`$, 31.001,
  56.004 against $`\Gamma_1 (k+1)(2k+3) - 4 = 12.667`$, 31, 56 (Pekeris 1938).
* Polytropes, $`\Gamma_1 = 5/3`$. Reference: the same wave equation written in Lane–Emden
  variables and solved by shooting (RK4 from the centre and from the surface to $`z_1/2`$, no mesh,
  no surface cut; `tests/pulsation.rs`), which reproduces the uniform sphere ($`n = 0`$) to
  $`10^{-6}`$. It gives $`\Omega^2 = 2.70587`$, 12.5356, 26.5820 for $`n = 1.5`$ and 9.25471,
  16.9845, 28.4825 for $`n = 3`$ (0, 1, 2 nodes). The Henyey solver on 3000 points with the surface
  cut at $`\theta = 10^{-5}`$ agrees to $`4\times10^{-5}`$ ($`n = 1.5`$) and $`1.1\times10^{-4}`$
  ($`n = 3`$); the test requires $`3\times10^{-4}`$.
* Literature values for the fundamental, $`\Omega^2 \approx 2.712`$ ($`n = 1.5`$) and 9.26 ($`n = 3`$),
  were quoted from memory **[check source]**; the likely sources are Hurley, Roberts & Wright
  (1966, ApJ 143, 535), Cox (1980), Schwarzschild (1941, ApJ 94, 245) for $`n = 3`$, and
  Christensen-Dalsgaard & Mullan (1994, MNRAS 270, 921) for precise values. The independent
  calculation agrees with 9.26 to 0.06% but differs from 2.712 by 0.23%, so the remembered
  $`n = 1.5`$ value is probably wrong. Neither is used in a test.
* Solar ZAMS fundamental period at 400, 800, 1600 points: 0.99832, 0.99848, 0.99853 h. Between 800
  and 1600 points it changes by $`4.2\times10^{-5}`$ (relative); with arithmetic midpoints it changed
  by $`1.36\times10^{-4}`$.
* The same fundamental mode is found from every mesh and from the previous mode as a guess; the
  first two solar overtones have one and two nodes.

### Instability strip

Whether a mode is driven is not computed. An empirical band in the HR diagram decides it, for
$`\log L/L_\odot \ge 0.3`$:

```math
\log T_{\mathrm{blue}} = 3.94 - 0.037\,(\log L - 0.5), \qquad \log T_{\mathrm{red}} = 3.80 - 0.023\,(\log L - 0.5)
```

Inside the band a star is labelled δ Scuti-type for $`\log L < 1.7`$ and Cepheid-type above.

The label is a lookup in observed boundaries. It is independent of the computed mode and is not a
stability result: nothing in the adiabatic calculation can place a model inside or outside the
strip. Since the model's $`T_{\mathrm{eff}}`$ is itself off for cool stars
([Validity](11-validity-and-roadmap.md)), the label inherits that error.

### Solar-like oscillations: scaling relations

```math
\nu_{\max} = 3090\,\mu\mathrm{Hz}\;\frac{g}{g_\odot}\left(\frac{T_{\mathrm{eff}}}{T_{\mathrm{eff},\odot}}\right)^{-1/2}, \qquad \Delta\nu = 135.1\,\mu\mathrm{Hz}\,\sqrt{\frac{\bar\rho}{\bar\rho_\odot}}
```

These use only $`M`$, $`R`$ and $`T_{\mathrm{eff}}`$, not the interior.

### Characteristic frequencies (E4 stage 1, plan 2.2)

Source: `crates/stellar-core/src/seismic.rs`; `Profile::cs`, `Profile::n2`; `Globals::delta_nu_asym_uhz`,
`Globals::g_cavities`. Diagnostics only: nothing feeds back into the structure.

*Sound speed, Lamb frequency and buoyancy (Brunt–Väisälä) frequency*

```math
c_s^2 = \frac{\Gamma_1 P}{\rho}, \qquad S_l^2 = \frac{l(l+1)\,c_s^2}{r^2}, \qquad N^2 = \frac{g^2 \rho}{P}\left[\delta\left(\nabla_{\mathrm{ad}} - \nabla\right) + \varphi\,\nabla_\mu\right]
```

$`g > 0`$ is the magnitude of the gravitational acceleration.

*Relation to the convective flag.* In a chemically homogeneous model $`N^2 < 0`$ where the
Schwarzschild criterion gives convection. The two do not coincide in general: the flag ignores
composition, while $`N^2`$ contains it, so a stabilising composition gradient gives $`N^2 > 0`$
inside a Schwarzschild-unstable (semiconvective) layer. $`N^2 < 0`$ is Ledoux instability. In
efficient convection $`\nabla \to \nabla_{\mathrm{ad}}`$ and $`N^2`$ is zero to within numerical
noise, of either sign.

The term $`\varphi\nabla_\mu`$ is the ideal-mixture form and is exact for the implemented EOS. For
the planned EOS it is replaced by the general composition term $`B`$ of
[Convection and mixing](05-convection-and-mixing.md):

```math
N^2 = \frac{g^2 \rho}{P}\left[\delta\left(\nabla_{\mathrm{ad}} - \nabla\right) + B\right]
```

This is the production expression: it does not difference nearly equal numbers. $`\nabla_\mu`$ is
taken by centred differences of $`\ln\mu`$ and $`\ln P`$ along the mesh (one-sided at the ends);
$`\delta`$, $`\nabla_{\mathrm{ad}}`$ and the actual $`\nabla`$ come from the EOS and the MLT of the
model. The definition
itself serves as a cross-check on the same profile (it is noisy in the deep interior, so it is a
test, not the output):

```math
N^2 = g\left(\frac{1}{\Gamma_1}\frac{d\ln P}{dr} - \frac{d\ln\rho}{dr}\right)
```

* p modes (pressure is the restoring force) propagate where $`\omega > S_l`$ and $`\omega > N`$.
* g modes (buoyancy) propagate where $`\omega < S_l`$ and $`\omega < N`$, so only in radiative
  layers.

### Asymptotic spacings (E4 stage 1, plan 2.2)

*Large frequency separation of p modes, and period spacing of g modes*

```math
\Delta\nu = \left[2\int_0^R \frac{dr}{c_s}\right]^{-1}, \qquad \Delta\Pi_l = \frac{2\pi^2}{\sqrt{l(l+1)}}\left[\int_{r_1}^{r_2} N\,\frac{dr}{r}\right]^{-1}
```

Both come from integrals over the existing profiles. The first replaces the $`\Delta\nu`$ scaling
relation by a value that depends on the interior.

*Implementation.* The $`\Delta\nu`$ integral uses the trapezoid rule in $`r`$, with
$`r_0/c_{s,0}`$ for the part inside the innermost point. A cavity is a run of consecutive points with
$`A = N^2 P/(g^2\rho) > 10^{-4}`$; the tolerance keeps the noise of nearly adiabatic layers (of either
sign, $`|A| \lesssim 10^{-6}`$) from opening spurious cavities, while radiative zones have
$`A \sim 0.1`$. Each cavity is reported with its edges in $`r/R`$ and $`m/M`$, $`\int N\,dr/r`$, its
own $`\Delta\Pi_1`$, a location (core, between convective regions, reaching the surface) and a flag
for thin layers ($`\ln(r_2/r_1) < 0.1`$ away from the centre, for example the radiative layer above a
convective envelope). The single number shown in the results panel is the cavity with the largest
$`\int N\,dr/r`$ that is not thin.

*Limits of the g-mode integral.* $`r_1`$ to $`r_2`$ is one connected g-mode cavity, a radiative
region with $`N^2 > 0`$. Disconnected regions are **not** summed: modes trapped in different
cavities form separate sequences. The output is therefore one value per radiative region, labelled
by where it lies. For a star with a convective core and a thin convective envelope the relevant
cavity is the radiative zone between them; for a red giant it is the radiative core. A narrow
$`N^2 > 0`$ layer (for example between two ionisation zones) is listed but is not a g-mode cavity
in the asymptotic sense unless many wavelengths fit in it.

A connected $`N^2 > 0`$ region is a *candidate* cavity. Where a g mode of a given frequency and
degree actually propagates is set by $`\omega < N`$ **and** $`\omega < S_l`$, so the true limits
$`r_1`$, $`r_2`$ depend on $`\omega`$ and $`l`$; the tabulated value uses the whole region and is
the low-frequency limit. Cavities separated by a thin evanescent layer are coupled, and the
observed spectrum is then not two independent sequences (mixed modes in subgiants and red giants
are the best-known case). The per-cavity values are diagnostics, not predicted spectra.

Both formulas are asymptotic (high radial order). The integrand $`1/c_s`$ is dominated by the outer
layers, so $`\Delta\nu`$ carries the model's surface errors.

### How good this is **[measured]**

* **N² against the convective flag** (ZAMS, 0.5–5 M☉): $`N^2 \le 0`$ at every convective point
  ($`A \le -10^{-11}`$ at most) and $`A > 10^{-3}`$ at every interior radiative point.
* **N² against its definition** (3 M☉ at 200 Myr, $`X_c \approx 0.3`$, away from composition jumps):
  median relative difference $`2.4\times10^{-5}`$; worst 2.2% where $`A > 10^{-2}`$; worst
  $`|\Delta A| = 7\times10^{-4}`$ in the nearly adiabatic radiative layers just below the photosphere.
* **Schwarzschild and Ledoux** differ in evolved models: in the same model one layer at the edge of the
  shrinking core is Schwarzschild-unstable but has $`N^2 > 0`$ (149 against 148 points).
* **Δν.** ZAMS Sun: 114.79 μHz asymptotic against 113.70 μHz scaling (+1.0%). The ratio falls with
  mass, to 0.91 for 3 and 5 M☉ ZAMS models.
* **ΔΠ₁.** ZAMS Sun: one cavity, the radiative core to 0.967 R (the envelope base), ΔΠ₁ = 3269 s,
  plus a thin surface layer. 1.5 M☉: the zone between core and envelope, 3434 s. 3 M☉: the radiative
  envelope, 5410 s. All tests in `tests/seismic.rs`. (Re-measured after stage 1, which moved them by
  2–4% through the new pp and CNO rates; the N² checks were not re-measured and pass unchanged.)

### Non-radial modes, Cowling approximation (E4 stage 2, plan 9.1)

Source: `crates/stellar-core/src/nonradial.rs` (`Approximation::Cowling`); tests in
`tests/nonradial.rs`.

Neglecting the perturbation of the gravitational potential, for the radial displacement $`\xi_r`$
and the Eulerian pressure perturbation $`p'`$ of a mode of degree $`l`$:

```math
\frac{d\xi_r}{dr} = -\left(\frac{2}{r} - \frac{g}{c_s^{2}}\right)\xi_r + \frac{1}{\rho\,c_s^{2}}\left(\frac{S_l^{2}}{\omega^{2}} - 1\right)p'
```

```math
\frac{dp'}{dr} = \rho\left(\omega^{2} - N^{2}\right)\xi_r - \frac{g}{c_s^{2}}\,p'
```

*Source.* Compared (task 0.3, 2026-11-11) with Christensen-Dalsgaard, *Lecture Notes on Stellar
Oscillations*, 5th ed. (2014), §5.2.2, eqs. 5.12–5.14, p. 75, which give the same pair with the
coefficient $`\Gamma_1^{-1} H_p^{-1}`$, $`H_p^{-1} = -d\ln p/dr`$, in place of $`g/c_s^2`$. The two are
equal by hydrostatic equilibrium and $`c_s^2 = \Gamma_1 P/\rho`$. The notes obtain them from the full
equations (eqs. 4.61–4.62, pp. 65–66) by dropping $`\Phi'`$; their $`N^2`$ (eq. 4.63) and $`S_l^2`$
(eq. 4.60) are the definitions used above. *Decided 2026-11-12:* these lecture notes are the reference for
the Cowling equations and their boundary conditions. Unno et al. (1989), which the notes cite for
the boundary conditions (§18.1), could not be obtained and is not needed for this task.

*Boundary conditions*

```math
\frac{p'}{\rho} = \frac{\omega^{2}\,r\,\xi_r}{l} \;\; (\text{centre}), \qquad p' = \rho\,g\,\xi_r \;\; (\text{surface})
```

Both follow from the same notes: the centre from $`\xi_r \simeq l\,\xi_h`$ (eq. 4.65, p. 67) with
$`\xi_h = p'/(\rho r \omega^2)`$ (eq. 4.39, p. 62, with $`\Phi' = 0`$); the surface from
$`\delta p = p' + \xi_r\,dp/dr = 0`$ (eq. 4.68, p. 67) with $`dp/dr = -\rho g`$.

The central condition holds for $`l \ge 1`$ only (it divides by $`l`$). Radial modes ($`l = 0`$)
have their own regularity condition and are the subject of the implemented solver; a comparison of
the two at $`l = 0`$ must use that condition.

Two unknowns plus the eigenvalue: the same size as the radial problem. Accurate for high-order or
high-$`l`$ modes, where the notes cite numerical confirmation (§5.2.1, p. 75); for low-order,
low-$`l`$ modes it can fail badly (the notes single out the $`l = 1`$ f mode, "drastically
different" from the full equations). **[measured]** against the full problem (plan 9.2) for the
$`n = 3`$ polytrope, $`l = 2`$: $`\bar\omega^2`$ too high by 14% (p₁), 9.9% (p₂), 6.5% (p₄), 3.7% (p₈),
2.4% (p₁₂), and by 3.9% (g₂), 1.5% (g₄), 0.5% (g₈); the $`l = 3`$ g₁ mode by 2.2% in $`\bar\omega`$.
p modes approach the full values slowly in a centrally condensed model.

### Non-radial modes, full problem (E4 stage 3, plan 9.2)

Source: `nonradial.rs` (`Approximation::Full`). Variables of Dziembowski (1971), as used by Unno et
al. (1989, §18.1), set up from Christensen-Dalsgaard (2014), eqs. 4.61–4.62 (momentum and
continuity with $`\Phi'`$), the adiabatic relation and Poisson's equation, with $`x = r/R`$ and
$`\bar\omega^2 = \omega^2 R^3/(GM)`$:

```math
y_1 = \frac{\xi_r}{r},\quad y_2 = \frac{1}{g r}\left(\frac{p'}{\rho} + \Phi'\right),\quad y_3 = \frac{\Phi'}{g r},\quad y_4 = \frac{1}{g}\frac{d\Phi'}{dr}
```

```math
V_g = \frac{g r \rho}{\Gamma_1 P},\qquad U = \frac{4\pi r^3\rho}{m},\qquad c_1 = \frac{(r/R)^3}{m/M},\qquad A^* = \frac{r N^2}{g}
```

```math
\begin{aligned} x\frac{dy_1}{dx} &= (V_g - 3)\,y_1 + \left[\frac{l(l+1)}{c_1\bar\omega^2} - V_g\right] y_2 + V_g\,y_3 \\ x\frac{dy_2}{dx} &= (c_1\bar\omega^2 - A^*)\,y_1 + (A^* - U + 1)\,y_2 - A^* y_3 \\ x\frac{dy_3}{dx} &= (1 - U)\,y_3 + y_4 \\ x\frac{dy_4}{dx} &= U A^* y_1 + U V_g\,y_2 + \left[l(l+1) - U V_g\right] y_3 - U y_4 \end{aligned}
```

The derivation is written out in the module comment. With $`y_3 = y_4 = 0`$ the first two are the
Cowling pair above in these variables ($`\xi_r = r y_1`$, $`p' = \rho g r y_2`$); this is how the
Cowling problem is solved. The horizontal displacement is $`\xi_h = r\,y_2/(c_1\bar\omega^2)`$
(notes, eq. 4.39).

*Boundary conditions.* Centre ($`l \ge 1`$): $`\xi_r \simeq l\,\xi_h`$ (eq. 4.65) and $`\Phi' \propto r^l`$;
surface: $`\delta p = 0`$ (eq. 4.68) and $`\Phi'`$ continuous with the vacuum solution
$`\propto r^{-l-1}`$, including the surface density term:

```math
c_1\bar\omega^2 y_1 - l\,y_2 = 0,\;\; y_4 - l\,y_3 = 0 \;\;(\text{centre}), \qquad y_1 - y_2 + y_3 = 0,\;\; U y_1 + (l+1)\,y_3 + y_4 = 0 \;\;(\text{surface})
```

At $`l = 0`$ the first central condition is replaced by the radial one, $`3\xi + \delta P/(\Gamma_1 P) = 0`$
with $`\delta P/P = V(y_2 - y_3 - y_1)`$, i.e. $`(3 - V_g)\,y_1 + V_g\,(y_2 - y_3) = 0`$, and the second
by $`y_4 = 0`$. This is the radial problem written with $`\Phi'`$ explicitly.

*Discretisation.* On the model mesh in $`\ln x`$, second-order Magnus scheme with the interval mean of
the coefficient matrix $`\mathsf{M}`$:

```math
y_{k+1} = \exp\!\left[\tfrac12\left(\ln x_{k+1} - \ln x_k\right)\left(\mathsf{M}_k + \mathsf{M}_{k+1}\right)\right] y_k
```

The matrix exponential is exact for constant coefficients, so the scheme neither damps nor
introduces sign changes in strongly evanescent layers (an implicit trapezoid rule would flip signs
where the step times the growth rate exceeds 2). The exponential is computed by scaling and
squaring with a degree-12 Taylor series.

**[measured]** (`tests/nonradial.rs`):

* $`n = 3`$ polytrope, $`\Gamma_1 = 5/3`$, 3000 points: $`l = 2`$ p₁ $`\bar\omega = 3.906672`$ against
  3.90698854, $`l = 3`$ g₁ 2.601205 against 2.60134109 ($`8\times10^{-5}`$ and $`5\times10^{-5}`$). Reference:
  a 1D shooting calculation quoted in the appendix of arXiv:2610.21105 (finite-element study of
  rotating $`N = 3`$ polytropes; units $`G = M = R = 1`$). **[compared]** only as quoted there.
* $`l = 0`$ with the radial central condition against the radial Henyey solver
  (`pulsation::radial_mode`, a different discretisation in mass): $`\bar\omega^2 = 9.253741`$,
  16.982761, 28.479537 against 9.253754, 16.982768, 28.479500 (fundamental and two overtones,
  $`\le 1.4\times10^{-6}`$).
* Against the Cowling approximation: see above.

### Finding the modes (plans 9.1, 9.2)

*Discriminant.* For trial $`\bar\omega`$ the solutions regular at the centre ($`Y_c`$: one vector for
Cowling, two for the full problem) and at the surface ($`Y_s`$) are carried with the propagators
above to a fitting point $`x_f`$, the first mesh point with $`x \ge 1/2`$:

```math
\mathcal{D}(\bar\omega) = \det\left[\,Y_c(x_f)\;\middle|\;Y_s(x_f)\,\right], \qquad x_f \approx \tfrac12
```

The starting vectors are continuous functions of $`\bar\omega`$ (for example $`(1, c_1\bar\omega^2/l)`$ at
the centre and $`(1, 1)`$ at the surface for Cowling), and after every interval the vectors of each
side are orthonormalised by Gram–Schmidt, which rescales by positive factors only and keeps the
orientation of their span. $`\mathcal{D}`$ is therefore continuous for $`\bar\omega > 0`$, bounded by 1,
and has no poles: a sign change brackets a mode. The orthonormalisation also keeps the two solutions
of each side independent through evanescent regions.

*Scan.* The step follows the local asymptotic spacing: a quarter of the smaller of $`2\pi\Delta\nu`$
(p modes) and $`\omega^2\Delta\Pi_l/2\pi`$ (g modes, with $`\Delta\Pi_l`$ from $`\int N\,dr/r`$ over every point
with $`N^2 > 0`$, which is never larger than the spacing of any single cavity), and at most 3% of
$`\bar\omega`$. A bracket is refined by Brent's method to $`10^{-13}`$ (relative).

*Eigenfunction.* The interval equations $`y_{k+1} - \exp(\dots)\,y_k = 0`$ and the four (two) boundary
conditions are the residuals of `NonRadialBvp`, a linear `BvpProblem`. At the root its banded
matrix (Henyey row order, assembled from the residuals of unit vectors) is singular; three steps of
inverse iteration with the banded LU solver give the null vector. The relative residual of every
eigenfunction is stored with the mode (typically $`10^{-15}`$–$`10^{-10}`$).

*Labels.* Eckart–Scuflaire–Osaki: going outward, at each zero of $`y_1`$ the point $`(y_1, y_2)`$ turns
counter-clockwise in a p-mode region ($`y_1`$ falls where $`y_2 > 0`$) and clockwise in a g-mode region;
$`n = n_p - n_g`$, $`n = 0`$ is the f mode. Radial modes are numbered from 1 (fundamental = p₁, no
zero). Consecutive modes must have consecutive $`n`$ (this holds in the Cowling approximation;
Scuflaire 1974, Osaki 1975). Where $`n`$ jumps by more than one, the interval is re-scanned with steps
5 and 25 times smaller; orders still missing, and orders found twice, are reported
(`ModeSpectrum::missing`, `duplicates`).

*Dipole modes of the full problem* (plan P.15). There the scheme fails for the mixed modes of centrally
condensed stars, and the labels are those of Takata (2006, PASJ 58, 893): the same rule applied to

```math
\mathcal{Y}_1 = \left(1 - \frac U3\right) y_1 + \frac{y_3 - y_4}{3}, \qquad \mathcal{Y}_2 = y_2 - y_3 - y_1
```

(his eqs. 69 and 70 as written in GYRE 7.0, `gyre_wave.fpp`, read 2026-12-24; both vanish for a rigid
displacement of the star, the check used here), counted from the inner turning point outward, with
$`n = n_p - n_g + 1`$ for $`n_p \ge n_g`$ and $`n_p - n_g`$ otherwise: there is no dipole f mode. Test
`dipole_labels_of_a_subgiant`: consecutive labels through the avoided crossings.

*Default range* (app, CLI): from the asymptotic frequency of the g mode of order 20,
$`\nu = 1/(20\,\Delta\Pi_l)`$ (or $`\Delta\nu/4`$ without g modes), to the acoustic cut-off at the
photosphere.

**[measured]**:

* $`n = 2`$ polytrope, $`\Gamma_1 = 5/3`$, $`l = 2`$, Cowling, 3000 points, against Robe (1968, Ann.
  Astrophys. 31, 475), as tabulated by Kazemi et al. (2021, arXiv:2107.13339, Table V, units
  $`\pi G\bar\rho = \tfrac34\,GM/R^3`$): g₆ … g₁ 0.09265, 0.12198, 0.16815, 0.24733, (g₂ 0.40168, not in
  Robe), 0.77606; f 6.07378; p₁ … p₆ 18.38588, 36.02134, 58.84537, 86.77059, 119.74130, 157.72165,
  against Robe's 0.09265, 0.1220, 0.1682, 0.2473, 0.7761, 6.074, 18.39, 36.02, 58.85, 86.77, 119.8,
  157.8: within $`5\times10^{-4}`$, the precision of the table. The 13 orders −6…6 are found in order,
  with no gap (589 evaluations of $`\mathcal{D}`$).
* ZAMS Sun (analytic physics, 1600 points), Cowling, 10–4000 μHz: $`l = 1`$ 65 modes (g₃₀ … p₃₄),
  $`l = 2`$ 86 modes (g₅₂ … p₃₃), no order missing. Mean spacing p₁₈–p₂₄ 113.08 μHz ($`l = 1`$) and
  113.43 μHz ($`l = 2`$) against the asymptotic $`\Delta\nu`$ = 114.78 μHz (−1.5%, −1.2%); mean period
  spacing g₁₅–g₂₀ 3141 s ($`l = 1`$) and 1816 s ($`l = 2`$) against $`\Delta\Pi_l`$ of the radiative core 3269
  and 1888 s (−3.9%, −3.8%). Both asymptotic relations hold only to first order in $`1/n`$.

### Light curves and fits to observations (plans O.1–O.3, O.5)

*New in stage 8; not from the review.* Code: `lightcurve.rs`, `photometry.rs`, `fitting.rs`,
`grid.rs`; tests `tests/light_curve.rs` and the unit tests of those modules.

* **Surface response.** With the adiabatic relation $`\delta T/T = \nabla_{\mathrm{ad}}\,\delta P/P`$
  at the outer mesh point and $`L = 4\pi R^2\sigma T_{\mathrm{eff}}^4`$:
  $`\delta L/L = 2\xi_s + 4\,\delta T_{\mathrm{eff}}/T_{\mathrm{eff}}`$; with the surface condition
  $`\delta P/P = -(4 + \Omega^2)\xi_s`$ this is $`[2 - 4\nabla_{\mathrm{ad}}(4 + \Omega^2)]\,\xi_s`$.
  Checked for polytropes n = 0, 1.5, 3 (Γ₁ = 5/3), modes with 0–2 nodes, to 10⁻⁶ of the analytic
  relation; the uniform sphere gives δL/L = −6. A 1.8 M☉ ZAMS model: δL/L ≈ −23 ξ_s (fundamental, Ω² ≈ 11.8).
  ∇_ad is that of the profile; (Γ₁ − 1)/Γ₁ when a profile has none.
* **Curve.** $`\Delta m = -(2.5/\ln 10)\,\delta L/L`$ (linear), $`v_{\mathrm{rad}} = -\dot R/p`$,
  $`p = 1.36`$ (Nardetto et al. 2004). Amplitude and zero phase are free. The period of a sampled
  curve, from the periodogram, equals the mode period to 10⁻⁷.
* **Photometry.** Weighted linear least squares for a harmonic series at fixed periods (normal
  equations, Cholesky), errors of amplitude and phase from the covariance matrix; generalised
  Lomb–Scargle power (Zechmeister & Kürster 2009, A&A 496, 577), peak refined by minimising χ²(P),
  σ_P from Δχ² = 1. A noisy sinusoid (400 points, S/N 15) is recovered within 3σ in P, A and φ.
* **Fit.** χ² of the data fitted at the model period(s) with free mean, amplitude and phase, plus
  optional Gaussian terms for T_eff, log L and log g. Data generated from a model of a 1.8 M☉ track
  (fundamental, and double-mode F + 1O) select that model; data from a model of a 2×2 grid select
  that model and its grid point (`stellar-cli` tests).
* **Overtones per model.** `EvolutionOptions::overtones` (off by default) solves and stores the first
  one or two overtones of every model, each warm-started from the previous model's overtone.

Limits: adiabatic, linear modes, so the light curve is a sinusoid per mode with free amplitude and the
phase lag between luminosity and radius is not reproduced (the outer layers are strongly
non-adiabatic); a fit constrains mainly the period(s), and T_eff, L or log g must be added to pin the
model. Bolometric magnitudes only until bolometric corrections for bands are added. Excitation is not
predicted. The χ² minimum along a track is as sharp as the models' spacing in period (no
interpolation).

### Limits of the non-radial modes

* Adiabatic: no excitation or damping; the frequencies of a model are computed whether or not the
  star would show them.
* The surface condition ($`\delta p = 0`$ at the photosphere) reflects every wave; modes near the
  acoustic cut-off (the top of the default range) are not reliable, and the near-surface layers
  dominate the error of high-order p modes (as for $`\Delta\nu`$).
* Composition steps left by instant mixing are sharp features in $`N^2`$ and trap g modes more
  strongly than a smooth profile would (better with the diffusive mixing of plan 8.1).
* g modes of high order have short wavelengths in the core, where the mesh has about 15% of the
  points; their frequencies need more points (1600 points were used for the solar numbers above).
* The model is spherical: rotation enters only through the first-order splitting below.

### Mixed modes of red giants (plan P.15)

In red giants the dipole modes couple the envelope p-mode cavity with the core g-mode cavity. The
period spacing $`\Delta\Pi_1 = 2\pi^2/\sqrt{2}\,\left(\int N\,dr/r\right)^{-1}`$ over the core cavity
separates hydrogen-shell-burning giants from core-helium-burning ones of the same $`\Delta\nu`$.
`examples/mixed_modes.rs` computes the dipole spectrum of a stored model around $`\nu_{\max}`$ and fits
$`\Delta\Pi_1`$, the coupling factor $`q`$ and $`\Delta\nu`$ of the asymptotic mixed-mode relation. **[measured]**

| Model | $`\Delta\Pi_1`$, fit | asymptotic | $`q`$ |
|---|---|---|---|
| 1 M☉, giant branch, 13 L☉ | 80.6 s | 81.1 s | 0.09 |
| 1 M☉, core helium burning, 49 L☉ | 246.6 s | 248.9 s | 0.29 (rough) |
| 2 M☉, core helium burning after the flash, 58 L☉ | 260.7 s | 262.8 s | 0.15 (rough) |

Bedding et al. (2011, Nature 471, 608) observe spacings of about 50 s and 100–300 s between neighbouring
modes of the two groups; these are smaller than $`\Delta\Pi_1`$. In the clump the mesh misses nodes in the core and some
orders are skipped, so the fit uses the sequence of the modes. During the flash and just after it the relation does
not hold: for the first quiet model of 1 M☉ the fit fails.

## Not planned yet: excitation

A non-adiabatic analysis would say which modes grow. It also needs an opacity with the iron peak
near $`2\times10^5`$ K, which drives β Cephei and slowly pulsating B stars. Until then, driving stays
empirical.

---
Previous: [Rotation](08-rotation.md) · [Contents](README.md) · Next: [Numerical method and checks](10-numerics-and-checks.md)
