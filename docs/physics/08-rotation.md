# 8. Rotation

## Implemented

Rotation enters the structure in a spherical approximation (stage 2, plan 5.2; off by default) and
the mixing as diffusion coefficients (stage 3, plan 8.4; off by default). Without them the 3D view
can still show the shape of a rotating star for display only (stage 1).

### Stage 1: shape and gravity darkening, display only (E3, plan 5.1)

Source: `crates/stellar-core/src/rotation.rs`, used by `crates/stellar-app/src/views/model3d.rs`.

Post-processing of a non-rotating model for the 3D view; the structure is not changed. The view
labels it "shape only, interior not recomputed". Choices made here:

* the polar radius is the radius of the non-rotating model, $`R_{\mathrm{pole}} = R`$, and $`M`$, $`L`$
  are the model's; the whole mass acts as a point mass (Roche model);
* $`\omega = \Omega/\Omega_{\mathrm{crit}}`$ is a display input from 0 to 0.95 (default 0);
* $`\beta_{\mathrm{gd}}`$ is 0.08 if the model has a convective envelope whose base lies below
  $`0.99\,R`$, else 0.25; the view can force either value;
* the drawing stretches every point radially by $`x(\theta)`$ about the rotation axis, interior
  included, for the picture only.

*Roche surface.* With $`\omega = \Omega/\Omega_{\mathrm{crit}}`$,
$`x(\theta) = R(\theta)/R_{\mathrm{pole}}`$ and $`\theta`$ measured from the rotation axis:

```math
\Omega_{\mathrm{crit}}^{2} = \frac{8\,G M}{27\,R_{\mathrm{pole}}^{3}}, \qquad \frac{1}{x} + \frac{4}{27}\,\omega^{2}\,x^{2}\sin^{2}\theta = 1
```

```math
x(\theta) = \frac{3}{\omega\sin\theta}\,\cos\!\left[\frac{\pi + \arccos(\omega\sin\theta)}{3}\right]
```

At break-up ($`\omega = 1`$) the equatorial radius is 1.5 times the polar radius.

*Effective gravity*

```math
g_r = -\frac{G M}{R^{2}} + \Omega^{2} R \sin^{2}\theta, \qquad g_\theta = \Omega^{2} R \sin\theta\cos\theta, \qquad g_{\mathrm{eff}} = \sqrt{g_r^{2} + g_\theta^{2}}
```

*Gravity darkening*: $`T_{\mathrm{eff}} \propto g_{\mathrm{eff}}^{\beta_{\mathrm{gd}}}`$ with $`\beta_{\mathrm{gd}} = 0.25`$ for
radiative envelopes (von Zeipel 1924, eq. 37, p. 675: $`T_e^4 = (4/aC)\,d\Phi/dn_i`$, the flux
proportional to the effective gravity $`d\Phi/dn`$, centrifugal term included) and
$`\beta_{\mathrm{gd}} \approx 0.08`$ for convective ones (Lucy 1967, eqs. 3 and 6, pp. 90–91; his table gives
0.069–0.088 for envelopes near 1 M☉, and he warns that other mixing-length formulations may give
different values). The constant is fixed by the luminosity (von Zeipel's eq. 38, p. 676, relates
his $`C`$ to $`L`$):

```math
T_{\mathrm{eff}}(\theta) \propto g_{\mathrm{eff}}^{\beta_{\mathrm{gd}}}, \qquad \oint \sigma\, T_{\mathrm{eff}}^{4}(\theta)\, dA = L
```

*Changed:* the convective value was attributed to von Zeipel and the formula showed only the
exponent 1/4; it is now written with $`\beta_{\mathrm{gd}}`$ and the 0.08 attributed to Lucy (1967).

*Numerics.* $`x(\theta)`$ uses the closed form, polished by two Newton steps on the Roche equation
for $`a = \omega\sin\theta < 0.5`$ (the cosine is near zero there and loses digits; near break-up
the root is double, so no polishing), and the series $`1 + 4a^2/27`$ for $`a < 10^{-6}`$. The normalisation integral uses the midpoint rule in
$`\theta`$ with 2000 intervals per hemisphere and the area element
$`dA = 2\pi R\sin\theta\,\sqrt{R^2 + (dR/d\theta)^2}\,d\theta`$, where
$`dx/d\theta = -x\,g_\theta/g_r`$ (the surface is an equipotential). The surface normal of the
drawing is along $`-\mathbf{g}_{\mathrm{eff}}`$.

**[measured]** (unit tests in `rotation.rs`) $`\omega = 0`$ gives a sphere, $`x = 1`$ to
$`10^{-15}`$, uniform $`T_{\mathrm{eff}}`$, area $`4\pi R^2`$ to $`10^{-6}`$;
$`\omega = 1`$ gives $`R_{\mathrm{eq}}/R_{\mathrm{pole}} = 1.5`$ to $`10^{-12}`$ with
$`g_{\mathrm{eff}} = 0`$ at the equator; the closed form satisfies the Roche equation to
$`10^{-12}`$; $`\oint\sigma T_{\mathrm{eff}}^4\,dA = L`$ to $`2\times10^{-4}`$ when checked with
an independent quadrature (Simpson's rule in $`\cos\theta`$) for $`\omega`$ up to 0.95 and both
exponents.

### Stage 2: structure (E3, plan 5.2)

Source: `structure/equations.rs`, `structure/local.rs`, `structure/solve.rs` (`spin_up`),
`structure/evolve.rs`, `structure/mixing.rs` (`solid_runs`, `transport_j`).


**A spherical approximation**, not the Kippenhahn & Thomas (1970) / Endal & Sofia (1976) method.
Here the radial centrifugal force is averaged over a sphere
($`\langle\sin^2\theta\rangle = 2/3`$) and the layers stay spherical. The full method works on
distorted equipotential surfaces and corrects two equations with geometric factors: hydrostatic
equilibrium ($`f_P`$) and radiative transport ($`f_T`$, entering as
$`\nabla_{\mathrm{rad}} \to \nabla_{\mathrm{rad}}\,f_T/f_P`$). Both corrections start at order
$`\Omega^2`$.

*Hydrostatic equilibrium*

```math
\frac{dP}{dm} = -\frac{G m}{4\pi r^4}\, f_P, \qquad f_P = 1 - \frac{2\,\Omega^2 r^3}{3\,G m} = 1 - \frac{3\,j^2}{2\,G m\, r}
```

*Specific angular momentum of a shell.* The second form of $`f_P`$ depends only on the local unknown
$`r`$ once $`j`$ is given, so it fits the existing solver.

```math
j = \tfrac{2}{3}\,\Omega\,r^{2}
```

*Evolution of the angular momentum*

* Radiative layers: $`j`$ of each shell is conserved.
* Convective zones rotate as a solid body:

```math
\Omega_{\mathrm{zone}} = \frac{\int_{\mathrm{zone}} j\,dm}{\int_{\mathrm{zone}} \tfrac{2}{3}\,r^{2}\,dm}
```

* ZAMS model: solid rotation at the chosen $`\omega`$.
* Total $`J = \int j\,dm`$ is conserved along the run only without mass loss. With a wind
  (phase 4), the lost mass carries its angular momentum away. For an isotropic wind that co-rotates
  with a spherical surface ($`\Omega_s`$ the surface rotation rate, $`\dot M < 0`$):

```math
\frac{dJ}{dt} = \frac{2}{3}\,\Omega_s\,R^{2}\,\dot M
```

  This follows automatically when the removed shells take their own $`j`$ with them. It excludes
  magnetic lever arms (magnetic braking, far stronger in cool stars) and anisotropic winds.

*Energy.* The total-energy equation of [Evolution in time](07-evolution.md) gains the rotational
kinetic energy:

```math
E_{\mathrm{rot}} = \int_0^M \tfrac{1}{3}\,\Omega^{2} r^{2}\,dm = \int_0^M \tfrac{1}{2}\,j\,\Omega\,dm, \qquad \Delta\!\left(E_{\mathrm{int}} + E_{\mathrm{grav}}\right) \to \Delta\!\left(E_{\mathrm{int}} + E_{\mathrm{grav}} + E_{\mathrm{rot}}\right)
```

*Virial check with rotation*

```math
\int_0^M \frac{3P}{\rho}\,dm + \int_0^M \tfrac{2}{3}\,\Omega^{2} r^{2}\,dm = \int_0^M \frac{G m}{r}\,dm
```

*Transport closure.* Radiative diffusion on spherical layers is unchanged by rotation:

```math
\frac{dT}{dm} = -\frac{3\,\kappa\,L}{64\pi^{2}\,a\,c\,r^{4}\,T^{3}}
```

Since $`\nabla = d\ln T/d\ln P`$ and $`dP/dm`$ now carries $`f_P`$, the radiative gradient must
carry the inverse factor, or the temperature equation would no longer be this diffusion law:

```math
\nabla_{\mathrm{rad,rot}} = \frac{\nabla_{\mathrm{rad}}}{f_P} = \frac{3\,\kappa\,L\,P}{16\pi\,a\,c\,G\,m\,T^{4}\,f_P}
```

This is the spherical limit ($`f_T = 1`$) of the full method's $`f_T/f_P`$. The same effective
gravity enters the convection formulas: $`g \to g\,f_P`$ in $`H_P`$, $`U`$ and
$`v_{\mathrm{conv}}`$; $`\nabla_{\mathrm{ad}}`$ is unchanged. The Schwarzschild criterion compares
$`\nabla_{\mathrm{rad,rot}}`$ with $`\nabla_{\mathrm{ad}}`$.

*Implemented.* Input `StarParams::omega` = Ω/Ω_crit on the ZAMS (CLI `--omega`, app "Rotation
Ω/Ω_crit"), default 0, range 0–0.8. Choices made:

* $`\Omega_{\mathrm{crit}}^2 = 8GM/(27R^3)`$ with $`R`$ the radius of the model, the definition of stage 1
  (Roche model with $`R_{\mathrm{pole}} = R`$). Geneva models (e.g. Georgy et al. 2013) use the polar
  radius at critical rotation instead, so their $`\omega`$ is not the same number; compare
  $`v_{\mathrm{eq}}`$.
* Every point carries $`j_k`$; an interval uses the mean of its two end values and $`f_P`$ at the
  midpoint. $`\nabla_{\mathrm{rad}}/f_P`$, $`g f_P`$ in $`H_P`$, $`U`$, $`v_{\mathrm{conv}}`$ (`evaluate_rotating`). The
  outer boundary uses the effective gravity $`GMf_P/R^2`$ in the photospheric pressure (grey closed
  form) and in the integrated atmosphere. The inner boundary is unchanged ($`f_P \to 1`$ as
  $`r \to 0`$).
* ZAMS: after the non-rotating solve, passes of $`\Omega = \omega\,\Omega_{\mathrm{crit}}(R)`$,
  $`j = \tfrac23\Omega r^2`$ from the radii of the last pass, each warm-started, until $`R`$ changes by
  less than $`10^{-6}`$ (3–5 passes); if a pass fails, $`\omega`$ is approached in smaller steps. Solid
  rotation then holds to $`10^{-4}`$ (the radii move between passes).
* Evolution: the composition step of the previous model also moves $`j`$. With instant mixing every
  mixed zone (convective, with its step overshoot) is made solid by the formula above; with the
  diffusion step (stage 3) $`\Omega`$ diffuses with the viscosity $`\nu`$, which makes convective zones
  solid as its limit. Radiative shells keep their $`j`$ while the structure is solved, so $`\Omega`$
  changes as they contract or expand. Remeshing remaps $`j`$ conservatively (as the composition);
  with a wind $`j`$ is interpolated at fixed $`m`$ and the removed layers take theirs.
* Outputs: `Profile::j`, `Profile::omega`; `Globals::omega_s`, `omega_frac`, `v_eq_km_s`
  ($`\Omega_s R`$), `j_total`, `e_rot`; the virial ratio includes $`\int\tfrac23\Omega^2r^2\,dm`$; the
  total-energy check includes $`E_{\mathrm{rot}}`$ (and the wind energy the $`\tfrac12 j\Omega`$ of the
  removed layers). The 3D view draws a rotating model at its own surface $`\Omega/\Omega_{\mathrm{crit}}`$.

**[measured]** (`tests/rotation.rs`, `examples/rotation_zams.rs`, analytic physics, 400 points)

| 5 M☉ ZAMS, ω | L [L☉] | R [R☉] | T_eff [K] | T_c [K] | v_eq [km/s] | 1 − f_P(R) | virial − 1 |
|---|---|---|---|---|---|---|---|
| 0 | 566.17 | 2.4362 | 18039 | 2.6831e7 | 0 | 0 | −2.9e−6 |
| 0.2 | 564.48 | 2.4431 | 18000 | 2.6825e7 | 68 | 0.008 | −2.9e−6 |
| 0.4 | 559.60 | 2.4641 | 17884 | 2.6809e7 | 136 | 0.032 | −3.0e−6 |
| 0.6 | 552.09 | 2.5000 | 17695 | 2.6784e7 | 202 | 0.071 | −3.0e−6 |
| 0.8 | 542.74 | 2.5520 | 17439 | 2.6752e7 | 266 | 0.126 | −3.1e−6 |

* $`\omega = 0`$ gives the non-rotating model exactly ($`j = 0`$, the regression values unchanged).
* $`L`$ falls and $`R`$ grows monotonically with $`\omega`$; at $`\omega = 0.6`$ $`L`$ is 2.5% lower, $`R`$
  2.6% larger, $`T_c`$ 0.17% lower.
* Between radiative neighbours $`d\ln T/dm`$ equals the diffusion law
  $`-3\kappa L/(64\pi^2acr^4T^4)`$ to $`2\times10^{-5}`$ at every $`\omega`$.
* $`J`$ is conserved to $`4\times10^{-16}`$ over 40 steps of a 3 M☉ run ($`\omega = 0.5`$, instant
  mixing, remeshing on). With the de Jager wind a 20 M☉ star ($`\omega = 0.4`$) loses 2.37% of $`J`$ in
  30 steps against 2.40% from $`\sum j_s\,\Delta M`$ (surface $`j`$ of the previous model times the mass
  lost).
* Main-sequence lifetime, 5 M☉, diffusion step: 71.99 Myr without rotation, 72.87 Myr (+1.2%) at
  $`\omega = 0.5`$ without rotational mixing.

*Range of validity (measured 2026-12-03, `examples/rotation_mist.rs`).* Compared with the MIST
v1.2 grid (Choi et al. 2016, ApJ 823, 102; MESA with the full $`f_P`$, $`f_T`$ of Endal & Sofia 1976),
[Fe/H] = 0, $`v/v_{\mathrm{crit}} = 0.4`$ against 0. The MIST shifts are rotating minus non-rotating at
the same central hydrogen just after the ZAMS (EEP ≈ 215, before rotational mixing has changed the
composition), read from the `*.track.eep` files. MIST divides by $`\sqrt{GM/R^3}`$, so its 0.4 is
$`\omega = 0.40`$–$`0.78`$ here (its surface $`\Omega`$ converted with this code's $`\Omega_{\mathrm{crit}}`$);
these five masses give the comparison at five rates. Same composition here (X = 0.7154, Z = 0.0142);
only the shifts are compared, not the absolute values.

| M [M☉] | ω | v_eq [km/s] here / MIST | ΔL/L here / MIST | ΔR/R here / MIST | ΔT_c/T_c here / MIST |
|---|---|---|---|---|---|
| 1.5 | 0.401 | 106 / 97 | −1.24% / −0.66% | +1.32% / +1.35% | −0.20% / −0.11% |
| 3 | 0.778 | 241 / 227 | −4.02% / −2.38% | +4.54% / +5.43% | −0.31% / −0.20% |
| 5 | 0.765 | 262 / 251 | −3.95% / −2.75% | +4.25% / +5.00% | −0.29% / −0.20% |
| 10 | 0.669 | 263 / 256 | −3.21% / −2.66% | +3.12% / +3.55% | −0.23% / −0.20% |
| 20 | 0.616 | 280 / 275 | −2.74% / −2.36% | +2.65% / +3.01% | −0.19% / −0.19% |

(analytic physics, 400 points.) Signs and trends agree at every mass. The radius shift is within
0.9 percentage points of MIST (here 0–17% smaller), the luminosity drop is 0.4–1.6 points larger
(1.2–1.9 times MIST's), and $`T_c`$ agrees to 0.1 points. The larger drop in L is the expected bias of
$`f_T = 1`$: the full method has $`f_T/f_P`$ instead of $`1/f_P`$ in $`\nabla_{\mathrm{rad}}`$, and
$`f_T < 1`$ partly offsets $`1/f_P`$. *Error bound:* for $`\omega \le 0.8`$ the structural
shifts are right to within about a factor 2 in L and 20% in R, i.e. absolute errors below 2% in L,
1% in R and 0.1% in $`T_c`$. Beyond ω ≈ 0.8 (the input limit) not measured. The earlier attempt with
the Geneva grid (Georgy et al. 2013; Ekström et al. 2012 tracks on VizieR) failed because the
tables were unreachable; Georgy et al. give lifetimes only (see stage 3 for those).

Not included: magnetic braking, the geometric factors $`f_P`$ and $`f_T`$ of the full method,
rotationally enhanced winds.

### Stage 3: rotational mixing (E3, plan 8.4)

Source: `structure/mixing.rs` (`rotational`). Option `MixingParams::rotational` (CLI
`--rotational-mixing`, default off; needs $`\omega > 0`$; switches on the diffusion step of
[Convection and mixing](05-convection-and-mixing.md)).

*Coefficients (decided 2026-12-02).* The parametric prescription of Heger, Langer & Woosley (2000,
ApJ 528, 368, §2.3 and §3; read in arXiv:astro-ph/9904132) **[compared]**, after Endal & Sofia (1978)
and Pinsonneault et al. (1989). Three of their five processes are coded, all in radiative layers
only:

* **Dynamical shear** (eqs. 20–22): unstable where $`Ri < Ri_c = 1/4`$;
  $`D_{\mathrm{DSI}} = \min(d_{\mathrm{inst}}, H_P)^2\,(1 - \max(Ri/Ri_c, 0))^2/\tau_{\mathrm{dyn}}`$,
  $`\tau_{\mathrm{dyn}} = \sqrt{r^3/Gm}`$.
* **Secular shear** (eqs. 26–34): unstable where both $`Ri_{s,1} = (P_r Re_c/8)\,N_T^2/(d\Omega/d\ln r)^2`$
  and $`Ri_{s,2} = N_\mu^2/(d\Omega/d\ln r)^2`$ are below $`Ri_c`$; $`Re_c = 2500`$; Prandtl number from the
  ion and radiative viscosities of eqs. 28–30 (Spitzer 1962) and $`\chi = K`$;
  $`v = \sqrt{\nu/Re_c\,|d\Omega/d\ln r|}`$ limited to $`c_s`$; $`D_{\mathrm{SSI}} = v\,\min(H_v, H_P)\,(1 - \max(Ri_{s,1}, Ri_{s,2})/Ri_c)^2`$.
* **Eddington–Sweet circulation** (eqs. 35–40): $`v_e`$ of Kippenhahn (1974) (formula below), the
  μ-current $`v_\mu = (H_P/\tau^*_{\mathrm{KH}})\,f_\mu B/(\delta|\nabla - \nabla_{\mathrm{ad}}|)`$ with
  $`\tau^*_{\mathrm{KH}} = Gm^2/[r(L + m\varepsilon_\nu)]`$, $`v_{\mathrm{ES}} = \max(|v_e| - |v_\mu|, 0)`$ limited to
  $`c_s`$, $`D_{\mathrm{ES}} = \min(d_{\mathrm{inst}}, H_{v})\,v_{\mathrm{ES}}`$.

```math
v_e = \frac{\nabla_{\mathrm{ad}}}{\delta\,(\nabla_{\mathrm{ad}} - \nabla)}\, \frac{\Omega^2 r^3 L}{(G m)^2} \left[\frac{2\,(\varepsilon_{\mathrm{nuc}} - \varepsilon_\nu)\, r^2}{L} - \frac{2 r^2}{m} - \frac{3}{4\pi\rho r}\right]
```

```math
D = D_{\mathrm{conv}} + D_{\mathrm{ov}} + D_{\mathrm{sc}} + f_c\left(D_{\mathrm{DSI}} + D_{\mathrm{SSI}} + D_{\mathrm{ES}}\right), \qquad \nu = D_{\mathrm{conv}} + D_{\mathrm{ov}} + D_{\mathrm{sc}} + D_{\mathrm{DSI}} + D_{\mathrm{SSI}} + D_{\mathrm{ES}}
```

(eqs. 53–54). $`f_c = 1/30`$ (Chaboyer & Zahn 1992) with $`f_\mu = 0.05`$ is Heger et al.'s calibration
against nitrogen and helium enrichment of 10–20 M☉ stars (their "B" models, §3); both are user
parameters (`f_c`, `f_mu`). Heger et al. offer a second set, $`f_c = 0.01`$, $`f_\mu = 0`$ (their models
without "B", supported by solar Li, Be, B calibrations, Fliegner 1993); **it is the default here**
(see the measurement below). Angular momentum diffuses with $`\nu`$ (eq. 46 in the form for
$`\Omega`$ with $`i = \tfrac23 r^2`$; the advection term vanishes for a thin shell).

Choices and deviations, stated:

* $`\varphi\nabla_\mu \to B`$, the general composition term of the model ($`= \nabla_\mu`$ for the ideal
  EOS), multiplied by $`f_\mu`$; negative $`B`$ is set to 0.
* **The Richardson numbers are written dimensionally**, $`Ri = N^2/(d\Omega/d\ln r)^2`$ with
  $`N^2 = (\rho g^2/P)[\delta(\nabla_{\mathrm{ad}} - \nabla) + f_\mu B]`$. The text extraction of the arXiv copy
  shows eqs. 20, 21 and 26 with single powers ($`g`$, $`\min\{d, H_P\}`$) that are not dimensionally
  consistent; the squares are implied by the definitions ($`Ri`$ dimensionless, $`D`$ in cm² s⁻¹).
* $`c_V \approx c_P/\Gamma_1`$ in the Prandtl number (exact for an ideal gas); the ion of the plasma
  viscosity is the mean ion of the composition.
* Not coded: the Solberg–Høiland and Goldreich–Schubert–Fricke instabilities (Heger et al. find
  them important only in late phases and for steep $`j`$ gradients); the rotationally enhanced wind
  of their eq. 48.
* The derivatives $`d\Omega/d\ln r`$ and $`H_v`$ are centred differences between mesh points;
  $`d_{\mathrm{inst}}`$ is the radial extent of the contiguous unstable run.

**[measured]** (`tests/mixing.rs`, analytic physics, 400 points) 5 M☉, $`\omega = 0.5`$, diffusion step, to the end of the
main sequence:

| | main sequence [Myr] | change |
|---|---|---|
| no rotation | 71.99 | – |
| $`\omega = 0.5`$, no rotational mixing | 72.87 | +1.2% |
| rotational mixing, $`f_c = 1/30`$, $`f_\mu = 0.05`$ (Heger et al. "B" set) | 72.93 | +1.3% |
| rotational mixing, $`f_c = 1/30`$, $`f_\mu = 0`$ | 121.84 | +69% |
| rotational mixing, $`f_c = 0.01`$, $`f_\mu = 0`$ (**default**; Heger et al.'s second set) | 91.20 | +27% |

The μ-gradient decides. At 35 Myr the rotational coefficients are $`10^6`$–$`10^7`$ cm² s⁻¹ in the
deep envelope (rising to $`10^{14}`$ near the surface, where the circulation velocity reaches its
$`c_s`$ cap), but with $`f_\mu = 0.05`$ they are zero in the layer just above the core, where the
receding core has left $`B \approx 0.8`$: no hydrogen reaches the core. With $`f_\mu = 0`$ the mixing
crosses that layer. The default $`f_c = 0.01`$, $`f_\mu = 0`$ is chosen because it gives the +20–30% of
the literature (Georgy et al. 2013: +24% for 5 M☉ at $`\omega_{\mathrm{ini}} = 0.5`$; Heger et al. support
it by solar Li, Be, B calibrations); it is a calibration, not a prediction. $`\omega = 0`$ reproduces
the diffusion step exactly (the coefficients vanish); $`J`$ is conserved to $`10^{-14}`$ over the run;
species masses to rounding.

Not included: magnetic braking, angular-momentum transport by magnetic torques or waves, the
advective (Zahn 1992) treatment of the circulation used by the Geneva models.


### Stage 4: splitting of non-radial modes (E3, plan 9.8)

Source: `crates/stellar-core/src/nonradial.rs` (`NonRadialMode::ledoux_c`, `splitting_uhz`,
`splitting_profile_uhz`); app: Oscillations tab; CLI: `--modes`, `--modes-csv`.

Rotation splits a mode of radial order $`n`$ and degree $`l`$ into $`2l+1`$ components of azimuthal
order $`m = -l \dots l`$. To first order in $`\Omega`$, for solid rotation, in the observer's frame:

```math
\delta\nu_{nlm} = \nu_{nlm} - \nu_{nl0} = m\,\left(1 - C_{nl}\right)\frac{\Omega}{2\pi}
```

Sign convention: perturbations vary as $`\exp[i(m\phi - \omega t)]`$, so $`m > 0`$ is a prograde
mode and has the higher frequency. $`C_{nl}`$ is the Ledoux constant, an integral over the
eigenfunctions (radial and horizontal displacements $`\xi_r`$, $`\xi_h`$):

```math
C_{nl} = \frac{\int_0^R \left(2\,\xi_r\,\xi_h + \xi_h^{2}\right)\rho\,r^{2}\,dr}{\int_0^R \left[\xi_r^{2} + l(l+1)\,\xi_h^{2}\right]\rho\,r^{2}\,dr}
```

(Ledoux 1951; the integral agrees with Reese 2015, eq. 3, **[compared]**). Limits: $`C_{nl} \to 0`$ for high-order p
modes; $`C_{nl} \to 1/[l(l+1)]`$ for high-order g modes, so $`l = 1`$ g modes are split by only
half the rotation frequency. Valid only for slow rotation ($`\Omega \ll \omega`$ and
$`\Omega \ll \Omega_{\mathrm{crit}}`$); centrifugal distortion (second order) is not included.

The integrals use $`dm = 4\pi r^2\rho\,dr`$ (trapezoid rule in $`m`$) and the eigenfunctions of the mode
solver, $`\xi_h = r\,y_2/(c_1\bar\omega^2)`$ ([Pulsations](09-pulsations.md)). For a rotation rate that
depends on radius, as in the evolved models of plan 5.2, the same first-order theory gives the
kernel integral, which is used whenever the model carries $`\Omega(r)`$:

```math
\delta\nu_{nlm} = \frac{m}{2\pi}\int_0^M K_{nl}\,\Omega\,dm, \qquad K_{nl} = \frac{\xi_r^{2} + l(l+1)\,\xi_h^{2} - 2\,\xi_r\xi_h - \xi_h^{2}}{\int_0^M \left[\xi_r^{2} + l(l+1)\,\xi_h^{2}\right] dm}
```

$`\int K\,dm = 1 - C_{nl}`$, so a uniform $`\Omega`$ gives the formula above (tested to $`10^{-10}`$). A model
without rotation in the structure uses the display value $`\Omega = \omega\,\Omega_{\mathrm{crit}}`$ of
stage 1, solid, labelled illustrative in the app.

**[measured]** ZAMS Sun, Cowling, 1600 points: $`C_{nl}`$ = 0.0057 (p₂₄) and 0.4944 (g₂₀) for $`l = 1`$;
0.0052 (p₂₄) and 0.1613 (g₂₀, against 1/6) for $`l = 2`$. The g-mode limit is approached slowly
(3% short at order 20 for $`l = 2`$).



## Why it matters

The ratio of centrifugal to gravitational acceleration at the equator is

```math
\epsilon_{\mathrm{rot}} = \frac{\Omega^2 R^3}{G M}
```

* Sun (period 25.4 d): $`2\times10^{-5}`$, negligible.
* Stars above about 1.3 M☉ are not braked by a magnetised wind. They typically rotate at
  150–300 km/s, which is 30–60% of the break-up speed (about 500 km/s for the 5 M☉ model).

For those stars rotation supports part of the weight, flattens the star, makes the poles hotter than
the equator, and mixes fresh hydrogen into the core (main sequence 20–30% longer in fast rotators,
literature value).

---
Previous: [Evolution in time](07-evolution.md) · [Contents](README.md) · Next: [Pulsations](09-pulsations.md)
