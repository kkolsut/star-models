# 5. Convection and mixing

This page covers three things: where energy is carried by convection, what the temperature gradient
is there, and how convection mixes the composition.

## Implemented

Source: `crates/stellar-core/src/structure/local.rs` (radiative gradient),
`crates/stellar-core/src/physics/convection.rs` (mixing-length theory),
`crates/stellar-core/src/structure/evolve.rs` (mixing).

### Radiative gradient

The gradient needed to carry the whole luminosity by radiation:

```math
\nabla_{\mathrm{rad}} = \frac{3\,\kappa\, L\, P}{16\pi\, a\, c\, G\, m\, T^4}
```

### Schwarzschild criterion

```math
\nabla_{\mathrm{rad}} > \nabla_{\mathrm{ad}} \;\Rightarrow\; \text{convective}, \qquad \nabla_{\mathrm{rad}} \le \nabla_{\mathrm{ad}} \;\Rightarrow\; \text{radiative},\; \nabla = \nabla_{\mathrm{rad}}
```

It is applied locally, in ZAMS and evolved models alike. The structure does not take composition
gradients into account; the Ledoux criterion (plan 8.3, below) acts on the mixing only.

### Mixing-length theory

Formulation of Kippenhahn, Weigert & Weiss (2012, §7), after Böhm-Vitense (1958).

*Gravity, pressure scale height, mixing length* (bounded scale height: C9, plan 1.4)

```math
g = \frac{G m}{r^2}, \qquad H_P = \frac{P}{\rho\, g}, \qquad \tilde H_P = \min\!\left(\frac{P}{\rho\, g},\ \sqrt{\frac{P}{G\,\rho^{2}}}\right), \qquad \ell = \alpha_{\mathrm{MLT}}\,\tilde H_P
```

$`H_P`$ diverges at the centre ($`\alpha H_P/r = 4900`$ at the innermost point of a 5 M☉ core with the
ordinary form); $`\tilde H_P`$ stays finite and needs no extra input. Only the mixing length uses
$`\tilde H_P`$; the $`H_P`$ that comes from the temperature gradient itself (in $`U`$ and
$`v_{\mathrm{conv}}`$ below) is the ordinary one. As $`g \to 0`$ the buoyancy vanishes, $`U`$ grows
and convection turns inefficient, but every quantity stays finite.

Source: Paxton et al. (2011, ApJS 192, 3), §5.1, unnumbered (arXiv:1009.1622v1, p. 28): the
alternate definition $`\lambda_P' = (P/G\rho^2)^{1/2}`$ is used when $`\lambda_P' < \lambda_P = P/g\rho`$,
which is the minimum above. Paxton et al. attribute it to Eggleton (1971), but that paper
(MNRAS 151, 351–364, read in full) does not contain it: it uses the ordinary $`H_P`$ in its
mixing-length formulae (Appendix, eq. 57). Eggleton (1972, MNRAS 156, 361), p. 364, only notes
that $`H_P \to \infty`$ at the centre and "perhaps should be replaced by something which tends to
a finite value"; it gives no formula. Cite Paxton et al. 2011 for the formula.

**[measured]** ZAMS models of 0.5, 1, 3, 5, 10 and 20 M☉, the Sun at 4.57 Gyr and the 3 and 5 M☉
main-sequence lifetimes are unchanged to $`10^{-4}`$ (the regression baseline): in a convective core
the gradient is adiabatic either way. What changes is $`v_{\mathrm{conv}}`$ near the centre, and
overshoot (2.1) and diffusion (8.1) now see a finite mixing length.

*Efficiency parameter and driving*

```math
U = \frac{3\, a\, c\, T^3}{c_P\, \rho^2\, \kappa\, \ell^2}\sqrt{\frac{8 H_P}{g\, \delta}}, \qquad W = \nabla_{\mathrm{rad}} - \nabla_{\mathrm{ad}}
```

*The cubic*, and the form solved in the code with $`\eta = \xi - U \ge 0`$

```math
(\xi - U)^3 + \frac{8U}{9}\left(\xi^2 - U^2 - W\right) = 0 \quad\Longleftrightarrow\quad \eta^3 + \frac{8U}{9}\left(\eta^2 + 2U\eta - W\right) = 0
```

Newton's method starts from the upper bound $`\eta_{\max} = \sqrt{U^2 + W} - U`$ and converges
monotonically.

*Gradient, velocity and flux fraction*

```math
\nabla = \nabla_{\mathrm{ad}} + \eta\,(\eta + 2U), \qquad v_{\mathrm{conv}} = \eta\, \ell \sqrt{\frac{g\, \delta}{8 H_P}}, \qquad \frac{F_{\mathrm{conv}}}{F} = \frac{\nabla_{\mathrm{rad}} - \nabla}{\nabla_{\mathrm{rad}}}
```

Limits: $`U \ll 1`$ gives $`\nabla \to \nabla_{\mathrm{ad}}`$ (efficient, deep interior);
$`U \gg 1`$ gives $`\nabla \to \nabla_{\mathrm{rad}}`$ (inefficient, just below the photosphere).

### Mixing

After each burning step, every convective zone of the previous model is mixed completely:

```math
X \;\leftarrow\; \bar X_{\mathrm{zone}} = \frac{\int_{\mathrm{zone}} X\, dm}{\int_{\mathrm{zone}} dm} \qquad \text{(same for } Y, Z\text{)}
```

### Step overshoot of convective cores (D16, plan 2.1)

Input $`\alpha_{\mathrm{ov}}`$ (`StarParams::alpha_ov`), default 0 (off), range 0–0.5. Before the
mixing step, a convective zone that starts at the innermost point is extended from its Schwarzschild
boundary $`r_{\mathrm{cc}}`$ (interpolated linearly in $`\nabla_{\mathrm{rad}} - \nabla_{\mathrm{ad}}`$) to

```math
r_{\mathrm{ov}} = r_{\mathrm{cc}} + \alpha_{\mathrm{ov}}\,\min\!\left(H_P(r_{\mathrm{cc}}),\ r_{\mathrm{cc}}\right), \qquad \alpha_{\mathrm{ov}} \approx 0.2
```

* Every mesh point with $`r \le r_{\mathrm{ov}}`$ is mixed with the core, and the burning rate is
  averaged over the same region for the time-step limit. A convective run reached by the extension is
  merged into it.
* $`H_P(r_{\mathrm{cc}})`$ is interpolated linearly in $`r`$ between the two points around the
  boundary. At the boundary $`H_P`$ is finite, so the bounded scale height of plan 1.4 is not needed
  here; $`\min(H_P, r_{\mathrm{cc}})`$ limits small cores.
* Mixing only: the temperature gradient in the extension stays radiative, and the structure
  equations do not see $`\alpha_{\mathrm{ov}}`$. A ZAMS model is identical for every value.
* Output: the mixed-core mass and radius (`mixed_core_q`, `mixed_core_r`) next to the convective core;
  equal to it for $`\alpha_{\mathrm{ov}} = 0`$.

Envelope overshoot and overshoot of convective shells are not included.

With instant mixing (the default) there is no other mixing outside the Schwarzschild boundaries. The
diffusion step below adds exponential overshoot, semiconvection, rotational mixing and settling.

### How good this is **[measured]**

* **Gradient.** Deep convection is adiabatic: $`\nabla - \nabla_{\mathrm{ad}} \le 1.4\times10^{-7}`$
  in the 5 M☉ core. In the Sun it peaks at 0.111 at $`r = 0.9997\,R`$.
* **$`\alpha_{\mathrm{MLT}}`$ has almost no effect today.** For 1 M☉, $`\alpha = 1.0, 1.8, 2.5`$
  gives $`R = 1.1293, 1.1218, 1.1191`$ R☉. The cause is the shallow convective envelope
  ($`2\times10^{-6}`$ of the mass), which comes from the opacity and the EOS, not from the
  convection theory.
* **Instant mixing is justified.** Gas crosses the 5 M☉ core in about a month
  ($`v_{\mathrm{conv}} \approx 10^4`$ cm/s); the main sequence lasts 72 Myr.
* **The mixing length is bounded at the centre** since plan 1.4. With the ordinary $`H_P`$ it was
  $`\alpha H_P / r = 4900`$ at the innermost point of the 5 M☉ core; only the plotted velocity was
  affected, and no regression value moved when the bound was added.
* **Overshoot lengthens the main sequence.** Main-sequence lifetime for
  $`\alpha_{\mathrm{ov}} = 0, 0.1, 0.2`$: 268.6, 304.0, 338.3 Myr for 3 M☉ and 72.0, 80.6, 88.6 Myr for
  5 M☉ (+26% and +23% at 0.2; re-measured after stage 1). The largest mixed core of the 3 M☉ run
  grows from 0.173 to 0.241 of the mass. 1.1 M☉, which keeps a radiative core, is bit-identical with
  and without overshoot to 5 Gyr. Fuel accounting closes to 0.4% in all six runs
  (`tests/overshoot.rs`). The default stays 0 until
  the joint assessment (plan 7.7).
* **The step is not a prediction.** Without overshoot (the default) the convection-related error of the
  evolution results is still dominated by its absence.

### Ledoux criterion and semiconvection (D17, plan 8.3)

```math
\nabla_{\mathrm{L}} = \nabla_{\mathrm{ad}} + \frac{\varphi}{\delta}\,\nabla_\mu, \qquad \nabla_\mu = \frac{d\ln\mu}{d\ln P}, \qquad \varphi = \left(\frac{\partial\ln\rho}{\partial\ln\mu}\right)_{P,T}
```

A layer with $`\nabla_{\mathrm{ad}} < \nabla_{\mathrm{rad}} < \nabla_{\mathrm{L}}`$ is semiconvective:
unstable by Schwarzschild, stabilised by the composition gradient, and mixed slowly.
$`\varphi = 1`$ for the implemented EOS.

*General composition term.* $`\varphi\,\nabla_\mu`$ assumes the composition enters the EOS only
through one mean molecular weight. That holds for the implemented EOS. It does not for the planned
ones, where $`\rho`$ depends separately on the ion and electron abundances, on ionisation and later
on non-ideal terms. The general form, with the sum over independent species (one mass fraction is
eliminated by $`\sum_i X_i = 1`$):

```math
B = \sum_i \left(\frac{\partial\ln\rho}{\partial X_i}\right)_{P,T,X_{j\ne i}} \frac{dX_i}{d\ln P}, \qquad \nabla_{\mathrm{L}} = \nabla_{\mathrm{ad}} + \frac{B}{\delta}
```

Reading of the derivative: when an independent $`X_i`$ is varied, the eliminated species varies by
the opposite amount so that the sum stays 1, and all other independent $`X_j`$ are held fixed. It
is not a derivative with every other mass fraction fixed.

Convention: this $`B`$ equals $`\delta`$ times the $`B`$ of Paxton et al. (2013, §3.3, eqs. 5–8),
where $`N^2 = (g^2\rho/P)\,\delta\,(\nabla_{\mathrm{ad}} - \nabla + B_{\mathrm{MESA}})`$. The two
forms were compared and are equivalent.

$`B`$ reduces to $`\varphi\nabla_\mu`$ for an ideal mixture. The partial derivatives come from the
EOS (by differences at fixed $`P`$, $`T`$). From phase 6 on, $`B`$ is the production expression, in
the Ledoux criterion and in $`N^2`$ ([Pulsations](09-pulsations.md)).

*Implemented* (option `MixingParams::ledoux`, CLI `--ledoux`, default off; it switches on the
diffusion step below). Source: `structure/mixing.rs`, `Profile::nabla_l`.

* $`\nabla_{\mathrm{L}} = \nabla_{\mathrm{ad}} + B/\delta`$ is a profile column (`nabla_L`) of every model;
  `Profile::ledoux_convective` ($`\nabla_{\mathrm{rad}} > \nabla_{\mathrm{L}}`$) and
  `Profile::semiconvective` ($`\nabla_{\mathrm{ad}} < \nabla_{\mathrm{rad}} \le \nabla_{\mathrm{L}}`$) are reported
  next to the Schwarzschild flag (`convective`) and the $`N^2 < 0`$ test (`ledoux_unstable`).
* With the option on, only Ledoux-convective layers get $`D_{\mathrm{conv}}`$ and burn as mixed zones;
  semiconvective layers get the coefficient of Langer, Sugimoto & Fricke (1983), as written by Heger,
  Langer & Woosley (2000, ApJ 528, 368, eq. 15, p. 6; read in arXiv:astro-ph/9904132) **[compared]**:

```math
D_{\mathrm{sc}} = \frac{\alpha_{\mathrm{sc}}\,K}{6\,c_P\,\rho}\,\frac{\nabla - \nabla_{\mathrm{ad}}}{\nabla_{\mathrm{L}} - \nabla}, \qquad K = \frac{4acT^3}{3\kappa\rho}
```

  with $`\nabla = \nabla_{\mathrm{rad}}`$ (the radiative gradient of the layer) and the denominator
  bounded below by $`10^{-6}`$. $`\alpha_{\mathrm{sc}}`$ (`alpha_sc`, default 0.04, the value of Heger et al.
  2000, p. 6, after Langer 1991) is a user parameter.
* **Mixing only.** The temperature gradient of the structure is not changed: semiconvective layers
  keep the mixing-length gradient of the Schwarzschild criterion (close to $`\nabla_{\mathrm{ad}}`$), not
  $`\nabla_{\mathrm{rad}}`$. The difference is at most $`B/\delta`$ in those layers. Doing it in the
  structure would put a jump of $`B/\delta`$ into $`\nabla`$ at $`\nabla_{\mathrm{rad}} = \nabla_{\mathrm{L}}`$ and a
  composition gradient (a non-local quantity) into the Newton problem.

**[measured]** (`tests/mixing.rs`) Homogeneous models have $`\nabla_{\mathrm{L}} = \nabla_{\mathrm{ad}}`$ exactly;
$`B`$ equals $`\nabla_\mu`$ (same differences) to $`10^{-9}`$ for the ideal EOS; species are conserved to
$`10^{-16}`$ of $`M`$ by the step; off, the results are those of the diffusion step (8.1). A 15 M☉
star at 6 Myr with the option on has 24 semiconvective points above its core (largest
$`D_{\mathrm{sc}} = 4.7\times10^{7}`$ cm² s⁻¹; $`X_c = 0.435`$), and the fuel accounting closes to 0.5%.

### Mixing as diffusion (plans 8.1, 8.2)

Replaces instant mixing; solved implicitly on the mass mesh for each species (Langer, El Eid &
Fricke 1985, A&A 145, 179, eq. 1, p. 180, without its nuclear term):

```math
\frac{\partial X_i}{\partial t} = \frac{\partial}{\partial m}\left[\left(4\pi r^{2}\rho\right)^{2} D\,\frac{\partial X_i}{\partial m}\right]
```

*Diffusion coefficients*: convection, and exponential overshoot beyond a reference point $`r_0`$
(Herwig 2000, $`f \approx 0.016`$, p. 954)

```math
D_{\mathrm{conv}} = \tfrac{1}{3}\,v_{\mathrm{conv}}\,\ell, \qquad D_{\mathrm{ov}}(r) = D_0\,\exp\!\left(-\frac{2\,|r - r_0|}{f\,H_{P,0}}\right)
```

Sources: $`D_{\mathrm{conv}}`$ is Langer et al. (1985), p. 180, text before eq. 2 ("$`D_c = 1/3\,v_c l`$",
after Weaver et al. 1978). $`D_{\mathrm{ov}}`$ is Herwig (2000), §3, eq. 2, p. 954
($`D_{\mathrm{OV}} = D_0 \exp(-2z/H_v)`$, $`H_v = f H_P`$, $`z`$ the geometric distance from the
edge of the convective zone), in the form with $`r_0`$ and $`H_{P,0}`$ of Paxton et al. (2011),
§5.2, eq. 2 ($`\lambda_{P,0}`$ "the pressure scale height at that location"). Pedersen et al.
(2018, A&A 614, A128, §2.2, eq. 2; compared in arXiv:1802.02051v1) write the same exponential with
$`H_{P}`$ at the Schwarzschild boundary instead of at $`r_0`$; the two differ at order $`f_0`$.

*Where $`D_0`$ is taken.* Not at the boundary itself: mixing-length theory gives
$`v_{\mathrm{conv}} \to 0`$ there, so $`D_0`$ would vanish and with it the overshoot. $`D_0`$ is
taken at a reference point $`r_0`$ inside the convective zone, a distance $`f_0 H_P`$ from the
Schwarzschild boundary $`r_{\mathrm{b}}`$ (on the convective side):

```math
|r_0 - r_{\mathrm{b}}| = f_0\,H_P(r_{\mathrm{b}}), \qquad D_0 = D_{\mathrm{conv}}(r_0), \qquad H_{P,0} = H_P(r_0)
```

The exponential of the formula above starts at $`r_0`$, with scale $`f\,H_{P,0}`$. Between $`r_0`$
and the far side it replaces $`D_{\mathrm{conv}}`$. $`f`$ and $`f_0`$ are two separate calibrated
parameters; $`f_0`$ does not modify the scale. *Value of $`f_0`$.* No source fixes it, and the
earlier "$`f_0 \approx 0.005`$ is a common choice" is withdrawn: Herwig (2000) has no $`f_0`$; the
MESA controls documentation (`overshoot_f0`, read 2026-11-11) gives default 0, requires the user
to set a positive value, and illustrates it with $`f_0 = 0.05`$, $`f = 0.25`$; Pedersen et al.
(2018, §3.1, arXiv v1 p. 4) use $`f_0 = 0.001`$ ("≈ 2 steps in resolution" into the core) with
$`f = 0.010`$–$`0.020`$ (their Table 2). Here $`f_0`$ is a user parameter with no sourced default;
it should be small compared with $`f`$ and a few mesh points wide. An exponential has no fixed
reach: how far the mixing is effective depends on the time available, and in the code on a
cut-off, below which $`D`$ is set to zero (a stated parameter; a relative one such as
$`D < 10^{-10} D_0`$ is a modelling choice of these pages, while Herwig 2000, p. 954, uses an
absolute $`10^{-2}`$ cm² s⁻¹). Two sources, cited separately: the exponential, its factor 2, a
normalisation near the boundary ($`D_0`$ "the diffusion coefficient in the convectively unstable
region near the convective boundary") and the absolute cut-off are Herwig's (2000, §3, eq. 2,
p. 954; earlier quoted here as §2) **[compared]**; the explicit reference point a distance
$`f_0 H_P`$ inside the zone, with the exponential starting there, is the convention of the MESA
code (Paxton et al. 2011, §5.2, eq. 2; `overshoot_f0` control; Pedersen et al. 2018, §2.1–2.2,
$`r_0 = r_{\mathrm{cc}} - f_0 H_{P,\mathrm{cc}}`$) **[compared]**, not Herwig's own
boundary-distance definition. $`H_P`$ is the bounded scale height $`\tilde H_P`$ for small cores.

*The parameters are not universal.* $`f \approx 0.016`$ and $`\alpha_{\mathrm{ov}} \approx 0.2`$ are
typical calibrations for intermediate-mass main-sequence stars; observations suggest a dependence on
mass. The two are not interchangeable by a fixed factor (a rough guide is
$`\alpha_{\mathrm{ov}} \sim 10 f`$), and they give different composition profiles: a step produces a
sharp edge, the exponential a smooth one. Both stay user parameters.

Instant mixing is the limit $`D \to \infty`$ inside convective zones and $`D = 0`$ elsewhere; the
new step must reproduce it. Rotational mixing ([Rotation](08-rotation.md)) adds further terms to
$`D`$.

*Implemented.* Source: `crates/stellar-core/src/structure/mixing.rs`, `solver/tridiagonal.rs`.
Instant mixing stays the default; any of the options `MixingParams::diffusion` (CLI `--diffusion`),
`f_ov`, `ledoux`, `rotational`, `settling` switches the composition step of an evolution run to the
diffusion step. Choices made:

* **Coefficients from the previous model**, as the instant mixing uses its zones. $`D`$ at the mesh
  points; at a face between two points the harmonic mean of the two (zero if either is zero, so a
  zone does not reach its first stable point, as with instant mixing), and
  $`(4\pi r^2\rho)^2 \to (4\pi r_k^2\rho_k)(4\pi r_{k+1}^2\rho_{k+1})`$.
* **Backward Euler on the point masses** of the composition step (half of each neighbouring
  interval) with zero flux at both ends: $`\Delta m_k(X'_k - X_k) = \Delta t\,[F_{k+1/2} - F_{k-1/2}]`$.
  The tridiagonal matrix has known column sums ($`\Delta m_k`$), so its Thomas elimination is
  written with pivots that are sums of positive terms (`solve_conservative`): no cancellation when
  the couplings exceed the cell masses by 20 orders of magnitude, as in a convective core.
* Each of $`X`$, $`Y`$, $`Z_0`$, $`X_{\mathrm{C}}`$, $`X_{\mathrm{O}}`$ diffuses with the same $`D`$, so the sum
  stays 1 at every point. **Burning follows the mixing**, as before: a convective zone (with its step
  overshoot) still burns as one unit at its averaged rate; points outside burn locally.
* $`D_{\mathrm{conv}} = \tfrac13 v_{\mathrm{conv}}\,\ell`$ with $`\ell = \alpha_{\mathrm{MLT}}\tilde H_P`$ of the model.
* Step overshoot (2.1) with diffusion: the extension gets the mean $`D_{\mathrm{conv}}`$ of the core.
* **Exponential overshoot** (8.2, option `f_ov`, CLI `--f-ov`, default 0 = off) at **every**
  convective boundary (core, shells, base of the envelope), as Herwig (2000) and MESA do; the step
  overshoot remains core-only. $`r_{\mathrm{b}}`$ is interpolated linearly in
  $`\nabla_{\mathrm{rad}} - \nabla_{\mathrm{ad}}`$ (or $`- \nabla_{\mathrm{L}}`$ with the Ledoux option); $`r_0`$,
  $`D_0 = D_{\mathrm{conv}}(r_0)`$ and $`H_{P,0} = \tilde H_P(r_0)`$ are interpolated linearly in $`r`$; between
  $`r_0`$ and $`r_{\mathrm{b}}`$ the exponential replaces $`D_{\mathrm{conv}}`$ where it is smaller. $`f_0`$
  (`f0_ov`, CLI `--f0-ov`) defaults to 0.005 **as a choice of this code, not a sourced value** (see
  above); the cut-off (`d_ov_min`, CLI `--d-ov-min`) defaults to Herwig's absolute
  $`10^{-2}`$ cm² s⁻¹.

**[measured]** (`tests/mixing.rs`, 400 points, analytic physics)

* $`D = 10^{30}`$ cm² s⁻¹ in the mixed zones and 0 elsewhere reproduces instant mixing of an evolved
  3 M☉ model to $`1\times10^{-16}`$; every species mass is conserved by the step to
  $`10^{-15}`$ of $`M`$ (diffusion, overshoot, Ledoux, settling).
* With $`D_{\mathrm{conv}} = \tfrac13 v_{\mathrm{conv}}\ell`$ the 3 M☉ main-sequence lifetime is 268.76 Myr, the same as
  with instant mixing to the printed digits ($`D_{\mathrm{conv}} \sim 10^{14}`$ cm² s⁻¹ mixes the core in
  days); total-energy residual $`-9\times10^{-4}`$, fuel ratio 0.997.
* Exponential overshoot, 3 M☉: $`f = 0, 0.01, 0.02`$ gives 268.8, 308.3, 349.4 Myr (+15%, +30%); compare
  the step $`\alpha_{\mathrm{ov}} = 0.1, 0.2`$: 304.0, 338.3 Myr. $`f = 0`$ is the plain diffusion step,
  bit for bit. The largest jump of $`X`$ between neighbouring points at 150 Myr is
  0.024 with $`f = 0.02`$ against 0.029 with the step $`\alpha_{\mathrm{ov}} = 0.2`$ (smaller, not zero:
  the receding core leaves a steep gradient in both).

### Gravitational settling (F1, plan 8.5)

Helium and metals sink slowly relative to hydrogen. An advection term with the diffusion velocity
$`w_i`$ of each species, from Thoul, Bahcall & Loeb (1994):

```math
\frac{\partial X_i}{\partial t} = -\frac{\partial}{\partial m}\left(4\pi r^{2}\rho\, X_i\, w_i\right)
```

Source: Thoul, Bahcall & Loeb (1994), eqs. 1–2, p. 829:
$`\partial X_s/\partial t = -(\rho r^2)^{-1}\,\partial_r[r^2 X_s T^{5/2}\xi_s]`$ with
$`\xi_s = w_s\rho/T^{5/2}`$ (Lagrangian time derivative); with $`dm = 4\pi r^2\rho\,dr`$ this is
the form above. $`w_s`$ is measured relative to the mean (mass-weighted) velocity (eqs. 5–6,
p. 830), so $`\sum_s \rho_s w_s = 0`$ (eq. 19, p. 831). The velocities come from Burgers'
equations with residual heat flows (eqs. 11–13, 17–19, pp. 830–831), solved as the linear system
eqs. 21–38 (pp. 831–832); radiative forces are neglected (p. 828). Their analytic fits
$`\xi_s = A_p\,\partial_r\ln p + A_T\,\partial_r\ln T + A_H\,\partial_r\ln C_H`$ (eq. 3, p. 829) with
quadratic coefficients in $`X`$ for H, O and Fe (eqs. 56–58, p. 839) use constant Coulomb
logarithms at their solar-centre values and are stated to hold for the solar interior only
(p. 840); $`w_{\mathrm{He}}`$ then follows from eq. 54 (p. 836). Outside the Sun the full system,
not the fits, is needed.

Size in the Sun over 4.6 Gyr: surface $`Y`$ falls by about 0.03 and $`Z`$ by about 10%. Checked
2026-11-12 against the standard solar models of Vinyoles et al. (2017, ApJ 835, 202, Table 4;
arXiv:1611.09867v4): B16-GS98 has $`Y_{\mathrm{ini}} = 0.2718`$, $`Y_S = 0.2426`$ ($`\Delta Y = -0.029`$)
and $`Z_{\mathrm{ini}} = 0.0187`$, $`Z_S = 0.0170`$ (−9%); B16-AGSS09met has 0.2613 → 0.2317
($`-0.030`$) and 0.0149 → 0.0134 (−10%). These are a test target for plan 8.5, not inputs.

*Implemented* (option `MixingParams::settling`, CLI `--settling`, default off). Sources:
`physics/settling.rs` (velocities), `structure/mixing.rs` (fluxes). Choices made:

* **The full Burgers system, not the fits**: TBL eqs. 11–22 for electrons, ¹H, ⁴He and one metal
  species, fully ionised ¹⁶O (TBL find O and Fe velocities within ~20% of each other in the Sun),
  solved in CGS units as a 10 × 10 linear system per mesh face (LU with partial pivoting after row
  equilibration). Unknowns $`w_s`$, $`r_s`$, $`eE`$, $`g`$; $`g`$ comes out as $`-(1/\rho)\,dp/dr`$, a check.
  The Coulomb logarithm is TBL eq. 12 **with the exponent 1.2** on $`4kT\lambda/(Z_sZ_te^2)`$: the
  printed equation lacks it; the README of the authors' routine (sns.ias.edu/~jnb, "SNdata/Export/
  Diffusion") calls this a typo and its code reads `CL(I,J)=0.81245*LOG(1.+0.18769*XIJ**1.2)`
  **[compared]**. The gas pressure is taken as $`nkT`$ (radiation pressure and degeneracy neglected,
  as in TBL); $`X_{\mathrm{C}}`$ and $`X_{\mathrm{O}}`$ from helium burning count as metals for the friction
  but do not settle.
* **Fluxes.** By linearity, $`w = w_0 + (\partial w/\partial Y')\,Y' + (\partial w/\partial Z')\,Z'`$ with
  hydrogen compensating ($`'`$ = radial gradient), from three solves with one matrix. Helium and the
  metals are the primary species and hydrogen takes the remainder: the pressure-and-temperature
  part $`w_0`$ is upwinded and implicit, which keeps $`Y`$ and $`Z_0`$ non-negative where they drain
  away; the self-gradient part is implicit diffusion with the face abundance frozen; the
  cross-gradient part is explicit. All are in flux form, so the species masses are conserved.
* Gravitational settling requires $`X \ge 10^{-3}`$ on both sides of the face, using
  the existing H-exhaustion definition. In H-free He/C/O layers the compensating
  species is absent. Treating a Y gradient there as an opposing H gradient generated
  spurious transport at the core edge in the [1 M☉ check](../measurements/post-ms-follow-up.md).
  The face still transmits ordinary mixing. This is a restriction on the three-ion
  approximation. A calculation of microscopic separation within the H-free core would
  need to transport the products of helium burning as well.
  In a radiative envelope settling empties the surface of helium and
  metals within $`10^8`$ yr, since radiative levitation is not included: the option is meant for stars
  with convective envelopes.

**[measured]**

* Velocities against the TBL fits (eqs. 3–4, accurate to 15%) at $`\rho = 150`$ g cm⁻³,
  $`T = 1.55\times10^7`$ K (where the fits fix the Coulomb logarithms): $`A_p(\mathrm{H})`$,
  $`A_T(\mathrm{H})`$, $`A_H(\mathrm{H})`$ within 1–6% for $`X = 0.35, 0.5, 0.7`$ (`settling.rs` tests).
* The analytic Sun at 4.57 Gyr (its convective envelope holds $`\sim10^{-6}`$ of the mass): surface
  $`Y`$ 0.280 → 0.010, $`Z`$ 0.0200 → 0.0005, central $`Y`$ 0.4705 → 0.4864, $`L`$ 0.513 → 0.523 L☉.
  The surface depletion is far too large because the envelope is too thin, not because of the
  velocities.
* With the full stage-4 physics (Fermi–Dirac EOS with ionisation, OPAL/Ferguson tables, Krishna Swamy
  atmosphere; 400 points), 1 M☉ with $`Y_0 = 0.2834`$, $`(Z/X)_0 = 0.0270`$, $`\alpha_{\mathrm{MLT}} = 2.02`$ at
  4.57 Gyr (the first model of the 8.6 calibration): surface $`Y`$ 0.2834 → 0.2516
  (**$`\Delta Y_s = -0.032`$**), surface $`Z`$ 0.01881 → 0.01688 (**−10.2%**), $`(Z/X)_s`$ 0.0270 → 0.0231. The
  target from the B16 standard solar models (−0.029 to −0.030 in $`Y`$, −9 to −10% in $`Z`$) is met;
  test `tests/mixing.rs::sun_with_full_physics` (ignored: hours).


## Planned

### Mixing-length cubic in the atmosphere (D13, plan phase 3)

With a non-grey $`T(\tau)`$ relation the cubic above changes near the surface: its coefficient and
its driving term take the Hopf factor $`A = 1 + q'(\tau)`$, and optically thin elements need a
separate loss parameter. The equations are in
[Boundary conditions](06-boundary-conditions.md); they reduce to the cubic of this page for
$`A = 1`$.

### After the main sequence (stage 9)

*Convective boundaries of growing cores (plan P.9, predictive mixing implemented as an option).* A
helium-burning core turns carbon and oxygen into a higher opacity, so $`\nabla_{\mathrm{rad}}`$ rises at
its edge: mixing at the boundary would make the next cell convective, but the Schwarzschild test on the
unmixed cell says no. With the point-wise test the core splits into a core and a detached shell, and
the lifetime and C/O depend on the mesh.

Implemented (`structure/evolve.rs`, `predictive_core_end`; `EvolutionOptions::predictive_mixing`, on in
the post-main-sequence options, off by default), after Paxton et al. (2018, ApJS 234, 34, §2; read
2026-12-24 from arXiv:1710.08424): before the composition step the point just outside the convective core is
mixed into it tentatively (mass average of every species); the EOS and opacity at that point's $`P`$,
$`T`$ with the mixed composition give $`\nabla_{\mathrm{rad}}`$ (at its $`L`$, $`m`$) and
$`\nabla_{\mathrm{ad}}`$; if $`\nabla_{\mathrm{rad}} > \nabla_{\mathrm{ad}}`$ the core takes the point and the
test is repeated, at most over half of the remaining points. The mixed gas has no composition gradient, so
the Ledoux criterion is the same. While the core burns helium the extension also stops, as in the source,

* where it would lower $`\nabla_{\mathrm{rad}}/\nabla_{\mathrm{ad}} - 1`$ below 0.005 at a point of the
  core, which would split the core at the minimum of $`\nabla_{\mathrm{rad}}`$ (their
  `predictive_superad_thresh`);
* where the helium brought in exceeds what the core burns in the step, so that $`Y_c`$ never rises (their
  `predictive_avoid_reversal`): this suppresses the core breathing pulses. Whether those are real is
  open; suppressing them is a choice.

*The same rule for overshoot and merging zones* (`evolve::helium_ingestion_limit`). With step overshoot a core
reached a detached convective shell and swallowed it whole: $`Y_c`$ rose from 0.030 to 0.048 within one step
of any length, and the run stopped **[measured]**. So the convective core of a helium-burning star always
mixes completely (for $`Y_c < 0.1`$ only the part that is already uniform), but it mixes with the rest (overshoot,
predictive mixing, a neighbouring zone; for $`Y_c < 0.1`$ also new growth of the convective core) only by the fraction $`f`$ of the way to their common mean,

```math
X_i \to X_i + f\,(\langle X_i\rangle - X_i), \qquad f = \min\!\left(1, \frac{\Delta Y_{\mathrm{burnt}}}{\langle Y\rangle - Y_{\mathrm{core}}}\right)
```

that brings in the helium burnt in the step. Leaving out whole cells instead does not work: a cell with more
helium than one step may bring in is never added, and the core stops growing (helium-burning lifetime of 5 M☉
9.8 instead of 13.6 Myr **[measured]**). For diffusion we first solve with all faces open.
The trial rise is the greater of the mass-averaged Y of the original core and that of the extended
run after diffusion, less the original core mean. This checks both possible averages because the
full network homogenises the accepted run before burning. If the rise exceeds the estimated burn,
solve again with zero diffusion and settling flux through the core edge. Use the same weight
$`f = \Delta Y_{\rm burnt}/\Delta Y_{\rm trial}`$ for all species and cells in
$`X = (1-f) X_{\rm closed} + f X_{\rm open}`$. Split the run there for burning.
This limits the integrated flux, including transport by exponential tails. It bounds the mean
increase against the old rates, with no guarantee of monotonic central Y after remapping and network
integration. With predictive mixing disabled both prescriptions are inactive.
Until 2026-12-25 growth of the convective core itself was not limited: $`Y_c`$ rose from 0.026 to 0.044 in one step
at 3 M☉, and the final carbon depended on when that happened by ±0.03 **[measured]**.

Otherwise the extended core is mixed as one unit, with step overshoot on top if that is on; with the diffusion
step the extension gets the mean $`D_{\mathrm{conv}}`$ of the core. The boundary between points is not
interpolated: with $`|\Delta Y| \le 0.05`$ per interval the mesh is fine at the edge of the core. Lifetimes
and C/O of helium-burning cores: [`docs/measurements/post-ms-validation.md`](../measurements/post-ms-validation.md).

*Overshoot below the convective envelope (plan P.16).* `MixingParams::f_ov_env` applies the exponential
overshoot of plan 8.2 at the base of the envelope only (at least `f_ov`; 0 = off, the default; any value
> 0 switches to the diffusion step). The third dredge-up depends on it. It is a choice, not a
measurement: Herwig (2000) uses 0.016, MIST 0.0174. `MixingParams::f_ov_pulse` does the same at the base of the
convective zone of a thermal pulse (a hydrogen-free zone inside the envelope around a C/O core); the pulses get
stronger and the dredge-up deeper. The NuGrid models take 0.008 (Ritter et al. 2018, arXiv:1709.08677, read
2026-12-25).

*Thermohaline mixing (plan P.14, implemented as an option).* `MixingParams::alpha_th` (CLI
`--thermohaline <α>`; 0 = off, the default; any value > 0 switches to the diffusion step). Where the mean
molecular weight increases outwards in a radiative layer ($`\nabla_\mu < 0`$), as above the hydrogen
shell after the red-giant bump once ³He burning lowers μ (Charbonnel & Zahn 2007, A&A 467, L15
**[check source]**; it needs the ³He network of plan P.6), the composition diffuses with

```math
D_{\mathrm{th}} = \alpha_{\mathrm{th}}\,\frac{3K}{2\rho c_P}\,\frac{-\nabla_\mu}{\nabla_{\mathrm{ad}} - \nabla}, \qquad K = \frac{4acT^3}{3\kappa\rho}
```

(Kippenhahn, Ruschenplatt & Thomas 1980; compared with MESA's `thermohaline_option = 'Kippenhahn'`,
`turb/private/thermohaline.f90`, read 2026-12-12: the same expression with the composition term B = ∇_μ
of an ideal gas and ∇ = ∇_rad in radiative layers). μ counts ³He as its own species (one particle per
mass unit against ¾ for ⁴He; `mixing::mu_with_he3`); ∇_μ from central differences in ln P. α_th is a
calibration: about 2 in the original form, about 667 (MESA's $`C_t = 1000`$ convention of Charbonnel &
Zahn) to reproduce red-giant surface abundances **[check source]**. Test `tests/network.rs`.

*Radiation-dominated envelopes (plan P.17, MLT++ implemented as an option).* `EvolutionOptions::mlt_plus_plus`
(CLI `--mlt-pp`; off by default, also with `--post-ms`). Paxton et al. (2013, ApJS 208, 4, §7.2, read
2026-12-12 from arXiv:1301.0319) as implemented in MESA (`star/private/turb_info.f90`,
`set_gradT_excess_alpha`, `adjust_gradT_excess`; defaults from `star/defaults/controls.defaults`):
per step a boost fraction α ∈ [0, 1] from λ_max = max L_rad/L_Edd (outside the β minimum) and
β_min = min P_gas/P × (1 + X_c) of the previous model, 1 for λ ≥ 1 and β ≤ 0.35, 0 for λ ≤ 0.4 or
β ≥ 0.45 with MESA's linear ramps (λ₁ = 1, β₁ = 0.35, λ₂ = 0.5, β₂ = 0.25, Δλ = Δβ = 0.1); where
∇ − ∇_ad > f₁ = 10⁻⁴ the gradient becomes $`a\nabla + (1 - a)\nabla_{\mathrm{ad}}`$, $`a = f_2 + (1 - f_2)(1 - \alpha)`$,
f₂ = 10⁻³. MESA's time smoothing of α is not reproduced. A numerical device, not physics.

### Not planned

* A different convection theory (full-spectrum turbulence, 3D-calibrated $`\alpha`$, time-dependent
  convection). They change only the thin superadiabatic layer and bring nothing before the opacity
  and EOS upgrades.
* Turbulent pressure. It is about 10% of the pressure at the top of the solar convection zone and
  shifts oscillation frequencies, but hardly changes $`R`$ or $`L`$.

---
Previous: [Nuclear burning](04-nuclear-burning.md) · [Contents](README.md) · Next: [Boundary conditions](06-boundary-conditions.md)
