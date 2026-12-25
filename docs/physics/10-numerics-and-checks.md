# 10. Numerical method and checks

How the equations of pages 1 to 9 are solved, and the quantities derived from a converged model.

## Implemented

Source: `crates/stellar-core/src/structure/mesh.rs`, `solver/henyey.rs`, `solver/banded.rs`,
`structure/initial.rs`, `structure/solve.rs`, `structure/model.rs`.

### Mesh

$`N`$ points in $`q = m/M`$ from $`10^{-6}`$ to 1, uniform in the stretched coordinate

```math
s(q) = a \ln q + b\, q - c \ln\!\left(1 - q + 10^{-12}\right), \qquad a = \frac{0.15}{\ln 10^{6}}, \quad b = 0.45, \quad c = \frac{0.40}{\ln 10^{12}}
```

This puts about 15% of the points near the centre (logarithmic in $`q`$), 45% in the interior
(uniform in $`q`$) and 40% in the envelope (logarithmic in $`1 - q`$).

### Unknowns and discretisation

```math
\mathbf{y}_k = \left(\ln r_k,\; \ln P_k,\; \ln T_k,\; L_k / L_{\mathrm{scale}}\right), \qquad k = 0, \dots, N-1
```

Between neighbouring points the equations are applied at the midpoint state (second-order
accurate), with $`\mathbf{f}`$ the right-hand sides of the
[structure equations](01-structure-equations.md):

```math
\mathbf{y}_{k+1} - \mathbf{y}_k = \left(m_{k+1} - m_k\right)\, \mathbf{f}\!\left(\frac{m_k + m_{k+1}}{2},\; \frac{\mathbf{y}_k + \mathbf{y}_{k+1}}{2}\right)
```

Counting: 2 central conditions, 2 surface conditions and $`4(N-1)`$ difference equations for
$`4N`$ unknowns.

### Henyey relaxation

All residuals $`\mathbf{F}(\mathbf{y})`$ are driven to zero together by damped Newton iteration:

```math
\mathsf{J}\, \delta\mathbf{y} = -\mathbf{F}(\mathbf{y}), \qquad \mathbf{y} \leftarrow \mathbf{y} + \lambda\, \delta\mathbf{y}, \qquad \lambda = \min\!\left(1,\; \min_j \frac{\Delta_j^{\max}}{\max_k |\delta y_{k,j}|}\right)
```

| Unknown | $`\Delta_j^{\max}`$ |
|---|---|
| $`\ln r`$ | 0.2 |
| $`\ln P`$ | 0.5 |
| $`\ln T`$ | 0.2 |
| $`L/L_{\mathrm{scale}}`$ | 0.5 |

The Jacobian is built by central finite differences and is banded (5 sub- and 5 super-diagonals):

```math
\mathsf{J}_{ij} \approx \frac{F_i(\mathbf{y} + h\,\mathbf{e}_j) - F_i(\mathbf{y} - h\,\mathbf{e}_j)}{2h}, \qquad h = 10^{-6}
```

A model is converged when the largest correction is below $`10^{-8}`$ with $`\lambda = 1`$. Iteration
limits: 250 from a cold start, 60 from a warm start, 40 in an evolution step.

> **Consequence for every upgrade.** Because derivatives are taken numerically with
> $`h = 10^{-6}`$, any iteration inside the physics (root search for $`\rho`$, ionisation,
> atmosphere integration) must converge to about $`10^{-12}`$, and any interpolation must have
> continuous first derivatives.

### Starting model

*Cold start*: an $`n = 3`$ polytrope from the Lane–Emden equation,

```math
\frac{1}{\xi^2}\frac{d}{d\xi}\left(\xi^2 \frac{d\theta}{d\xi}\right) = -\theta^n, \qquad \theta(0) = 1,\; \theta'(0) = 0
```

```math
\rho_c = 54.18\, \bar\rho, \qquad P_c = 11.05\, \frac{G M^2}{R^4}, \qquad \rho = \rho_c\, \theta^3, \quad P = P_c\, \theta^4
```

scaled to rough estimates of the ZAMS radius and luminosity ($`M`$ in solar masses):

```math
\frac{R}{R_\odot} \approx \begin{cases} 0.89\, M^{0.8} & M < 1.3 \\ 0.89 \cdot 1.3^{0.8}\, (M/1.3)^{0.6} & M \ge 1.3 \end{cases} \qquad \frac{L}{L_\odot} \approx \begin{cases} 0.7\, M^{4.5} & M < 2 \\ 0.7 \cdot 2^{4.5}\, (M/2)^{3.5} & M \ge 2 \end{cases}
```

The outer layers are patched with a plane-parallel envelope:

```math
P_{\mathrm{env}}(m) = \frac{G M\, (M - m)}{4\pi R^4} + P_{\mathrm{ph}}
```

*Warm start*: the previous model scaled by homology, then continuation in the parameters with step
halving if Newton fails.

```math
R \propto M^{0.75}, \qquad P \propto M^{-1}, \qquad T \propto M^{0.25}, \qquad L \propto M^{3.5}
```

### Derived quantities

```math
L = 4\pi R^2 \sigma T_{\mathrm{eff}}^4, \qquad \log g = \log_{10} \frac{G M}{R^2}, \qquad \bar\rho = \frac{3 M}{4\pi R^3}
```

Convective-zone boundaries are located where $`\nabla_{\mathrm{rad}} - \nabla_{\mathrm{ad}}`$ changes
sign, by linear interpolation between mesh points.

### Self-checks

*Virial check.* Equal to 1 for hydrostatic equilibrium, up to the surface term
$`4\pi R^3 P_{\mathrm{ph}}`$ and the cut at $`m_0`$ (both negligible). Deviations of $`10^{-5}`$ to
$`10^{-4}`$ measure the discretisation error.

```math
\frac{\displaystyle\int_0^M \frac{3P}{\rho}\, dm}{\displaystyle\int_0^M \frac{G m}{r}\, dm} = 1
```

*Energy check*, with the solver's own midpoint rule. It holds by construction for a converged model,
so it tests the discretisation, not energy conservation over time (for that see the budget in
[Evolution in time](07-evolution.md)).

```math
\frac{\displaystyle\int_{m_0}^M \left(\varepsilon_{\mathrm{nuc}} + \varepsilon_{\mathrm{grav}}\right) dm + L_0}{L} = 1
```

*Gravitational redshift* (E2, plan 1.8). An output only:

```math
z = \frac{G M}{R\,c^{2}}, \qquad v_z = c\,z = \frac{G M}{R\,c}
```

636 m/s for 1 M☉ at 1 R☉ (test); results panel, compare tab, CLI, summary JSON
(`grav_redshift_m_s`) and track CSV. Relativistic corrections to the structure are $`2\times10^{-6}`$
(Sun) to $`1.2\times10^{-5}`$ (60 M☉), below the discretisation error, so they stay out of the solver;
About §15 lists general relativity under "Not modelled".

*Sanity checks*: all values finite, $`r`$ increasing, $`P`$ decreasing, $`L > 0`$, $`\beta`$ above
its floor.

*Validation of the solver*: Lane–Emden zeros $`\xi_1 = \pi`$ ($`n = 1`$) and $`\xi_1 = 6.89685`$
($`n = 3`$); banded solver against a dense one; mesh and central cut-off convergence (next
section).

### Mesh and central-cut-off convergence (track V.2)

`crates/stellar-core/examples/mesh_convergence.rs`, analytic physics, measured 2026-11-17 on
`agent/cool-start` **[measured]**. Nested meshes of 401, 801, 1601 and 3201 points (uniform in
$`s(q)`$, so every point of a coarse mesh is a point of the finer ones; local profiles are compared
at the 401 shared points, without interpolation). Evolved models are reached with the same sequence
of time steps on every mesh (taken from the 401-point run; none had to be split), so only the
spatial discretisation differs. $`e_N`$: difference to the 3201-point model (relative for globals;
for profiles the largest absolute difference of $`\ln r`$, $`\ln P`$, $`\ln T`$, $`L/L_s`$,
$`\varepsilon/\varepsilon_c`$, and of $`dX/dq`$); $`p = \log_2(e_N/e_{2N})`$.

| Model | $`e_{801}`$: $`L`$, $`R`$, $`T_c`$, $`\rho_c`$ | $`e_{801}`$: $`\ln P`$, $`\ln T`$ profiles | $`e_{801}`$: $`X_c`$, $`dX/dq`$ | observed $`p`$ |
|---|---|---|---|---|
| 1 M☉ ZAMS | 4.9e-5, 2.0e-5, 2.1e-5, 5.8e-5 | 4.1e-4, 2.5e-4 | – | 2.07–2.32 |
| 1 M☉, 8 Gyr ($`X_c = 0.35`$) | 4.5e-5, 2.3e-5, 2.9e-5, 1.3e-4 | 4.3e-4, 2.6e-4 | 1.2e-4, 0.16 | 2.07–2.32 |
| 1 M☉, 15 Gyr ($`X_c = 0.0013`$) | 5.5e-5, 3.7e-5, 4.5e-5, 8.3e-5 | 4.9e-4, 3.4e-4 | 4.5e-3, 0.017 | 2.06–2.32 |
| 3 M☉ ZAMS | 3.9e-5, 2.8e-5, 2.7e-5, 7.2e-5 | 4.3e-4, 1.1e-4 | core mass 7.3e-5 | 2.05–2.38 |
| 3 M☉, 130 Myr ($`X_c = 0.48`$) | 5.6e-6, 2.0e-5, 5.3e-5, 1.4e-4 | 2.5e-4, 5.9e-5 | 2.1e-4, 0.014 | ≈2 (401→801), 0.1–1.5 (801→1601) |
| 3 M☉, 255 Myr ($`X_c = 0.087`$) | 1.7e-4, 1.9e-4, 6.5e-4, 2.1e-3 | 1.5e-3, 6.5e-4 | 9.9e-3, 2.4 | ≈1 (401→801), irregular |

Findings:

* Where the structure is smooth (radiative cores, homogeneous models, the 1 M☉ star throughout
  the main sequence) the scheme converges at second order, as designed; the default 800 points
  give $`L`$, $`R`$ to 5×10⁻⁵, the profiles to 5×10⁻⁴ in $`\ln P`$. Before this measurement the
  pages quoted "less than 0.5%".
* With a receding convective core (3 M☉) the composition profile is a staircase left by instant
  mixing on a mesh fixed in $`q`$: $`dX/dq`$ does not converge (its largest difference stays 2.4 at
  every resolution: a step whose position moves with the mesh), and the central quantities converge
  at first order or irregularly, $`X_c`$ to 1% and $`T_c`$ to 6.5×10⁻⁴ at 801 points near the end of the
  main sequence. This is a property of the composition treatment (plans 5.R, 8.1), not of the
  structure solver; it bounds what later changes of central values can be attributed to physics
  for convective-core stars (differences below about 1% in $`X_c`$ are mesh effects at 800 points).
* Since plan 5.R evolution runs remesh every step by default (`physics/07`,
  [Remeshing](07-evolution.md#remeshing-plan-5r)); the table above was measured without it
  (`mesh_convergence.rs` sets `remesh: None`, so the meshes stay nested). Remeshing a converged
  ZAMS model changes $`L`$, $`R`$ by 1–2×10⁻⁵, below the mesh error at 800 points.
* $`r_{\mathrm{env}}`$ (envelope base, interpolated between points) converges irregularly at the
  10⁻⁵ level.

*Central cut-off* $`m_0 = q_0 M`$, 1601 points, relative to $`q_0 = 10^{-8}`$:

| $`q_0`$ | 1 M☉: $`L`$, $`R`$ | 1 M☉: $`T_c`$, $`\rho_c`$ | 3 M☉: $`L`$, $`R`$, core mass | 3 M☉: $`T_c`$, $`\rho_c`$ |
|---|---|---|---|---|
| 10⁻⁷ | 7e-7, 3e-7 | −1.3e-5, −2.2e-5 | −2e-7, 3e-7, −1.3e-6 | −1.3e-5, −2.1e-5 |
| 10⁻⁶ (default) | 1.3e-6, 8e-7 | −7.0e-5, −1.2e-4 | 1.0e-6, 7e-7, −9e-7 | −7.0e-5, −1.1e-4 |
| 10⁻⁵ | 2.0e-6, 8e-7 | −3.4e-4, −5.8e-4 | 1.2e-6, 1.0e-6, −4.0e-6 | −3.4e-4, −5.2e-4 |
| 10⁻⁴ | 3.7e-6, 3e-7 | −1.6e-3, −2.7e-3 | 3.1e-6, −1.8e-6, −7.3e-6 | −1.6e-3, −2.4e-3 |

Global values (and the convective-core mass) are stable to a few 10⁻⁶ over four decades of
$`q_0`$. The full output is in [`docs/measurements/v2-mesh-convergence.md`](../measurements/v2-mesh-convergence.md). $`T_c`$ and $`\rho_c`$ are the
values at the first mesh point, not at $`m = 0`$; they differ from the centre by
about $`q_0^{2/3}`$ (relative; $`r_0 \propto m_0^{1/3}`$ and $`\Delta T/T \propto r_0^2`$): 7×10⁻⁵ in $`T_c`$ and 1.2×10⁻⁴ in $`\rho_c`$ at the default
$`q_0 = 10^{-6}`$, larger than the mesh error at 800 points.

### Helium tied to metallicity (F5, plan 1.7)

An optional input mode, not a change of the physics: the checkbox "Helium follows metallicity" in the
app and `--helium-from-z` in the CLI set $`X`$ from $`Z`$; `stellar-core` is unchanged. The parameters
are those of the MIST models (Choi et al. 2016, §3.1, eqs. 1–3):

```math
Y = Y_p + \frac{\Delta Y}{\Delta Z}\,Z, \qquad Y_p = 0.249, \quad \frac{\Delta Y}{\Delta Z} = \frac{Y_{\odot,\mathrm{proto}} - Y_p}{Z_{\odot,\mathrm{proto}}} = 1.5, \qquad X = 1 - Y - Z
```

with the Asplund et al. (2009) protosolar $`Y = 0.2703`$, $`Z = 0.0142`$ (Choi et al. 2016,
Table 1), so that at $`Z = 0.0142`$ the mode reproduces the protosolar preset of the code
($`X = 0.7154`$) to within rounding (the mode gives 0.7155). *Changed:* the page gave $`Y_p \approx 0.248`$ without a source;
no source read gives that value together with 1.5. The pairs found are:

| Source | $`Y_p`$ | $`\Delta Y/\Delta Z`$ | Location |
|---|---|---|---|
| Choi et al. 2016 (MIST), from Planck 2015 | 0.249 | 1.5 | §3.1, eqs. 1–2 |
| Bressan et al. 2012 (PARSEC), $`Y_p`$ from Komatsu et al. 2011 | 0.2485 | 1.78 | §3 (from its solar calibration), used in §4 |
| Planck 2018 VI, BBN (PArthENoPE) at the Planck baryon density | 0.2454 | – | §2.1; Table 2 caption |
| Aver et al. 2021, H II regions (measured) | 0.2453 ± 0.0034 | – | abstract |

Current determinations of $`Y_p`$ are lower than 0.249 by about 0.004. With $`Y_p = 0.2453`$ and the
same protosolar anchor the slope would be $`(0.2703 - 0.2453)/0.0142 = 1.76`$; the two pairs agree
at $`Z = 0.0142`$ and differ by at most 0.0037 in $`Y`$ (at $`Z = 0`$) for $`Z \le 0.0142`$. Either pair may be
offered; the default follows MIST so that both numbers come from one source.

### Virial check with rotation (E3, plan 5.2)

With rotation the virial ratio is $`(\int 3P/\rho\,dm + \int\tfrac23\Omega^2r^2\,dm)/\int Gm/r\,dm`$
(see [Rotation](08-rotation.md)). **[measured]** $`3\times10^{-6}`$ from 1 for a 5 M☉ ZAMS model at every
$`\Omega/\Omega_{\mathrm{crit}}`$ up to 0.8, the same as without rotation.

### Conservation in the mixing step (plans 8.1–8.5)

The implicit diffusion step is in flux form with zero-flux boundaries, and its tridiagonal solver
(`solver/tridiagonal.rs`) uses the column sums of the matrix to keep every pivot a sum of positive
terms. **[measured]** Species masses are kept to $`10^{-15}`$ of $`M`$ per step (couplings up to
$`10^{20}`$ times the cell masses), the angular momentum to $`10^{-14}`$ over a whole main sequence.

## Solver cost (plan P.1)

A red-giant step with the full physics took about a minute at 400 points (plan 5.V). Measured on the
build machine (`examples/physics_cost.rs`, `perf`): with the red-giant physics the EOS cost
880 µs per call, the opacity tables 41 µs, the rates 32 µs (the analytic EOS 0.2 µs). After the
tabulated Fermi–Dirac integrals ([Equation of state](02-equation-of-state.md), plan 6.6) the time is
spread over the table lookups (19%), the opacity interpolation (about 20%), building table rows
(11%) and libm. Two changes that keep the converged model:

* *Microphysics memo* (`structure/local.rs`, `MicroMemo`, owned by the structure problem): the
  finite-difference Jacobian perturbs $`\ln r`$ and $`L`$ as often as $`\ln P`$ and $`\ln T`$, and the
  former leave the midpoint $`(\rho, T)`$ unchanged; the opacity, rates and neutrino losses of the
  last 8 states are reused (the EOS had such a memo already). Results are bit-identical.
* *Modified Newton* (`solver/henyey.rs`, `NewtonOptions::reuse_jacobian`; `solver/banded.rs`,
  `BandedMatrix::factor`): the LU factors of the last Jacobian are kept and reused while the largest
  residual falls by more than ×10 per iteration with full steps; otherwise a new Jacobian is built.
  On for physics with Fermi–Dirac electrons, off for the analytic physics (whose results stay
  bit-identical). The factors reproduce the one-shot elimination exactly (test
  `stored_factors_reproduce_the_elimination`); the converged model satisfies the same equations to
  the same tolerance.

**[measured]** CPU time per evolution step, calibrated Sun from the ZAMS, red-giant physics, 400
points (`examples/evolve_cost.rs`; the machine was shared, load ~17 on 3 cores):

| | quadrature | table | table + reuse |
|---|---|---|---|
| ZAMS solve (from the analytic model) | 139 s | 31 s | 29 s |
| one evolution step (3 Newton iterations) | 34 s | 6.8 s | 3.1 s |

The coloured finite differences proposed in the plan would not reduce the work: the Jacobian is
already built from local evaluations of one interval at a time. Later changes:

* *Staggered Jacobian* (`BvpProblem::interval_jacobian`, 2026-12-25). In the staggered form below three rows of an
  interval depend on the midpoint state and $`L_k`$, the energy row on point $`k+1`$. Perturbing every unknown at both
  ends evaluated 32 states per interval; the distinct ones are 9 (test `staggered_jacobian_is_the_jacobian`).
* *Atmosphere derivatives* (`AtmosphereSlopes`, 2026-12-25). $`P`$ and $`T`$ at the fitting point depend on $`r_N`$ and
  $`L`$ only. Their derivatives, four integrations, are kept from step to step while both stay within 10%; the
  boundary condition itself always comes from a full integration, so only the path of the iteration changes.
* *Root in $`\eta`$* (`eos_fd.rs`, 2026-12-25). It starts from the last state extrapolated with
  $`\partial\ln P/\partial\eta`$ and $`\partial\ln P/\partial\ln T`$: two evaluations for a neighbouring state. These three
  took 60 red-giant steps from 93 s to 33 s with the same 379 iterations.
* *Rounding of $`L`$* (`L_NOISE`, 2026-12-25). In the core of a clump star $`\nabla - \nabla_{\mathrm{ad}} \approx 10^{-10}`$, so the last
  digit of $`\ln T`$ stands for $`10^{-4}`$ of $`L`$ and its correction never falls further. The noise-floor test weights $`L`$ by
  $`10^{-3}`$; the residual limit of the same test fixes $`L`$.
* *Midpoint Jacobian* (`BvpProblem::midpoint_rows`). Every difference equation has the form
  $`(y_{k+1} - y_k)_j - G\big(\tfrac12(y_k + y_{k+1})\big) = 0`$, so the blocks of both ends of an interval are
  $`\mp\delta + \tfrac12\,\partial G`$: one set of derivatives of $`G`$ instead of two (test
  `midpoint_jacobian_is_the_jacobian`). Not for the staggered form below.
* *Atmosphere* (`atmosphere::surface_from`). One evaluation of the outer boundary cost 94 ms, against 25 ms
  for a sweep over 860 points of the interior: the height $`\Delta r`$ of the atmosphere was found by six
  substitutions, each a full integration, and every Jacobian needs four evaluations. A secant iteration
  from the last known $`\Delta r`$ needs two or three.
* *Fewer steps*: the burning shell in its own frame
  ([page 7](07-evolution.md#after-the-main-sequence-stage-9-plans-p3-p4-p8-p10p12-p16)).

### Newton iterations in fast phases (plan P.10)

Options of the solver used by the post-main-sequence runs only:

* *Noise floor* (`NewtonOptions::noise_tol` = $`10^{-6}`$). With steps of days $`\varepsilon_{\mathrm{grav}} = -\Delta u/\Delta t`$
  turns the rounding of $`u`$ into corrections of $`L`$ that never reach the tolerance of $`10^{-8}`$. A solution is also
  accepted when its corrections have stopped falling (by less than ×3 from one full step to the next) below
  `noise_tol` with every residual below $`10^{-7}`$; corrections of $`L`$ are measured against the largest
  $`|L(m)|`$ in the star.
* *Luminosity unit*: $`\sqrt{L_{\mathrm{surface}}\,\max|L(m)|}`$ instead of the surface value; in a helium flash the two
  differ by up to $`10^6`$.
* *Backtracking* (`backtrack_from` = 6). Newton can cycle where a layer changes between convective and
  radiative transport, a kink of the equations. From the sixth iteration the Jacobian is fresh every time and
  a step is halved until the norm of the residuals falls.

### Staggered energy equation (plan P.10)

*Problem.* The scheme of this page evaluates every source at the interval midpoints. A pattern in $`T`$ and
$`L`$ that alternates in sign from point to point averages to zero there: the equations do not see it, and
nothing damps it. With long steps it stays at rounding level. When $`\Delta t`$ is far below the time heat takes
to cross a cell, the energy equation only fixes the midpoint temperatures, and the pattern grows: in the
helium flash of 1 M☉ $`L`$ alternated between $`+61`$ and $`-61\,L_\odot`$ over the whole degenerate core, every
second point was "convective", and the run stopped **[measured]**.

*Staggered form* (`PrevStep::staggered`, `EvolutionOptions::staggered`; on in the post-main-sequence options,
off by default). $`L_k`$ is the luminosity at the face between the points $`k`$ and $`k+1`$, and the energy
equation is the balance of the cell around a point:

```math
L_k - L_{k-1} = \Delta m_k\,(\varepsilon_{\mathrm{nuc}} - \varepsilon_\nu + \varepsilon_{\mathrm{grav}})_k, \qquad \Delta m_k = \tfrac12 (m_{k+1} - m_{k-1})
```

The temperature equation between $`k`$ and $`k+1`$ uses $`L_k`$; the other two equations are unchanged. This is the
arrangement of variables of MESA. The system keeps its banded form, since the energy equation of cell $`k`$ still
couples neighbouring points only.

---
Previous: [Pulsations](09-pulsations.md) · [Contents](README.md) · Next: [Validity, limits and order of work](11-validity-and-roadmap.md)
