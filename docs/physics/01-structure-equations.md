# 1. Structure equations

## Implemented

Source: `crates/stellar-core/src/structure/equations.rs`.

A star is treated as a sphere in hydrostatic equilibrium. The independent variable is the mass $`m`$
enclosed within radius $`r`$, from the centre ($`m = 0`$) to the surface ($`m = M`$).

*Mass conservation*

```math
\frac{dr}{dm} = \frac{1}{4\pi r^2 \rho}
```

*Hydrostatic equilibrium*

```math
\frac{dP}{dm} = -\frac{G m}{4\pi r^4}
```

*Energy conservation*

```math
\frac{dL}{dm} = \varepsilon_{\mathrm{nuc}} + \varepsilon_{\mathrm{grav}}, \qquad \varepsilon_{\mathrm{nuc}} = \varepsilon_{pp} + \varepsilon_{\mathrm{CNO}} + \varepsilon_{3\alpha}
```

*Energy transport*

```math
\frac{dT}{dm} = -\frac{G m T}{4\pi r^4 P}\,\nabla, \qquad \nabla \equiv \frac{d\ln T}{d\ln P}
```

The closure relations $`\rho(P,T)`$, $`\kappa(\rho,T)`$, $`\varepsilon_{\mathrm{nuc}}(\rho,T)`$ and
$`\nabla`$ are given in pages 2 to 5. $`\varepsilon_{\mathrm{grav}}`$ is zero for a static (ZAMS)
model and is defined in [Evolution in time](07-evolution.md).

### Form used by the solver

The unknowns are $`\ln r`$, $`\ln P`$, $`\ln T`$ and $`L`$:

```math
\frac{d\ln r}{dm} = \frac{1}{4\pi r^3 \rho}, \qquad \frac{d\ln P}{dm} = -\frac{G m}{4\pi r^4 P}, \qquad \frac{d\ln T}{dm} = \nabla\,\frac{d\ln P}{dm}, \qquad \frac{dL}{dm} = \varepsilon_{\mathrm{nuc}} + \varepsilon_{\mathrm{grav}}
```

### Assumptions

* Spherical symmetry; no rotation and no magnetic field.
* Hydrostatic equilibrium at all times (no acceleration term).
* Constant total mass, unless an evolution run has a wind. Then $`M`$ changes between time steps
  and is constant within each structure solve (see "Variable mass" below).
* A ZAMS model is chemically homogeneous and in thermal equilibrium
  ($`\varepsilon_{\mathrm{grav}} = 0`$). An evolved model has a composition per mesh point.
* Thermal-neutrino losses only when switched on (below); reaction neutrinos are always subtracted in
  the reaction energies.
* Newtonian gravity.

### Variable mass (E1, plans 4.1–4.2)

With mass loss, $`M`$ depends on time and the mesh points $`m_k = q_k M(t)`$ no longer follow the
same gas. Each structure solve uses the current mass; the composition and the previous model's
$`\ln P`$, $`\ln T`$ are interpolated to the new $`m_k`$ at fixed $`m`$ before the step. See
[Evolution in time](07-evolution.md#mass-loss-e1-plans-41-43).

### Thermal-neutrino losses (F7, plan 9.6)

```math
\frac{dL}{dm} = \varepsilon_{\mathrm{nuc}} + \varepsilon_{\mathrm{grav}} - \varepsilon_\nu
```

and $`L_0 = (\varepsilon_0 + \varepsilon_{\mathrm{grav},0} - \varepsilon_{\nu,0})\,m_0`$ at the inner
boundary. Selectable (`PhysicsOptions::neutrinos`, CLI `--neutrinos`, app Physics › Thermal neutrinos),
off by default (rule 7), on in `PhysicsOptions::red_giant()`. Code: `physics/neutrino.rs`.

$`\varepsilon_\nu(\rho, T, \text{composition})`$ is the loss by *thermal* neutrinos, from the fits
of Itoh, Hayashi, Nishikawa & Kohyama (1996, ApJS 102, 411–424). It is separate from the *reaction*
neutrinos, which are already subtracted in the $`Q`$ values of [Nuclear burning](04-nuclear-burning.md)
and are not counted twice.

| Process | Itoh et al. (1996) | Fit valid for (paper) |
|---|---|---|
| pair | §2, eqs. 2.1–2.10 (fit of Itoh et al. 1989) | $`10^{0} \le \rho/\mu_e \le 10^{14}`$ g cm⁻³, $`10^{7} \le T \le 10^{11}`$ K |
| photo | §3, eqs. 3.1–3.8, Table 2 | $`10^{0} \le \rho/\mu_e \le 10^{11}`$ g cm⁻³, $`10^{7} \le T \le 10^{11}`$ K |
| plasma | §4, eqs. 4.1–4.11 (Haft, Raffelt & Weiss 1994, eqs. 23–27) | not stated |
| bremsstrahlung, gas | §5.1, eqs. 5.1–5.15 | $`10^{0} \le \rho/\mu_e \le 10^{12}`$ g cm⁻³, $`10^{8} \le T \le 10^{11}`$ K |
| bremsstrahlung, liquid | §5.2–5.3, eqs. 5.16–5.28 | $`10^{4} \le \rho \le 4.3\times10^{11}`$ g cm⁻³, $`1 \le \Gamma \le 160`$ |
| bremsstrahlung, crystal ($`\Gamma \ge 180`$); recombination (§6) | not coded | — |

The rates of the paper are per unit volume; $`\varepsilon_\nu`$ is their sum divided by $`\rho`$.
Stated accuracy where a process dominates: about 10% (pair), 1% (photo), 5% (plasma).

*Source of the coefficients (gate 0.3).* The coefficients and the way the pieces are joined were
transcribed from F. X. Timmes' implementation of the paper (`sneut5`) as distributed in MESA
(`neu/private/mod_neu.f90`, LGPL, fetched 2026-11-22), not re-typed from the printed tables. The port
is tested process by process against that code compiled from source, on 126 points with
$`\rho = 1`$–$`10^9`$ g cm⁻³, $`T = 10^{7.2}`$–$`10^{9.5}`$ K and three mixtures (agreement to
$`10^{-9}`$; `tools/reference/neutrino/`). MESA's copy has one deviation from `sneut5`, in the Fermi
temperature that selects the bremsstrahlung fit (the $`1 + 1.018\,x^2`$ under the root is lost); the
code and the reference values use the `sneut5` expression
$`T_F = 5.9302\times10^9\,[\sqrt{1 + 1.018(\rho_6 Y_e)^{2/3}} - 1]`$ K.

*Choices taken with the implementation* (as in MESA unless stated):

* bremsstrahlung: the gas fit for $`T \ge 0.3\,T_F`$, the liquid-metal fit for $`T \le 0.05\,T_F`$,
  a cosine blend between; the mixture enters through $`\bar A`$, $`\bar Z`$, $`Y_e = \bar Z/\bar A`$
  (the liquid-metal fit is for one ion species);
* $`\sin^2\theta_W = 0.2229`$, three neutrino families;
* "Applied wherever valid": the sum is zero below $`10^7`$ K and multiplied by
  $`\tfrac12[1 - \cos(\pi(\log T - 7)/0.5)]`$ up to $`10^{7.5}`$ K ($`C^1`$). Below $`10^7`$ K the pair,
  photo and bremsstrahlung fits are outside their ranges and plasma neutrinos are many orders of
  magnitude below $`\varepsilon_{\mathrm{nuc}}`$. No other temperature or density threshold.
* *Not in MESA:* the photo fit has separate coefficient sets for $`10^7`$–$`10^8`$, $`10^8`$–$`10^9`$
  and $`>10^9`$ K that do not join (jumps of 2–8% at $`10^8`$ K for $`\rho = 10^5`$–$`10^8`$ g cm⁻³,
  $`3\times10^{-4}`$ at $`10^9`$ K). They are blended with a $`C^1`$ cosine weight over
  $`|\log T - 8| < 0.05`$ and $`|\log T - 9| < 0.05`$, so that the finite-difference Jacobian of red-giant
  cores (near $`10^8`$ K) does not cross a step.
* Still discontinuous, as published: the plasma correction $`f_{xy}`$ (eq. 4.11) switches to 1 outside
  $`|x| \le 0.7`$, $`y \ge 0`$, a step of up to 5% in $`\varepsilon_{\mathrm{plasma}}`$ along those lines.

*Measured* (`tests/red_giant.rs`): at the centre of the Sun $`\varepsilon_\nu/\varepsilon_{\mathrm{nuc}}`$ is
below $`10^{-8}`$ and the ZAMS luminosity changes by less than $`10^{-6}`$; in a degenerate helium core
($`\rho = 10^6`$, $`T = 8\times10^7`$ K) plasma neutrinos dominate with $`\varepsilon_\nu`$ of order
1–10 erg g⁻¹ s⁻¹.

Outputs: profile column `eps_nu`; $`L_\nu = \int\varepsilon_\nu\,dm`$ (`Globals::e_nu`), included in
`energy_ratio` and in the total-energy check of evolution runs ($`\int\!\!\int\varepsilon_\nu\,dm\,dt`$,
`RunTotals::nu_dt`); $`L_\nu/L`$ in the history.

Plasma neutrinos cool the helium cores of red giants near $`10^8`$ K, where they shift the temperature
maximum off-centre and set the core mass at helium ignition. With Fermi–Dirac electrons, conduction and
neutrinos all on (`Physics::red_giant_core`), "as far as possible" runs go on past a degenerate core and
stop at helium ignition (see [Evolution](07-evolution.md)).

## Planned

### Rotation (E3, plan 5.2)

A spherically averaged centrifugal force adds one factor to hydrostatic equilibrium; see
[Rotation](08-rotation.md):

```math
\frac{dP}{dm} = -\frac{G m}{4\pi r^4}\, f_P, \qquad f_P = 1 - \frac{2\,\Omega^2 r^3}{3\,G m}
```

### Not planned: general relativity (E2)

The relativistic form of hydrostatic equilibrium multiplies $`dP/dr`$ by

```math
\left(1 + \frac{P}{\rho c^2}\right)\left(1 + \frac{4\pi r^3 P}{m c^2}\right)\left(1 - \frac{2 G m}{r c^2}\right)^{-1}
```

Each factor differs from 1 by about $`GM/(Rc^2)`$: $`2.1\times10^{-6}`$ for the Sun and
$`1.2\times10^{-5}`$ for the 60 M☉ ZAMS model. This is below the discretisation error of the solver
($`10^{-5}`$ to $`10^{-4}`$), so it stays out. Only the surface redshift is planned as an output; see
[Numerical method and checks](10-numerics-and-checks.md).

---
[Contents](README.md) · Next: [Equation of state](02-equation-of-state.md)
