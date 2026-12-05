# 6. Structure equations

The model solves the classical equations of stellar structure for a spherical star in hydrostatic and
thermal equilibrium. The independent variable is the mass $`m`$ enclosed within radius $`r`$ (the
Lagrangian form). It runs from the centre ($`m = 0`$) to the surface ($`m = M`$).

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
\frac{dL}{dm} = \varepsilon_{\mathrm{nuc}} + \varepsilon_{\mathrm{grav}} - \varepsilon_\nu, \quad \varepsilon_{\mathrm{nuc}} = \varepsilon_{pp} + \varepsilon_{\mathrm{CNO}} + \varepsilon_{3\alpha} + \varepsilon_{\mathrm{C}\alpha}
```

*Energy transport*

```math
\frac{dT}{dm} = -\frac{G m T}{4\pi r^4 P}\,\nabla, \qquad \nabla \equiv \frac{d\ln T}{d\ln P}
```

The temperature gradient $`\nabla`$ comes from radiative diffusion or from convection (see
[Energy transport & convection](08-energy-transport.md)).

The solver works with $`\ln r`$, $`\ln P`$, $`\ln T`$ and $`L`$, which keeps quantities spanning many
orders of magnitude well conditioned. $`\rho`$, $`\kappa`$, $`\varepsilon`$ and $`\nabla`$ are
functions of $`(P, T)`$ and the composition, given by the [microphysics](07-microphysics.md).

## Rotation (option)

With **Rotation Ω/Ω_crit** above 0 (CLI `--omega`) the structure is rotating, in a spherical
approximation: the centrifugal force is averaged over each spherical shell, and every shell keeps a
specific angular momentum $`j`$. Hydrostatic equilibrium gains a factor $`f_P`$:

```math
\frac{dP}{dm} = -\frac{G m}{4\pi r^4}\, f_P, \qquad f_P = 1 - \frac{3\,j^2}{2\,G m\, r}, \qquad j = \tfrac{2}{3}\,\Omega\, r^2
```

Radiative diffusion on spherical shells is unchanged by rotation, so the radiative gradient carries
the inverse factor, and convection sees the reduced gravity:

```math
\nabla_{\mathrm{rad}} = \frac{3\,\kappa\, L\, P}{16\pi\, a\, c\, G\, m\, T^4\, f_P}, \qquad g \to \frac{G m}{r^2}\, f_P
```

The input is the rotation on the ZAMS, solid, as a fraction of the critical (break-up) rate of a
Roche model with polar radius $`R`$:

```math
\omega = \frac{\Omega}{\Omega_{\mathrm{crit}}}, \qquad \Omega_{\mathrm{crit}}^2 = \frac{8\,G M}{27\,R^3}
```

Since $`j`$ depends on the radii, the ZAMS model is solved a few times, until $`R`$ changes by less
than $`10^{-6}`$. A 5 M☉ star at $`\omega = 0.6`$ ($`v_{\mathrm{eq}} = 202`$ km/s) is 2.5% fainter and 2.6%
larger than without rotation. The shape is not computed (the layers stay spherical); the 3D view
draws the Roche surface for the model's surface $`\Omega/\Omega_{\mathrm{crit}}`$. Measured against the MIST rotating models (MESA, Choi et al. 2016) for 1.5–20 M☉ at ω = 0.40–0.78: same signs and trends; the radius shift is within 0.9 percentage points of MIST's, the drop in L is 1.2–1.9 times theirs (at most 1.6 points too large, the cost of the spherical approximation) and $`T_c`$ agrees to 0.1 points. The approximation is not measured beyond ω = 0.8 and fails well before break-up.

## Assumptions

* ZAMS models are static: the gravitational energy term $`\varepsilon_{\mathrm{grav}} = -T\,ds/dt`$ is
  zero. During evolution $`\varepsilon_{\mathrm{grav}}`$ is added to $`\varepsilon`$ (see
  [Evolution in time](12-evolution.md)).
* ZAMS models are chemically homogeneous: $`X`$, $`Y`$, $`Z`$ are the same everywhere. Evolved models
  store a composition per mesh point, set by burning and convective mixing (see
  [Evolution in time](12-evolution.md)).
* Thermal-neutrino losses $`\varepsilon_\nu`$ (Itoh et al. 1996) are off unless switched on (Physics ›
  Thermal neutrinos, CLI `--neutrinos`); then $`dL/dm = \varepsilon_{\mathrm{nuc}} + \varepsilon_{\mathrm{grav}} - \varepsilon_\nu`$.
  Reaction neutrinos are always removed in the $`Q`$ values. See [Microphysics](07-microphysics.md#thermal-neutrino-losses).
* Rotation only in the spherical approximation above (off by default); no magnetic fields. Element
  diffusion (settling) and slow mixing are options of evolution runs (see
  [Evolution in time](12-evolution.md#mixing-by-diffusion-options)); mass loss only in evolution runs
  with a wind.

---
← Previous: [Profile quantities & export](05-profiles-and-export.md) · [Contents](README.md) · Next: [Microphysics](07-microphysics.md) →
