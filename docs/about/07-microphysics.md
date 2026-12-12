# 7. Microphysics

## Equation of state: fully ionised ideal gas plus radiation

```math
P = P_{\mathrm{gas}} + P_{\mathrm{rad}} = \frac{\rho\, k\, T}{\mu\, m_u} + \frac{a T^4}{3}
```

*Mean molecular weight (full ionisation)*

```math
\frac{1}{\mu} = 2X + \frac{3}{4}\,Y + \frac{1}{2}\,Z + \frac{7}{12}\,X_{\mathrm{C}} + \frac{9}{16}\,X_{\mathrm{O}}
```

```math
\beta = \frac{P_{\mathrm{gas}}}{P}, \qquad \delta = -\left(\frac{\partial \ln\rho}{\partial \ln T}\right)_{\!P} = \frac{4 - 3\beta}{\beta}
```

```math
c_P = \frac{k}{\mu\, m_u}\left[\frac{3}{2} + \frac{12\,(1-\beta)}{\beta} + \frac{(4 - 3\beta)^2}{\beta^2}\right]
```

```math
\nabla_{\mathrm{ad}} = \left(\frac{\partial \ln T}{\partial \ln P}\right)_{\!s} = \frac{2\,(4 - 3\beta)}{32 - 24\beta - 3\beta^2}
```

$`\nabla_{\mathrm{ad}}`$ is 0.4 for a pure gas and 0.25 for pure radiation.

Given $`P`$ and $`T`$, the density follows directly from the first equation. During Newton iterations
$`\beta`$ is limited to at least $`10^{-3}`$, which keeps unphysical trial states finite. Converged
models that reach this floor are rejected.

## Equation of state, optional: Fermi–Dirac electrons with ionisation (plans 6.1–6.5)

Physics › Equation of state offers, besides the ideal gas: Fermi–Dirac electrons with ideal ions and radiation ("degenerate": partial degeneracy and relativity, full ionisation); the same with the ionisation equilibrium of H and He ("ionisation", ground-state weights, NIST ionisation energies 13.598, 24.587 and 54.418 eV); and the full version, which adds the pressure-ionisation free-energy term of Pols et al. (1995) and molecular hydrogen (rigid rotor and harmonic oscillator, D₀ = 4.478 eV). Paczyński's (1983) interpolation is offered for comparison only.

Every quantity is computed at given degeneracy parameter η and T: the generalised Fermi–Dirac integrals (segmented Gauss quadrature, relative accuracy 10⁻¹² against high-precision values) give the electron density, pressure and energy; the equilibrium conditions give the ionisation fractions at that η; charge neutrality gives ρ. For given P and T the EOS solves for η, and c_P, ∇_ad, Γ₁ follow from differences at fixed composition. The metals (Grevesse & Noels 1993 mixture, ⟨A⟩ = 17.0) keep their electrons in one pool that ionises like hydrogen; there are no metal ionisation stages. Every EOS passes a thermodynamic-consistency scan (ρ(∂h/∂P)_T = 1 − δ, c_V > 0).

Not included: electron–positron pairs, excited atomic states; Coulomb corrections only in "full + Coulomb" (liquid one-component plasma of Potekhin & Chabrier 2000, switched on above log T = 5.5–6.5). The Fermi–Dirac integrals come from a table (plan 6.6); the Fermi–Dirac EOSs are still several hundred times slower than the ideal gas: a model takes seconds to tens of seconds instead of a fraction of a second. Without pressure ionisation, ideal ionisation equilibrium recombines hydrogen in dense interiors (a quarter of it at the centre of the Sun), so "ionisation" is for comparison; "full" is the version for models. With a Fermi–Dirac EOS, "as far as possible" runs stop once the core becomes degenerate (η_c > 1).

## Opacity: analytic Rosseland mean (CGS)

*Electron scattering*

```math
\kappa_{\mathrm{es}} = 0.2\,(1 + X)
```

*Kramers free–free*

```math
\kappa_{\mathrm{ff}} = 3.68\times10^{22}\,(1 - Z)(1 + X)\,\rho\,T^{-3.5}
```

*Kramers bound–free*, where $`t`$ is the guillotine factor

```math
\kappa_{\mathrm{bf}} = \frac{4.34\times10^{25}}{t}\,Z\,(1 + X)\,\rho\,T^{-3.5}, \qquad t = 2.82\,\bigl[\rho\,(1 + X)\bigr]^{0.2}
```

*H⁻ ion* (cool envelopes)

```math
\kappa_{\mathrm{H}^-} = 2.5\times10^{-31}\,\frac{Z}{0.02}\,\rho^{1/2}\,T^{9}
```

*Molecular floor*

```math
\kappa_{\mathrm{mol}} = 0.1\,Z
```

*Combined opacity*

```math
\kappa = \kappa_{\mathrm{mol}} + \left[\frac{1}{\kappa_{\mathrm{H}^-}} + \frac{1}{\kappa_{\mathrm{es}} + \kappa_{\mathrm{ff}} + \kappa_{\mathrm{bf}}}\right]^{-1}
```

The harmonic combination makes H⁻ dominate only in cool layers. Without it the steep $`T^9`$ term would
run away at high temperature. For $`Z = 0`$, the H⁻ term uses $`Z = 10^{-4}`$. These coefficients
follow Carroll & Ostlie (2017), converted to CGS.

### Opacity across regimes

![Analytic opacity: total κ at fixed log R, and its contributions at log R = −1.5](images/opacity.svg)

The left panel slices the opacity at fixed $`\log R = \log\rho - 3\log T_6`$, as the OPAL and OP
tables do, and overlays the solar ZAMS model along its own $`\rho`$–$`T`$ path. The right panel shows
the separate contributions near that path.

* **The H⁻/Kramers blend is smooth.** Where $`\kappa_{\mathrm{H}^-}`$ equals the Kramers +
  scattering sum ($`\log T \approx 4.18`$ at $`\log R = -1.5`$), the harmonic combination gives half
  of each. That is a dip of at most a factor of 2, with no discontinuity in $`\kappa`$ or its slope.
* **Too high in the core.** At the centre of the 1 M☉ ZAMS model the analytic $`\kappa \approx 2.7`$,
  and at present-day solar central conditions it gives 2.6. Standard solar models with OPAL/OP
  opacities have roughly 1.2–1.5 there. Since $`L \propto 1/\kappa`$ in a radiative core (a homology
  argument), this is the leading suspect for the underluminous analytic Sun (0.42 L☉ instead of about
  0.7 L☉); its share has not been isolated.
* **Too low below the convection zone.** At the present Sun's convection-zone base
  ($`T \approx 2.2 \times 10^6`$ K, $`\rho \approx 0.19`$ g cm⁻³) the analytic opacity is about 9,
  against roughly 20 from OPAL/OP. A lower $`\kappa`$ gives a lower $`\nabla_{\mathrm{rad}}`$, so the
  convective envelope ends too shallow. The missing ionisation zones in the EOS add to this (see
  [Accuracy & limitations](15-limitations.md)).
* **No line opacity or ionisation-edge structure.** Kramers laws are smooth power laws. The real
  opacity has bumps from metal lines and from H and He ionisation (for example the Z bump near
  $`\log T \approx 5.3`$) that these formulas cannot reproduce.

The OPAL/OP figures are approximate values from standard solar models, for orientation. Regenerate the
plot and the reference values with:

```sh
cargo run --release -p stellar-core --example opacity_map -- docs/about/images/opacity.svg
```

## Opacity, optional: OPAL and Ferguson tables with electron conduction (plans 7.1–7.5)

Physics › Opacity offers tabulated Rosseland means: OPAL (Iglesias & Rogers 1996; 3.75 ≤ log T ≤ 8.70) for the interior and Ferguson et al. (2005; 2.70 ≤ log T ≤ 4.50, with molecules and grains) for cool layers, both for the Grevesse & Noels (1993) heavy-element mixture (CNO fraction of Z 0.709). log κ is interpolated in log T and log R = log ρ − 3 log T₆ with continuous first derivatives (bicubic Hermite), and between the (X, Z) compositions in X and ln Z. The two sets are blended over 3.75 ≤ log T ≤ 4.0; outside the tables (including the missing high-density corner of OPAL) they are blended over 0.5 dex into the analytic formulas above.

Electron conduction adds as a conductance, 1/κ = 1/κ_rad + 1/κ_cond, with κ_cond = 16σT³/(3ρK) and the thermal conductivity K from the table of A. Y. Potekhin (Cassisi et al. 2007, updated 2021) for an effective ion charge ⟨Z²⟩^½. At the centre of the ZAMS Sun the tables give κ = 1.56, 0.57 of the analytic value at the same state; between 0.55 and 0.96 R they give 2–3 times more.

Compositions outside the tables are clamped to the nearest one. Where helium burning has made carbon and oxygen and no hydrogen is left (X < 0.01), the OPAL type 2 tables (C/O-enhanced, X = 0, eight Z) are used with the produced carbon and oxygen as the extra C and O: linear between the tabulated C/O compositions, smooth in Z, and continuous with the scaled-solar tables when no C/O has been made. With hydrogen present, produced C/O count as metals of the scaled-solar tables (Z at most 0.1).

> The tables are embedded unchanged with attribution (see References); they are not covered by the code's licence.

## Thermal-neutrino losses, optional (plan 9.6)

Physics › Thermal neutrinos (off by default; on in the Red giants preset; CLI --neutrinos) removes the energy carried off by neutrinos made in the plasma itself, dL/dm = ε_nuc + ε_grav − ε_ν. ε_ν is the sum of four processes from the fits of Itoh et al. (1996): pair annihilation e⁺e⁻ → νν̄, photoneutrinos γe → eνν̄, plasmon decay and bremsstrahlung on nuclei (weakly degenerate gas and liquid-metal fits, blended between 0.05 and 0.3 of the Fermi temperature). Recombination neutrinos are left out. The coefficients follow F. X. Timmes' implementation of the paper as distributed in MESA, against which the code is tested process by process. The rates are zero below 10⁷ K and switched on smoothly up to 10<sup>7.5</sup> K; the photo fit's coefficient sets, which do not join at 10⁸ and 10⁹ K, are blended over ±0.05 dex.

On the main sequence ε_ν is negligible (below 10⁻⁸ of ε_nuc at the solar centre). In the degenerate helium core of a red giant plasma neutrinos carry off 1–10 erg g⁻¹ s⁻¹: they cool the densest, central part, so the temperature maximum moves off-centre and helium ignites in a shell. The reaction neutrinos of the pp chain and CNO cycle are separate; they are removed in the Q values and not counted again. L_ν = ∫ε_ν dm enters the energy check of evolution runs, ε_ν is a profile column (eps_nu) and L_ν/L is plotted with the energy sources.

## Nuclear energy generation [erg g⁻¹ s⁻¹]

The pp and CNO rates are built from the reaction rates of Solar Fusion III (Acharya et al. 2025).
The rate of each reaction is the thermal average of its cross section, written with the astrophysical
factor $`S(E)`$ and the values $`S(0)`$, $`S'(0)`$, $`S''(0)`$ recommended in their Table I ($`\mu`$ is
the reduced mass, $`b`$ sets the Coulomb barrier):

```math
\langle\sigma v\rangle = \sqrt{\frac{8}{\pi\mu}}\,(kT)^{-3/2} \int_0^\infty S(E)\, \exp\!\left(-\frac{E}{kT} - \frac{b}{\sqrt{E}}\right) dE, \qquad b = \pi\alpha_{\mathrm{fs}} Z_1 Z_2 \sqrt{2\mu c^2}, \qquad S(E) = S(0) + S'(0)\,E + \tfrac12 S''(0)\,E^2
```

| Reaction | $`S(0)`$ [MeV b] | $`S'(0)`$ [b] | $`S''(0)`$ [b MeV⁻¹] |
|---|---|---|---|
| p + p | $`4.09\times10^{-25}`$ | $`4.5\times10^{-24}`$ | $`9.9\times10^{-23}`$ |
| ³He + ³He | 5.21 | −4.90 | 22.42 |
| ³He + ⁴He | $`5.61\times10^{-4}`$ | $`-3.03\times10^{-4}`$ | – |
| p + ¹⁴N | $`1.68\times10^{-3}`$ | – | – |

The integrals are computed once, tabulated against temperature and interpolated smoothly. Compared
with the formulas of Kippenhahn & Weigert (1990) used before, the p + p rate is 5–7% higher and the
p + ¹⁴N rate about half.

```math
T_6 = \frac{T}{10^6\,\mathrm{K}}, \qquad T_8 = \frac{T}{10^8\,\mathrm{K}}
```

*pp chain*

```math
\varepsilon_{pp} = \psi\,\varepsilon_{pp,\mathrm{I}}, \qquad \varepsilon_{pp,\mathrm{I}} = \frac{r_{11}}{2}\,\frac{E_{\mathrm{I}}}{\rho}, \qquad r_{11} = \tfrac12\, n_p^2\, \langle\sigma v\rangle_{11}\, f_1
```

$`\varepsilon_{pp,\mathrm{I}}`$ counts the pp I chain only: two p + p reactions per helium nucleus,
26.20 MeV deposited. Once helium is abundant, ³He also burns with ⁴He (the pp II chain), which makes
more helium per p + p reaction; $`\psi`$ accounts for it (pp III is neglected):

```math
\alpha = \left(\frac{Y}{4X}\right)^{2} \frac{\langle\sigma v\rangle_{34}^{\,2}}{\langle\sigma v\rangle_{11}\,\langle\sigma v\rangle_{33}}, \qquad \phi = 1 + \frac{2}{\sqrt{1 + 2/\alpha} + 1}, \qquad F_{\mathrm{II}} = \frac{2\,(\phi - 1)}{\phi}, \qquad \psi = \phi\,\left(1 - 0.021\,F_{\mathrm{II}}\right)
```

* $`\phi`$ (1 to 2) is the number of helium nuclei made per pp I chain, $`F_{\mathrm{II}}`$ the share
  made through pp II, which deposits 2.1% less energy per helium nucleus.
* $`\alpha`$ uses the same Solar Fusion III rates, with the screening factors.
* $`\psi`$ is near 1 on the ZAMS and grows as helium builds up: φ = 1.02 at the ZAMS Sun's centre, 1.10 at 4.57 Gyr, where 17% of the helium is made through pp II.
* The hydrogen consumed per unit energy changes with it; see [Evolution in time](12-evolution.md).

*CNO cycle.* The slowest step, p + ¹⁴N, sets the rate.

```math
\varepsilon_{\mathrm{CNO}} = n_p\, n_{14}\, \langle\sigma v\rangle_{1,14}\, f_7\, \frac{E_{\mathrm{CNO}}}{\rho}
```

```math
n_p = \frac{\rho X}{m_{\mathrm{H}}}, \qquad n_{14} = \frac{\rho X_{\mathrm{CNO}}}{m_{14}}, \qquad X_{\mathrm{CNO}} = f_{\mathrm{CNO}}\, Z + X_{\mathrm{C}}, \qquad E_{\mathrm{I}} = 26.20\ \mathrm{MeV}, \qquad E_{\mathrm{CNO}} = 25.03\ \mathrm{MeV}
```

*Triple-α* (Kippenhahn & Weigert 1990)

```math
\varepsilon_{3\alpha} = 5.09\times10^{11}\;\rho^2\, Y^3\, f_{4}\, f_{8}\; T_8^{-3}\, \exp\!\left(-\frac{44.027}{T_8}\right)
```

*¹²C(α,γ)¹⁶O* on the carbon made by helium burning (Caughlan & Fowler 1988)

```math
\varepsilon_{\mathrm{C}\alpha} = f_{\mathrm{C}\alpha}\,\rho\, X_{\mathrm{C}}\, Y\, N_A\langle\sigma v\rangle_{\mathrm{CF88}}\, f_{2,6}\,\frac{Q_{\mathrm{C}\alpha}}{4}, \qquad Q_{\mathrm{C}\alpha} = \frac{7.162\ \mathrm{MeV}}{12\,m_u}
```

The rate multiplier $`f_{\mathrm{C}\alpha}`$ is 1 (CF88); MESA uses 1.7 with the same fit, which shows
the present uncertainty. Carbon and oxygen made by helium burning are tracked separately from the
initial metals $`Z`$; carbon mixed into hydrogen joins the CNO catalysts.

*Electron screening for all regimes* (Chugunov & DeWitt 2009, with the electron factor of
Potekhin & Chabrier 2012; triple-α in two static stages)

```math
\ln f_{ij} = \frac{C_{ij} + \Gamma_{ij}^{2}}{1 + \Gamma_{ij}^{2}}\left[f_0\!\left(\frac{\Gamma_i}{t_{ij}}\right) + f_0\!\left(\frac{\Gamma_j}{t_{ij}}\right) - f_0\!\left(\frac{\Gamma_c}{t_{ij}}\right)\right]\sqrt{1 + k_{\mathrm{TF}}^{2}\,\tilde D_{\mathrm{ion}}^{2}}, \qquad \Gamma_s = Z_s^{5/3}\,\frac{e^2}{a_e kT}, \qquad \ln f_{3\alpha} = \ln f_{2,2} + \ln f_{4,2}\ \ (t_{ij} = 1)
```

$`f_0`$ is the free energy of a one-component plasma, $`t_{ij}`$ a quantum correction, and the
square root the screening by electrons, whose degeneracy comes from the EOS (classical with the
ideal EOS). In the weak limit this is the Salpeter formula:

```math
f_{Z_1 Z_2} = \exp\!\left(0.188\, Z_1 Z_2\, \zeta\, \rho^{1/2}\, T_6^{-3/2}\right), \qquad \zeta^2 = 2X + 1.5\,Y + 4Z
```

The charge products are:

| Reaction | $`Z_1 Z_2`$ |
|---|---|
| p + p | 1 |
| p + ¹⁴N (the slowest CNO step) | 7 |
| α + α | 4 |
| α + ⁸Be | 8 |
| ¹²C + α | 12 |

The exponent is not capped. At weak coupling the Debye–Hückel exponent with electrons (the weak
limit above) is used: below $`\Gamma_{ij} = 0.3`$, with
$`\Gamma_{ij} = 2Z_iZ_j e^2/[(Z_i^{1/3} + Z_j^{1/3})\,a_e kT]`$, the weak exponent; above 0.8 the
all-regime formula; a smooth ($`C^1`$) blend between, with the limits of the weak-to-strong switch of
Timmes' `screen5` (MESA). At intermediate coupling the free-energy fit of a trace nucleus such as
¹⁴N is well below its Debye–Hückel form, and applied there it put the solar CNO rate 12% below
Salpeter's, which is accurate to about 1% in the Sun (Gruzinov & Bahcall 1998). At the centre of the
Sun the rates are now within 0.2% of the weak formula. Every model reports its largest exponent,
with a warning above 0.3 (see [Results](04-results.md#screening-exponent)).

> EOS, opacity and nuclear rates sit behind interfaces (`Eos`, `Opacity`, `Nuclear`), so tabulated
> physics can replace them without touching the solver.

---
← Previous: [Structure equations](06-structure-equations.md) · [Contents](README.md) · Next: [Energy transport & convection](08-energy-transport.md) →
