# Verification of the stellar physics in the About pages

Reviewed [About §§1–18](../about/README.md) at `e99e3ce` on 2026-12-24. The checks below use
the release build of `stellar-cli` and `stellar-core`. They distinguish agreement with the
equations, agreement with the running code and agreement with independent solar data.

**Verdict.** The four structure equations, ideal gas plus radiation thermodynamics and ordinary
mixing-length calculation are consistent within their stated approximations. The solar examples
in §15 are reproducible. The most important physical discrepancy is that the calibrated model
attributes about three times too much solar luminosity to the CNO cycle. Two optional settings
also need attention before interpreting their output quantitatively.

| Priority | Finding | Affected results |
|---|---|---|
| High | The CNO rate counts all initial C, N and O as ¹⁴N | Solar energy sources and the transition from pp to CNO burning |
| High when enabled | MLT++ alternates between two envelope structures in a 60 M☉ test | Radius, effective temperature, time steps and flux profiles |
| Important for rotation | The structure and buoyancy calculations use different gravities | Exported buoyancy frequencies and diagnostics derived from them |
| Documentation | Fuel sign, rotation terms, solar preset and mass thresholds | Readers cannot reproduce these results from the printed formulas or settings |

## Solar test

At 1 M☉ on the zero-age main sequence (ZAMS), with `X = 0.70`, `Z = 0.02`, `α = 1.8`,
`f_cno = 0.7` and 800 points, I get the following results for [§15](../about/15-limitations.md).
The last column is the radius at the base of the convective envelope divided by the stellar radius.

| Physics | L/L☉ | R/R☉ | Effective temperature (K) | Rcz/R |
|---|---:|---:|---:|---:|
| Analytic defaults | 0.41652 | 1.12190 | 4378 | 0.96683 |
| Only opacity changed to tables | 0.67893 | 1.39149 | 4442 | 0.95673 |
| All upgrades, uncalibrated | 0.64754 | 0.90461 | 5444 | 0.72657 |

The analytic model has a very shallow convective envelope. Opacity alone raises the luminosity
substantially while increasing the radius. The equation of state and surface treatment matter
for the envelope. A detailed solar evolution calculation gives a ZAMS luminosity of about
0.68 L☉, with its own composition and calibration
([Bahcall, Pinsonneault & Basu 2001, Table 2](https://arxiv.org/pdf/astro-ph/0010346#page=13)).

### The present Sun at 4.57 Gyr

[§3](../about/03-parameters.md) gives the older calibration without diffusion. The
[app preset](../../crates/stellar-app/src/app.rs#L950) calls
[`StarParams::sun_calibrated`](../../crates/stellar-core/src/structure/model.rs#L170).
It uses all upgrades, gravitational settling, `X₀ = 0.6874`, `Z₀ = 0.01967`, `Y₀ = 0.29293`,
`α = 2.225` and `f_cno = 0.70870`. These agree with §15. The
[calibration test](../../crates/stellar-core/tests/mixing.rs#L241) uses 400 points and both step
targets set to 0.05. It returned `L/L☉ = 1.0004` and `R/R☉ = 1.0001`. The following comparison
uses the default 800 points and default evolution steps.

| Quantity | Model | Solar target or independent estimate |
|---|---:|---:|
| L/L☉ | 1.00474 | 1 (fitted) |
| R/R☉ | 1.00185 | 1 (fitted) |
| Surface Z/X | 0.02448 | 0.0245 (adopted GN93 target) |
| Surface helium mass fraction | 0.26038 | 0.2485 ± 0.0035 |
| Rcz/R | 0.71655 | 0.713 ± 0.001 |
| CNO power / L☉ | 2.36% | 0.79% (+0.09, −0.11 percentage points) |

The helium and envelope measurements are the helioseismic values in
[Vinyoles et al. 2017, Table 4](https://arxiv.org/pdf/1611.09867#page=8).
The CNO estimate comes from the solar neutrino analysis of
[Gonzalez-Garcia et al. 2024, Eq. 3.4](https://arxiv.org/pdf/2311.16226#page=11)
with a luminosity constraint and fixed CNO flux ratios. The uncertainties quoted here belong to
the reference estimates. The model has additional systematic uncertainties.

### Why the CNO excess matters

The [§7 rate](../about/07-microphysics.md) uses the slow proton capture on ¹⁴N. The
[implementation](../../crates/stellar-core/src/physics/nuclear.rs#L381) sets
$`n_{14} = \rho(f_{\rm CNO} Z + X_{\rm C})/m_{14}`$. This effectively places the entire
initial CNO mass, including oxygen, in ¹⁴N. At solar core temperatures the branch that
processes ¹⁶O takes much longer than the Sun's age. Even CN equilibrium is spatially limited
([Haxton & Serenelli 2008, pp. 3–4](https://arxiv.org/pdf/0805.2013#page=4)).
Accurate reaction cross sections alone cannot correct the catalyst abundance.

I repeated the run changing only `--f-cno`. For a sensitivity test I counted one ¹⁴N nucleus
per initial C or N nucleus, using the [GN93 number fractions and mean mass](../../crates/stellar-core/src/mixture.rs#L28).
This gives $`14.003074(0.245518+0.064578)/17.0175 = 0.25517`$ for this **effective** parameter.
The physical GN93 CNO mass fraction among metals remains 0.70870. The opacity, equation of state
and starting X and Z were unchanged.

| Catalyst prescription | CNO / nuclear power (track) | ∫ εCNO dm / L☉ (profile) | L/L☉ | R/R☉ |
|---|---:|---:|---:|---:|
| Current preset | 2.344% | 2.357% | 1.00474 | 1.00185 |
| C and N only, without recalibration | 0.860% | 0.870% | 1.01078 | 1.00261 |

The columns use different denominators. The profile integral uses the nominal solar luminosity
for comparison with neutrino data. The size of the change makes the catalyst prescription a
priority for investigation. The experiment does not establish a universal replacement value.
Track CN and oxygen processing separately across temperatures and ages, then repeat the solar
calibration and test the CNO luminosity independently.

### Core convection and CNO dominance occur at different masses

[§3](../about/03-parameters.md) places both transitions near 1.2 M☉.
[§15](../about/15-limitations.md) places CNO dominance near 1.5 M☉. For the analytic ZAMS
defaults above, the mass sweep gives the following fractions of the **whole star**.

| M/M☉ | Convective core mass / M | CNO / nuclear power |
|---:|---:|---:|
| 1.20 | 0 | 0.62% |
| 1.32 | 0 | 2.12% |
| 1.33 | 0.0002 | 2.32% |
| 1.50 | 0.0308 | 8.85% |
| 2.00 | 0.1135 | 46.23% |
| 2.05 | 0.1184 | 49.53% |
| 2.06 | 0.1194 | 50.16% |
| 5.00 | 0.2317 | 96.25% |

The steep temperature dependence of CNO burning concentrates its heat near the centre.
The local radiative gradient can exceed the adiabatic gradient well before CNO supplies half
the integrated power. At 1.5 M☉ even the central CNO share is only 34%. Quote separate
thresholds with the composition, physics and age. These numbers apply to this model configuration.

## Optional settings with inconsistent diagnostics

### MLT++ in a radiation-dominated envelope

With `--mass 60 --opacity tables --mlt-pp` and the other physics at defaults, the first
ten years took 11 accepted steps. The radius in solar units was 11.09348 at age zero,
10.72011 at 0.625 yr, 11.09325 at 1.625 yr and 10.72009 at 2.625 yr. It kept alternating,
with effective temperatures near 46,538 and 47,344 K. With MLT++ off, one step covered
the same interval and the radius went from 11.09348 to 11.09346.

The [evolution step](../../crates/stellar-core/src/structure/evolve.rs#L584) takes the reduction
factor from the previous structure. The two profiles give opposite instructions for the next
step, full reduction and zero reduction. The local [MLT++ prescription](../../crates/stellar-core/src/physics/mltpp.rs)
omits the time smoothing described by [Paxton et al. 2013, §7.2](https://arxiv.org/pdf/1301.0319#page=28).
This is evidence of numerical switching. The oscillation should not be read as stellar variability.

There is a second problem with the [§8 flux relation](../about/08-energy-transport.md).
[`local.rs`](../../crates/stellar-core/src/structure/local.rs#L175) reduces the gradient after
the MLT solve while retaining the original convective velocity and flux. At
`m/M = 0.99999999045` in the final model, `∇ = 0.25372` and `∇rad = 0.52508`.
The implied nonradiative fraction $`1-\nabla/\nabla_{\rm rad}`$ is 51.68%, yet
`F_conv_frac` is 3.61%. With MLT++ off the maximum absolute difference is below
$`4\times10^{-11}`$. Report the extra 48.07 percentage points as artificial transport
separately from ordinary convection. This discrepancy concerns the flux partition.
It does not imply a loss of 48% of the luminosity.

Test a smoothed or iterated reduction factor for convergence under step refinement. Flag
unresolved switching and document the option in [§17](../about/17-cli.md). The step rejection
rule in [§12](../about/12-evolution.md) also has exceptions when the minimum time step or the
retry limit is reached. The solver can then accept a step above the target.

### Buoyancy in rotating stars

The [structure](../../crates/stellar-core/src/structure/local.rs#L158) uses
$`g_{\rm eff}=f_P Gm/r^2`$ for pressure support and the pressure scale height.
[`Profile::gravity`](../../crates/stellar-core/src/structure/model.rs#L370) supplies
$`Gm/r^2`$ to the [buoyancy calculation](../../crates/stellar-core/src/structure/model.rs#L967).
For a check internal to the spherical approximation in [§6](../about/06-structure-equations.md),
I independently calculated the stratification from adjacent profile points using

```math
N_{\rm strat}^2 = g_{\rm eff}\left(\frac{1}{\Gamma_1}\frac{d\ln P}{dr}
                     - \frac{d\ln\rho}{dr}\right).
```

For 5 M☉ on the ZAMS the median of exported $`N^2/N_{\rm strat}^2`$ was 1.00004 without
rotation and **1.15215** at $`\Omega/\Omega_{\rm crit}=0.6`$. This samples radiative layers
with `r/R > 0.92` and `∇ad − ∇ > 0.02`, excluding endpoints. Multiplying the rotating
profile's exported values by $`f_P^2`$ gives 1.00004. The check measures a local discrepancy
in **squared** buoyancy frequency. It gives no percentage error for a mode period.

Use the same effective gravity for the stratification check. Review the
[nonradial coefficients](../../crates/stellar-core/src/nonradial.rs#L95) and
[acoustic cut-off](../../crates/stellar-core/src/pulsation.rs#L150) together before changing the
mode solver. [§13](../about/13-pulsations.md) should identify the spherical, adiabatic
approximation and restrict first-order rotational splittings to slow rotation relative to
the mode frequency. A consistent rotating oscillation calculation requires more than a
change of gravity in one formula.

For nonideal matter the code already uses the more general composition term
[`B`](../../crates/stellar-core/src/seismic.rs#L99). In the code's convention

```math
N^2 = \frac{g^2 \rho}{P}\left[\delta(\nabla_{\rm ad}-\nabla)+B\right],
\qquad B = \sum_i\left(\frac{\partial\ln\rho}{\partial X_i}\right)_{P,T}
                        \frac{dX_i}{d\ln P}.
```

The density change is evaluated along the composition profile at fixed P and T.
The simpler $`B=\nabla_\mu`$ in §13 applies to the fully ionised ideal mixture.
Compare [Paxton et al. 2013, §3.3](https://arxiv.org/pdf/1301.0319#page=8)
when translating conventions for the Ledoux term.

## Corrections to the printed equations

### Fuel and energy in §§4, 6, 9 and 12

With $`\Delta A=A_{\rm new}-A_{\rm old}`$, the first fuel equation in
[§12](../about/12-evolution.md#checks) has the wrong sign. Its following wind equation
and [the code](../../crates/stellar-core/src/structure/evolve.rs#L868) use the correct sign.
Use a mass symbol for the hydrogen consumed, since the quantity has units of grams.

```math
\Delta M_{{\rm H,burn}}=-\Delta\!\int_0^M X\,dm-X_s|\Delta M|,
\qquad
\frac{\sum_{\rm steps} Q_{\rm H}^{\rm eff}\Delta M_{{\rm H,burn}}}
     {\int_0^t L\,dt'}\simeq 1
\quad\text{during hydrogen-powered evolution}.
```

In the default 1 M☉ run to 4.57 Gyr, the hydrogen mass fell from 0.70000 to 0.67967 M☉.
The reported ratio was positive, 0.98968. The full diagnostic also adds the triple-alpha
and ¹²C + α fuel contributions. For the optional [time-dependent ³He network](../../crates/stellar-core/src/physics/pp_network.rs),
the equilibrium energy per gram in [`q_h_eff`](../../crates/stellar-core/src/structure/evolve.rs#L825)
is only approximate while energy is stored in intermediate nuclei.

Define the integrand in [§4](../about/04-results.md#energy-check) and the central luminosity
in [§9](../about/09-boundary-conditions.md) with the same net source as [§6](../about/06-structure-equations.md).

```math
\varepsilon_{\rm net}=\varepsilon_{\rm nuc}+\varepsilon_{\rm grav}-\varepsilon_\nu,
\qquad L_0\simeq m_0\varepsilon_{{\rm net},0}.
```

The neutrino term here is thermal. Reaction neutrino losses are already deducted in the Q values.
Evolution assumes quasi-static hydrostatic balance and allows thermal imbalance. The default
$`c_P`$ form of gravitational heating assumes fixed composition. Its sign follows the entropy
change under that assumption. The energy form $`-du/dt-P\,d(1/\rho)/dt`$ includes the changing
composition through the internal energy. At 2 Gyr the default 1 M☉ total-energy residual
was $`-4.38\times10^{-4}`$. Changing only to `--eps-grav-energy` gave $`+1.80\times10^{-6}`$.

### Rotation in §§4, 6 and 12

The centrifugal factor in §6 is correct for spherical shells with
$`j=2\Omega r^2/3`$. It also enters $`dT/dm=(T/P)\nabla\,dP/dm`$ and cancels in
pure radiative diffusion. Integrating the rotating hydrostatic equation between the first
and last mesh points gives

```math
\int_{m_0}^{M}\left(\frac{3P}{\rho}+j\Omega\right)dm
=\int_{m_0}^{M}\frac{Gm}{r}\,dm+[4\pi r^3P]_{r_0}^{r_N}.
```

The [§4 virial ratio](../about/04-results.md#virial-check) omits
$`\int j\Omega\,dm=2E_{\rm rot}`$. The [solver includes it](../../crates/stellar-core/src/structure/model.rs#L1044).
For the rotating 5 M☉ test, independent trapezoidal integration gives 0.995391 from pressure
alone and 0.999998 with rotation, neglecting the small endpoint terms. The quoted changes in
luminosity (−2.49%) and radius (+2.62%) in §6 are reproducible. In §12 include
$`\Delta E_{\rm rot}`$ in the stellar energy change and $`j\Omega/2`$ in the specific
[energy removed with the wind](../../crates/stellar-core/src/structure/evolve.rs#L858).

## Other documentation findings

| Sections | Correction or qualification |
|---|---|
| [§1](../about/01-overview.md), [§14](../about/14-views.md) | Describe the default as an illustrative 1 M☉ ZAMS star. Rotation in the 3D view is a display control. Structural rotation is separately available with `--omega`. Crossing an empirical instability strip flags a possible pulsator. |
| [§4](../about/04-results.md), [§7](../about/07-microphysics.md) | The default ZAMS Sun's reported maximum screening exponent is 0.230 at `m/M = 0.543` for ³He + ³He. §4 gives 0.18. Distinguish the warning on `ln f` from the interpolation threshold on the coupling parameter `Γij`. The printed `4Z` in the weak-screening formula is approximate. The [screening code](../../crates/stellar-core/src/physics/screening.rs) uses the mixture, giving about `5.36Z` for fully ionised GN93 metals with classical electrons. |
| [§5](../about/05-profiles-and-export.md), [§12](../about/12-evolution.md) | CSV `Z` tracks the original metal component, which can move under settling. Newly made C and O are separate. [The catalyst abundance](../../crates/stellar-core/src/composition.rs#L77) is `f_cno Z + X_C`, so §12's assertion that it stays fixed has limited validity. |
| [§8](../about/08-energy-transport.md), [§12](../about/12-evolution.md) | Schwarzschild determines heat transport. Ledoux and semiconvection are available for composition mixing. [`ledoux_convective`](../../crates/stellar-core/src/structure/model.rs#L386) also requires Schwarzschild instability, which excludes Ledoux-only instability in a layer with an inverted molecular-weight gradient. |
| [§9](../about/09-boundary-conditions.md), [§13](../about/13-pulsations.md) | The integrated Krishna Swamy atmosphere places the last mesh point below the photosphere. In the upgraded ZAMS example it is at optical depth 3.1 and 7313 K. The photosphere is at 0.312 and 5444 K. The radial boundary and cut-off use the last mesh point. |
| [§10](../about/10-numerical-method.md), [§11](../about/11-initial-model.md) | The [positivity check](../../crates/stellar-core/src/structure/model.rs#L1234) applies to surface L. The [polytrope initialisation](../../crates/stellar-core/src/structure/initial.rs#L165) inverts the EOS centrally, then uses `T = max(T_eff, T_c (P/P_c)^(1/(n+1)))` for the starting guess. |
| [§15](../about/15-limitations.md), [§17](../about/17-cli.md) | Separate analytic defaults from optional ionisation, degeneracy, Coulomb corrections and opacity tables. List `--eos full-coulomb`, `--thermohaline`, `--mlt-pp` and `--he3-network`. [`--post-ms`](../../crates/stellar-core/src/structure/evolve.rs#L165) enables the ³He network. Predictive core mixing requires instantaneous mixing. Following the flash is an attempted calculation with limited [validation](post-ms-validation.md). |

Change the [app text](../../crates/stellar-app/src/views/about.rs), [equation source](../../crates/stellar-app/equations/equations.json)
and corresponding About pages together when applying corrections.

## Verification checks and limits

* **Four structure equations.** I integrated each equation in radius, independently of the
  solver's midpoint discretisation in enclosed mass. The table gives absolute relative
  differences between trapezoidal integrals and endpoint changes across the exported mesh.
  The pressure and temperature integrals include the effective gravity. These are checks on
  the numerical solution at the sampled resolution.

  | Model | Mass | Pressure | Temperature | Luminosity |
  |---|---:|---:|---:|---:|
  | Default 1 M☉ ZAMS | 0.0034% | 0.0175% | 0.0052% | 0.0069% |
  | Calibrated 1 M☉ at 4.57 Gyr | 0.0029% | 0.0246% | 0.0124% | 0.0072% |
  | Rotating 5 M☉ ZAMS, ω = 0.6 | 0.0034% | 0.0162% | 0.0064% | 0.0146% |

* **Structure and transport.** I recomputed density, analytic opacity, radiative gradient,
  mixing-length gradient by bisection and the grey boundary conditions from the exported CGS
  profiles. For the analytic ZAMS cases at 0.5, 1, 1.5, 2 and rotating 5 M☉, relative
  differences were below $`5\times10^{-10}`$. The gas and radiation limits of
  $`(\Gamma_1,\nabla_{\rm ad})`$ are $`(5/3,2/5)`$ and $`(4/3,1/4)`$.
  Independent trapezoidal integration of the default 1 M☉ net source including the centre
  gave `L_integrated/L = 1.000034`. The solver's own midpoint check gives unity by construction.
* **Nuclear inputs.** I compared the adopted pp, ³He + ³He, ³He + ⁴He and p + ¹⁴N S factors
  with [Solar Fusion III, Table I](https://journals.aps.org/rmp/abstract/10.1103/8lm7-gs18).
  Direct midpoint integration in `E/kT` from 0 to 200 in steps of 0.005, solving
  $`r_{11}=2r_{33}+r_{34}`$ for equilibrium ³He and using classical weak screening,
  reproduced the central pp and CNO rates at 1.5, 2 and 5 M☉ to within $`3\times10^{-9}`$
  relative. At 1 M☉ the weak-screening CNO rate was 0.11% higher, consistent with the
  interpolation at `Γp,N = 0.328`. These checks use the same assumed catalyst abundance.
* **Resolution.** Doubling the default solar mesh from 800 to 1600 points changed ZAMS
  luminosity by 0.0039% and radius by 0.0016%. Reducing the evolution targets by factors
  of two gave 3 M☉ main-sequence lifetimes of 268.57, 267.72, 267.33 and 267.11 Myr.
  The corresponding 1 M☉ luminosities at 4.57 Gyr were 0.51292, 0.51322, 0.51338
  and 0.51346 L☉ with the analytic defaults.
* **Evolution and pulsation.** With winds, 5, 20 and 60 M☉ models reached central hydrogen
  exhaustion with 4.995, 19.508 and 51.389 M☉. Tests include uniform-density and polytropic
  radial modes, nonradial modes and composition mixing. The default solar fundamental period
  is about one hour. Adiabatic periods and empirical instability-strip membership cannot
  establish that a mode is excited.
* **Scope.** 217 standard core tests and six explicitly selected extended tests passed.
  The very long `one_solar_mass_to_the_helium_flash` test was left out. This review does
  not establish accuracy through the helium flash, later burning phases or the full mass and
  composition grid. The trial with MLT++ was limited to reproducing the early switching.

## Reproduce the main checks

Run the tests and time-step study at the repository root.

```bash
cargo test --release --locked -p stellar-core
cargo test --release --locked -p stellar-core --test cool_star --test mixing -- --ignored --nocapture
cargo run --release --locked -p stellar-core --example timestep_study
```

Run this Bash block from the repository root. It places profiles and tracks in a new
temporary directory. `--max-age` is in Gyr, so `1e-8` here means ten years.

```bash
cargo build --release --locked -p stellar-cli
star="$PWD/target/release/stellar-cli"
work=$(mktemp -d)
cd "$work" || exit 1
"$star" -o sun.csv --json sun.json
"$star" --opacity tables -o tables.csv --json tables.json
upgrades=(--eos full --opacity tables --atmosphere krishna-swamy)
"$star" "${upgrades[@]}" -o full.csv --json full.json
"$star" --sweep 1.2,1.32,1.33,1.5,2,2.05,2.06,5
solar=("${upgrades[@]}" --x 0.6874 --z 0.01967 --alpha 2.225 --settling
       --evolve --until age --max-age 4.57)
"$star" "${solar[@]}" --f-cno 0.70870 --track calibrated-track.csv -o calibrated.csv
"$star" "${solar[@]}" --f-cno 0.25516657764677536 --track cn-track.csv -o cn.csv
"$star" --mass 5 -o five.csv
"$star" --mass 5 --omega 0.6 -o rot.csv
hot=(--mass 60 --opacity tables --evolve --until age --max-age 1e-8)
"$star" "${hot[@]}" --track mt60off-track.csv -o mt60off.csv
"$star" "${hot[@]}" --mlt-pp --track mt60-track.csv -o mt60.csv
```

<details>
<summary>Independent checks of the exported profiles with Python 3</summary>

Run in the same temporary directory. The integrals use trapezoids in radius or `q = m/M`
from the first exported point to the last. The solar CNO cases have `M = 1 M☉`.
The common mass factor cancels in the virial ratios.

```python
from csv import DictReader
from math import log, pi
from statistics import median

G, Ms, Ls = 6.67430e-8, 1.98847e33, 3.828e33

def read(name):
    with open(name + ".csv") as f:
        return [{k: float(v) for k, v in row.items()} for row in DictReader(f)]

def integral(rows, value, coordinate="q"):
    return sum((b[coordinate] - a[coordinate]) * (value(a) + value(b)) / 2
               for a, b in zip(rows, rows[1:]))

def derivatives(a):
    r, rho = a["r_cm"], a["rho_g_cm3"]
    g = G * Ms * a["m_msun"] / r**2 - 2 * a["omega_rad_s"]**2 * r / 3
    dm = 4 * pi * r**2 * rho
    dp = -g * rho
    dt = dp * a["nabla"] * a["T_K"] / a["P_dyn_cm2"]
    dl = dm * (a["eps_total"] + a["eps_grav"] - a["eps_nu"])
    return dm, dp, dt, dl

for name in ["sun", "calibrated", "rot"]:
    p = read(name)
    units = [("m_msun", Ms), ("P_dyn_cm2", 1), ("T_K", 1), ("L_lsun", Ls)]
    for i, (field, scale) in enumerate(units):
        delta = (p[-1][field] - p[0][field]) * scale
        estimate = integral(p, lambda a: derivatives(a)[i], "r_cm")
        print(name, field, "difference (%)", 100 * abs(estimate / delta - 1))

for name in ["calibrated", "cn"]:
    p = read(name)
    print(name, "CNO / Lsun", integral(p, lambda a: a["eps_cno"]) * Ms / Ls)

for name in ["mt60off", "mt60"]:
    print(name, "flux gap", max(abs(1 - a["nabla"] / a["nabla_rad"] - a["F_conv_frac"])
                                for a in read(name) if a["convective"]))

for name in ["five", "rot"]:
    p = read(name)
    w = integral(p, lambda a: G * Ms * a["m_msun"] / a["r_cm"])
    pressure = integral(p, lambda a: 3 * a["P_dyn_cm2"] / a["rho_g_cm3"])
    spin = integral(p, lambda a: a["omega_rad_s"] * a["j_cm2_s"])
    print(name, "virial", pressure / w, (pressure + spin) / w)
    ratios, corrected = [], []
    for a, b, c in zip(p, p[1:], p[2:]):
        r = b["r_cm"]
        if r <= 0.92 * p[-1]["r_cm"] or b["nabla_ad"] - b["nabla"] <= 0.02:
            continue
        g = G * Ms * b["m_msun"] / r**2
        fp = 1 - 2 * b["omega_rad_s"]**2 * r / (3 * g)
        diff = log(c["P_dyn_cm2"] / a["P_dyn_cm2"]) / b["Gamma1"]
        diff -= log(c["rho_g_cm3"] / a["rho_g_cm3"])
        n2 = fp * g * diff / (c["r_cm"] - a["r_cm"])
        ratios.append(b["N2_s-2"] / n2)
        corrected.append(ratios[-1] * fp**2)
    print(name, "N² ratios", len(ratios), median(ratios), median(corrected))
```

</details>
