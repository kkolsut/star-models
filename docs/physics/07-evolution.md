# 7. Evolution in time

## Implemented

Source: `crates/stellar-core/src/structure/evolve.rs`, `structure/equations.rs`.

Evolution is a sequence of structure models on a mesh in $`q = m/M`$: the base mesh of
[Numerics](10-numerics-and-checks.md), refined before every step where the previous model needs it
([Remeshing](#remeshing-plan-5r)). The total mass is
constant unless a wind is switched on ([Mass loss](#mass-loss-e1-plans-41-43)). Each time step
$`\Delta t`$ has two parts.

### Step 1: composition

Mixing first, then burning with the rates of the previous model (an explicit step), with the
equations of [Nuclear burning](04-nuclear-burning.md). Every convective zone of the previous model
(a convective core including its overshoot region) is mixed to its mass average
([Convection and mixing](05-convection-and-mixing.md)); then each mixed zone burns as one unit
(C7, plan 1.1):

```math
\langle \dot X \rangle_{\mathrm{zone}} = \frac{\int_{\mathrm{zone}} \dot X\, dm}{\int_{\mathrm{zone}} dm}, \qquad X_{\mathrm{zone}}^{\mathrm{new}} = \max\!\left(0,\; \bar X_{\mathrm{zone}} + \langle \dot X \rangle_{\mathrm{zone}}\,\Delta t\right), \qquad \dot X = -\frac{\varepsilon_{pp}}{Q_{pp}^{\mathrm{eff}}} - \frac{\varepsilon_{\mathrm{CNO}}}{Q_{\mathrm{CNO}}}
```

and the same for helium with $`\dot Y_{3\alpha} = -\varepsilon_{3\alpha}/Q_{\mathrm{He}}`$ (the helium made
by hydrogen burning is added first), then for carbon burnt to oxygen by ¹²C(α,γ)¹⁶O (plan 9.5; the
carbon made by triple-α is added first). All five mass fractions $`X, Y, Z_0, X_{\mathrm C}, X_{\mathrm O}`$
are mixed. A radiative point is a zone of its own. The amount burnt is
limited to what the zone contains, so the zone stays uniform even at exhaustion; before, each point
burnt at its own rate and was clipped on its own, which made the burning step and the time-step limit
(which already used the zone average) disagree slightly near hydrogen exhaustion. A convective core
that shrinks leaves a hydrogen gradient behind.

**[measured]** the change alone moves the 3 M☉ main-sequence lifetime by $`1.7\times10^{-5}`$ and the
5 M☉ one by $`10^{-6}`$; the burning step removes exactly the hydrogen implied by the zone-averaged
rates (to $`10^{-9}`$ per step, `tests/evolution.rs`).

### Step 2: structure with gravitational energy

The structure equations are solved again for the new composition. The energy equation contains the
heat released or absorbed as each layer contracts or expands:

```math
\varepsilon_{\mathrm{grav}} = -T\frac{ds}{dt} = -c_P T\left(\frac{d\ln T}{dt} - \nabla_{\mathrm{ad}}\frac{d\ln P}{dt}\right) \approx -\frac{c_P T}{\Delta t}\left(\Delta\ln T - \nabla_{\mathrm{ad}}\,\Delta\ln P\right)
```

$`\Delta`$ is the change against the previous model at the same mass. The term is evaluated
implicitly (with the new $`c_P`$, $`T`$, $`\nabla_{\mathrm{ad}}`$), so contraction
($`\varepsilon_{\mathrm{grav}} > 0`$) and expansion ($`\varepsilon_{\mathrm{grav}} < 0`$) are both
handled. The contribution of the composition change to $`ds`$ is neglected.

### Time-step control

*Burning limit.* No shell may change its hydrogen, nor (wherever $`\varepsilon_{3\alpha} > 0`$) its
helium, by more than the following in one step; a mixed zone counts as one shell with its
mass-averaged rate, and shells with $`X`$ (or $`Y`$) $`\le 10^{-8}`$ are ignored. The helium limit is
C8, plan 1.2; it does not act on the main sequence. Since plan 9.5 the produced carbon burnt by
¹²C(α,γ)¹⁶O, $`|\Delta X_{\mathrm C}|`$, has the same limit.

```math
|\Delta X| \le \min\!\left(0.01,\ \max(0.3\,X,\ 10^{-5})\right), \qquad |\Delta Y| \le \min\!\left(0.01,\ \max(0.3\,Y,\ 10^{-5})\right)
```

*Structural limit.* The next step is scaled so that the largest change of $`\ln r`$, $`\ln P`$,
$`\ln T`$ (anywhere) and $`\ln L`$ (surface) is about 0.02:

```math
\Delta t_{\mathrm{next}} = \Delta t \cdot \min\!\left(2,\ \max\!\left(\tfrac{1}{2},\ \frac{0.02}{\max|\Delta \ln r, \Delta\ln P, \Delta\ln T, \Delta\ln L|}\right)\right)
```

* A step that changes the structure by more than 0.08 is repeated with half the time step.
* If Newton fails (limit 40 iterations), the step is divided by 3, up to 12 attempts; the smallest
  step is 1 year.
* The first step is 10% of the burning limit, at most $`10^6`$ years.
* With a wind, $`|\Delta M|/M \le 10^{-3}`$ per step (see [Mass loss](#mass-loss-e1-plans-41-43)).

### Phases and stop conditions

| Phase | Condition |
|---|---|
| Zero-age main sequence | age 0 |
| Main sequence | $`X_c \ge 10^{-3}`$ |
| H-shell burning | $`X_c < 10^{-3}`$ |
| Red giant | shell burning, $`R > 5\,R_{\mathrm{ZAMS}}`$ and $`T_{\mathrm{eff}} < 5000`$ K |
| Core helium burning | triple-α gives more than 10% of the nuclear energy |

A run stops at the chosen condition (end of the main sequence, a given age, or as far as possible),
or when $`T_{\mathrm{eff}} < 2600`$ K, $`T_c > 3\times10^8`$ K, after 3000 steps, or at 30 Gyr.

*Degenerate cores* (`evolve::Evolution::degenerate_core_stop`). With a Fermi–Dirac EOS an "as far as
possible" run can reach a degenerate core ($`\eta_c > 1`$, `DEGENERATE_CORE_ETA`):

* with the full red-giant core physics (Fermi–Dirac electrons, electron conduction, thermal neutrinos;
  all-regime screening is always on; `Physics::red_giant_core`, the "Red giants" preset) the run goes
  on up the red-giant branch and stops at **helium ignition in the degenerate core**,
  $`L_{\mathrm{He}} = \int(\varepsilon_{3\alpha} + \varepsilon_{\mathrm{C}\alpha})\,dm \ge 10\,L_\odot`$
  while $`\eta_c > 1`$ (`HELIUM_IGNITION_LSUN`). The helium flash itself is not modelled.
* with any piece missing, it stops as soon as $`\eta_c > 1`$, as before stage 5.

*Choice of the ignition criterion (decided 2026-11-22, ticket 9.7-gate).* 10 L☉ is MESA's
`power_he_burn_upper_limit` in the `1M_pre_ms_to_wd` test case, used in published work to define the tip
of the red-giant branch (Arancibia-Rojas et al. 2024, MNRAS 527, 11184; also used together with
`stop_at_phase_He_Burn`). $`L_{\mathrm{He}}`$ runs away from there to about $`10^{9.5}\,L_\odot`$ within a
few $`10^4`$ yr, so the core mass at the stop hardly depends on the threshold (thresholds of 10 to
$`10^3\,L_\odot`$ are in use). The alternatives in the ticket (1% of $`L_{\mathrm{nuc}}`$, $`\approx 25\,L_\odot`$
at the tip of a 1 M☉ star; the time where $`L_{\mathrm{He}}`$ grows faster than the step) select the same
moment within the runaway. Reference values for 1 M☉, solar metallicity: core mass at the flash
$`\approx 0.48\,M_\odot`$, $`L_{\mathrm{tip}} \approx 10^{3.4}\,L_\odot`$, ignition off-centre at about half the
core mass (Bildsten et al. 2012, ApJ 744, L6, MESA).

### Fuel accounting

The code compares the hydrogen burnt with the energy radiated; with per-channel energies each step's
hydrogen counts with the effective $`Q_{\mathrm{H}}^{\mathrm{eff}}`$ of the model it burnt in, the
hydrogen-burning power over the hydrogen consumption rate:

```math
\sum_{\mathrm{steps}} Q_{\mathrm{H}}^{\mathrm{eff}}\,\Delta\!\left[\int X\, dm\right] \approx \int_0^t L\, dt', \qquad Q_{\mathrm{H}}^{\mathrm{eff}} = \frac{\int (\varepsilon_{pp} + \varepsilon_{\mathrm{CNO}})\,dm}{\int \left(\varepsilon_{pp}/Q_{pp}^{\mathrm{eff}} + \varepsilon_{\mathrm{CNO}}/Q_{\mathrm{CNO}}\right) dm}
```

Since plan 9.5 the fuel of helium burning is added: carbon made by triple-α times $`Q_{3\alpha}`$ and
carbon burnt to oxygen times $`Q_{\mathrm C\alpha}`$
([Carbon and oxygen](04-nuclear-burning.md#carbon-and-oxygen-d18-plan-95-implemented)); each
channel is also compared with its own $`\int\!\!\int\varepsilon\,dm\,dt`$ (`fuel_by_channel`).

This is a *fuel* check, not energy conservation (that is the next section). It is close to 1 only on
the main sequence, where hydrogen burning supplies nearly all the luminosity; contraction, expansion
and helium burning break it by design. It used to be called the "energy budget" in the app and the
About page; it is now called fuel accounting everywhere, and the app and CLI show it next to the
total-energy check.

**[measured]** 1 M☉ to 4.57 Gyr: 0.9897 (0.9949 with halved time steps); 1.8, 3 and 5 M☉ to the end
of the main sequence: 0.9960, 0.9964, 0.9965 (5 M☉: 0.9993 with halved time steps). Halving the steps
halves the deviation: it is the first-order time error of the explicit burning step, not a missing
energy (before stage 1 the Sun gave 0.9947 with the single $`Q_{\mathrm{H}}`$). The burning step itself
removes exactly the hydrogen implied by the per-channel rates, to $`10^{-9}`$ per step
(`tests/evolution.rs`).

### Total energy conservation (plan 1.10)

For constant mass and hydrostatic equilibrium (for the term added by a wind see
[Mass loss](#mass-loss-e1-plans-41-43)):

```math
\int_0^t L\,dt' = \int_0^t\!\!\int_0^M \left(\varepsilon_{\mathrm{nuc}} - \varepsilon_\nu\right) dm\,dt' \;-\; \Delta\!\left(E_{\mathrm{int}} + E_{\mathrm{grav}}\right), \qquad E_{\mathrm{int}} = \int_0^M u\,dm, \quad E_{\mathrm{grav}} = -\int_0^M \frac{G m}{r}\,dm
```

Conventions that keep every term counted once:

* $`u`$ is the thermal energy only (gas, radiation and, later, ionisation and degeneracy energy). It
  contains no rest mass and no nuclear binding energy; those enter only through
  $`\varepsilon_{\mathrm{nuc}}`$. Today $`u = \tfrac32 P_{\mathrm{gas}}/\rho + aT^4/\rho`$, returned by
  the EOS (`EosState::u`).
* $`\varepsilon_{\mathrm{nuc}}`$ is the heat given to the gas, with reaction neutrinos already
  removed in the $`Q`$ values. $`\varepsilon_\nu`$ is the thermal-neutrino loss only (plan 9.6; zero
  unless switched on, see [Structure equations](01-structure-equations.md#thermal-neutrino-losses-f7-plan-96)).
* The work done at the surface, $`4\pi R^2 P_{\mathrm{ph}}\,dR/dt`$, is omitted; it is negligible
  for a photospheric boundary.

*Implementation* (`Globals::run`, `Globals::energy_check`). Each model stores $`E_{\mathrm{int}}`$ and
$`E_{\mathrm{grav}}`$ (trapezoid rule in $`m`$; the central point mass $`m_0`$ as a uniform sphere) and
$`\int\varepsilon_{\mathrm{nuc}}\,dm`$ with the solver's midpoint rule. A run accumulates
$`\int L\,dt`$ and $`\int\!\!\int\varepsilon_{\mathrm{nuc}}\,dm\,dt`$ with the end-of-step values,
as in the implicit structure step, and reports

```math
\mathcal{R} = \frac{\int L\,dt - \int\!\!\int\varepsilon_{\mathrm{nuc}}\,dm\,dt + \Delta(E_{\mathrm{int}} + E_{\mathrm{grav}})}{\int L\,dt} = \mathcal{R}_{\mathrm{comp}} + \mathcal{R}_{\mathrm{num}}
```

*The two parts.* The implemented $`\varepsilon_{\mathrm{grav}}`$ drops the composition term of
$`ds`$ (D17), while $`\Delta E_{\mathrm{int}}`$ computed from the two models contains it. At fixed
$`P`$ and $`T`$ the missing heat is the change of the specific enthalpy $`h = u + P/\rho`$, so the run
also accumulates

```math
\mathcal{R}_{\mathrm{comp}} \int L\,dt = \sum_{\mathrm{steps}} \int \left[h(P, T, X^{\mathrm{new}}) - h(P, T, X^{\mathrm{old}})\right] dm
```

at the previous model's $`P`$, $`T`$. It does not shrink with the time step; the remainder
$`\mathcal{R}_{\mathrm{num}}`$ (time and mesh discretisation) does. No equation for the composition
term is planned; this residual measures it.

**[measured]** (`tests/evolution.rs`; default steps → halved steps)

| Run | $`\mathcal{R}`$ | $`\mathcal{R}_{\mathrm{comp}}`$ | $`\mathcal{R}_{\mathrm{num}}`$ |
|---|---|---|---|
| 1 M☉ to 4.57 Gyr | $`-4.46 \to -4.48\times10^{-4}`$ | $`-4.45 \to -4.48\times10^{-4}`$ | $`-9.3 \to -4.7\times10^{-7}`$ |
| 5 M☉ to the end of the main sequence | $`-1.091 \to -1.096\times10^{-3}`$ | $`-1.093 \to -1.097\times10^{-3}`$ | $`2.1 \to 1.0\times10^{-6}`$ |
| 1.8 M☉, 3 M☉ to the end of the main sequence | $`-7.8\times10^{-4}`$, $`-9.4\times10^{-4}`$ | | $`1.1\times10^{-6}`$, $`2.4\times10^{-6}`$ |

The numerical part halves with the time step (first order); the composition part converges. So on
the main sequence the check closes to the composition term of $`\varepsilon_{\mathrm{grav}}`$, a few
$`10^{-4}`$ of the radiated energy, and the numerics are three orders of magnitude below it.

### Mass loss (E1, plans 4.1–4.3)

Source: `crates/stellar-core/src/physics/mass_loss.rs`, `structure/evolve.rs`,
`structure/mesh.rs` (`remap_fixed_mass`, `outer_integral`). Off by default
(`EvolutionOptions::wind = Wind::Off`); with the wind off every result is unchanged (the regression
tests pass unmodified, and a wind of zero efficiency reproduces a wind-off run bit for bit).

**Current mass.** `StarParams::mass` is the initial mass; `Globals::mass` is the current mass, and
`Globals::mdot_msun_yr` the rate $`\dot M \le 0`$ of the run's wind at that model.
`solve_structure` takes the current mass, and the pulsation solver, the seismic scalings, the
redshift and the exports use it.

#### Rates

*Hot stars* (de Jager, Nieuwenhuijzen & van der Hucht 1988), in M☉ yr⁻¹, with a metallicity factor
(Vink, de Koter & Lamers 2001):

```math
\log\left(-\dot M\right) = -8.158 + 1.769\,\log\frac{L}{L_\odot} - 1.676\,\log T_{\mathrm{eff}}, \qquad \dot M \propto \left(\frac{Z}{0.019}\right)^{0.69}
```

*Source comparison.* The three coefficients agree with de Jager et al. (1988), §4, remark 3,
p. 264. That linear form is the paper's own reduction of its fit to the linear terms; the fit
itself is a 20-term Chebyshev expansion in $`\log T_{\mathrm{eff}}`$ and $`\log(L/L_\odot)`$
(eq. 1, p. 262, normalised form p. 263, coefficients in Table VI), valid for
$`3.3 \le \log T_{\mathrm{eff}} \le 4.8`$ and $`2.5 \le \log(L/L_\odot) \le 6.7`$ (p. 263), and
covering O through M stars, not only hot ones. The linear form drops the higher terms; at the
paper's central point ($`\log T_{\mathrm{eff}} = 4.05`$, $`\log L/L_\odot = 4.6`$) it gives
$`\log(-\dot M) = -6.81`$, the value the paper quotes there (p. 264); its departure from the full
fit elsewhere is not quantified in the paper. The unit is not stated on the pages read; the values
of Table I (e.g. 4.90 for $`-\log(-\dot M)`$ of an O3 If star, p. 270) are in M☉ yr⁻¹.

The metallicity factor was compared with Vink et al. (2001), §7, eqs. 21–22 and the text after
them, and the abstract: $`\dot M \propto Z^{0.85}\,v_\infty^{p}`$ at fixed $`v_\infty/v_{\mathrm{esc}}`$;
with $`v_\infty \propto Z^{0.13}`$ this becomes $`\dot M \propto Z^{0.69}`$ for
$`T_{\mathrm{eff}} \gtrsim 25\,000`$ K and $`Z^{0.64}`$ for B supergiants below, for
$`1/30 \le Z/Z_\odot \le 3`$, with $`Z_\odot = 0.019`$ (§4). *Changed:* the exponent was 0.7 and the
reference metallicity 0.02; they are now the source's 0.69 and 0.019 (O-star side). Multiplying the
de Jager fit by Vink's factor is a combination made here, not a prescription of either paper; the
Vink factor belongs to Vink's own recipe (eq. 24, which has $`+0.85\log(Z/Z_\odot)`$ at fixed
$`v_\infty/v_{\mathrm{esc}}`$).

*Cool giants* (Reimers 1975), in solar units, default $`\eta = 0.477`$:

```math
\dot M = -4\times10^{-13}\,\eta\,\frac{L\,R}{M} \qquad [M_\odot\,\mathrm{yr}^{-1}]
```

The original (Reimers 1975, Mém. Soc. R. Sci. Liège, 6e sér., 8, 369) was not obtained. The
coefficient $`4\times10^{-13}`$ for $`L/(gR)`$ in solar units, i.e. $`L R / M`$, is confirmed by
Reimers (1977, A&A 61, 217), p. 217, who quotes it as his 1975 proposal and recalibrates it to
$`1.4\times10^{-13}`$ (p. 223, i.e. $`\eta \approx 0.35`$ in the form above). The factor $`\eta`$
does not appear there.

*Decided 2026-11-12:* $`\eta`$ is a user parameter with default 0.477, the median over 56 Galactic
globular clusters of McDonald & Zijlstra (2015, MNRAS 448, 502; arXiv:1501.00874 read 2026-11-12),
$`\eta_R = 0.477 \pm 0.070`$ (standard deviation) $`^{+0.050}_{-0.062}`$ (systematic), abstract and
§2.2 eq. 1, which is the formula above with the same $`4\times10^{-13}`$. They find $`\eta`$ varies
by less than about 30% over a factor 200 in iron abundance, so no metallicity factor is applied to
the cool-star branch. The calibration is for low-mass red giants; for other stars it is an
extrapolation, stated in the UI tooltip. The original Reimers (1975) paper was not read; its form
is confirmed by Reimers (1977) and by McDonald & Zijlstra.

*Switch.* The hot-star rate applies for $`T_{\mathrm{eff}} \ge 8000`$ K and Reimers below, as a step
(no blending). The plan says "near 8000 K"; a step is the simplest reading, and on the main sequence
the stars that matter (above about 15 M☉) are far hotter. $`Z`$ in the metallicity factor is the
surface value of the model. A user efficiency factor (default 1, range 0–10) multiplies both rates;
$`\eta`$ has range 0–5. `Wind::Constant` imposes a fixed rate, for tests.

**[measured]** ZAMS rates with the hot-star formula, against the estimates of
`physics-review.md` §5 (E1), which used the de Jager fit without the metallicity factor
(`tests/mass_loss.rs`): see the table below. With $`Z = 0.02`$ the factor is $`1.036`$.

| Mass | $`L`$ [L☉] | $`T_{\mathrm{eff}}`$ [K] | de Jager $`-\dot M`$ [M☉/yr] | Review estimate |
|---|---:|---:|---:|---:|
| 5 M☉ | 566.2 | 18 039 | $`3.79\times10^{-11}`$ | $`4\times10^{-11}`$ |
| 20 M☉ | $`4.453\times10^{4}`$ | 35 583 | $`2.74\times10^{-8}`$ | $`3\times10^{-8}`$ |
| 60 M☉ | $`5.175\times10^{5}`$ | 48 544 | $`1.25\times10^{-6}`$ | $`1.3\times10^{-6}`$ |

#### Moving mesh

With $`m_k = q_k\,M(t)`$, a quantity $`f`$ followed at fixed mass obeys

```math
\left(\frac{\partial f}{\partial t}\right)_{m} = \left(\frac{\partial f}{\partial t}\right)_{q} - q\,\frac{\dot M}{M}\,\left(\frac{\partial f}{\partial q}\right)_{t}
```

This applies to the composition **and** to the thermal variables. Comparing $`T`$ and $`P`$ at
fixed $`q`$ in $`\varepsilon_{\mathrm{grav}}`$ would drop a term
$`q\,(\dot M/M)\,T\,\partial s/\partial q`$. That term is a rate: a shorter time step does not make
it smaller, so it cannot be controlled by a step limit. It is equivalent to

```math
\varepsilon_{\mathrm{grav}} = -\frac{c_P T}{\Delta t}\left[\left(\Delta_q \ln T - \nabla_{\mathrm{ad}}\,\Delta_q \ln P\right) - q\,\frac{\Delta M}{M}\left(\frac{\partial\ln T}{\partial q} - \nabla_{\mathrm{ad}}\,\frac{\partial\ln P}{\partial q}\right)\right]
```

*Implementation.* Each step:

1. $`\dot M`$ is evaluated on the previous model (explicit), and $`M_{\mathrm{new}} = M + \dot M\,\Delta t`$
   (never below the lower mass limit of 0.1 M☉, where the run stops);
2. the composition step (mixing, burning) runs on the previous model's mesh, as without a wind;
3. the composition and the previous model's $`\ln P`$, $`\ln T`$ are interpolated to the new
   $`m_k = q_k M_{\mathrm{new}}`$ at fixed $`m`$, i.e. from the old mesh at
   $`q = q_k M_{\mathrm{new}}/M`$, linearly in the mesh's stretched coordinate (`remap_fixed_mass`);
4. the structure is solved for $`M_{\mathrm{new}}`$ with that composition and $`\varepsilon_{\mathrm{grav}}`$
   against the interpolated $`\ln P`$, $`\ln T`$; the Newton starting guess is the previous solution
   at fixed $`q`$.

The mesh in $`q`$ is unchanged, so the outermost new points, at $`1 - q`$ down to $`10^{-13}`$, all
take old values from near $`q = M_{\mathrm{new}}/M`$: the gas now at the surface was a layer of
depth $`|\Delta M|`$ before the step. Its decompression appears as $`\varepsilon_{\mathrm{grav}} < 0`$
in the outer layers.

A new time-step limit keeps the interpolation accurate near the surface:

```math
\frac{|\Delta M|}{M} \le 10^{-3} \quad \text{per step} \qquad (\texttt{EvolutionOptions::dm\_max})
```

**[measured]** (`examples/mass_loss_study.rs`, `tests/mass_loss.rs`, 800 points, $`Z = 0.02`$,
standard rates)

| Run | Steps | Main sequence [Myr] | Final $`M`$ [M☉] | Lost | Fuel accounting | $`E_{\mathrm{wind}}/\int L\,dt`$ | $`\mathcal{R}`$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 5 M☉, no wind | 149 | 72.00 | 5 | – | 0.99654 | – | $`-1.091\times10^{-3}`$ |
| 5 M☉, wind | 149 | 72.07 | 4.9949 | 0.102% | 0.99657 | $`-5.0\times10^{-6}`$ | $`-1.091\times10^{-3}`$ |
| 5 M☉, wind, halved steps | 300 | 71.84 | 4.9949 | 0.102% | 0.99929 | $`-4.9\times10^{-6}`$ | $`-1.096\times10^{-3}`$ |
| 20 M☉, no wind | 199 | 7.848 | 20 | – | 0.99729 | – | $`-1.828\times10^{-3}`$ |
| 20 M☉, wind | 199 | 7.863 | 19.517 | 2.42% | 0.99765 | $`-8.3\times10^{-5}`$ | $`-1.829\times10^{-3}`$ |
| 60 M☉, no wind | 253 | 3.515 | 60 | – | 1.00026 | – | $`-3.239\times10^{-3}`$ |
| 60 M☉, wind | 269 | 3.544 | 51.390 | 14.35% | 1.00124 | $`-5.0\times10^{-4}`$ | $`-3.155\times10^{-3}`$ |
| 60 M☉, wind, halved steps | 540 | 3.541 | 51.392 | 14.35% | 1.00253 | $`-5.0\times10^{-4}`$ | $`-3.155\times10^{-3}`$ |

Halved steps means `dx_max`, `dlog_target` and `dm_max` all halved. The residual $`\mathcal{R}`$ is
nearly all the composition term (D17), as without a wind; its numerical part is
$`-2.3\times10^{-5}`$ for 60 M☉ ($`-1.7\times10^{-5}`$ with halved steps). The fuel accounting of
60 M☉ is above 1 because the star expands on the main sequence
($`\int\varepsilon_{\mathrm{grav}}\,dm \approx -4\times10^{-3}\,L`$), which the fuel check does not
count; halving the steps halves the first-order error of the explicit burning step, which pulled it
down, so it moves away from 1, towards $`1 - L_{\mathrm{grav}}/L`$.

The plan expected 5 M☉ to lose less than 0.1%; it loses 0.102% (0.0051 M☉). The review's 0.003 M☉
used the ZAMS rate, but the rate grows 3.7× over the main sequence as $`L`$ rises and
$`T_{\mathrm{eff}}`$ falls, and the metallicity factor adds 3.6%. 20 M☉ loses 0.48 M☉ (review
estimate: about 0.2 M☉), 60 M☉ 8.6 M☉ (5–10 M☉ estimated; the plan's acceptance range 5–15% holds).
With the lower mass, the 60 M☉ main sequence ends 16% fainter, at almost the same age.

A run at a constant rate ($`10^{-8}`$ M☉/yr, 5 M☉ to 30 Myr) ends at the exact mass
$`M_0 - \dot M t`$ and converges on halving all step limits: the differences of $`L`$, $`R`$,
$`T_c`$ and $`X_c`$ between successive halvings shrink by a factor 0.57–0.67. Along a 60 M☉ run the
mass equals $`M_0 + \sum \dot M\,\Delta t`$ to $`10^{-12}`$ relative.

The expected trouble in the outermost layers did not appear: no step failed or was rejected
for the wind. In the 60 M☉ run the outer 1% of the mass gives
$`\int\varepsilon_{\mathrm{grav}}\,dm \approx -(0.4\text{–}1)\times10^{-4}\,L`$, the same with halved
steps, so it is a converged physical term (the decompression of the gas uncovered by the wind), not
a $`1/\Delta t`$ artefact. The interpolation is not exactly conservative: over the 60 M☉ main
sequence it creates $`1.1\times10^{-4}`$ of the hydrogen burnt ($`1.4\times10^{-4}`$ with halved
steps; measured with a temporary diagnostic, not a test).

#### Fuel accounting and total energy with a wind

$`X_s`$ being the surface hydrogen fraction of the previous model, the hydrogen burnt in a step is
the loss of $`\int X\,dm`$ less what the wind removed:

```math
\left[\int X\,dm\right]_{t}^{0} = \int_0^t\!\!\int_0^{M(t')} \left(\frac{\varepsilon_{pp}}{Q_{pp}^{\mathrm{eff}}} + \frac{\varepsilon_{\mathrm{CNO}}}{Q_{\mathrm{CNO}}}\right) dm\,dt' + \int_0^t X_s\,|\dot M|\,dt'
```

The total-energy check gains the thermal and gravitational energy of the gas removed: in each step
the layers between $`M_{\mathrm{new}}`$ and $`M`$ of the previous model, with the trapezoid rule in
$`m`$ as for $`E_{\mathrm{int}}`$ and $`E_{\mathrm{grav}}`$ (`RunTotals::wind_energy`):

```math
E_{\mathrm{wind}} = \sum_{\mathrm{steps}} \int_{M_{\mathrm{new}}}^{M} \left(u - \frac{G m}{r}\right) dm, \qquad \mathcal{R} = \frac{\int L\,dt - \int\!\!\int\varepsilon_{\mathrm{nuc}}\,dm\,dt + \Delta(E_{\mathrm{int}} + E_{\mathrm{grav}}) + E_{\mathrm{wind}}}{\int L\,dt}
```

$`E_{\mathrm{wind}} < 0`$: the star loses bound gas, so its own $`E_{\mathrm{int}} + E_{\mathrm{grav}}`$
rises. The work of the surface pressure on the outflow, $`P/\rho`$ per gram at the photosphere, is
omitted; it is of order $`u_s`$, three orders of magnitude below $`G M/R`$. The check reports
$`E_{\mathrm{wind}}/\int L\,dt`$ separately.

### Remeshing (plan 5.R)

Source: `crates/stellar-core/src/structure/remesh.rs`. On by default
(`EvolutionOptions::remesh`; CLI `--no-remesh` keeps the base mesh).

The base mesh is fixed in $`q`$, and a hydrogen-burning shell, or the composition step left by a
receding convective core, is far thinner than its interior spacing. Before every step the mesh is
rebuilt from the base mesh: an interval is bisected in $`q`$ while the previous model, interpolated
linearly in $`m`$, changes across it by more than

| Quantity | Limit per interval |
|---|---|
| $`\ln P`$ | 0.1 |
| $`\ln T`$ | 0.05 |
| $`X`$ | 0.05 |
| $`\int \varepsilon_{\mathrm{nuc}}\,dm`$ | 2% of $`L_{\mathrm{nuc}}`$ |

The worst interval is split first, at most 8 times, until as many points as the base mesh has
were added. Starting again from the base mesh every step lets the refinement follow a moving
shell and vanish where it is no longer needed; the split points are dyadic subdivisions of the base
intervals, so a point that is still needed keeps its place from step to step.

* *Composition*: conservative remap. Every point stands for the mass between the midpoints to its
  neighbours (the point masses of the composition step), with uniform composition; a new cell takes
  the mass-weighted mean of the old cells it overlaps. Every species is conserved to rounding; where
  a new cell straddles two old ones they are mixed (diffusion over one cell, the price of
  conservation).
* *Previous model*: $`\ln P`$, $`\ln T`$ for $`\varepsilon_{\mathrm{grav}}`$, and the starting
  solution are interpolated at fixed $`m`$, linearly in the stretched coordinate, as for the wind
  ([Moving mesh](#moving-mesh)); with a wind the two maps are applied in turn. The structural change
  that controls $`\Delta t`$ is measured against the previous model on the new points.

Measured (`tests/remesh.rs`, analytic physics, 2026-11-21) **[measured]**:

* A converged ZAMS model re-solved on a mesh refined by tight criteria (800 → 1600 points) changes
  by $`\Delta L/L = 6.6\times10^{-6}`$, $`\Delta R/R = 8.9\times10^{-6}`$ (1 M☉) and
  $`1.4\times10^{-5}`$, $`2.1\times10^{-5}`$ (3 M☉): below the mesh error at 800 points
  ([V.2](10-numerics-and-checks.md#mesh-and-central-cut-off-convergence-track-v2), 5×10⁻⁵).
* The composition remap conserves every species to $`10^{-13}M`$ and keeps $`\sum X_i = 1`$ to
  $`10^{-13}`$, on a 3 M☉ model at 130 Myr.
* Shell luminosity of a 3 M☉ star in the Hertzsprung gap ($`q_{\mathrm{He}} = 0.053`$, reached on a
  fixed base mesh of 400 points; one step), relative to the finest refinement (2491 points): base
  mesh $`+9.1\times10^{-4}`$, default criteria (641 points) $`-3.8\times10^{-4}`$, criteria halved
  (1264 points) $`-2.1\times10^{-4}`$. The hydrogen-burning luminosity converges with refinement;
  the default criteria reduce the error of the base mesh by a factor of 2.4.

### Pre-main-sequence contraction (F8, plan 9.4)

Source: `structure/solve.rs` (`solve_pre_main_sequence`), `structure/initial.rs`
(`pre_main_sequence_guess`, `pre_main_sequence_radius`), `structure/equations.rs`
(`StructureProblem::contraction`), `structure/evolve.rs` (`Evolution::pre_main_sequence`). Optional:
CLI `--pre-ms` (with `--until zams` to stop on the ZAMS), app checkbox "start on the pre-main
sequence". Off by default; ZAMS-started runs are unchanged.

*Starting model.* A large, fully convective star: the guess is an $`n = 1.5`$ polytrope,

```math
\rho_c = 5.991\,\bar\rho, \qquad P_c = 0.770\,\frac{G M^{2}}{R^{4}}, \qquad R_0 = \frac{0.770}{5.991}\,\frac{4\pi}{3}\,\frac{G M \mu m_u}{k\,T_{c,0}}, \qquad T_{c,0} = 10^{6}\ \mathrm{K}
```

(the constants are those of the tabulated Lane–Emden solution, checked in `initial.rs`; $`R_0`$ is the
ideal-gas radius with that central temperature; MESA's `create_pre_main_sequence_model` uses
$`9\times10^5`$ K). The model has no previous step, so it is solved with the energy source of
homologous contraction at a rate $`1/\tau = -d\ln R/dt`$ (at fixed $`m`$: $`d\ln P/dt = 4/\tau`$,
$`d\ln T/dt = 1/\tau`$):

```math
\varepsilon_{\mathrm{grav}} = -c_P T\left(\frac{d\ln T}{dt} - \nabla_{\mathrm{ad}}\frac{d\ln P}{dt}\right) = c_P T\,\frac{4\nabla_{\mathrm{ad}} - 1}{\tau}, \qquad \tau_0 = \frac{3}{7}\,\frac{G M^{2}}{R_0 L_0}
```

$`\tau_0`$ is the contraction time of an $`n = 1.5`$ polytrope ($`E = -\tfrac37 GM^2/R`$, $`L = -dE/dt`$) with
$`L_0`$ from $`T_{\mathrm{eff}} = 4000`$ K. The surface condition then sets $`R`$; $`1/\tau`$ is rescaled by
$`(R_0/R)^3`$ (on the Hayashi track $`L \propto R^2`$, so $`1/\tau \propto R^3`$), at most $`e^{0.3}`$ in
$`R`$ per correction, until $`R`$ is within 2% of $`R_0`$.

*Evolution.* From there the run is an ordinary evolution run (the same composition, structure and
time-step steps), with $`\varepsilon_{\mathrm{grav}}`$ against the previous model. Nuclear burning is
**not switched off**: the rates are computed at every step as on the main sequence, and are
negligible until $`T_c`$ approaches $`10^7`$ K; switching them on at an arbitrary moment would put a
step into the track. Deuterium burning (near $`10^6`$ K, a pause of about 1 Myr in the contraction of a
solar-mass star) and the approach of ³He and ¹²C to equilibrium are **neglected**: there are no
deuterium or out-of-equilibrium CN abundances in the composition vector. The first time step is
$`10^{-3}\,t_{\mathrm{KH}}`$, $`t_{\mathrm{KH}} = GM^2/(RL)`$ of the starting model; the usual control takes
over from there. The age counts from the start of the contraction.

*Phases.* "Pre-main sequence" until the nuclear share of the luminosity
$`(L_{\mathrm{nuc}} - L_\nu)/L`$ first reaches 0.99 (`ZAMS_NUCLEAR_FRACTION`); that model is labelled
"zero-age main sequence", its radius becomes the ZAMS radius of the run (red-giant label), and the run
continues as a main-sequence run. The stop condition "ZAMS" (`StopCondition::Zams`) ends the run there.

**[measured]** 1 M☉, default composition and analytic physics, 800 points, default step control
(`examples/pre_ms_probe.rs`; the test `tests/pre_main_sequence.rs` repeats it on 300 points):

* Starting model: $`R = 7.49\,R_\odot`$, $`L = 0.56\,L_\odot`$, $`T_c = 1.02\times10^6`$ K,
  $`t_{\mathrm{KH}} = 7.5`$ Myr, convective throughout, $`\int\varepsilon_{\mathrm{grav}}\,dm / L = 1`$,
  virial ratio $`1 + 10^{-5}`$.
* The track: down the Hayashi line at $`T_{\mathrm{eff}} \approx 1830`$–1900 K, then along a Henyey-type
  track to 4400 K. 569 steps; the ZAMS label ($`L_{\mathrm{nuc}}/L = 0.9987`$) at 85.8 Myr. This is
  longer than published solar-mass tracks (Iben 1965, ApJ 141, 993: about 50 Myr, quoted from
  memory **[check source]**). The likely cause is the Hayashi line, about 2500 K too cool with the
  analytic opacity (real solar-mass pre-main-sequence stars are near 4000–4500 K), which makes $`L`$ and
  the contraction rate too low; not measured. The opacity tables and an integrated atmosphere
  ([Opacity](03-opacity.md), [Boundary conditions](06-boundary-conditions.md)) should move it; not
  run here. The centre is radiative from the tenth step on
  ($`7.1\,R_\odot`$); not investigated.
* Arrival on the ZAMS against the static ZAMS model of the same mass and composition: $`L`$ +1.0%, $`R`$
  +0.09%, $`T_{\mathrm{eff}}`$ +0.2%, $`X_c = 0.69916`$ against 0.70000 (hydrogen burnt during the approach).
  The remaining 1% of $`L`$ is the contraction still going on at the threshold.
* Total energy with $`\varepsilon_{\mathrm{nuc}} \approx 0`$: the residual of the check of
  [Total energy conservation](#total-energy-conservation-plan-110) is the time discretisation alone and is
  first order in the step. To 2 Myr (300 points): $`2.3\times10^{-3}`$, $`1.07\times10^{-3}`$ and
  $`4.7\times10^{-4}`$ for step targets 0.02 (default), 0.01 and 0.005 in $`\Delta\ln`$. At the ZAMS (800
  points, default steps) $`1.4\times10^{-3}`$.
* Virial ratio along the whole contraction: within $`10^{-5}`$ of 1.


### Limits

* Results after the main sequence are qualitative with the analytic physics: without degeneracy and with the
  analytic opacity low-mass stars do not climb the red giant branch. With the post-main-sequence physics and
  options they are checked against published tracks
  ([page 11](11-validity-and-roadmap.md#after-the-main-sequence-stage-9)).
* The base mesh is fixed in $`q`$; thin shells and composition steps are resolved by remeshing
  ([Remeshing](#remeshing-plan-5r)) up to its limits (8 bisections of a base interval, as many added
  points as the base mesh has).

## Planned

### Composition term in $`\varepsilon_{\mathrm{grav}}`$ (D17, plan P.5, implemented as an option)

Source: `structure/equations.rs` (`PrevStep::comp_old`, `StructureProblem::eps_grav`), switched on by
`EvolutionOptions::eps_grav_energy` (CLI `--eps-grav-energy`); off by default. The energy form, at fixed
$`m`$, with $`u`$ and $`\rho`$ from the EOS at the new composition and $`u_{\mathrm{old}}`$, $`\rho_{\mathrm{old}}`$
from the EOS at the previous model's $`P`$, $`T`$ and **its own** composition (before mixing and
burning), both at the same points and interval midpoints as the difference equations:

```math
\varepsilon_{\mathrm{grav}} = -\frac{u(P, T, X) - u_{\mathrm{old}}}{\Delta t} - P\,\frac{1/\rho(P, T, X) - 1/\rho_{\mathrm{old}}}{\Delta t}
```

with $`P`$ at the end of the step (backward Euler, as the rest of the step). It equals
$`-T\,ds/dt`$ including the composition terms (MESA's "dedt" form, Paxton et al. 2018, ApJS 234, 34,
and 2019, ApJS 243, 10 **[check source]**). The old composition goes through the same wind and
remeshing maps as the new one. With the energy form the run reports $`\mathcal{R}_{\mathrm{comp}} = 0`$
(the term is in the equations).

**[measured]** (`tests/evolution.rs::energy_form_of_eps_grav_closes_the_energy_budget`, 1 M☉,
analytic physics, to 2 Gyr): c_P form residual $`-4.38\times10^{-4}`$ (composition part
$`-4.37\times10^{-4}`$); energy form $`1.80\times10^{-6}`$, $`9.4\times10^{-7}`$ with halved steps
(first order). $`L`$ changes by $`-1.2\times10^{-4}`$, $`R`$ by $`+5\times10^{-5}`$.

*Heat carried by mixing* (`StructureProblem::mixing_heat`). When a helium-burning core takes in helium,
the enthalpy at fixed $`P`$, $`T`$ rises in the layers that receive it and falls in those that lose it.
Convection, which does the mixing, exchanges this energy within the zone. Booked layer by layer it is a
source $`-\Delta h_{\mathrm{comp}}/\Delta t`$ of opposite signs across the edge of the core, without limit for
small $`\Delta t`$, that radiation would have to carry. So every mixed zone shares its mean: the heat
$`\Delta h_{\mathrm{comp},k} - \langle\Delta h_{\mathrm{comp}}\rangle`$, which sums to zero over the zone, is added to
$`\varepsilon_{\mathrm{grav}}\,\Delta t`$.

### After the main sequence (stage 9, plans P.3, P.4, P.8, P.10–P.12, P.16)

*Post-main-sequence options* (`EvolutionOptions::post_main_sequence`, CLI `--post-ms`, app *Evolution ›
Post-main-sequence options*; off by default): the mesh, time-step and $`\varepsilon_{\mathrm{grav}}`$ settings below,
the full reaction network ([page 4](04-nuclear-burning.md#reaction-network-plan-p6-implemented-as-an-option)),
predictive mixing ([page 5](05-convection-and-mixing.md)), the staggered energy equation
([page 10](10-numerics-and-checks.md#staggered-energy-equation-plan-p10)), steps down to $`10^{-6}`$ yr, at most
20000 steps, and the helium flash followed instead of stopping at helium ignition. The matching physics is
`PhysicsOptions::post_main_sequence` (CLI `--post-ms-physics`, app *Physics › Post-main sequence*): the
red-giant physics with the Coulomb corrections. Results against published tracks:
[`docs/measurements/post-ms-validation.md`](../measurements/post-ms-validation.md).

*Mesh (P.3, implemented).* A red giant at the tip has a degenerate helium core of $`0.47\,M_\odot`$ with
radius $`\sim 0.03\,R_\odot`$ under an envelope of $`\sim 100\,R_\odot`$, and a hydrogen shell of
$`\sim 10^{-3}\,M_\odot`$. The remeshing of plan 5.R already starts from the base mesh every step, so
refinement that is no longer needed disappears (the "merging" of the plan). `RemeshOptions::evolved()` adds,
all off by default: $`|\Delta Y| \le 0.05`$ (helium-burning shell, edge of the C/O core) and
$`|\Delta\ln\rho| \le 0.2`$ (core–envelope transition) per interval; at most 2% of the hydrogen-burning and of
the helium-burning luminosity per interval, each on its own where it supplies more than $`10^{-3}`$ of
$`L_{\mathrm{nuc}}`$ (`separate_shells`), so at least 50 intervals across each shell; up to 12 bisections of a base
interval; at most 3000 points (`max_points`). `Evolution::mesh_capped` tells whether a run hit that limit.

*Time steps (P.4, implemented).* After a step converges, the largest of the following, each relative to its
limit, rejects the step above `reject_factor` and sets the next one:

| Quantity | Option | Post-MS value |
|---|---|---|
| structural change, seen from the moving shell | `dlog_target_post_ms` | 0.04 (0.02 on the main sequence) |
| $`|\Delta \ln L_{\mathrm{He}}|`$ where $`L_{\mathrm{He}} > 10^{-3}L`$ | `dlog_lhe` | 0.1 |
| change of the helium-core mass, edge $`X = 10^{-3}`$ interpolated between points | `dm_core_max` | $`10^{-3}\,M_\odot`$ |
| $`|\Delta\eta_c|`$ | `deta_max` | 0.5 |

Before the step, the fuel burnt in a shell is limited to 0.5 in $`X`$ or $`Y`$ (`dx_shell_max`); cells that hold
less than that do not limit it, since the network burns them implicitly. The general rule (`dx_max` and 30% of
the local value) stays where the centre still has the fuel; a mixed zone counts with its mean abundance.

*The hydrogen shell in its own frame.* A burning shell sweeps outward in mass and takes its profile along. Two
consequences made the first runs need $`10^4`$ steps and more up the giant branch:

* At a fixed mass $`\ln P`$ and $`\ln T`$ change by the profile of the shell even when the star does not change.
  The structural change of a point is therefore the smaller of the change at fixed $`m`$ and that against the old
  model at $`m - \Delta M_c`$, with $`\Delta M_c`$ the growth of the core (`evolve::max_change`).
* Burning at the old temperature profile held fixed in mass is wrong once the shell moves by a good part of its
  thickness. The network therefore takes the hydrogen-burning rates at mass $`m`$ and time $`t`$ into the step from
  the old model at $`m - \Delta M\,t/\Delta t`$, $`\Delta M = \Delta t \int \dot X\,dm / X_{\mathrm{env}}`$, in 8 stages
  (`evolve::MovingShell`).

**[measured]** 1 M☉ at $`L = 135\,L_\odot`$: $`L`$ at a given age agrees to 0.04% between steps of
$`3\times10^4`$ and $`1.7\times10^5`$ yr; without the moving frame it was 0.8% off at the shorter steps and 25% at
twice their length.

*Two traps of the core-mass limit.* It uses the interpolated edge (`he_core_mass_interpolated`): with the
point-wise value, which jumps by a whole cell when a point crosses the threshold, the first 1 M☉ run stalled,
the step shrinking from 7×10⁶ to 10² yr **[measured]**. And it applies only while a helium core exists in both
models: when a convective core runs out of hydrogen the whole mixed core crosses $`X = 10^{-3}`$ at once.

*Phases and core masses (P.8, implemented).* New global outputs: the C/O-core mass fraction
`co_core_q` (contiguous points from the centre with $`X < 10^{-3}`$ and $`Y < 0.1`$, once $`Y_c < 10^{-3}`$: the burning
shell leaves a wide layer with about 1% of helium behind, in which a limit of $`10^{-3}`$ got stuck; the helium core
keeps its definition $`X < 10^{-3}`$), $`L_{\mathrm{He}}`$ and $`L_{\mathrm{H}}`$ in L☉. Phases, in the order tested:

| Phase | Condition |
|---|---|
| Early AGB | $`X_c, Y_c < 10^{-3}`$ and a C/O core |
| Helium flash | $`\eta_c > 3`$ and $`L_{\mathrm{He}} \ge 10\,L_\odot`$ (ignition at $`\eta_c`$ of 1 to 3, as at 3 M☉, is quiet); it lasts, through the sub-flashes, until $`\eta_c < 3`$ |
| Core helium burning | helium burning more than 10% of the nuclear energy |
| (main sequence, H-shell burning, red giant as before) | |
| Thermally pulsing AGB | on the early AGB with less than 10% of the helium core between the two shells, $`L_{\mathrm{He}}`$ above 10× its minimum since then and above $`L_{\mathrm{H}}`$; every later model (needs the run's history) |

The red-giant bump is not a phase label (it needs the history of $`L`$); it is to be read from the
track (plan P.11). New stop conditions (CLI `--until he-end | tp | c-ign`, grid specs the same, app
*Stop at*): end of core helium burning, first thermal pulse, carbon ignition at
$`T_c \ge 6\times10^8`$ K **[check source]** (`CARBON_IGNITION_TC`; with the red-giant physics also the
end of "as far as possible" runs). The safety stops at 2600 K and $`T_c > 3\times10^8`$ K now apply only
without the red-giant core physics.

*Helium flash (P.10).* Followed hydrostatically. The "Not planned" entry of the plan ("needs a
hydrodynamic term") was wrong: one-dimensional hydrostatic codes follow the flash and its sub-flashes
(Serenelli & Weiss 2005, A&A 442, 1041; Bildsten et al. 2012, ApJ 744, L6; both read 2026-12-24), since the
heating time stays far above the dynamical time. As a check every model of a run reports the neglected
acceleration, `Globals::accel_ratio` = max $`|\ddot r|\,r^2/(Gm)`$ at fixed $`m`$ from three successive
models (`evolve::acceleration_ratio`); the plan's threshold of $`10^{-3}`$ is reported by
`examples/post_ms_validation.rs`, not enforced. The flash is followed when `FlashTreatment::Follow` is set
(the post-main-sequence options). It needs the staggered energy equation and the Newton options of
[page 10](10-numerics-and-checks.md#newton-iterations-in-fast-phases-plan-p10). The fallback of the plan (a
zero-age horizontal-branch model built from the pre-flash one) was for the case that the flash cannot be
followed; it was not built. Reference values:
Bildsten et al. (2012), MESA, 1 M☉: initiating flash off-centre at $`L = 10^{3.4}\,L_\odot`$ with
$`L_{\mathrm{He}} \approx 10^{9.3}\,L_\odot`$, five sub-flashes moving inward, convective helium burning for about 10%
of the time, about 2 Myr until the core burns quietly; Serenelli & Weiss (2005): up to $`10^{10}\,L_\odot`$, central
carbon 0.043 afterwards. Our flashes: 1 M☉ $`3.1\times10^9\,L_\odot`$, six sub-flashes,
quiet after 1.7 Myr, central carbon 0.055; 1.5 M☉ $`3.0\times10^9`$, five, 1.65 Myr; 2 M☉ without overshoot
$`2.1\times10^9`$, three, 1.4 Myr. The neglected acceleration stays below $`2\times10^{-6}`$ of gravity.

*Helium burning, AGB and massive stars (P.11, P.16, P.12).* No new structure equations beyond the
boundary treatment (page 5) and the winds below; mostly runs and measurements against the reference set
(page 11).

*Evolved-star wind (plans P.12, P.16, implemented as an option).* `Wind::Evolved` (CLI
`--wind-evolved`, `--blocker-eta`; `physics/mass_loss.rs`), MESA's "Dutch" combination with an AGB
branch. The formulas were transcribed from MESA's implementation (`star/private/winds.f90`, read
2026-12-12, as for the CF88 rate of plan 9.5); the papers themselves were not read **[check source]**:

| $`T_{\mathrm{eff}}`$ | Rate [M☉ yr⁻¹; L, R, M in solar units] |
|---|---|
| ≥ 11 000 K, surface $`X \ge 0.4`$ | Vink et al. (2001), eq. 24 (hot side) or 25 (cool side) of the bi-stability jump, jump temperature from their eqs. 14–15, blended over ±100 K; $`v_\infty/v_{\mathrm{esc}} = 2.6`$, 1.3 times $`(Z/0.019)^{0.13}`$ |
| ≥ 11 000 K, surface $`X < 0.4`$ | Nugis & Lamers (2000): $`10^{-11} L^{1.29} Y^{1.7} Z^{0.5}`$ |
| ≤ 10 000 K | Reimers $`4\times10^{-13}\eta LR/M`$; on the AGB ($`X_c, Y_c < 10^{-3}`$) the larger of Reimers and Blöcker (1995), $`\eta_B\, 4.83\times10^{-9} M^{-2.1} L^{2.7}\cdot 4\times10^{-13} LR/M`$ |
| between | linear in $`T_{\mathrm{eff}}`$ |

Log of the hot-side Vink rate at its reference point ($`L = 10^5`$, $`M = 30`$, 40 kK, $`Z_\odot`$):
$`-6.697 - 1.226\log 1.3 = -6.837`$ (test `mass_loss::tests::evolved_star_rates`). $`\eta_B`$ (default 0.05) is a calibration, not a prediction.
Instead of Blöcker, Vassiliadis & Wood (1993) can be chosen on the AGB (CLI `--vw-wind`):
$`\log(-\dot M) = -11.4 + 0.0123\,P`$ with $`\log P = -2.07 + 1.94\log R - 0.9\log M`$ (days, solar units), at most
$`L/(c\,v_{\mathrm{exp}})`$ with $`v_{\mathrm{exp}} = -13.5 + 0.056\,P`$ km/s between 3 and 15 km/s. Taken from two papers that
quote it (Marigo 2001, arXiv:astro-ph/0109168; arXiv:2410.21972, which has 0.0125 for the coefficient); its
variant for M > 2.5 M☉ is not included.

---
Previous: [Boundary conditions](06-boundary-conditions.md) · [Contents](README.md) · Next: [Rotation](08-rotation.md)
