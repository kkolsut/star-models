# 12. Evolution in time

Starting from the ZAMS model, **Evolve** follows the star in time. Before every step the mesh is
refined where a burning shell or a composition step needs it, with the composition remapped so that
every species is conserved; the checkbox *remesh during evolution* (on by default) turns this off and
keeps the ZAMS mesh. The total mass
is constant unless the wind is switched on (see [Mass loss](#mass-loss); off by default). Each time step
has two parts:

1. The composition changes by nuclear burning and convective mixing.
2. The structure is solved again, including the energy released or absorbed as layers contract or
   expand.

## Composition

*Hydrogen burning* (pp chain and CNO cycle)

```math
\frac{\partial X}{\partial t} = -\frac{\varepsilon_{pp}}{Q_{pp}^{\mathrm{eff}}} - \frac{\varepsilon_{\mathrm{CNO}}}{Q_{\mathrm{CNO}}}, \qquad Q_{pp}^{\mathrm{eff}} = 6.27\times10^{18}\,\left(1 - 0.021\,F_{\mathrm{II}}\right), \qquad Q_{\mathrm{CNO}} = 5.99\times10^{18}\ \mathrm{erg\,g^{-1}}
```

Each channel uses its own energy per gram of hydrogen burnt: 26.20 MeV per helium nucleus for the pp I
chain and 25.03 MeV for the CNO cycle, after neutrino losses. The pp II branch deposits 2.1% less than
pp I, so $`Q_{pp}^{\mathrm{eff}}`$ falls with the pp II share $`F_{\mathrm{II}}`$ (see
[Microphysics](07-microphysics.md)).

*Helium burning*: triple-α makes carbon, ¹²C(α,γ) turns it into oxygen; both are tracked apart from
the initial metals Z

```math
\frac{\partial Y}{\partial t} = -\frac{\partial X}{\partial t} - \frac{\varepsilon_{3\alpha}}{Q_{\mathrm{He}}} - \frac{1}{3}\,\frac{\varepsilon_{\mathrm{C}\alpha}}{Q_{\mathrm{C}\alpha}}, \qquad \frac{\partial X_{\mathrm{C}}}{\partial t} = \frac{\varepsilon_{3\alpha}}{Q_{\mathrm{He}}} - \frac{\varepsilon_{\mathrm{C}\alpha}}{Q_{\mathrm{C}\alpha}}, \qquad \frac{\partial X_{\mathrm{O}}}{\partial t} = \frac{4}{3}\,\frac{\varepsilon_{\mathrm{C}\alpha}}{Q_{\mathrm{C}\alpha}}, \qquad Q_{\mathrm{He}} = 5.85\times10^{17}, \quad Q_{\mathrm{C}\alpha} = 5.76\times10^{17}\ \mathrm{erg\,g^{-1}}
```

*Instant mixing*

```math
X \;\leftarrow\; \bar X_{\mathrm{zone}} = \frac{\int_{\mathrm{zone}} X\, dm}{\int_{\mathrm{zone}} dm} \qquad \text{(same for } Y, Z, X_{\mathrm{C}}, X_{\mathrm{O}}\text{) in every convective zone}
```

After mixing, every mixed zone burns as one unit, at its mass-averaged rate:

```math
X_{\mathrm{zone}}^{\mathrm{new}} = \max\!\left(0,\; \bar X_{\mathrm{zone}} + \langle \dot X \rangle_{\mathrm{zone}}\,\Delta t\right), \qquad \langle \dot X \rangle_{\mathrm{zone}} = \frac{\int_{\mathrm{zone}} \dot X\, dm}{\int_{\mathrm{zone}} dm}
```

and the same for helium.

* Burning uses the energy-generation rates of the previous model. This is an explicit step, kept small
  by the time-step limits below. No zone burns more than it contains.
* The CNO catalyst abundance $`X_{\mathrm{CNO}} = f_{\mathrm{CNO}}\,Z`$ keeps its initial value.
* Mixing uses the Schwarzschild convective zones of the previous model. A convective core that shrinks
  during the main sequence therefore leaves a hydrogen gradient behind. (With the options below mixing
  is a diffusion step instead.)

*Step overshoot* (input $`\alpha_{\mathrm{ov}}`$, default 0 = off). Before mixing, a convective core that
starts at the centre is extended from its Schwarzschild boundary $`r_{\mathrm{cc}}`$ to

```math
r_{\mathrm{ov}} = r_{\mathrm{cc}} + \alpha_{\mathrm{ov}}\,\min\!\left(H_P(r_{\mathrm{cc}}),\ r_{\mathrm{cc}}\right)
```

and every mesh point with $`r \le r_{\mathrm{ov}}`$ is mixed with the core.

* $`H_P(r_{\mathrm{cc}})`$ is interpolated between the mesh points around the boundary;
  $`\min(H_P, r_{\mathrm{cc}})`$ keeps the extension finite for small cores.
* Mixing only: the temperature gradient in the extension stays radiative.
* The mixed core feeds more hydrogen into the burning region. With $`\alpha_{\mathrm{ov}} = 0.2`$ the
  main sequence lasts 338 Myr instead of 269 Myr for 3 M☉ (+26%) and 88.6 Myr instead of 72.0 Myr
  for 5 M☉ (+23%). A 1.1 M☉ star, which has no convective core, is unaffected.
* $`\alpha_{\mathrm{ov}} \approx 0.2`$ is a typical calibration for intermediate-mass stars; it depends
  on mass and is not universal.

## Mixing by diffusion (options)

Instant mixing is the default. Any of the options below (app: Mixing (evolution); CLI
`--diffusion`, `--f-ov`, `--ledoux`, `--rotational-mixing`, `--settling`) replaces it by an implicit
diffusion step for every species, with zero flux at the centre and the surface:

```math
\frac{\partial X_i}{\partial t} = \frac{\partial}{\partial m}\!\left[(4\pi r^2 \rho)^2 D\, \frac{\partial X_i}{\partial m}\right] - \frac{\partial}{\partial m}\left(4\pi r^2\rho\, X_i\, w_i\right)
```

The step conserves the mass of every species to rounding. A convective zone still burns as one unit
after the step. The coefficients come from the previous model:

*Convection and exponential overshoot* (Langer et al. 1985; Herwig 2000, with the reference point of
MESA)

```math
D_{\mathrm{conv}} = \tfrac{1}{3}\, v_{\mathrm{conv}}\, \ell, \qquad D_{\mathrm{ov}} = D_0 \exp\!\left(-\frac{2\,|r - r_0|}{f\, H_{P,0}}\right), \quad |r_0 - r_b| = f_0\, H_P(r_b)
```

$`D_{\mathrm{conv}} \sim 10^{14}`$ cm² s⁻¹ mixes a convective core in days, so the plain diffusion step
gives the same main sequence as instant mixing (3 M☉: 268.8 Myr both). The exponential overshoot acts
at every convective boundary; $`f = 0.01, 0.02`$ lengthens the 3 M☉ main sequence to 308 and 349 Myr
(+15%, +30%), with a smooth edge of the mixed region instead of the step's sharp one. $`f_0`$ (default
0.005) has no sourced value; keep it small compared with $`f`$.

*Ledoux criterion and semiconvection* (Langer et al. 1983)

```math
\nabla_{\mathrm{L}} = \nabla_{\mathrm{ad}} + \frac{B}{\delta}, \qquad D_{\mathrm{sc}} = \frac{\alpha_{\mathrm{sc}}\, K}{6\, c_P\, \rho}\, \frac{\nabla_{\mathrm{rad}} - \nabla_{\mathrm{ad}}}{\nabla_{\mathrm{L}} - \nabla_{\mathrm{rad}}}, \quad K = \frac{4 a c T^3}{3 \kappa \rho}
```

With the Ledoux option only layers with $`\nabla_{\mathrm{rad}} > \nabla_{\mathrm{L}}`$ are mixed as convective;
layers that are unstable by Schwarzschild but stabilised by the composition gradient are
semiconvective and mixed slowly. Mixing only: the temperature gradient of the structure is unchanged.

*Rotational mixing* (Heger, Langer & Woosley 2000; needs Rotation Ω/Ω_crit > 0): Eddington–Sweet
circulation, secular and dynamical shear as diffusion. The composition gets the fraction $`f_c`$
(default 0.01) of their coefficients, the angular momentum all of it; composition gradients count
with the weight $`f_\mu`$ (default 0):

```math
D = D_{\mathrm{conv}} + D_{\mathrm{ov}} + D_{\mathrm{sc}} + f_c\left(D_{\mathrm{DSI}} + D_{\mathrm{SSI}} + D_{\mathrm{ES}}\right), \qquad \nu = D_{\mathrm{conv}} + D_{\mathrm{ov}} + D_{\mathrm{sc}} + D_{\mathrm{DSI}} + D_{\mathrm{SSI}} + D_{\mathrm{ES}}
```

```math
v_e = \frac{\nabla_{\mathrm{ad}}}{\delta\,(\nabla_{\mathrm{ad}} - \nabla)}\, \frac{\Omega^2 r^3 L}{(G m)^2} \left[\frac{2\,(\varepsilon_{\mathrm{nuc}} - \varepsilon_\nu)\, r^2}{L} - \frac{2 r^2}{m} - \frac{3}{4\pi\rho r}\right], \qquad v_{\mathrm{ES}} = \max\left(|v_e| - |v_\mu|,\, 0\right)
```

Main-sequence lifetime of 5 M☉ at $`\omega = 0.5`$ (72.0 Myr without rotation): 72.9 Myr (+1.3%)
with $`f_c = 1/30`$, $`f_\mu = 0.05`$, which shuts the mixing off at the composition gradient left above
the core, and 91.2 Myr (+27%) with the default $`f_c = 0.01`$, $`f_\mu = 0`$ (the published range for fast
rotators is 20–30%). Both sets are calibrations of Heger et al. (2000), not predictions.

*Angular momentum.* Radiative shells keep their $`j`$; with instant mixing every mixed zone is made to
rotate as a solid body, with the diffusion step $`\Omega`$ diffuses with the viscosity $`\nu`$ (which makes
convective zones solid); a wind carries off the $`j`$ of the removed layers; no magnetic braking. The
total angular momentum is conserved to $`10^{-14}`$ without a wind.

```math
\Omega_{\mathrm{zone}} = \frac{\int_{\mathrm{zone}} j\,dm}{\int_{\mathrm{zone}} \tfrac{2}{3}\, r^2\, dm}, \qquad \frac{\partial \Omega}{\partial t} = \frac{1}{i}\frac{\partial}{\partial m}\!\left[(4\pi r^2\rho)^2\, i\,\nu\, \frac{\partial \Omega}{\partial m}\right],\ i = \tfrac{2}{3} r^2
```

*Gravitational settling* (Thoul, Bahcall & Loeb 1994): the velocities $`w_i`$ of helium and the metals
relative to hydrogen come from Burgers' equations for electrons, H, He and O, solved at every mesh
face (they reproduce the published solar fits to 1–6%). Helium and metals sink; hydrogen rises. The
option is meant for stars with convective envelopes: without radiative levitation it empties the
surface of a radiative envelope. With the full stage-4 physics the Sun's surface helium falls by 0.032 and its surface metals by 10%
in 4.57 Gyr, as in standard solar models (about 0.03 and 10%).

## Structure with gravitational energy

The energy equation gains the gravitational term:

```math
\frac{dL}{dm} = \varepsilon_{\mathrm{nuc}} + \varepsilon_{\mathrm{grav}} - \varepsilon_\nu
```

```math
\varepsilon_{\mathrm{grav}} = -T\frac{ds}{dt} = -c_P T\left(\frac{d\ln T}{dt} - \nabla_{\mathrm{ad}}\frac{d\ln P}{dt}\right) \approx -\frac{c_P T}{\Delta t}\left(\Delta\ln T - \nabla_{\mathrm{ad}}\,\Delta\ln P\right)
```

$`\varepsilon_{\mathrm{grav}}`$ is evaluated implicitly, against the previous model at the same mass.
The Henyey solver therefore handles both:

* contraction ($`\varepsilon_{\mathrm{grav}} > 0`$: the layer heats up and releases gravitational
  energy);
* expansion ($`\varepsilon_{\mathrm{grav}} < 0`$).

Both happen on the thermal timescale after the main sequence. The previous model is the starting guess
for Newton, and the luminosity unknown is re-scaled to the current luminosity every step.

*Energy form (option, plan P.5).* The form above holds the composition fixed and so drops the heat
released by the change of composition itself (a few $`10^{-4}`$ of the radiated energy on the main
sequence, more at moving composition steps). With **Post-main-sequence options** (CLI `--post-ms` or
`--eps-grav-energy`) the code uses instead

```math
\varepsilon_{\mathrm{grav}} = -\frac{u - u_{\mathrm{old}}}{\Delta t} - P\,\frac{1/\rho - 1/\rho_{\mathrm{old}}}{\Delta t}
```

with $`u`$, $`\rho`$ from the EOS at the new composition and $`u_{\mathrm{old}}`$, $`\rho_{\mathrm{old}}`$ from
the previous model at its own composition. The total-energy check then closes to the time
discretisation (1.8×10⁻⁶ instead of 4.4×10⁻⁴ for the Sun to 2 Gyr).

## Time steps

```math
|\Delta X| \le \min\!\left(0.01,\ \max(0.3\,X,\ 10^{-5})\right)\ \ (\text{same for } Y \text{ where } \varepsilon_{3\alpha} > 0), \qquad \Delta t_{\mathrm{next}} = \Delta t \cdot \min\!\left(2,\ \max\!\left(\tfrac{1}{2},\ \frac{0.02}{\max|\Delta \ln r, \Delta\ln P, \Delta\ln T, \Delta\ln L|}\right)\right)
```

* **Burning limit:** no shell may lose more than 0.01 of $`X`$, or more than 30% of its hydrogen, in
  one step; the same holds for helium wherever triple-α burns. A mixed zone counts as a single shell.
  The 30% rule has a floor of $`10^{-5}`$, and shells with $`X`$ (or $`Y`$) $`\le 10^{-8}`$ are
  skipped, so the step does not shrink without bound as the fuel runs out.
* **Structural limit:** the step grows or shrinks so that $`\ln r`$, $`\ln P`$, $`\ln T`$ and
  $`\ln L`$ change by about 0.02 per step. A step that changes them by more than 0.08 is rejected and
  repeated with half the time step.
* **Newton failure** (no convergence within 40 iterations): the step is divided by 3 and retried, up
  to 12 times. The smallest step is 1 year.
* **First step:** 10% of the burning limit, at most $`10^6`$ years.
* **Wind limit** (with mass loss): $`|\Delta M|/M \le 10^{-3}`$ per step.

## Mass loss

Off by default (**mass loss (wind)** in the Evolution section, `--wind` in the CLI). When on, the
star loses mass at the rate

```math
\log\left(-\dot M\right) = -8.158 + 1.769\,\log\frac{L}{L_\odot} - 1.676\,\log T_{\mathrm{eff}} + 0.69\,\log\frac{Z}{0.019} \qquad (T_{\mathrm{eff}} \ge 8000\ \mathrm{K};\ M_\odot\,\mathrm{yr}^{-1})
```

```math
-\dot M = 4\times10^{-13}\,\eta\,\frac{L\,R}{M} \qquad (T_{\mathrm{eff}} < 8000\ \mathrm{K};\ L, R, M \text{ in solar units};\ M_\odot\,\mathrm{yr}^{-1})
```

* **Hot stars:** the linear form of the de Jager, Nieuwenhuijzen & van der Hucht (1988) fit (§4,
  remark 3), times the metallicity factor of Vink, de Koter & Lamers (2001, eqs. 21–22). Multiplying
  the two is a choice made here, not a prescription of either paper. $`Z`$ is the surface value.
* **Cool stars:** Reimers (1975), with $`\eta = 0.477`$ by default (McDonald & Zijlstra 2015,
  calibrated on low-mass red giants in globular clusters; for other stars an extrapolation).
* The two meet as a step at 8000 K. **efficiency** (default 1) multiplies both rates.

Each step the mass changes explicitly, with the rate of the previous model. The mesh stays fixed in
$`q = m/M`$, so a mesh point no longer follows the same gas: before the structure is solved, the
composition and the previous model's $`\ln P`$, $`\ln T`$ are interpolated to the new mesh at fixed
mass $`m`$. $`\varepsilon_{\mathrm{grav}}`$ then compares the same gas. (Comparing at fixed $`q`$ would
miss a term proportional to $`\dot M`$ that does not shrink with the time step.)

```math
M \leftarrow M + \dot M\,\Delta t, \qquad m_k = q_k\,M, \qquad f^{\mathrm{prev}}_k = f^{\mathrm{old}}\!\left(q_k\,\frac{M + \dot M\,\Delta t}{M}\right), \qquad \frac{|\Delta M|}{M} \le 10^{-3}
```

Measured with the default composition ($`Z = 0.02`$) and 800 points, to the end of the main sequence:

| Mass | Ṁ on the ZAMS [M☉/yr] | Final mass | Lost |
|---|---:|---:|---:|
| 5 M☉ | $`3.9\times10^{-11}`$ | 4.995 M☉ | 0.10% |
| 20 M☉ | $`2.8\times10^{-8}`$ | 19.52 M☉ | 2.4% |
| 60 M☉ | $`1.3\times10^{-6}`$ | 51.39 M☉ | 14.3% |

The 60 M☉ main sequence ends at almost the same age (3.54 against 3.52 Myr) but at 16% lower
luminosity. Below about 15 M☉ the wind is negligible on the main sequence. The gas uncovered by the wind
decompresses; in the 60 M☉ run this absorbs about $`10^{-4}`$ of the luminosity in the outer 1% of the
mass. Halving every step limit changes the final 60 M☉ mass by $`5\times10^{-5}`$ of itself.

## Pre-main-sequence contraction

Optional (CLI `--pre-ms`, app checkbox **start on the pre-main sequence**). The run starts from a
large, fully convective star instead of the ZAMS: an $`n = 1.5`$ polytrope

```math
\rho_c = 5.991\,\bar\rho, \qquad P_c = 0.770\,\frac{G M^{2}}{R^{4}}
```

with the radius at which its central temperature is $`10^6`$ K, solved as a converged structure model
whose only energy source is homologous contraction at a rate $`1/\tau`$,
$`\varepsilon_{\mathrm{grav}} = c_P T (4\nabla_{\mathrm{ad}} - 1)/\tau`$ ($`\tau`$ is adjusted until the radius
is right). From there the run is an ordinary run with $`\varepsilon_{\mathrm{grav}}`$ against the previous
model; the first time step is $`10^{-3}`$ of the Kelvin–Helmholtz time $`t_{\mathrm{KH}} = GM^2/(RL)`$. Nuclear
burning is computed all along and takes over as $`T_c`$ rises; the model where it first supplies 99% of the
luminosity is labelled ZAMS, and the age counts from the start of the contraction. Deuterium burning and
the approach of ³He and ¹²C to equilibrium are not modelled. With the analytic opacity the Hayashi track
is far too cool (see below); the track is qualitative.

Measured for 1 M☉ (default composition, analytic physics, 800 points): the starting model has
$`R = 7.5\,R_\odot`$ and $`L = 0.56\,L_\odot`$; the star descends the Hayashi line at about 1850 K (far too cool:
the analytic opacity) and reaches the ZAMS after 569 steps at 86 Myr, with $`L`$ 1.0%, $`R`$ 0.09% and
$`T_{\mathrm{eff}}`$ 0.2% above the static ZAMS model of the same mass. While contraction is the only source the
total-energy residual is $`2.3\times10^{-3}`$ and halves with the time step; the virial ratio stays within
$`10^{-5}`$ of 1.

## After the main sequence

Two switches prepare a run for the later phases: the physics **Post-main sequence** (*Physics*; CLI
`--post-ms-physics`: Fermi–Dirac equation of state with ionisation and Coulomb corrections, opacity tables
with conduction, Krishna Swamy atmosphere, thermal neutrinos) and the **Post-main-sequence options**
(*Evolution*; CLI `--post-ms`), which the physics preset also switches on. The options change how a run is
computed:

* *Reaction network.* ³He, ¹²C, ¹⁴N, ¹⁶O, ²⁰Ne and ²²Ne are followed one by one: the pp chain with ³He out of
  equilibrium, ¹²C → ¹⁴N and ¹⁶O → ¹⁴N by proton captures, triple-α, ¹²C(α,γ), ¹⁴N → ²²Ne and ¹⁶O(α,γ)²⁰Ne. The
  surface C/N ratio then falls at the first dredge-up. Without the network all C, N and O count as ¹⁴N.
* *Moving shell.* The hydrogen-burning shell moves outward through the mass of the star. Its burning is
  computed in its own frame, so a step can be longer than the time the shell needs to cross its own thickness.
* *Growing cores.* A helium-burning core takes in the layer above it if that layer would be convective once
  mixed (predictive mixing, Paxton et al. 2018), but never more helium than it burns. This choice
  excludes core breathing pulses.
* *Energy.* $`\varepsilon_{\mathrm{grav}} = -du/dt - P\,d(1/\rho)/dt`$, which includes the change of composition, and
  luminosities defined at the faces of the mass cells, which short steps need.
* *Mesh and steps.* Up to 3000 points, with both burning shells resolved separately; steps limited by the change of
  $`L_{\mathrm{He}}`$, of the core mass and of the central degeneracy, down to $`10^{-6}`$ yr.
* *Helium flash.* Followed through its peak ($`L_{\mathrm{He}}`$ of 2–3 × 10⁹ L☉ for 1–2 M☉) and the sub-flashes. The star stays in
  hydrostatic equilibrium: the neglected acceleration is below $`10^{-6}`$ of gravity.

How well the results agree with published tracks is listed in
[Accuracy & limitations](15-limitations.md#evolution).

## Evolutionary phases

| Phase | Condition |
|---|---|
| Pre-main sequence | a run started on the pre-main sequence, until $`(L_{\mathrm{nuc}} - L_\nu)/L`$ first reaches 0.99 |
| Zero-age main sequence | age 0, homogeneous composition; or the first model with $`(L_{\mathrm{nuc}} - L_\nu)/L \ge 0.99`$ of a pre-main-sequence run |
| Main sequence | core hydrogen burning, $`X_c \ge 10^{-3}`$ |
| H-shell burning (subgiant / Hertzsprung gap) | central hydrogen exhausted ($`X_c < 10^{-3}`$); hydrogen burns in a shell around the helium core |
| Red giant | shell burning, radius above 5 × the ZAMS radius and $`T_{\mathrm{eff}} < 5000`$ K |
| Core helium burning | helium burning supplies more than 10% of the nuclear energy |
| Helium flash | helium ignited in a degenerate core: $`\eta_c > 3`$ and $`L_{\mathrm{He}} \ge 10\,L_\odot`$ (followed only with the post-main-sequence options) |
| Early AGB | central hydrogen and helium exhausted ($`X_c, Y_c < 10^{-3}`$), a carbon–oxygen core, helium burning in a shell |
| Thermally pulsing AGB | from the first helium-shell flash on the early AGB, once less than 10% of the helium core lies between the two shells ($`L_{\mathrm{He}}`$ above 10× its minimum since then and above the hydrogen-burning luminosity) |

The C/O-core mass ($`X < 10^{-3}`$, $`Y < 0.1`$ from the centre), $`L_{\mathrm{H}}`$ and $`L_{\mathrm{He}}`$ are reported
for every model.

## Stop conditions

| Choice | The run stops when |
|---|---|
| ZAMS | (pre-main-sequence runs) the model is labelled zero-age main sequence |
| End of main sequence | central hydrogen is below $`10^{-3}`$ |
| Age | the chosen age is reached; the last step is shortened to land on it |
| As far as possible | the solver cannot continue even with tiny steps; with the analytic physics also when $`T_{\mathrm{eff}}`$ drops below 2600 K (outside the range of the analytic opacities) or $`T_c`$ exceeds $`3 \times 10^8`$ K; with the red-giant physics at helium ignition in a degenerate core (unless the post-main-sequence options follow the flash) or at carbon ignition. Results after the main sequence are qualitative with the analytic physics (see [Accuracy & limitations](15-limitations.md#evolution)) |
| End of core helium burning | central helium below $`10^{-3}`$ with a carbon–oxygen core (CLI `--until he-end`) |
| First thermal pulse | (with the post-main-sequence options; CLI `--until tp`) the first helium-shell flash on the AGB |
| Carbon ignition | (with the post-main-sequence options; CLI `--until c-ign`) $`T_c \ge 6\times10^8`$ K; carbon burning is not modelled |
| Safety limits (always) | 3000 steps (20000 with the post-main-sequence options), or an age of 30 Gyr |

## Checks

**Total-energy check.** Over a run, the energy radiated must equal the nuclear energy released minus
the change of the star's thermal and gravitational energy. $`u`$ is the thermal energy per gram; rest
mass and nuclear binding energy enter only through $`\varepsilon_{\mathrm{nuc}}`$.

```math
\mathcal{R} = \frac{\int L\,dt - \int\!\!\int(\varepsilon_{\mathrm{nuc}} - \varepsilon_\nu)\,dm\,dt + \Delta(E_{\mathrm{int}} + E_{\mathrm{grav}})}{\int L\,dt}, \qquad E_{\mathrm{int}} = \int u\,dm, \qquad E_{\mathrm{grav}} = -\int \frac{G m}{r}\,dm
```

The residual has two parts, reported separately:

* The $`\varepsilon_{\mathrm{grav}}`$ of the solver leaves out the heat from the change of composition
  at fixed $`P`$ and $`T`$. The run adds that term up (the change of the enthalpy $`u + P/\rho`$); it
  does not shrink with the time step.
* The rest is numerical and shrinks with the time step.

For the Sun evolved to 4.57 Gyr the residual is $`-4.5\times10^{-4}`$: $`-4.45\times10^{-4}`$ is the
composition term and $`-9\times10^{-7}`$ numerical (halved by halving the time steps). For 5 M☉ to the
end of the main sequence they are $`-1.09\times10^{-3}`$ and $`2\times10^{-6}`$. Automated tests
require below 1% and check both parts on halving the steps.

With a wind, the gas removed carries off its thermal and gravitational energy, $`E_{\mathrm{wind}}`$
(negative: the star loses bound gas). It is reported as a third part:

```math
E_{\mathrm{wind}} = \sum_{\mathrm{steps}} \int_{M_{\mathrm{new}}}^{M_{\mathrm{old}}} \left(u - \frac{G m}{r}\right) dm, \qquad \mathcal{R} = \frac{\int L\,dt - \int\!\!\int(\varepsilon_{\mathrm{nuc}} - \varepsilon_\nu)\,dm\,dt + \Delta(E_{\mathrm{int}} + E_{\mathrm{grav}}) + E_{\mathrm{wind}}}{\int L\,dt}
```

For 60 M☉ to the end of the main sequence $`E_{\mathrm{wind}}/\int L\,dt = -5.0\times10^{-4}`$, and the
residual is $`-3.16\times10^{-3}`$, nearly all of it the composition term, as without a wind
($`-3.24\times10^{-3}`$); the numerical part is $`-2.3\times10^{-5}`$.

**Fuel accounting.** The hydrogen burnt, each step with the effective energy per gram of the model it
burnt in, against the energy radiated:

```math
\sum_{\mathrm{steps}} Q_{\mathrm{H}}^{\mathrm{eff}}\,\Delta\!\left[\int X\, dm\right] \approx \int_0^t L\, dt', \qquad Q_{\mathrm{H}}^{\mathrm{eff}} = \frac{\int (\varepsilon_{pp} + \varepsilon_{\mathrm{CNO}})\,dm}{\int \left(\varepsilon_{pp}/Q_{pp}^{\mathrm{eff}} + \varepsilon_{\mathrm{CNO}}/Q_{\mathrm{CNO}}\right) dm}
```

With a wind, the hydrogen carried off, $`X_s|\Delta M|`$ with the surface value $`X_s`$, is not
counted as burnt:

```math
\Delta X_{\mathrm{burnt}} = -\Delta\!\left[\int X\,dm\right] - X_s\,|\Delta M|
```

It is close to 1 only on the main sequence, where hydrogen burning supplies nearly all the
luminosity. 60 M☉ with a wind gives 1.0012 (1.0003 without). For the Sun evolved to 4.57 Gyr it is 0.990 (0.995 with halved time steps: the difference
is the first-order error of the explicit burning step); for 3 M☉ to the end of the main sequence
0.996. Along every run:

* the virial check stays at 1 to about $`10^{-4}`$;
* the energy check, which includes $`\varepsilon_{\mathrm{grav}}`$, stays at 1.

The app shows the total-energy residual and the fuel accounting under the checks of an evolved model;
the CLI prints them, and the track and history CSV files have them as columns.

### Time-step convergence

The same tracks were run with the step targets halved repeatedly: structural change 2%, 1%, 0.5% and
0.25%, with the hydrogen limit $`\Delta X`$ halved alongside. The results converge at **first order**,
as expected from burning explicitly with the previous model's rates: each halving roughly halves the
difference.

| Quantity | 2% (default) | 1% | 0.5% | 0.25% |
|---|---:|---:|---:|---:|
| 1 M☉ at 4.57 Gyr: $`L`$ [L☉] | 0.51296 | 0.51326 | 0.51341 | 0.51349 |
| 1 M☉ at 4.57 Gyr: $`X_c`$ | 0.50958 | 0.50931 | 0.50917 | 0.50910 |
| 3 M☉ main-sequence lifetime [Myr] | 268.56 | 267.70 | 267.32 | 267.09 |
| 3 M☉ convective core at $`X_c = 0.3`$ [$`m/M`$] | 0.11221 | 0.11210 | 0.11215 | 0.11221 |
| Steps (3 M☉ to the end of the main sequence) | 137 | 276 | 556 | 1114 |

At the default settings the errors are small compared with the physics uncertainties:

* 1 M☉ at 4.57 Gyr: $`L`$, $`R`$ and $`T_c`$ within about 0.1%;
* 3 M☉: main-sequence lifetime within about 0.6% of the extrapolated value (about 266.9 Myr);
* values exactly at the end of the main sequence scatter by up to about 1%, because the last step lands
  anywhere below $`X_c = 10^{-3}`$.

A step is rejected when it changes the structure by more than $`4\times`$ the target. In these runs the
step-size control keeps every step well below that, so a stricter threshold ($`1.5\times`$) changes
nothing. Reproduce the table with:

```sh
cargo run --release -p stellar-core --example timestep_study
```

## In the app

* **Evolution section** (left panel): choose the stop condition and press **Evolve**. Tick **mass
  loss (wind)** for a run with a wind, with its **efficiency** and **Reimers η**.
  * **Stop** interrupts a run.
  * **Continue** resumes it from its latest model, for example with a later stop condition.
  * **Reset to ZAMS** discards the run.
  * **Sun's age** evolves to 4.57 Gyr.
* **Timeline** (above the views): drag to choose an age, step with **<** and **>**, **Play** through
  the run, or tick **follow latest** to watch it as it is computed. Every tab shows the selected
  model.
* **HR track and timeline models:** every step is added to the HR track. Full models are kept for the
  timeline only when one of these changes, which keeps memory bounded on runs of thousands of steps:
  * $`T_{\mathrm{eff}}`$ by more than 0.006 dex;
  * $`L`$ or $`R`$ by more than 0.015 dex;
  * $`X_c`$ by more than 0.02;
  * the phase or the pulsation state.
* **Exports:** **Pin current model** pins the selected age. **Track CSV** exports the global
  properties of every timeline model. The Time evolution tab exports every step (history CSV). Both
  have the current mass and $`\dot M`$ as columns (`M_msun`, `Mdot_msun_yr`).
* **Time evolution tab:** twelve linked time-series panels covering the whole run; a run with a wind
  adds two (mass, mass-loss rate), and the timeline shows $`M`$ and $`\dot M`$.
  * The x axis is age, or model number, which spreads out the fast phases after the main sequence.
  * Vertical lines mark phase changes, and a vertical marker shows the selected age.
  * Shaded intervals in the period panel mark the instability strip.
  * A click on any panel selects that age.
  * **fit all on screen** shrinks the panels to show all of them at once.
* Changing any input parameter discards the run, because the ZAMS star itself changes.
* **Scale:**
  * With **fixed for run**, the y axes, the $`\log P`$ axis and the colour scales span every model
    computed in the run, and are updated as models arrive.
    * Fractions use 0–1.
    * The energy-generation range starts 8 dex below each model's peak.
    * The HR diagram shows the whole diagram.
  * With **adapt to model**, each view fits the model on screen, and the HR diagram is zoomed on the
    track.
  * Switching the mode resets any manual zoom.

> Typical runs: the Sun to 4.57 Gyr takes 27 steps (0.3 s). A 5 M☉ star from the ZAMS across the
> Hertzsprung gap to 2600 K takes about 1650 steps (15 s), computed in the background while the
> timeline fills.

---
← Previous: [Initial model & continuation](11-initial-model.md) · [Contents](README.md) · Next: [Pulsations & oscillations](13-pulsations.md) →
