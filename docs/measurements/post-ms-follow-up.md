# Post-main-sequence discrepancies — follow-up

The [original questions](post-ms-open-discrepancies.md) give the baseline, including runs
from [validation](post-ms-validation.md). Values below use solar masses and luminosities,
years unless stated, and decimal logarithms. Tables from MIST are measurements of the
[non-rotating v1.2 EEP files](https://mist.science/model_grids.html)
([Choi et al. 2016](https://doi.org/10.3847/0004-637X/823/2/102)). The rankings and
proposed experiments are inferences. A difference between two codes alone gives no
uncertainty interval. No parameters have been fitted to these differences.

## 1. Blue loops

**Direct comparison.** At [Fe/H] = −0.25 the file header gives Z = 0.00803343
and Y = 0.2610, hence X ≈ 0.7310. The baseline uses X = 0.7400 and Y = 0.2520.
Use MIST phase 3 with central helium below 0.9 for the peak.

| Mass | MIST core at ignition | MIST peak log Teff | Yc at peak | Baseline peak | Baseline − MIST |
|---|---|---|---|---|---|
| 6 | 0.8932 | 3.8743 | 0.122 | 3.655 | −0.219 |
| 7 | 1.0772 | 3.9081 | 0.095 | 3.641 | −0.267 |
| 8 | 1.2910 | 3.9415 | 0.120 | 3.630 | −0.312 |

All three MIST peaks are **cooler** than at Z = 0.0143. Extrapolating the solar-Z
trend overstates the expected temperature. The discrepancy survives the direct test.

**Controlled runs.** At 6 M☉, 400 base points and ov = 0.2, exponential mixing
below the envelope **restores the loop**. It recovers 0.161 of the missing
0.220 dex. Switching to diffusion on its own changes the peak by only
0.0005 dex. All three low-Z runs have the same 0.9104 core at ignition.

| Z | Mixing | Deepest envelope base | M_flat | Shell mass | H deficit | Peak log Teff | Yc at peak |
|---|---|---|---|---|---|---|---|
| 0.008 | instant | 1.6370 | 1.6371 | 1.2939 | 0.1116 | 3.6547 | 0.191 |
| 0.008 | diffusion only | 1.6370 | 1.6371 | 1.2944 | 0.1114 | 3.6552 | 0.193 |
| 0.008 | fenv = 0.0174 | 1.6153 | 1.6042 | 1.2912 | 0.1015 | 3.8162 | 0.089 |
| 0.0142857 | instant | 1.4738 | 1.4740 | 1.2822 | 0.0674 | 3.8673 | 0.231 |

M_flat, shell and deficit are sampled nearest Yc = 0.8. M_flat is the first
point outward of the shell with X ≥ X_surface − 0.001. The formal base is the
minimum reached during first dredge-up. The low-Z star without envelope
overshoot still has a 0.101 gap from the shell to that base just before
exhaustion. The fenv run enters the Cepheid strip at Yc = 0.287 and reaches
its temperature maximum with a **positive** 0.076 gap. The solar-Z control
peaks within 0.001 of crossing. A strict crossing rule would miss a loop.
Changing the H profile matters before the shell reaches the original jump.

**Additional checks with fenv = 0.0174.** Every track below enters the
instability strip. The last column compares with the direct low-Z MIST peaks.

| Mass | Base points | X | Z | Peak log Teff | Yc at peak | Δ vs MIST |
|---|---|---|---|---|---|---|
| 6 | 800 | 0.74 | 0.008 | 3.8170 | 0.135 | −0.057 |
| 6 | 400 | 0.73096657 | 0.00803343 | 3.8239 | 0.125 | −0.050 |
| 7 | 400 | 0.74 | 0.008 | 3.8276 | 0.138 | −0.080 |
| 8 | 400 | 0.74 | 0.008 | 3.8265 | 0.133 | −0.115 |

The 6 M☉ peak temperature changes by <0.001 dex when doubling the base mesh,
but its timing shifts by ΔYc ≈ 0.046. Matching the rounded MIST Y and file Z
recovers another 0.008 dex. These runs support including envelope mixing in
comparisons to MIST. They leave the mass dependence of the remaining shortfall
open. There is no basis here for increasing fenv or changing the global default.

**Interpretation and further tests**

1. Compare the hydrogen profile first. [Walmswell, Tout & Eldridge 2015](https://doi.org/10.1093/mnras/stu2666)
   found that excess helium outside the shell favours red models. A shallower first
   dredge-up can leave more such material and delay the shell encounter. Compare
   the peak of ε_pp + ε_CNO with the *relic* X jump after envelope retreat at
   equal Yc. Track the jump mass, its ΔX, width, and ∫(X_surface − X) dm above
   that peak. A smaller gap and deficit favour earlier clearing. A positive gap
   at exhaustion is consistent with delayed clearing. If the shell
   passes the jump early and the star stays red, examine envelope structure.
2. The diffusion-only control isolates the change of solver. Deeper mixing
   moves the nearly uniform envelope inward by 0.033 here. The remaining
   difference at 400 points is 0.058 dex.
3. A larger H-burning core can leave a wider gradient and a more massive He core.
   The 6 M☉ ignition offset is only +0.017. The loop can still switch branches if
   shell crossing is marginal. Shorter core burning also gives the shell less time.
   Separate these effects by restarting one ignition model with and without
   predictive mixing, then with the independent rate change. Changing ov from
   the ZAMS changes both burning stages. Check L_H, L_He and shell travel at
   fixed Yc before attributing the result to either. No unique additive temperature
   shift can be inferred for a switch between branches.

## 2. Ignition around two solar masses

The two grids used for the Z interpolation each have a sharp drop **above** 2.
Here ignition is the first L_He ≥ 10 after central H exhaustion. Phase 3 supplies
the minimum luminosity and duration. The pairs below are adjacent tabulated
masses across the steep drop, plus the 2.00 comparison.

| Z | Mass | Core at ignition | log L at ignition | Minimum log L | He duration (Myr) |
|---|---|---|---|---|---|
| 0.0142857 | 2.00 | 0.3826 | 2.771 | 1.582 | 197.8 |
| 0.0142857 | 2.02 | 0.3275 | 2.117 | 1.497 | 304.5 |
| 0.0254039 | 2.00 | 0.3978 | 2.941 | 1.581 | 184.5 |
| 0.0254039 | 2.06 | 0.3675 | 2.662 | 1.529 | 230.9 |
| 0.0254039 | 2.08 | 0.3241 | 2.071 | 1.489 | 313.0 |
| 0.0200000 baseline | 2.00 | 0.3235 | 1.984 | 1.489 | 299.6 |

**Local scan.** At Z = 0.02 and ov = 0.2 the sharp fall in ignition core mass
lies between 1.96 and 1.98 M☉. Its displacement relative to the two MIST brackets
is about 0.04–0.10 M☉ using bracket midpoints. This measures the core-mass
transition. The last mass with a thermonuclear flash remains undetermined.

| Mass | Core at ignition | log L at ignition | Maximum log L through ignition | ηc at ignition |
|---|---|---|---|---|
| 1.90 | 0.41240 | 3.049 | 3.049 | 12.08 |
| 1.96 | 0.38050 | 2.792 | 2.792 | 9.94 |
| 1.98 | 0.32285 | 2.037 | 2.317 | 5.36 |
| 2.00 | 0.32346 | 1.984 | 2.335 | 5.05 |

At 2.00 the original comparison used the RGB maximum as ignition. The actual
threshold is reached after the luminosity drops to 96.4 L☉. The MIST extractor
now reports both quantities separately (2.870 and 2.872 interpolated).
Even the two low-core models trigger the code's HeliumFlash label with central
Tmax. The MIST low-core rows above likewise have central degeneracies 5.77 and
4.88. The scan stops at ignition and cannot establish the strength of the
subsequent runaway. The original “quiet” description needs that qualification.

1. The transition dominates. Against the two low-core-mass rows the lifetime
   difference falls from +58% to −1.6% and −4.3%, and the minimum luminosity
   differs by ≤0.009 dex. Ignition luminosity is lower by 0.09–0.13 dex.
   These are illustrative branch comparisons across different compositions.
   Both 2.00 endpoints are on the higher-core-mass side, so interpolation alone
   cannot explain the discrepancy. At 2.02–2.06 it *would* mix branches.
2. Compare fixed mass for predictions and also report the transition bracket and
   M/M_HeF for morphology. Tabulate ηc and the mass coordinate of Tmax at ignition.
   Distinguish the code's flash label (ηc > 3 at ignition) from the steepest drop
   in ignition core mass and from its minimum. Refine the mass spacing around
   each diagnostic independently. EEP sampling can miss a short luminosity peak.
3. First test H-core mixing at fixed X,Y,Z using TAMS mixed mass and the full
   H gradient in addition to lifetime. There is no constant conversion from
   f = 0.016. As a scale estimate solve ℓ²/D(ℓ) = t_available with ℓ measured
   from the formal edge, D(ℓ) = D₀ exp[−2(ℓ + f₀ H_b)/(f H₀)], then divide ℓ by
   min(H_b,r_cc). A smaller cap raises the equivalent α for the same distance.
   D₀, age and the cap all evolve. Compare neutrino cooling and degeneracy next
   if the TAMS profiles agree.
4. The [SSE driver](../../tools/sse_reference/driver.f) reads LUMS(5), a fitted
   characteristic luminosity. Check the descent and loop minimum in the
   [Hurley et al. 2000 prescription](https://doi.org/10.1046/j.1365-8711.2000.03426.x)
   against a time-sampled track. Agreement in core mass and duration does not
   fix the minimum of L_H + L_He + L_grav − L_ν. The low-core MIST rows favour
   the measured minimum over the SSE fit here. A 23% offset from the fit alone
   does not justify changing burning rates.

## 3. Weak third dredge-up

1. Check local resolution and the H discontinuity together, restarting the
   **same** pre-dredge-up checkpoint. [Herwig 2000, § on numerical resolution](https://arxiv.org/pdf/astro-ph/0007139#page=6)
   gives ΔM_h ≈ 10⁻⁶ for f = 0.016 and an envelope advance of 2 × 10⁻⁵ per year.
   His criteria Δm ≤ ΔM_h/10 and Δt < ΔM_h/|dm_base/dt| give 10⁻⁷ and 0.05 yr
   in that example. Measure the homogenised thickness for each run. Refine
   locally and halve the step separately, then together. The global point count
   gives no such guarantee. A step crossing the layer can stall penetration,
   while remapping can also smear the jump and exaggerate it.
2. Inspect the active boundary, D₀, H₀, f₀ and D on the first stable cells.
   The harmonic face coefficient vanishes if either cell has zero D. The envelope
   selector in mixing.rs requires a convective surface. Check for a radiative skin
   or detached surface zone before assuming fenv acted. Freeze structure, mix
   the next cell on trial, recompute opacity and the convective-side stability
   margin, then undo the trial. A sign reversal localised at the jump warrants
   iterating the boundary with mixing. Extending a core rule blindly to the
   envelope would change the physics.
3. For equal H and fixed D₀, f₀ = 0.005 alone multiplies D at the boundary by
   exp(−2 f₀/f), or 0.92, 0.54 and 0.29 for f = 0.126, 0.016 and 0.008.
   Moving the sampling point also changes D₀. Check that effect especially
   at the pulse base. The baseline moves onset by one pulse when changing
   envelope f, while adding pulse mixing changes the outcome by pulse six.
   A +0.012 core offset at 3 M☉ is weak evidence for delayed onset.
4. Use λ = (pre-pulse core − post-dredge minimum)/(pre-pulse core − previous
   post-dredge minimum), with one H threshold and resolved extrema. Compare
   by pulse number, envelope mass and core mass. [Pignatari et al. 2016](https://arxiv.org/abs/1307.6961)
   report developed 3 M☉ efficiencies around 0.8–0.9, versus 0.6–0.7 in their
   Karakas comparison. [Karakas et al. 2002](https://adsabs.harvard.edu/pdf/2002PASA...19..515K)
   fit onset and growth toward a maximum. Neither supplies a universal early
   λ(Mc). The 2 and 5 M☉ histories with absent or delayed mixing cannot test
   the NuGrid prescription. C-rich opacity is a lower priority while C/O < 1.

## 4. Interpulse timing

[Wagenhuber & Groenewegen 1998, eq. 11](https://arxiv.org/pdf/astro-ph/9809338#page=7)
give at Z = 0.02, with envelope mass E, initial pulse core C₀ and current core C,

    log10(t_ip/yr) = −3.628(C − 1.9454)
                     − 10^(−2.080 + 0.200(E + α_MLT − 1.5))
                     − 10^(−0.626 − 70.30 C₀(C − C₀)).

The first term alone gives 6001 and 8312 yr at 0.904 and 0.865. The mass
difference gives a factor 1.39 against the observed 1.78–2.19. Including
turn-on at C = C₀, assuming E = 5 − C and α = 2.02 for illustration, gives
2964 and 4094 yr. This accounts for the scale of the early periods. It leaves
no well-defined residual against a 25-pulse mean. Compare peak-to-peak times
at equal pulse index and actual envelope mass, tracking core growth and hot
bottom burning. Dredge-up restrains net core growth and can lengthen later
periods through the leading term.

The end-He offset against MIST is +0.037, falling to +0.024 by the first
pulse. Net changes are −0.227 here and −0.214 there. The excess is already
present before second dredge-up. Isolate that episode by comparing the maximum
H-free core before penetration with its subsequent minimum. NuGrid's end-He
value and individual pulse history are needed for the same decomposition.

## 5. Carbon near helium exhaustion

The measured range is 0.390–0.454. In order of suspicion, check late ingestion,
time splitting, then the abundance reported at the stopping point. A fixed
rate cannot explain changes with resolution alone. Pure ¹²C + α capture consumes
three units of carbon per unit of helium. Thus an extra 0.01 in helium mass
fraction can lower carbon by about 0.03 before dilution and competing reactions.
The last 0.001 alone could account for only about 0.003 by capture in a closed core.

Restart before Yc = 0.05, compare at interpolated Yc = 0.05, 0.01 and 0.001,
and integrate the helium flux into the core and the α-capture counts separately.
A jump in flux aligned with a change of mesh index implicates the boundary.
For a smooth stability excess s = ∇rad/∇ad − 1, use the zero
m_b = m_k + (m_{k+1} − m_k)s_k/(s_k − s_{k+1}) and weight the boundary
cell by its overlap with [0,m_b]. At a composition jump evaluate neutrality
on the mixed side first. Interpolation alone cannot regularise a zone merger.

An independent sensitivity test is the buoyancy constraint of
[Constantino, Campbell & Lattanzio 2017](https://arxiv.org/abs/1709.06381),
which reduces late ingestion and can shorten the lifetime. Their approach
uses a rate proportional to L/(RT) times the convective luminosity fraction,
with a separate efficiency. Integrate the allowed mass over Δt and exchange
that amount conservatively. Maximal overshoot instead changes the target
mixed mass. Compare both against lifetimes, period spacings and carbon jointly.
Neither has been adopted as a numerical convergence fix.

## 6. Diffusion and failed steps

**Checkpoint diagnosis.** I copied the repository's 1 M☉ RGB-tip fixture and
enabled settling and fenv = 0.0174 at that point. With the new ingestion
limiter alone, the step size collapsed near Yc = 0.732. From the same
step 4975 checkpoint (Yc = 0.8007), instant mixing, diffusion alone and
fenv alone all reached Yc = 0.2413 at step 5050. Settling alone and settling
plus fenv both stopped at step 5017 near Yc = 0.732 after repeated 40-iteration Newton failures.
This implicates settling in this reproduction. It does not exclude other
failure modes for exponential mixing or establish the result for a model
with settling all the way from the ZAMS.

**Settling fix.** The three-ion solve uses H as the compensating species for
Y and Z₀, but the C/O produced by burning counts in friction without moving
with Z₀. At step 5000, adjacent points at 0.14762–0.14763 M☉ have essentially
zero X, Y jumping from 0.732 to 0.915, and carbon falling from 0.248 to 0.058.
Feeding the Y gradient to a solver that assumes compensating hydrogen
introduces a fictitious hydrogen gradient. Z₀ just outside the core ranged
from 0.00018 to 0.028. The implemented approximation sets microscopic
settling fluxes to zero where either adjacent X is below the existing
exhaustion threshold (0.001). Ordinary mixing continues. This is a domain
limit of the approximation. It omits real microscopic separation in the
H-free core, which would require a treatment including mobile C/O.
The independent regression test checks a pure He/C jump with and without
ordinary diffusion. A second test checks that settling remains active in
H-bearing layers and stops at a closed face.

**Ingestion fix.** With predictive mixing on, the old diffusion path skipped the
ingestion check. The network subsequently homogenises each mixed run, so changing
D alone can still leave an instantaneous composition jump. For a face with
D Δt/(Δr)² ≫ 1, even the implicit diffusion solve can approach complete mixing.
These are plausible causes of a retry plateau. The reported failure at Yc ≈ 0.72
does not by itself identify either cause.

The [mixing equations](../physics/05-convection-and-mixing.md) now apply the
burn budget to the *actual* trial core mean as well as the extended mean. When
limited, close the edge to all fluxes in a second solve, interpolate between
the closed and open solutions with one weight for all species, and split the
run for burning. In integral form the permitted inward helium transfer is
at most M_core Δt (⟨ε_3α/Q_He⟩ + ⟨ε_Cα/Q_Cα⟩/3) using the existing run-averaged
rates. For exponential overshoot the check also runs when the formal mixed run
has no extension. This retains the existing exception for early growth of
the convective core itself above Yc = 0.1. It does not couple structure and
composition or ensure that every Newton failure disappears.

The ingestion regression test varies the allowed burn by 100×, checks both a fully
mixed extension and an exponential tail, and checks species totals. The step
4975 and 5000 experiments test the settling change independently because they
start after the ingestion fix was already in use. With the settling fix,
both restarts kept settling and fenv on and reached central helium exhaustion.

| Restart step | Starting Yc | Final step | Final Yc | End energy residual |
|---|---|---|---|---|
| 4975 | 0.8007 | 5167 | 0.000947 | 0.00119 |
| 5000 | 0.7320 | 5190 | 0.000954 | 0.00118 |

The residuals still exceed the 0.001 validation target. These are continuation
tests of convergence. Both inherit the earlier composition history, so their
partial durations cannot be used as full lifetimes.

**From the giant-branch tip.** The fixture command below, final code, 400 points,
settling and fenv on throughout: 5163 steps through the flash (peak L_He 3.08 × 10⁹,
1.73 Myr) to central helium exhaustion, without a stop. Core helium burning lasts
107.6 Myr and ends with X(¹²C) = 0.445. With instant mixing the validation run
gives 106.1 Myr and 0.465. The energy residual is 0.00118. Settling starts at the tip here, so the
composition left by the main sequence has none. A run with settling from the ZAMS
through core helium burning remains to be made.

## 7. Giant-branch temperature

The +124 to +201 K at 1 M☉ warrants tracking for colours and radii. At fixed
luminosity, R ∝ Teff⁻² gives about −5% to −10% in radius. First vary the
surface boundary and mixing length together and separately. A smaller α
generally cools a convective giant by making convection less efficient.
[Salaris et al. 2018](https://arxiv.org/abs/1801.09441) show the sensitivity
to the outer boundary and solar calibration. The sign of a switch to another
atmosphere after recalibration needs measurement. Mixture-dependent opacity
and settling come next. The SSE comparison shows that the offset depends
strongly on the reference.

Run the four combinations of α = 2.02 or 1.82 and Krishna Swamy or grey,
interpolating Teff on the ascending RGB at the stated log L. Subtract paired
values at fixed atmosphere or fixed α and report the difference of those
differences as the interaction. Grey is only a sensitivity probe. A quantitative
MIST attribution requires its atmosphere, composition-consistent high- and
low-temperature tables and a solar calibration for each combination.
The present data cannot assign a number of kelvin to each contribution.

## 8. Other differences

| Observation | Ranked interpretation and first discriminant |
|---|---|
| High surface C/N | First check the minimum mixed mass coordinate against the CN-processed profile, then settling and the initial isotopic mixture. The final/initial mass ratios are 0.564 and 0.401 at 1 M☉. Deeper mixing of N-rich gas should lower the ratio. Compare diffusion-only, fenv and settling at common initial composition. |
| 15 M☉ | Match Z and Y first, then mass at ignition and H-profile shape, then the wind law and convective criterion. The +0.59 dex temperature and −0.25 dex minimum luminosity are large. Compare time spent red and luminosity at equal Yc because extrema can occur at different phases. One mismatched track gives no estimate of intrinsic spread. |
| Short lifetimes and heavy cores | Separate H-core size from available He fuel. An ignition excess of 5% predates substantial He consumption. More H-core mixing can raise core mass and luminosity, while later ingestion limits can reduce fuel. The rate experiment recovers about 2–5 percentage points of the 10% deficit and cannot cause the earlier core excess. Compare ∫L_He dt, integrated reactions and mixed mass at fixed Yc with a rate-only restart and a separate H-core experiment. |
| Early AGB | Disappearance at 800–1600 points favours shell resolution or remapping. Check the number of cells producing 90% of L_He, remesh events and the temperature of the peak. Halve the step at fixed mesh, then refine only the shell. Treat the 30 kyr oscillation as unresolved. |
| 60 M☉ | Check feedback of the lagged MLT++ boost first, then multiple hydrostatic branches near the local Eddington limit. Repeat one step with fixed boost. If switching vanishes, iterate boost and structure together to convergence before accepting the step. Keep the option off for validation until step and mesh tests agree. |

## Reproduction

Run from the repository root. The MIST extractor docstring gives the download
URL. Unpack m0.25, p0.00 and p0.25 into one directory. The profile files are
large and each invocation expects a new path. Masses in profiles are solar,
radii and pressure heights are in cm, ε_H in erg g⁻¹ s⁻¹ and D in cm² s⁻¹.
The saved overshoot coefficient is evaluated on the accepted profile before
the next predictive extension or ingestion limit.

```sh
python3 tools/mist_reference/extract.py /path/to/eeps --discrepancies
cargo build --release -p stellar-core --example post_ms_validation
B=target/release/examples/post_ms_validation
for m in 1.90 1.96 1.98 2.00; do
    "$B" "$m" 400 he-ign ov=0.2 "ign$m.csv"
done
"$B" 6 400 he-end ov=0.2 z=0.008 x=0.74 profiles=low-p.csv low.csv
"$B" 6 400 he-end ov=0.2 z=0.0142857 x=0.7154 profiles=solar-p.csv solar.csv
"$B" 6 400 he-end ov=0.2 z=0.008 x=0.74 diffusion profiles=diff-p.csv diff.csv
"$B" 6 400 he-end ov=0.2 z=0.008 x=0.74 fenv=0.0174 profiles=env-p.csv env.csv
for m in 7 8; do
    "$B" "$m" 400 he-end ov=0.2 z=0.008 x=0.74 fenv=0.0174 "env$m.csv"
done
"$B" 6 800 he-end ov=0.2 z=0.008 x=0.74 fenv=0.0174 env800.csv
"$B" 6 400 he-end ov=0.2 z=0.00803343 x=0.73096657 fenv=0.0174 envY.csv
python3 tools/mist_reference/shell.py low.csv low-p.csv > low-shell.csv
# Work on a copy. The example overwrites ckpt every 25 steps.
cp crates/stellar-core/tests/data/rgb_tip_1msun.json tip-copy.json
"$B" 1 400 he-end settling fenv=0.0174 ckpt=tip-copy.json tip-track.csv
cargo test --release -p stellar-core --lib --test mixing --test helium_burning --test post_ms
```

The shell tool measures the running minimum of the *formal* envelope base
and the peak of ε_H. Its gap is a proxy for the distance to the H jump.
Inspect X(m) directly for a diffusive tail, an erased jump or a detached zone.
Use wind-free tracks with a complete dredge-up history.
