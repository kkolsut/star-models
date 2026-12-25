# 17. Command-line tool

The same solver is available headless, for scripting and batch runs:

```sh
cargo run --release -p stellar-cli -- [options]
```

| Option | Meaning |
|---|---|
| `--mass <M>` | stellar mass in M☉ (default 1) |
| `--x <X>` | hydrogen mass fraction (default 0.70) |
| `--z <Z>` | metallicity (default 0.02) |
| `--helium-from-z` | helium follows metallicity: $`Y = 0.249 + 1.5\,Z`$, $`X = 1 - Y - Z`$; `--x` is ignored |
| `--alpha <α>` | mixing-length parameter (default 1.8) |
| `--f-cno <f>` | CNO fraction of $`Z`$ (default 0.7) |
| `--points <N>` | mesh points (default 800) |
| `--alpha-ov <α>` | step overshoot of a convective core, 0–0.5 (default 0; mixing only, used by `--evolve`) |
| `--omega <ω>` | rotation: initial Ω/Ω_crit on the ZAMS, 0–0.8 (default 0; spherical approximation, checked against MIST to ≲2% in L, 1% in R) |
| `--diffusion` | mix the composition by diffusion instead of instantly (used by --evolve) |
| `--f-ov <f>` | exponential overshoot at every convective boundary, 0–0.1 (default 0; implies --diffusion) |
| `--f-ov-env <f>` | exponential overshoot below the convective envelope only (default 0 = as `--f-ov`; implies --diffusion); the third dredge-up on the AGB depends on it |
| `--f-ov-pulse <f>` | exponential overshoot at the base of the convective zone of thermal pulses only (default 0 = as `--f-ov`; implies --diffusion) |
| `--thermohaline <α>` | thermohaline mixing where the mean molecular weight increases outwards (default 0; implies --diffusion) |
| `--f0-ov <f₀>` | reference point of the exponential overshoot, f₀ H_P inside the zone (default 0.005) |
| `--d-ov-min <D>` | cut-off of the overshoot diffusion coefficient [cm² s⁻¹] (default 0.01) |
| `--ledoux` | Ledoux criterion with semiconvective mixing (implies --diffusion) |
| `--alpha-sc <α>` | semiconvection efficiency (default 0.04) |
| `--rotational-mixing` | Eddington–Sweet circulation and shear (Heger et al. 2000); needs --omega; implies --diffusion |
| `--f-c <f>, --f-mu <f>` | rotational mixing: share given to the composition (default 0.01), weight of μ-gradients (default 0) |
| `--settling` | gravitational settling of helium and metals (Thoul et al. 1994; implies --diffusion) |
| `-o, --output <file>` | write the profile CSV |
| `--json <file>` | write the summary JSON |
| `--modes <l1,l2,…>` | print the oscillation modes of these degrees (Cowling; $`l = 0`$ with the full equations) |
| `--full-modes` | solve the modes of `--modes` with the full equations (perturbed potential) |
| `--modes-csv <file>` | write the modes of `--modes` as CSV |
| `--sweep <M1,M2,…>` | solve a ZAMS sequence by continuation and print a table |
| `--evolve` | evolve the star from the ZAMS and print the track |
| `--pre-ms` | start `--evolve` on the pre-main sequence: a contracting n = 1.5 polytrope with $`T_c = 10^6`$ K; the age counts from there (deuterium burning neglected) |
| `--until <tams\|age\|max\|zams\|he-end\|tp\|c-ign>` | stop condition: end of main sequence (default), age, as far as possible, arrival on the ZAMS (with `--pre-ms`), end of core helium burning, first thermal pulse, or carbon ignition ($`T_c \ge 6\times10^8`$ K) |
| `--post-ms` | options for runs past the main sequence ([Evolution in time](12-evolution.md#after-the-main-sequence)): the full reaction network, a finer mesh and time-step control with the hydrogen shell burnt in its own frame, energy form of $`\varepsilon_{\mathrm{grav}}`$, predictive mixing at the edge of convective cores, luminosities at cell faces, and the helium flash followed instead of stopping at helium ignition. Use with `--post-ms-physics` |
| `--network`, `--he3-network` | the full reaction network, or only ³He out of equilibrium (both part of `--post-ms`) |
| `--eps-grav-energy` | energy form of $`\varepsilon_{\mathrm{grav}}`$, $`-du/dt - P\,d(1/\rho)/dt`$, which includes the composition term (also part of `--post-ms`) |
| `--max-age <Gyr>` | target age with `--until age`; otherwise a safety limit |
| `--wind` | mass loss during `--evolve`: de Jager et al. (1988) for $`T_{\mathrm{eff}} \ge 8000`$ K, Reimers below (off by default) |
| `--wind-efficiency <f>` | factor applied to both wind rates (default 1) |
| `--wind-evolved` | evolved-star wind instead of `--wind`: Vink et al. (2001), or Nugis & Lamers (2000) for surface $`X < 0.4`$, above 11 000 K; Reimers, or Blöcker (1995) on the AGB, below 10 000 K |
| `--blocker-eta <η>` | Blöcker $`\eta_B`$ for `--wind-evolved` (default 0.05; a calibration) |
| `--vw-wind` | Vassiliadis & Wood (1993) instead of Blöcker on the AGB, with `--wind-evolved` |
| `--reimers-eta <η>` | Reimers $`\eta`$ (default 0.477, McDonald & Zijlstra 2015) |
| `--track <file>` | write the evolutionary track (one row per model) as CSV |
| `--eos <ideal\|degenerate\|ionisation\|full\|full-coulomb\|paczynski>` | equation of state (default ideal); `degenerate`, `ionisation`, `full` and `full-coulomb` use Fermi–Dirac electrons and are **slow** (see below) |
| `--opacity <analytic\|tables>` | opacity (default analytic) |
| `--atmosphere <grey\|integrated\|krishna-swamy>` | outer boundary condition (default grey) |
| `--neutrinos` | thermal-neutrino losses (Itoh et al. 1996; off by default) |
| `--red-giant` | the red-giant physics: full EOS, tables, Krishna Swamy atmosphere, neutrinos (overrides the four options above; **slow**) |
| `--post-ms-physics` | as `--red-giant`, with the Coulomb corrections of the ions: the physics for `--post-ms` runs |
| `--overtones <n>` | radial overtones besides the fundamental (0–2): printed for a static model, stored for every model with `--evolve` (columns `P_1O_days`, `P_2O_days` of the track) |
| `--light-curve <file>` | write the bolometric light and radial-velocity curve of the model (the final one with `--evolve`) over phase 0–2 |
| `--lc-modes <n,…>`, `--lc-amp <mag,…>`, `--lc-phase <φ,…>` | modes of the curve (0 = fundamental, default 0), their bolometric semi-amplitudes (default 0.2 mag) and phases of maximum radius |
| `--p-factor <p>` | projection factor of the radial velocity (default 1.36) |
| `--obs <file>` | observed photometry (time, magnitude, optional error): periodogram, fit at the model period(s); with `--evolve` the best models of the track |
| `--obs-flux`, `--band <name>` | the file holds fluxes; band label |
| `--obs-modes <n,…>` | model modes of the observed signal(s): 0, 1, 2, or 0,1 for double-mode data (default 0) |
| `--harmonics <H>` | harmonics per period in the fit (default 1) |
| `--fold-csv <file>` | folded observations with fit and residuals |
| `--fit-teff <T:σ>`, `--fit-logl <v:σ>`, `--fit-logg <v:σ>` | constraints added to $`\chi^2`$ of a fit along a track or a grid |
| `--fit-top <n>`, `--fit-csv <file>` | number of best models printed (default 10); every model with its $`\chi^2`$ as CSV |
| `--grid <spec.json> --out <dir>` | run a batch grid (below); an existing `--out` directory is resumed |
| `--jobs <n>` | worker threads of `--grid` (default: processors, limited by the available memory) |
| `--max-points <n>`, `--retry-failed` | compute at most n points in this run; recompute failed points |
| `--fit-grid <dir>` | fit `--obs` and the `--fit-*` constraints across every model of a computed grid |
| `-v, --verbose` | print every Newton iteration (every model with `--evolve`) |
| `-h, --help` / `-V, --version` | print help / version |

The Fermi–Dirac EOS is used only when asked for (`--eos degenerate|ionisation|full|full-coulomb`, `--red-giant` or
`--post-ms-physics`), and the CLI prints a warning when it is: it needs a lot of computing power. The first model
takes tens of seconds and every evolution step up to a second at 400 points, so a run takes from a quarter of an
hour (5 M☉ to the end of core helium burning) to about an hour and a half (1 M☉ through the helium flash). The ideal gas (the
default) is enough on the main sequence.

## Model grids

`--grid spec.json --out dir` computes a grid of models (plan O.4). The spec is JSON:

```json
{
  "fixed": { "z": 0.014, "helium_from_z": true, "n_points": 400 },
  "vary": [
    { "param": "mass", "min": 1.6, "max": 2.4, "step": 0.1 },
    { "param": "alpha_ov", "values": [0.0, 0.1, 0.2] },
    { "param": "f_ov", "min": 0.001, "max": 0.1, "step": 1, "scale": "log" }
  ],
  "run": { "mode": "evolve", "until": "tams", "overtones": 1 }
}
```

* Every point starts from the default parameters (the Sun, analytic physics), takes the `fixed`
  values, then its varied values. Parameters: `mass`, `x`, `z`, `alpha_mlt`, `f_cno`, `n_points`,
  `alpha_ov`, `omega`, `diffusion`, `f_ov`, `f0_ov`, `d_ov_min`, `ledoux`, `alpha_sc`,
  `rotational_mixing`, `f_c`, `f_mu`, `settling`, `eos`, `opacity`, `atmosphere`, `neutrinos` and
  `helium_from_z`.
* A range includes both ends (min, min + step, …, and max even when the range is not a multiple of
  the step); with `"scale": "log"` the step is in dex. A list may hold numbers, `true`/`false` or keys
  such as `"tables"`. The points are all combinations, the first varied parameter outermost.
* `run`: `mode` `zams` (default) or `evolve`; `until` `tams`, `age` (with `max_age_gyr`), `max` or
  `zams` (with `pre_ms`); `max_age_gyr`, `pre_ms`, `wind`, `wind_efficiency`, `reimers_eta`, `remesh`
  (default true), `pulsation` (default true), `overtones` (0–2), `max_steps`.

The directory gets `grid.json` (a copy of the spec), one track CSV per finished point (`p00012.csv`,
the format of `--track`; one row for a ZAMS grid) and `index.csv` (point, status, file, models, time,
mass, X, Z, α_MLT, the other varied parameters, end reason or error), rewritten after every point.
Points with invalid parameters or a solver failure are recorded as `failed`; the grid goes on.
Running the same command again resumes: finished points are skipped, as are failed ones unless
`--retry-failed`. A directory holding a different spec is refused. Points run in parallel; the
default number of workers is the processor count, limited by half the available memory (cgroup limit
or MemAvailable) divided by 48 MB per worker (128 MB with tabulated physics). Each point is solved
from a cold start, exactly like a single run with the same parameters, so a grid point's track file
equals the `--track` output of that run byte for byte.

`--fit-grid dir --obs data.txt` ranks every model of every point by $`\chi^2`$ (see
[Light curves and observations](13-pulsations.md#light-curves-and-observations)), prints the best
ones and the spread of mass, age and $`Z`$ among the models within $`\Delta\chi^2`$ of the best.

## Examples

```sh
stellar-cli --mass 1 -o sun.csv --json sun.json
stellar-cli --sweep 0.5,1,2,5,10,20
stellar-cli --mass 1 --points 1600 --modes 0,1,2 --modes-csv modes.csv
stellar-cli --mass 3 --z 0.008 -v
stellar-cli --mass 1 --evolve --until age --max-age 4.57
stellar-cli --mass 5 --evolve --until max --track track.csv -o final_profile.csv
stellar-cli --mass 1 --evolve --pre-ms --until zams --track pre_ms.csv
stellar-cli --mass 3 --evolve --alpha-ov 0.2
stellar-cli --mass 3 --evolve --f-ov 0.016
stellar-cli --mass 5 --omega 0.5 --evolve --rotational-mixing
stellar-cli --mass 1 --evolve --until age --max-age 4.57 --settling
stellar-cli --mass 60 --evolve --wind --track m60.csv
stellar-cli --mass 1 --alpha 2.02 --points 400 --post-ms-physics --evolve --post-ms --until he-end --track m1.csv   # through the helium flash
stellar-cli --mass 1 --z 0.0142 --helium-from-z
stellar-cli --mass 1 --eos full --opacity tables --atmosphere krishna-swamy --f-cno 0.709
stellar-cli --mass 1.8 --overtones 1 --light-curve lc.csv --lc-modes 0,1 --lc-amp 0.2,0.1
stellar-cli --mass 1.8 --obs star.txt --harmonics 2 --fold-csv folded.csv
stellar-cli --mass 1.8 --evolve --overtones 1 --obs star.txt --obs-modes 0,1 --fit-teff 7200:150
stellar-cli --grid spec.json --out grid/
stellar-cli --fit-grid grid/ --obs star.txt --fit-teff 7200:150 --fit-csv fit.csv
```

The summary also prints the central degeneracy parameter $`\eta_c`$ and, with an integrated
atmosphere, the fitting depth, the photosphere's depth and height above the last mesh point, and the
photospheric pressure. The profile CSV has the columns `B_comp`, `eta_degeneracy`, `Gamma_C`,
`x_H`, `x_He1`, `x_He2`, `x_H2` (local diagnostics of the EOS), `nabla_L`, `omega_rad_s`, `j_cm2_s`,
`D_mix_cm2_s` and `nu_mix_cm2_s` (rotation and mixing). With rotation the summary prints
$`\Omega/\Omega_{\mathrm{crit}}`$, $`v_{\mathrm{eq}}`$, $`J`$ and $`E_{\mathrm{rot}}`$, and the mixing options in use.

Besides the global quantities, the summary prints the gravitational redshift, the largest screening
exponent, the fundamental radial mode with $`\omega/\omega_{\mathrm{ac}}`$, and any warnings. With
`--evolve` the table has a column with the total-energy residual of the run so far, and the final
model's summary adds the total-energy check (with its composition and numerical parts), the fuel
accounting and the largest screening exponent of the run. With `--wind` the table also shows the
current mass and $`\dot M`$, and the summary the mass and hydrogen lost and the energy carried off
by the wind.

The CLI and the app both use the `stellar-core` library, so identical parameters give the same model to
within the solver tolerance. The app warm-starts from the previous model; the CLI starts cold unless
`--sweep` is used.

---
← Previous: [Constants & units](16-constants.md) · [Contents](README.md) · Next: [References & software](18-references.md) →
