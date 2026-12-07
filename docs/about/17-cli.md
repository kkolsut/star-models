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
| `--until <tams\|age\|max\|zams>` | stop condition: end of main sequence (default), age, as far as possible, or arrival on the ZAMS (with `--pre-ms`) |
| `--max-age <Gyr>` | target age with `--until age`; otherwise a safety limit |
| `--wind` | mass loss during `--evolve`: de Jager et al. (1988) for $`T_{\mathrm{eff}} \ge 8000`$ K, Reimers below (off by default) |
| `--wind-efficiency <f>` | factor applied to both wind rates (default 1) |
| `--reimers-eta <η>` | Reimers $`\eta`$ (default 0.477, McDonald & Zijlstra 2015) |
| `--track <file>` | write the evolutionary track (one row per model) as CSV |
| `--eos <ideal\|degenerate\|ionisation\|full\|paczynski>` | equation of state (default ideal); `degenerate`, `ionisation` and `full` use Fermi–Dirac electrons and are **slow** (see below) |
| `--opacity <analytic\|tables>` | opacity (default analytic) |
| `--atmosphere <grey\|integrated\|krishna-swamy>` | outer boundary condition (default grey) |
| `--neutrinos` | thermal-neutrino losses (Itoh et al. 1996; off by default) |
| `--red-giant` | the red-giant physics: full EOS, tables, Krishna Swamy atmosphere, neutrinos (overrides the four options above; **very slow**) |
| `-v, --verbose` | print every Newton iteration (every model with `--evolve`) |
| `-h, --help` / `-V, --version` | print help / version |

The Fermi–Dirac EOS is used only when asked for (`--eos degenerate|ionisation|full` or `--red-giant`),
and the CLI prints a warning when it is: it needs a lot of computing power. One model takes from tens of
seconds to minutes, and an evolution run up the red-giant branch to helium ignition takes many hours to
days on a laptop. The ideal gas (the default) is enough on the main sequence.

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
stellar-cli --mass 1 --z 0.0142 --helium-from-z
stellar-cli --mass 1 --eos full --opacity tables --atmosphere krishna-swamy --f-cno 0.709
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
