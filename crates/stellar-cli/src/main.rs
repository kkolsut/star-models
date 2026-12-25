//! Headless ZAMS model builder.
//!
//! ```text
//! stellar-cli --mass 1 --x 0.70 --z 0.02 -o sun.csv --json sun.json
//! stellar-cli --sweep 0.5,1,2,5,10
//! stellar-cli --mass 60 --evolve --wind --track m60.csv
//! stellar-cli --mass 1 --evolve --pre-ms --until zams
//! stellar-cli --mass 1 --eos full --opacity tables --atmosphere krishna-swamy
//! stellar-cli --mass 1.8 --light-curve lc.csv --lc-modes 0,1 --lc-amp 0.2,0.1
//! stellar-cli --mass 1.8 --obs star.txt --harmonics 2
//! stellar-cli --mass 1.8 --evolve --overtones 1 --obs star.txt --fit-teff 7200:150
//! stellar-cli --grid spec.json --out grid/
//! stellar-cli --fit-grid grid/ --obs star.txt --fit-teff 7200:150
//! ```

mod grid;
mod observe;

use std::time::Instant;

use anyhow::{Context, Result, bail};
use clap::Parser;
use stellar_core::output::{profile_csv, summary_json};
use stellar_core::physics::options::{AtmosphereChoice, EosChoice, OpacityChoice, PhysicsOptions};
use stellar_core::structure::model::MixingParams;
use stellar_core::{Physics, SolveControl, SolveEvent, StarModel, StarParams, solve_model};

#[derive(Parser, Debug)]
#[command(version, about = "Build a zero-age main-sequence stellar model")]
struct Args {
    /// Stellar mass [M☉]
    #[arg(long, default_value_t = 1.0)]
    mass: f64,
    /// Hydrogen mass fraction X
    #[arg(long, default_value_t = 0.70)]
    x: f64,
    /// Metallicity Z (Y = 1 − X − Z)
    #[arg(long, default_value_t = 0.02)]
    z: f64,
    /// Helium follows metallicity: Y = 0.249 + 1.5 Z, X = 1 − Y − Z (MIST, Choi et al. 2016); --x is ignored
    #[arg(long)]
    helium_from_z: bool,
    /// Mixing-length parameter α_MLT
    #[arg(long, default_value_t = 1.8)]
    alpha: f64,
    /// Fraction of Z in C, N and O
    #[arg(long, default_value_t = 0.7)]
    f_cno: f64,
    /// Number of mesh points
    #[arg(long, default_value_t = 800)]
    points: usize,
    /// Step overshoot of a convective core, α_ov in units of min(H_P, r_cc) (0–0.5; mixing only, used by --evolve)
    #[arg(long, default_value_t = 0.0)]
    alpha_ov: f64,
    /// Rotation: initial Ω/Ω_crit on the ZAMS (0–0.8), solid rotation, spherical approximation (illustrative)
    #[arg(long, default_value_t = 0.0)]
    omega: f64,
    /// Mix composition by diffusion (D = ⅓ v_conv ℓ) instead of instantly (used by --evolve)
    #[arg(long)]
    diffusion: bool,
    /// Exponential overshoot f at every convective boundary (Herwig 2000; implies --diffusion; 0 = off)
    #[arg(long, default_value_t = 0.0)]
    f_ov: f64,
    /// Exponential overshoot f below the convective envelope only (plan P.16; implies --diffusion; 0 = as --f-ov).
    /// The third dredge-up on the AGB depends on it; a choice (Herwig 2000: 0.016)
    #[arg(long, default_value_t = 0.0)]
    f_ov_env: f64,
    /// Exponential overshoot at the base of the convective zone of thermal pulses
    /// only (0 = as --f-ov); makes the third dredge-up deeper (NuGrid models: 0.008)
    #[arg(long, default_value_t = 0.0)]
    f_ov_pulse: f64,
    /// Reference point of the exponential overshoot, f₀ H_P inside the convective zone
    #[arg(long, default_value_t = 0.005)]
    f0_ov: f64,
    /// Cut-off of the overshoot diffusion coefficient [cm² s⁻¹]
    #[arg(long, default_value_t = 1e-2)]
    d_ov_min: f64,
    /// Ledoux criterion with semiconvective mixing (implies --diffusion)
    #[arg(long)]
    ledoux: bool,
    /// Semiconvection efficiency α_sc (Langer et al. 1983; with --ledoux)
    #[arg(long, default_value_t = 0.04)]
    alpha_sc: f64,
    /// Rotational mixing: Eddington–Sweet circulation and shear (Heger et al. 2000; needs --omega; implies --diffusion)
    #[arg(long)]
    rotational_mixing: bool,
    /// Rotational mixing: f_c = D/ν (default 0.01; Heger et al. 2000 also use 1/30 with --f-mu 0.05)
    #[arg(long, default_value_t = 0.01)]
    f_c: f64,
    /// Rotational mixing: f_μ, sensitivity to μ-gradients (default 0)
    #[arg(long, default_value_t = 0.0)]
    f_mu: f64,
    /// Gravitational settling of helium and metals (Thoul et al. 1994; implies --diffusion)
    #[arg(long)]
    settling: bool,
    /// Thermohaline mixing efficiency α_th (plan P.14; 0 = off; ~667 in the convention of Charbonnel & Zahn 2007)
    #[arg(long, default_value_t = 0.0)]
    thermohaline: f64,
    /// Write the radial profile to this CSV file
    #[arg(short, long)]
    output: Option<String>,
    /// Write parameters + global properties to this JSON file
    #[arg(long)]
    json: Option<String>,
    /// Comma-separated list of masses: solve a ZAMS sequence by continuation
    #[arg(long, value_delimiter = ',')]
    sweep: Option<Vec<f64>>,
    /// Evolve the star from the ZAMS, or from the pre-main sequence with --pre-ms (see --until and --max-age)
    #[arg(long)]
    evolve: bool,
    /// Stop condition for --evolve: tams (end of main sequence), age (needs --max-age), max (as far as
    /// possible), zams (arrival on the ZAMS, with --pre-ms), he-end (end of core helium burning), tp (first
    /// thermal pulse) or c-ign (carbon ignition)
    #[arg(long, default_value = "tams")]
    until: String,
    /// Start --evolve on the pre-main sequence: a contracting, fully convective n = 1.5 polytrope with
    /// T_c = 10⁶ K (deuterium burning neglected); the age counts from there
    #[arg(long)]
    pre_ms: bool,
    /// Age to stop at [Gyr] (with --until age), or safety limit otherwise
    #[arg(long)]
    max_age: Option<f64>,
    /// Mass loss for --evolve: de Jager et al. (1988) above 8000 K, Reimers below (off by default)
    #[arg(long)]
    wind: bool,
    /// Evolved-star wind for --evolve instead of --wind (plans P.12, P.16): Vink et al. (2001) or Nugis & Lamers
    /// (2000) above 11 000 K, Reimers or (on the AGB) Blöcker (1995) below 10 000 K
    #[arg(long)]
    wind_evolved: bool,
    /// Blöcker η_B of the AGB wind (with --wind-evolved); a choice, 0.02–0.1 is used in published runs
    #[arg(long, default_value_t = 0.05)]
    blocker_eta: f64,
    /// Vassiliadis & Wood (1993) instead of Blöcker on the AGB (with --wind-evolved)
    #[arg(long)]
    vw_wind: bool,
    /// Keep the base mesh during --evolve (no refinement of burning shells and composition steps)
    #[arg(long)]
    no_remesh: bool,
    /// Options for runs past the main sequence (plans P.3–P.5, P.10): remeshing for evolved stars, energy form of
    /// ε_grav, time-step limits on L_He, core mass and η_c, the helium flash followed instead of stopping there
    #[arg(long)]
    post_ms: bool,
    /// MLT++ for --evolve (plan P.17): reduce the superadiabatic excess in radiation-dominated envelopes near the
    /// Eddington limit (Paxton et al. 2013, as in MESA); a numerical device, off by default
    #[arg(long)]
    mlt_pp: bool,
    /// pp chain with ³He out of equilibrium for --evolve (plan P.6; also part of --post-ms)
    #[arg(long)]
    he3_network: bool,
    /// Full reaction network for --evolve (plan P.6; also part of --post-ms): ³He, the CNO cycle out of equilibrium,
    /// ¹⁴N → ²²Ne and ¹⁶O(α,γ)²⁰Ne
    #[arg(long)]
    network: bool,
    /// Energy form of ε_grav for --evolve (−du/dt − P d(1/ρ)/dt, includes the composition term; plan P.5)
    #[arg(long)]
    eps_grav_energy: bool,
    /// Factor applied to the wind rates (with --wind)
    #[arg(long, default_value_t = 1.0)]
    wind_efficiency: f64,
    /// Reimers η for the cool-star wind (with --wind); default from McDonald & Zijlstra (2015)
    #[arg(long, default_value_t = stellar_core::physics::mass_loss::REIMERS_ETA_DEFAULT)]
    reimers_eta: f64,
    /// Write the evolutionary track to this CSV file (with --evolve)
    #[arg(long)]
    track: Option<String>,
    /// Equation of state: ideal, degenerate (Fermi–Dirac, fully ionised), ionisation (+ H/He
    /// ionisation, no pressure ionisation), full (+ Pols pressure ionisation and H₂), paczynski (comparison only).
    /// degenerate, ionisation and full use Fermi–Dirac electrons and need a lot of computing power
    #[arg(long, default_value = "ideal")]
    eos: String,
    /// Opacity: analytic (Kramers + H⁻ + e⁻ scattering) or tables (OPAL GN93 + Ferguson et al. 2005, Potekhin conduction)
    #[arg(long, default_value = "analytic")]
    opacity: String,
    /// Atmosphere: grey (Eddington, one κ), integrated (grey, integrated with convection) or krishna-swamy
    #[arg(long, default_value = "grey")]
    atmosphere: String,
    /// Thermal-neutrino losses (Itoh et al. 1996: pair, photo, plasma, bremsstrahlung)
    #[arg(long)]
    neutrinos: bool,
    /// The red-giant physics: full EOS, opacity tables with conduction, Krishna Swamy atmosphere and
    /// thermal neutrinos (overrides --eos, --opacity, --atmosphere, --neutrinos). "As far as possible"
    /// runs then follow a degenerate core up to helium ignition. Uses the Fermi–Dirac EOS: slow (about
    /// a second per evolution step at 400 points)
    #[arg(long)]
    red_giant: bool,
    /// The physics for runs past the main sequence (plan P.18): --red-giant with the Coulomb corrections of the
    /// ions in the EOS. Use with --evolve --post-ms
    #[arg(long)]
    post_ms_physics: bool,
    /// Non-radial (and radial) oscillation modes of the static model: comma-separated degrees, e.g. 0,1,2.
    /// The range runs from the g mode of order ~20 to the acoustic cut-off. l = 0 uses the full equations
    #[arg(long, value_delimiter = ',')]
    modes: Option<Vec<u32>>,
    /// Solve the modes with the full equations (perturbed potential) instead of the Cowling approximation
    #[arg(long)]
    full_modes: bool,
    /// Write the modes of --modes to this CSV file
    #[arg(long)]
    modes_csv: Option<String>,
    /// Radial overtones to compute besides the fundamental mode: printed for a static model, stored for every
    /// model with --evolve (one more mode solve per overtone and model; needed to fit overtone or double-mode data)
    #[arg(long, default_value_t = 0)]
    overtones: usize,
    /// Write the synthetic bolometric light and radial-velocity curve of the model (the final one with --evolve)
    /// over phase 0–2 to this CSV file
    #[arg(long)]
    light_curve: Option<String>,
    /// Radial modes in the light curve: 0 = fundamental, 1 = first overtone, …; two for a double-mode curve
    #[arg(long, value_delimiter = ',', default_value = "0")]
    lc_modes: Vec<usize>,
    /// Bolometric semi-amplitude of each light-curve mode [mag] (linear theory leaves it free)
    #[arg(long, value_delimiter = ',', default_value = "0.2")]
    lc_amp: Vec<f64>,
    /// Phase of maximum radius of each light-curve mode [cycles] (linear theory leaves it free)
    #[arg(long, value_delimiter = ',', default_value = "0")]
    lc_phase: Vec<f64>,
    /// Projection factor p of the radial velocity, v_rad = −(dR/dt)/p
    #[arg(long, default_value_t = stellar_core::lightcurve::P_FACTOR_DEFAULT)]
    p_factor: f64,
    /// Observed photometry: text or CSV with columns time [d], magnitude (or flux with --obs-flux), optional error.
    /// Prints the periodogram period and the fit at the model period(s); with --evolve the best models of the track
    #[arg(long)]
    obs: Option<String>,
    /// The second column of --obs holds fluxes, not magnitudes
    #[arg(long)]
    obs_flux: bool,
    /// Band label of --obs (the model curves are bolometric)
    #[arg(long, default_value = "")]
    band: String,
    /// Harmonics per period in the fit of --obs
    #[arg(long, default_value_t = 1)]
    harmonics: usize,
    /// Model modes the observed signal(s) belong to: 0 = fundamental, 1 = first overtone; 0,1 for double-mode data
    #[arg(long, value_delimiter = ',', default_value = "0")]
    obs_modes: Vec<usize>,
    /// Folded observations with the fit and residuals at the model period, to this CSV file
    #[arg(long)]
    fold_csv: Option<String>,
    /// Constraint on T_eff for the fit along a track or a grid: value:sigma [K]
    #[arg(long)]
    fit_teff: Option<String>,
    /// Constraint on log L/L☉: value:sigma
    #[arg(long)]
    fit_logl: Option<String>,
    /// Constraint on log g [cgs]: value:sigma
    #[arg(long)]
    fit_logg: Option<String>,
    /// Number of best models to print in a fit
    #[arg(long, default_value_t = 10)]
    fit_top: usize,
    /// Write every model of a fit with its χ² to this CSV file
    #[arg(long)]
    fit_csv: Option<String>,
    /// Run a batch grid of models from this JSON spec (see docs/about/17-cli.md); needs --out
    #[arg(long)]
    grid: Option<String>,
    /// Output directory of --grid (track CSV per point, index.csv, grid.json); an existing one is resumed
    #[arg(long)]
    out: Option<String>,
    /// Worker threads for --grid (default: processors, limited by the available memory)
    #[arg(long)]
    jobs: Option<usize>,
    /// Compute at most this many grid points in this run (the rest stay pending for a later resume)
    #[arg(long)]
    max_points: Option<usize>,
    /// Recompute the grid points that failed in an earlier run
    #[arg(long)]
    retry_failed: bool,
    /// Fit --obs and/or the --fit-* constraints across every model of a computed grid directory
    #[arg(long)]
    fit_grid: Option<String>,
    /// Print every Newton iteration
    #[arg(short, long)]
    verbose: bool,
}

/// Physics options from the command line.
fn physics_options(args: &Args) -> Result<PhysicsOptions> {
    if args.post_ms_physics {
        return Ok(PhysicsOptions::post_main_sequence());
    }
    if args.red_giant {
        return Ok(PhysicsOptions::red_giant());
    }
    let keys = |all: &[&str]| all.join(", ");
    Ok(PhysicsOptions {
        eos: EosChoice::from_key(&args.eos)
            .with_context(|| format!("--eos must be one of {}", keys(&EosChoice::ALL.map(|c| c.key()))))?,
        opacity: OpacityChoice::from_key(&args.opacity)
            .with_context(|| format!("--opacity must be one of {}", keys(&OpacityChoice::ALL.map(|c| c.key()))))?,
        atmosphere: AtmosphereChoice::from_key(&args.atmosphere).with_context(|| {
            format!("--atmosphere must be one of {}", keys(&AtmosphereChoice::ALL.map(|c| c.key())))
        })?,
        neutrinos: args.neutrinos,
    })
}

/// Primordial helium Y_p and enrichment ΔY/ΔZ of the "helium follows
/// metallicity" mode (MIST, Choi et al. 2016, §3.1; docs/physics/10).
const Y_PRIMORDIAL: f64 = 0.249;
const DY_DZ: f64 = 1.5;

/// X for a given Z with Y = Y_p + (ΔY/ΔZ) Z.
fn x_from_z(z: f64) -> f64 {
    1.0 - (Y_PRIMORDIAL + DY_DZ * z) - z
}

struct Printer {
    verbose: bool,
}

impl SolveControl for Printer {
    fn report(&mut self, event: SolveEvent) {
        match event {
            SolveEvent::Stage(s) => eprintln!("» {s}"),
            SolveEvent::Iteration { iter, max_correction, residual, damping } if self.verbose => {
                eprintln!("   it {iter:3}  max|Δy| = {max_correction:9.3e}  max|F| = {residual:9.3e}  λ = {damping:.3}")
            }
            _ => {}
        }
    }
}

fn print_summary(m: &StarModel) {
    let g = &m.globals;
    println!(
        "M = {:.3} M☉   X = {:.4}  Y = {:.4}  Z = {:.4}   α_MLT = {}",
        g.mass,
        m.params.x,
        m.params.y(),
        m.params.z,
        m.params.alpha_mlt
    );
    println!("  R      = {:.4} R☉", g.radius);
    println!("  L      = {:.4} L☉", g.luminosity);
    println!("  T_eff  = {:.0} K   log g = {:.3}", g.teff, g.log_g);
    println!("  T_c    = {:.4e} K   ρ_c = {:.4e} g/cm³   P_c = {:.4e} dyn/cm²", g.tc, g.rhoc, g.pc);
    println!("  gravitational redshift v_z = GM/(Rc) = {:.0} m/s", g.grav_redshift_m_s);
    println!(
        "  energy: pp {:.1}%  CNO {:.1}%  3α {:.2}%  ¹²C(α,γ) {:.2}%",
        100.0 * g.frac_pp,
        100.0 * g.frac_cno,
        100.0 * g.frac_3a,
        100.0 * g.frac_ca
    );
    if g.c_c + g.o_c > 1e-6 {
        let ratio = if g.o_c > 0.0 { format!("{:.3}", g.c_c / g.o_c) } else { "∞".into() };
        println!(
            "  centre: X = {:.4}, Y = {:.4}, carbon {:.4}, oxygen {:.4} (from helium burning), C/O = {ratio}",
            g.x_c, g.y_c, g.c_c, g.o_c
        );
    }
    if g.conv_core_q > 0.0 {
        println!("  convective core: m/M = {:.4}, r/R = {:.4}", g.conv_core_q, g.conv_core_r);
        if m.params.alpha_ov > 0.0 {
            println!(
                "  mixed core (α_ov = {}): m/M = {:.4}, r/R = {:.4}",
                m.params.alpha_ov, g.mixed_core_q, g.mixed_core_r
            );
        }
    } else {
        println!("  radiative core");
    }
    match (g.conv_env_base_r, g.conv_env_base_q) {
        (Some(r), Some(q)) => println!("  convective envelope base: r/R = {r:.4}, m/M = {q:.6}"),
        _ => println!("  no convective envelope"),
    }
    println!(
        "  zones: {}",
        m.zones.iter().map(|z| format!("[r/R {:.4}–{:.4}]", z.r_inner, z.r_outer)).collect::<Vec<_>>().join(" ")
    );
    println!(
        "  seismic: Δν = {:.2} μHz (asymptotic), {:.2} μHz (scaling); ν_max = {:.0} μHz (scaling)",
        g.delta_nu_asym_uhz, g.delta_nu_uhz, g.nu_max_uhz
    );
    if g.g_cavities.is_empty() {
        println!("  candidate g-mode cavities: none");
    }
    for c in &g.g_cavities {
        println!(
            "  candidate g-mode cavity ({}): r/R {:.4}–{:.4}, ΔΠ₁ = {:.1} s (asymptotic estimate)",
            c.label(),
            c.r_inner,
            c.r_outer,
            c.delta_pi1_s
        );
    }
    let s = &g.screening;
    if !s.reaction.is_empty() {
        println!("  screening: largest exponent {:.3} ({}, m/M = {:.3})", s.max_exponent, s.reaction, s.q);
    }
    if let Some(w) = s.warning() {
        println!("  warning: {w}");
    }
    if let Some(mode) = &m.pulsation {
        println!(
            "  fundamental radial mode: P = {:.4} h, ω/ω_ac = {:.3} at the photosphere",
            mode.period_s / 3600.0,
            mode.omega_over_ac
        );
        if let Some(w) = mode.cutoff_warning() {
            println!("  warning: {w}");
        }
        for (i, o) in m.overtones.iter().enumerate() {
            match o {
                Some(o) => println!(
                    "  radial overtone {}: P = {:.4} h, P/P₀ = {:.4}",
                    i + 1,
                    o.period_s / 3600.0,
                    o.period_s / mode.period_s
                ),
                None => println!("  radial overtone {}: not found", i + 1),
            }
        }
    }
    if let Some(c) = g.energy_check() {
        println!(
            "  run: total-energy residual {:.2e} (composition term {:.2e}, numerical {:.2e}); fuel accounting {:.5}",
            c.residual, c.composition, c.numerical, c.fuel_ratio
        );
        if c.fuel_by_channel[1..].iter().any(Option::is_some) {
            let f = |v: Option<f64>| v.map_or("–".to_string(), |v| format!("{v:.4}"));
            println!(
                "  run: fuel accounting per channel (fuel × Q / ∫∫ε): H {}, 3α {}, ¹²C(α,γ) {}",
                f(c.fuel_by_channel[0]),
                f(c.fuel_by_channel[1]),
                f(c.fuel_by_channel[2])
            );
        }
        if let Some(run) = &g.run {
            println!("  run: largest screening exponent {:.3}", run.max_screening);
            if run.wind_mass > 0.0 {
                println!(
                    "  wind: initial mass {:.4} M☉, lost {:.4e} M☉ (hydrogen {:.4e} M☉), now Ṁ = {:.3e} M☉/yr; \
                     energy of the lost gas {:.2e} of ∫L dt",
                    m.params.mass,
                    run.wind_mass / stellar_core::constants::M_SUN,
                    run.wind_hydrogen / stellar_core::constants::M_SUN,
                    g.mdot_msun_yr,
                    c.wind
                );
            }
        }
    }
    let r = &g.residuals;
    println!(
        "  checks: virial {:.5}  energy {:.5} (discretisation)  Newton iters {}  max|F| {:.1e}",
        g.virial_ratio,
        g.energy_ratio,
        g.newton_iterations,
        r.max()
    );
    println!(
        "  residuals: continuity {:.1e}  hydrostatic {:.1e}  energy {:.1e}  transport {:.1e}  boundary {:.1e}",
        r.continuity, r.hydrostatic, r.energy, r.transport, r.boundary
    );
    println!("  physics: {}; MLT α = {}", m.physics, m.params.alpha_mlt);
    let s = &g.surface;
    if s.integrated {
        println!(
            "  atmosphere: fit at τ = {:.3}, photosphere at τ = {:.3}, Δr = {:.3e} R, P_ph = {:.4e} dyn/cm²{}",
            s.tau_fit,
            s.tau_ph,
            s.dr / (g.radius * stellar_core::constants::R_SUN),
            s.p_phot,
            if s.convective { ", convective" } else { "" }
        );
    }
    println!("  central degeneracy η_c = {:.3}", g.eta_c);
    if g.j_total > 0.0 {
        println!(
            "  rotation (spherical approximation, illustrative): Ω/Ω_crit = {:.3}, v_eq = {:.1} km/s, J = {:.4e} g cm²/s, \
             E_rot = {:.3e} erg",
            g.omega_frac, g.v_eq_km_s, g.j_total, g.e_rot
        );
    }
    if m.params.mixing.diffusive() {
        let mx = &m.params.mixing;
        let mut parts = vec!["diffusion".to_string()];
        if mx.f_ov > 0.0 {
            parts.push(format!("exponential overshoot f = {}, f₀ = {}", mx.f_ov, mx.f0_ov));
        }
        if mx.f_ov_env > mx.f_ov {
            parts.push(format!("overshoot below the envelope f = {}", mx.f_ov_env));
        }
        if mx.f_ov_pulse > mx.f_ov {
            parts.push(format!("overshoot below pulse convection f = {}", mx.f_ov_pulse));
        }
        if mx.ledoux {
            parts.push(format!("Ledoux, α_sc = {}", mx.alpha_sc));
        }
        if mx.rotational {
            parts.push(format!("rotational mixing f_c = {:.4}, f_μ = {}", mx.f_c, mx.f_mu));
        }
        if mx.settling {
            parts.push("settling".into());
        }
        if mx.alpha_th > 0.0 {
            parts.push(format!("thermohaline α_th = {}", mx.alpha_th));
        }
        println!("  mixing: {}", parts.join(", "));
    }
}

fn main() -> Result<()> {
    let args = Args::parse();
    if let Some(spec) = &args.grid {
        let out = args.out.as_deref().context("--grid needs --out <directory>")?;
        let text = std::fs::read_to_string(spec).with_context(|| format!("reading {spec}"))?;
        let spec = stellar_core::grid::GridSpec::from_json(&text).map_err(anyhow::Error::msg)?;
        let n = spec.validate().map_err(anyhow::Error::msg)?;
        let points = spec.expand().map_err(anyhow::Error::msg)?;
        let invalid = points.iter().filter(|p| p.invalid.is_some()).count();
        eprintln!(
            "grid spec: {n} points{}",
            if invalid > 0 { format!(", {invalid} with invalid parameters") } else { String::new() }
        );
        if points.iter().any(|p| p.physics.is_expensive()) {
            eprintln!("warning: {}", stellar_core::physics::options::COMPUTE_WARNING);
        }
        let opts = grid::GridRunOptions {
            jobs: args.jobs,
            max_points: args.max_points,
            retry_failed: args.retry_failed,
            quiet: false,
        };
        let t0 = Instant::now();
        let s = grid::run_grid(&spec, std::path::Path::new(out), &opts)?;
        eprintln!(
            "grid finished in {:.1}s: {} computed now; {} done, {} failed, {} pending of {}",
            t0.elapsed().as_secs_f64(),
            s.computed,
            s.done,
            s.failed,
            s.pending,
            s.total
        );
        return Ok(());
    }
    if let Some(dir) = &args.fit_grid {
        return observe::fit_grid(&args, std::path::Path::new(dir));
    }
    let options = physics_options(&args)?;
    if options.is_expensive() {
        eprintln!("warning: {}", stellar_core::physics::options::COMPUTE_WARNING);
    }
    let physics = Physics::from_options(&options);
    let x = if args.helium_from_z { x_from_z(args.z) } else { args.x };
    let base = StarParams {
        mass: args.mass,
        x,
        z: args.z,
        alpha_mlt: args.alpha,
        f_cno: args.f_cno,
        n_points: args.points,
        alpha_ov: args.alpha_ov,
        omega: args.omega,
        mixing: MixingParams {
            diffusion: args.diffusion,
            f_ov: args.f_ov,
            f0_ov: args.f0_ov,
            d_ov_min: args.d_ov_min,
            ledoux: args.ledoux,
            alpha_sc: args.alpha_sc,
            rotational: args.rotational_mixing,
            f_c: args.f_c,
            f_mu: args.f_mu,
            settling: args.settling,
            alpha_th: args.thermohaline,
            f_ov_env: args.f_ov_env,
            f_ov_pulse: args.f_ov_pulse,
        },
    };
    base.validate().map_err(anyhow::Error::msg)?;
    let mut ctl = Printer { verbose: args.verbose };

    if let Some(masses) = &args.sweep {
        if masses.is_empty() {
            bail!("--sweep needs at least one mass");
        }
        let mut prev: Option<StarModel> = None;
        println!(
            "{:>8} {:>9} {:>11} {:>8} {:>11} {:>9} {:>7} {:>9} {:>9}",
            "M/M☉", "R/R☉", "L/L☉", "Teff", "Tc", "ρc", "CNO%", "q_cc", "r_env"
        );
        for &m in masses {
            let p = StarParams { mass: m, ..base.clone() };
            let t0 = Instant::now();
            let model = solve_model(&p, &physics, prev.as_ref(), &mut ctl).with_context(|| format!("M = {m}"))?;
            let g = &model.globals;
            println!(
                "{:8.3} {:9.4} {:11.4e} {:8.0} {:11.4e} {:9.3} {:7.2} {:9.4} {:>9}   ({:.2}s)",
                g.mass,
                g.radius,
                g.luminosity,
                g.teff,
                g.tc,
                g.rhoc,
                100.0 * g.frac_cno,
                g.conv_core_q,
                g.conv_env_base_r.map(|r| format!("{r:.4}")).unwrap_or_else(|| "-".into()),
                t0.elapsed().as_secs_f64()
            );
            prev = Some(model);
        }
        return Ok(());
    }

    if args.evolve {
        return evolve(&args, &base, &physics, &mut ctl);
    }

    let t0 = Instant::now();
    let mut model = solve_model(&base, &physics, None, &mut ctl)?;
    eprintln!("solved in {:.2}s", t0.elapsed().as_secs_f64());
    model.pulsation = stellar_core::pulsation::fundamental_mode(&model, None).ok();
    model.overtones = stellar_core::structure::evolve::overtone_modes(&model, args.overtones, &[]);
    if let Some(w) = base.ideal_gas_warning() {
        eprintln!("warning: {w}");
    }
    print_summary(&model);
    if let Some(path) = &args.output {
        std::fs::write(path, profile_csv(&model)).with_context(|| format!("writing {path}"))?;
        eprintln!("profile written to {path}");
    }
    if let Some(path) = &args.json {
        std::fs::write(path, summary_json(&model)).with_context(|| format!("writing {path}"))?;
        eprintln!("summary written to {path}");
    }
    if let Some(degrees) = &args.modes {
        print_modes(&model, degrees, args.full_modes, args.modes_csv.as_deref())?;
    }
    if let Some(path) = &args.light_curve {
        observe::write_light_curve(&args, &model, path)?;
    }
    if args.obs.is_some() {
        observe::fit_static(&args, &model)?;
    }
    Ok(())
}

/// Scan for the modes of the given degrees, print them and optionally write CSV.
fn print_modes(model: &StarModel, degrees: &[u32], full: bool, csv: Option<&str>) -> Result<()> {
    use stellar_core::nonradial::{Approximation, ScanOptions, modes_csv, scan_modes};
    let mut spectra = Vec::new();
    for &l in degrees {
        let approx = if full || l == 0 { Approximation::Full } else { Approximation::Cowling };
        let opts = ScanOptions::default_for(model, l, approx);
        let t0 = Instant::now();
        let s = scan_modes(model, &opts).map_err(anyhow::Error::msg)?;
        println!(
            "\nl = {l} ({} equations): {} modes between {:.2} and {:.1} μHz ({:.2}s)",
            approx.label(),
            s.modes.len(),
            opts.freq_min_uhz,
            opts.freq_max_uhz,
            t0.elapsed().as_secs_f64()
        );
        println!("{:>6} {:>12} {:>12} {:>9} {:>11}", "mode", "ν [μHz]", "period [h]", "C_nl", "inertia");
        for m in &s.modes {
            println!(
                "{:>6} {:12.4} {:12.5} {:9.5} {:11.3e}",
                m.label(),
                m.freq_uhz,
                m.period_s / 3600.0,
                m.ledoux_c,
                m.inertia
            );
        }
        if !s.missing.is_empty() {
            println!("warning: orders not found between the modes listed: {:?}", s.missing);
        }
        spectra.push(s);
    }
    if let Some(path) = csv {
        let pr = &model.profile;
        let omega = (pr.rotating() && pr.omega.len() == pr.len()).then_some(pr.omega.as_slice());
        std::fs::write(path, modes_csv(&spectra, &pr.q, omega)).with_context(|| format!("writing {path}"))?;
        eprintln!("modes written to {path}");
    }
    Ok(())
}

fn evolve(args: &Args, base: &StarParams, physics: &Physics, ctl: &mut Printer) -> Result<()> {
    use stellar_core::{Evolution, EvolutionOptions, EvolutionStep, StopCondition, fmt_age};
    let stop = match args.until.as_str() {
        "tams" => StopCondition::EndOfMainSequence,
        "age" => StopCondition::Age(args.max_age.context("--until age needs --max-age <Gyr>")? * 1e9),
        "max" => StopCondition::AsFarAsPossible,
        "zams" if args.pre_ms => StopCondition::Zams,
        "zams" => bail!("--until zams needs --pre-ms"),
        "he-end" => StopCondition::EndOfCoreHelium,
        "tp" => StopCondition::FirstThermalPulse,
        "c-ign" => StopCondition::CarbonIgnition,
        other => bail!("unknown --until {other} (use tams, age, max, zams, he-end, tp or c-ign)"),
    };
    let wind = if args.wind_evolved {
        stellar_core::Wind::Evolved {
            efficiency: args.wind_efficiency,
            reimers_eta: args.reimers_eta,
            blocker_eta: args.blocker_eta,
            vassiliadis_wood: args.vw_wind,
        }
    } else if args.wind {
        stellar_core::Wind::Standard { efficiency: args.wind_efficiency, reimers_eta: args.reimers_eta }
    } else {
        stellar_core::Wind::Off
    };
    wind.validate().map_err(anyhow::Error::msg)?;
    let base_opts = if args.post_ms { EvolutionOptions::post_main_sequence(stop) } else { EvolutionOptions::default() };
    let mut opts = EvolutionOptions { stop, wind, overtones: args.overtones, ..base_opts };
    if args.no_remesh {
        opts.remesh = None;
    }
    opts.eps_grav_energy |= args.eps_grav_energy;
    opts.mlt_plus_plus |= args.mlt_pp;
    opts.he3_network |= args.he3_network;
    opts.full_network |= args.network;
    if let (Some(a), false) = (args.max_age, matches!(stop, StopCondition::Age(_))) {
        opts.max_age_yr = a * 1e9;
    }
    let t0 = Instant::now();
    let mut evo = if args.pre_ms {
        Evolution::pre_main_sequence(stellar_core::solve_pre_main_sequence(base, physics, ctl)?, opts)
    } else {
        Evolution::new(solve_model(base, physics, None, ctl)?, opts)
    };
    // The run's first model carries the wind rate set by `Evolution::new`.
    let mut track = vec![evo.model.clone()];
    println!(
        "{:>5} {:>11} {:>10} {:>9} {:>10} {:>10} {:>7} {:>8} {:>10} {:>8} {:>7} {:>9} {:>11} {:>8} {:>9}  phase",
        "step",
        "age",
        "dt [yr]",
        "M/M☉",
        "Ṁ [M☉/yr]",
        "L/L☉",
        "Teff",
        "R/R☉",
        "Tc",
        "Xc",
        "q_He",
        "P_fund",
        "pulsator",
        "energy",
        "E-resid"
    );
    let print = |step: usize, m: &StarModel, dt: f64| {
        let g = &m.globals;
        let period = m.pulsation.as_ref().map(|p| format!("{:.4}d", p.period_days())).unwrap_or_else(|| "-".into());
        let puls = stellar_core::pulsation::classify(g.teff, g.luminosity)
            .map(|p| match p {
                stellar_core::pulsation::PulsatorType::DeltaScuti => "δ Sct",
                stellar_core::pulsation::PulsatorType::Cepheid => "Cepheid",
            })
            .unwrap_or("");
        println!(
            "{:5} {:>11} {:10.3e} {:9.5} {:10.3e} {:10.4e} {:7.0} {:8.4} {:10.4e} {:8.5} {:7.4} {:>9} {:>11} {:8.5} {:>9}  {}",
            step,
            fmt_age(g.age_yr),
            dt,
            g.mass,
            g.mdot_msun_yr,
            g.luminosity,
            g.teff,
            g.radius,
            g.tc,
            g.x_c,
            g.he_core_q,
            period,
            puls,
            g.energy_ratio,
            g.energy_check().map(|c| format!("{:.2e}", c.residual)).unwrap_or_else(|| "-".into()),
            g.phase.label()
        );
    };
    print(0, &track[0], 0.0);
    loop {
        match evo.step(physics, ctl)? {
            EvolutionStep::Advanced { dt_yr, .. } => {
                if args.verbose || evo.steps.is_multiple_of(10) {
                    print(evo.steps, &evo.model, dt_yr);
                }
                track.push(evo.model.clone());
            }
            EvolutionStep::Finished(reason) => {
                print(evo.steps, &evo.model, 0.0);
                eprintln!("finished after {} steps in {:.1}s: {reason}", evo.steps, t0.elapsed().as_secs_f64());
                println!();
                print_summary(&evo.model);
                break;
            }
        }
    }
    if let Some(path) = &args.track {
        let refs: Vec<&StarModel> = track.iter().collect();
        std::fs::write(path, stellar_core::output::track_csv(&refs)).with_context(|| format!("writing {path}"))?;
        eprintln!("track written to {path}");
    }
    if let Some(path) = &args.output {
        std::fs::write(path, profile_csv(&evo.model)).with_context(|| format!("writing {path}"))?;
        eprintln!("final profile written to {path}");
    }
    if let Some(path) = &args.light_curve {
        observe::write_light_curve(args, &evo.model, path)?;
    }
    if args.obs.is_some() || args.fit_teff.is_some() || args.fit_logl.is_some() || args.fit_logg.is_some() {
        observe::fit_track(args, &track)?;
    }
    Ok(())
}
