//! Post-main-sequence validation run (plans 5.V, P.13, P.10, P.11): one track
//! with the red-giant physics and the post-main-sequence options, from the ZAMS
//! to the given stop, with one line per model on stdout and the track in a CSV
//! file. At the end a summary of the quantities of the acceptance table of
//! stage 9 (`docs/execution-plan.md`) against the reference values of the SSE
//! fits (Hurley, Pols & Tout 2000; `tools/sse_reference`).
//!
//! `cargo run --release -p stellar-core --example post_ms_validation -- \
//!     <mass> <n_points> <stop: tip|he-ign|he-end|tp|c-ign|max> [options] [out.csv]`
//!
//! `tip` stops at helium ignition in a degenerate core (the flash is not
//! followed). `he-ign` stops at the first L_He ≥ 10 L☉, including quiet ignition. Composition X = 0.70, Z = 0.02,
//! α_MLT = 2.02 (the validation set of plan 7.9). Options:
//!
//! * `nocoulomb`: EOS without the Coulomb corrections (plan P.2);
//! * `eqnet`, `he3net`: pp and CNO in equilibrium, or only ³He out of it,
//!   instead of the full network (plan P.6);
//! * `x=<X>`, `z=<Z>`: composition;
//! * `ov=<α_ov>`: step overshoot of the convective core;
//! * `mlt=<α_MLT>`, `f0=<f₀>`: mixing length and overshoot reference offset;
//! * `profiles=<path>`: separate post-MS profile CSV for shell and boundary checks;
//! * `fenv=<f>`: exponential overshoot below the convective envelope (plan
//!   P.16), which switches to mixing by diffusion;
//! * `fpdcz=<f>`: the same at the base of the convective zone of a thermal
//!   pulse;
//! * `diffusion`: diffusion without requiring additional mixing processes;
//! * `settling`: gravitational settling of helium and metals (plan 8.5);
//! * `fca=<f>`: multiplier of the ¹²C(α,γ) rate (1: CF88);
//! * `keep=<dir>`: store a checkpoint at the start of every phase there;
//! * `grey`: integrated grey atmosphere instead of Krishna Swamy (plan P.7);
//! * `wind`: the evolved-star wind (plans P.12, P.16); `vw`: with Vassiliadis &
//!   Wood instead of Blöcker on the AGB;
//! * `mltpp`: MLT++ (plan P.17);
//! * `nopred`, `cpform`: without predictive mixing, with the c_P form of
//!   ε_grav (diagnostics); `maxsteps=<n>`: step limit;
//! * `dx=<ΔX>`, `dlog=<Δ ln>`: time-step targets (defaults 0.01, 0.02; Δ ln is
//!   doubled after the main sequence);
//! * `dxs=<ΔX>`: limit in burning shells (default 0.1; 0: `dx` everywhere);
//! * `mdl=`, `mdt=`, `mdy=`, `mdrho=`: mesh criteria (share of the luminosity,
//!   Δ ln T, ΔY and Δ ln ρ per interval);
//! * `verbose`: print every Newton iteration;
//! * `ckpt=<file.json>`: write a checkpoint every 25 steps and resume from it
//!   if it exists (the solution is rebuilt from the profile).
//!
//! Inside the instability strip in core helium burning the fundamental radial
//! period is printed (`# strip: …`).

use std::io::Write;
use std::time::Instant;

use stellar_core::physics::mass_loss::{REIMERS_ETA_DEFAULT, Wind};
use stellar_core::physics::nuclear::AnalyticNuclear;
use stellar_core::physics::options::{AtmosphereChoice, PhysicsOptions};
use stellar_core::pulsation;
use stellar_core::structure::evolve::{FlashTreatment, HELIUM_IGNITION_LSUN, X_EXHAUSTED};
use stellar_core::structure::model::MixingParams;
use stellar_core::{
    Evolution, EvolutionOptions, EvolutionStep, NoControl, Phase, Physics, SolveControl, SolveEvent, StarModel,
    StarParams, StopCondition, solve_model,
};

/// SSE reference values at Z = 0.02 (tools/sse_reference, driver output of
/// 2026-12-12): M, t_MS [Myr], L_HeI [L☉], L_ZAHB/L_HeB [L☉], t_He [Myr],
/// M_c,HeI [M☉].
const SSE: [(f64, f64, f64, f64, f64, f64); 9] = [
    (0.8, 26518.0, 2775.2, 52.283, 132.02, 0.4774),
    (1.0, 11003.0, 2751.6, 57.991, 131.51, 0.4767),
    (1.5, 2729.2, 2693.2, 65.009, 131.59, 0.4750),
    (2.0, 1164.2, 244.08, 40.036, 292.85, 0.3185),
    (2.5, 619.37, 387.81, 70.007, 166.20, 0.3732),
    (3.0, 377.54, 630.56, 129.94, 91.150, 0.4506),
    (5.0, 104.02, 3130.8, 1145.1, 15.429, 0.8636),
    (10.0, 24.288, 25126.0, 14488.0, 2.7565, 2.1960),
    (15.0, 12.600, 69862.0, 81305.0, 1.3823, 3.7969),
];

/// The options without and with a value.
const FLAGS: [&str; 12] = [
    "nocoulomb",
    "grey",
    "wind",
    "vw",
    "mltpp",
    "nopred",
    "cpform",
    "eqnet",
    "he3net",
    "settling",
    "verbose",
    "diffusion",
];
const VALUES: [&str; 19] = [
    "x", "z", "ov", "fenv", "fpdcz", "fca", "keep", "maxsteps", "dx", "dlog", "dxs", "ckpt", "mdl", "mdt", "mdy",
    "mdrho", "profiles", "mlt", "f0",
];

/// Prints every Newton iteration (option `verbose`).
struct Verbose(bool);

impl SolveControl for Verbose {
    fn report(&mut self, e: SolveEvent) {
        if self.0
            && let SolveEvent::Iteration { iter, max_correction, residual, damping } = e
        {
            println!(
                "#   iteration {iter}: correction {max_correction:.2e}, residual {residual:.2e}, damping {damping:.2}"
            );
        }
    }
}

fn cpu_s() -> f64 {
    let s = std::fs::read_to_string("/proc/self/stat").unwrap_or_default();
    let f: Vec<&str> = s.rsplit(')').next().unwrap_or("").split_whitespace().collect();
    let v = |i: usize| f.get(i).and_then(|v| v.parse::<f64>().ok()).unwrap_or(0.0);
    (v(11) + v(12)) / 100.0
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mass: f64 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(1.0);
    let n_points: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(400);
    let stop_key = args.get(3).map(String::as_str).unwrap_or("tip");
    let nocoulomb = args.iter().any(|a| a == "nocoulomb");
    let grey = args.iter().any(|a| a == "grey");
    let wind = args.iter().any(|a| a == "wind");
    let kv = |key: &str| args.iter().find_map(|a| a.strip_prefix(&format!("{key}=")).map(str::to_string));
    let dx: Option<f64> = kv("dx").and_then(|v| v.parse().ok());
    let dlog: Option<f64> = kv("dlog").and_then(|v| v.parse().ok());
    let ckpt = kv("ckpt");
    let out = args
        .iter()
        .skip(4)
        .find(|a| !a.contains('=') && a.ends_with(".csv"))
        .cloned()
        .unwrap_or_else(|| "post_ms.csv".into());

    // An option that is not known would be ignored without a word.
    for a in args.iter().skip(4) {
        let known = match a.split_once('=') {
            Some((key, value)) => {
                VALUES.contains(&key) && (matches!(key, "ckpt" | "keep" | "profiles") || value.parse::<f64>().is_ok())
            }
            None => FLAGS.contains(&a.as_str()) || a.ends_with(".csv"),
        };
        assert!(known, "unknown option {a}");
    }

    let stop = match stop_key {
        "tip" | "max" | "he-ign" => StopCondition::AsFarAsPossible,
        "he-end" => StopCondition::EndOfCoreHelium,
        "tp" => StopCondition::FirstThermalPulse,
        "c-ign" => StopCondition::CarbonIgnition,
        other => panic!("unknown stop {other}"),
    };
    let mut opts = EvolutionOptions { pulsation: false, ..EvolutionOptions::post_main_sequence(stop) };
    if stop_key == "tip" {
        opts.helium_flash = FlashTreatment::Stop;
    }
    if let Some(v) = dx {
        opts.dx_max = v;
    }
    if let Some(v) = dlog {
        opts.dlog_target = v;
        opts.dlog_target_post_ms = Some(2.0 * v);
    }
    if let Some(v) = kv("dxs").and_then(|v| v.parse::<f64>().ok()) {
        opts.dx_shell_max = (v > 0.0).then_some(v);
    }
    if let Some(o) = opts.remesh.as_mut() {
        for (key, v) in [("mdl", &mut o.dl), ("mdt", &mut o.dlnt), ("mdy", &mut o.dy), ("mdrho", &mut o.dlnrho)] {
            if let Some(x) = kv(key).and_then(|v| v.parse().ok()) {
                *v = x;
            }
        }
    }
    if args.iter().any(|a| a == "mltpp") {
        opts.mlt_plus_plus = true;
    }
    // Diagnostics: switch single post-MS options off.
    if args.iter().any(|a| a == "nopred") {
        opts.predictive_mixing = false;
    }
    if args.iter().any(|a| a == "cpform") {
        opts.eps_grav_energy = false;
    }
    if let Some(n) = kv("maxsteps").and_then(|v| v.parse::<usize>().ok()) {
        opts.max_steps = n;
    }
    if wind {
        opts.wind = Wind::Evolved {
            efficiency: 1.0,
            reimers_eta: REIMERS_ETA_DEFAULT,
            blocker_eta: 0.05,
            vassiliadis_wood: args.iter().any(|a| a == "vw"),
        };
    }
    if args.iter().any(|a| a == "eqnet" || a == "he3net") {
        opts.full_network = false;
        opts.he3_network = args.iter().any(|a| a == "he3net");
    }
    let keep = kv("keep");
    let mut po = PhysicsOptions::post_main_sequence();
    if nocoulomb {
        po = PhysicsOptions::red_giant();
    }
    if grey {
        po.atmosphere = AtmosphereChoice::IntegratedGrey;
    }
    let mut physics = Physics::from_options(&po);
    if let Some(f) = kv("fca").and_then(|v| v.parse().ok()) {
        physics.nuclear = Box::new(AnalyticNuclear { f_c_alpha: f });
    }
    let params = StarParams {
        mass,
        x: kv("x").and_then(|v| v.parse().ok()).unwrap_or(0.70),
        z: kv("z").and_then(|v| v.parse().ok()).unwrap_or(0.02),
        alpha_mlt: kv("mlt").map_or(2.02, |v| v.parse().unwrap()),
        n_points,
        alpha_ov: kv("ov").and_then(|v| v.parse().ok()).unwrap_or(0.0),
        mixing: MixingParams {
            diffusion: args.iter().any(|a| a == "diffusion"),
            f0_ov: kv("f0").map_or_else(|| MixingParams::default().f0_ov, |v| v.parse().unwrap()),
            f_ov_env: kv("fenv").map_or(0.0, |v| v.parse().expect("fenv=<number>")),
            f_ov_pulse: kv("fpdcz").map_or(0.0, |v| v.parse().expect("fpdcz=<number>")),
            settling: args.iter().any(|a| a == "settling"),
            ..Default::default()
        },
        ..StarParams::sun()
    };
    println!("# {mass} M☉, {n_points} points, stop {stop_key}; {}", physics.describe());
    println!("# overshoot {}, {:?}", params.alpha_ov, params.mixing);

    let mut profiles = kv("profiles").map(|path| {
        assert_ne!(path, out);
        let mut file = std::io::BufWriter::new(std::fs::File::create_new(path).expect("new profile CSV"));
        writeln!(file, "step,k,m_sun,r_cm,X,Y,eps_H,convective,nabla_rad,nabla_ad,hp_cm,D_ov_cm2_s").unwrap();
        file
    });
    let t0 = Instant::now();
    let resumed = ckpt.as_deref().and_then(load_checkpoint);
    let (mut evo, mut track, mut csv) = if let Some((mut model, dt, r_zams, steps)) = resumed {
        // Mixing options may change at a checkpoint (`fenv=` from the first pulse on).
        model.params.mixing = params.mixing;
        if kv("mlt").is_some() {
            model.params.alpha_mlt = params.alpha_mlt;
        }
        println!("# resumed from checkpoint at step {steps}, age {:.6e} yr", model.globals.age_yr);
        let mut evo = Evolution::resume(model.clone(), dt, r_zams, opts);
        evo.steps = steps;
        let csv = std::fs::OpenOptions::new().create(true).append(true).open(&out).expect("csv");
        (evo, vec![model], csv)
    } else {
        let analytic = solve_model(&params, &Physics::analytic(), None, &mut NoControl).expect("analytic ZAMS");
        let zams = solve_model(&params, &physics, Some(&analytic), &mut NoControl).expect("ZAMS");
        let evo = Evolution::new(zams.clone(), opts);
        (evo, vec![zams], std::fs::File::create(&out).expect("csv"))
    };
    if csv.metadata().expect("CSV metadata").len() == 0 {
        writeln!(
            csv,
            "step,age_yr,dt_yr,phase,L,Teff,R,M,Mc_He,Mc_CO,L_H,L_He,Tc,rho_c,eta_c,X_c,Y_c,C_c,O_c,points,iterations,cpu_s,accel_ratio,dPi1_s,q_conv_core,q_env_base,T_max,m_Tmax,C_s,N_s,O_s,He3_s,Y_s,N14_c,Ne22_c,Ne20_c,E_resid"
        )
        .unwrap();
    }
    let mut verbose = Verbose(args.iter().any(|a| a == "verbose"));
    let reason = loop {
        if stop_key == "he-ign"
            && evo.model.globals.x_c < X_EXHAUSTED
            && evo.model.globals.l_he_lsun >= HELIUM_IGNITION_LSUN
        {
            break "helium ignition".to_string();
        }
        let c = cpu_s();
        match evo.step(&physics, &mut verbose) {
            Ok(EvolutionStep::Advanced { dt_yr, .. }) => {
                let m = evo.model.clone();
                let g = &m.globals;
                let p = &m.profile;
                let (surface, centre) = (p.net_at(p.len() - 1), p.net_at(0));
                // Fundamental radial mode inside the instability strip.
                if g.phase == Phase::CoreHelium
                    && let Some(kind) = pulsation::classify(g.teff, g.luminosity)
                    && let Ok(mode) = pulsation::fundamental_mode(&m, None)
                {
                    println!(
                        "# strip: {kind:?} age {:.6e} yr, Y_c {:.4}, log T_eff {:.4}, log L {:.4}, R {:.2} R☉, M {:.3} M☉, P0 {:.4} d",
                        g.age_yr,
                        g.y_c,
                        g.teff.log10(),
                        g.luminosity.log10(),
                        g.radius,
                        g.mass,
                        mode.period_s / 86400.0
                    );
                }
                let k_tmax = (0..p.len()).fold(0, |a, k| if p.t[k] > p.t[a] { k } else { a });
                let (t_max, m_tmax) = (p.t[k_tmax], p.q[k_tmax] * g.mass);
                let line = format!(
                    "{},{:.6e},{:.3e},{:?},{:.5e},{:.1},{:.5e},{:.5},{:.5},{:.5},{:.4e},{:.4e},{:.4e},{:.4e},{:.3},{:.4e},{:.4e},{:.4e},{:.4e},{},{},{:.2},{:.2e},{:.1},{:.5},{:.5},{:.4e},{:.5},{:.4e},{:.4e},{:.4e},{:.4e},{:.4},{:.3e},{:.3e},{:.3e},{:.2e}",
                    evo.steps,
                    g.age_yr,
                    dt_yr,
                    g.phase,
                    g.luminosity,
                    g.teff,
                    g.radius,
                    g.mass,
                    g.he_core_q * g.mass,
                    g.co_core_q * g.mass,
                    g.l_h_lsun,
                    g.l_he_lsun,
                    g.tc,
                    g.rhoc,
                    g.eta_c,
                    g.x_c,
                    g.y_c,
                    g.c_c,
                    g.o_c,
                    m.profile.len(),
                    g.newton_iterations,
                    cpu_s() - c,
                    g.accel_ratio,
                    g.g_cavities.first().map(|c| c.delta_pi1_s).unwrap_or(0.0),
                    g.conv_core_q,
                    g.conv_env_base_q.unwrap_or(1.0),
                    t_max,
                    m_tmax,
                    surface[0],
                    surface[1],
                    surface[2],
                    p.x_he3.last().unwrap(),
                    p.y.last().unwrap(),
                    centre[1],
                    centre[4],
                    centre[3],
                    g.energy_check().map(|e| e.residual).unwrap_or(0.0)
                );
                writeln!(csv, "{line}").unwrap();
                if let Some(e) = &evo.last_failure {
                    println!("# step {}: a failed attempt, {e}", evo.steps);
                }
                if evo.steps.is_multiple_of(10) || g.phase != track.last().unwrap().globals.phase {
                    println!("{line}");
                }
                if let Some(dir) = keep.as_deref()
                    && g.phase != track.last().unwrap().globals.phase
                {
                    let path = format!("{dir}/{mass}_{:?}_{}.json", g.phase, evo.steps);
                    save_checkpoint(&path, &m, evo.dt_yr, evo.r_zams(), evo.steps);
                }
                if let Some(path) = ckpt.as_deref()
                    && evo.steps.is_multiple_of(25)
                {
                    save_checkpoint(path, &m, evo.dt_yr, evo.r_zams(), evo.steps);
                }
                if let Some(file) = &mut profiles
                    && g.x_c < X_EXHAUSTED
                {
                    // Coefficients on the accepted profile, before the next
                    // step's predictive extension and helium flux limit.
                    let mixing = stellar_core::structure::mixing::coefficients(p, &m.zones, &m.params, None);
                    for k in 0..p.len() {
                        writeln!(
                            file,
                            "{},{k},{:.10e},{:.8e},{:.8e},{:.8e},{:.8e},{},{:.8e},{:.8e},{:.8e},{:.8e}",
                            evo.steps,
                            p.q[k] * g.mass,
                            p.r[k],
                            p.x[k],
                            p.y[k],
                            p.eps_pp[k] + p.eps_cno[k],
                            p.convective[k],
                            p.nabla_rad[k],
                            p.nabla_ad[k],
                            p.hp[k],
                            mixing.d_ov[k]
                        )
                        .unwrap();
                    }
                }
                track.push(m);
            }
            Ok(EvolutionStep::Finished(r)) => break r,
            Err(e) => break format!("error: {e}"),
        }
    };
    if let Some(file) = &mut profiles {
        file.flush().expect("flush profile CSV");
    }
    let elapsed = t0.elapsed().as_secs_f64();
    println!("# stop after {} steps ({:.0} s wall, {:.0} s CPU): {reason}", evo.steps, elapsed, cpu_s());
    summary(mass, &track);
}

/// Checkpoint: the model with its solution and L scale (not serialised with
/// the model), the next time step, the ZAMS radius and the step count.
#[derive(serde::Serialize, serde::Deserialize)]
struct Checkpoint {
    model: StarModel,
    solution: Vec<f64>,
    l_scale: f64,
    dt_yr: f64,
    r_zams: f64,
    steps: usize,
}

fn save_checkpoint(path: &str, m: &StarModel, dt_yr: f64, r_zams: f64, steps: usize) {
    let c = Checkpoint { model: m.clone(), solution: m.solution.clone(), l_scale: m.l_scale, dt_yr, r_zams, steps };
    let tmp = format!("{path}.tmp");
    if std::fs::write(&tmp, serde_json::to_vec(&c).unwrap()).is_ok() {
        let _ = std::fs::rename(&tmp, path);
    }
}

fn load_checkpoint(path: &str) -> Option<(StarModel, f64, f64, usize)> {
    let c: Checkpoint = serde_json::from_slice(&std::fs::read(path).ok()?).ok()?;
    let mut m = c.model;
    m.solution = c.solution;
    m.l_scale = c.l_scale;
    Some((m, c.dt_yr, c.r_zams, c.steps))
}

fn summary(mass: f64, track: &[StarModel]) {
    let reference = SSE.iter().find(|r| (r.0 - mass).abs() < 1e-9);
    let g = |m: &StarModel| m.globals.clone();
    let lsun = |m: &StarModel| m.globals.luminosity;
    // A resumed segment can start long after the events being measured.
    let start = &track[0].globals;
    let includes_ms = start.x_c >= X_EXHAUSTED;
    if includes_ms && let Some(m) = track.iter().find(|m| m.globals.x_c < X_EXHAUSTED) {
        let r = reference.map(|r| format!(" (SSE {:.1} Myr)", r.1)).unwrap_or_default();
        println!("end of main sequence: {:.1} Myr{r}", m.globals.age_yr / 1e6);
    }
    // Helium ignition: first model with L_He ≥ 10 L☉.
    if (includes_ms
        || (matches!(start.phase, Phase::ShellHydrogen | Phase::RedGiant) && start.l_he_lsun < HELIUM_IGNITION_LSUN))
        && let Some((i, m)) = track
            .iter()
            .enumerate()
            .find(|(_, m)| m.globals.x_c < X_EXHAUSTED && m.globals.l_he_lsun >= HELIUM_IGNITION_LSUN)
    {
        let r = reference
            .map(|r| format!(" (SSE: L {:.0} L☉, log L {:.3}, M_c {:.4} M☉)", r.2, r.2.log10(), r.5))
            .unwrap_or_default();
        let gm = g(m);
        println!(
            "helium ignition at {:.4} Gyr (model {i}): L {:.1} L☉, log L {:.3}, M_c {:.4} M☉, η_c {:.2}, T_eff {:.0} K{r}",
            gm.age_yr / 1e9,
            lsun(m),
            lsun(m).log10(),
            gm.he_core_q * gm.mass,
            gm.eta_c,
            gm.teff
        );
        if includes_ms {
            let tip = track[..=i].iter().filter(|s| s.globals.x_c < X_EXHAUSTED).map(lsun).fold(0.0, f64::max);
            println!("maximum post-MS luminosity through ignition: L {:.1} L☉ (log {:.3})", tip, tip.log10());
        }
    }
    // Flash and quiescent core helium burning.
    let flash: Vec<&StarModel> = track.iter().filter(|m| m.globals.phase == Phase::HeliumFlash).collect();
    if let (Some(a), Some(b)) = (flash.first(), flash.last())
        && flash.len() > 1
    {
        let peak = flash.iter().map(|m| m.globals.l_he_lsun).fold(0.0, f64::max);
        let accel = flash.iter().map(|m| m.globals.accel_ratio).fold(0.0, f64::max);
        println!(
            "helium flash: {} models over {:.3} Myr, peak L_He {:.3e} L☉, largest r̈/(Gm/r²) {:.1e} (P.10 check: < 10⁻³)",
            flash.len(),
            (b.globals.age_yr - a.globals.age_yr) / 1e6,
            peak,
            accel
        );
    }
    let core_he: Vec<&StarModel> = track.iter().filter(|m| m.globals.phase == Phase::CoreHelium).collect();
    if let (Some(a), Some(b)) = (core_he.first(), core_he.last()) {
        let r =
            reference.map(|r| format!(" (SSE: L_ZAHB/L_HeB {:.1} L☉, t_He {:.2} Myr)", r.3, r.4)).unwrap_or_default();
        println!(
            "core helium burning: start L {:.1} L☉, T_eff {:.0} K, M_c {:.4}; duration {:.2} Myr; end X_C {:.3}, X_O {:.3}{r}",
            lsun(a),
            a.globals.teff,
            a.globals.he_core_q * a.globals.mass,
            (b.globals.age_yr - a.globals.age_yr) / 1e6,
            b.globals.c_c,
            b.globals.o_c
        );
    }
    if let Some(m) = track.iter().find(|m| m.globals.phase == Phase::ThermallyPulsingAgb) {
        println!(
            "first thermal pulse at {:.4} Gyr: M_He-core {:.4} M☉, M_CO-core {:.4} M☉, L {:.0} L☉",
            m.globals.age_yr / 1e9,
            m.globals.he_core_q * m.globals.mass,
            m.globals.co_core_q * m.globals.mass,
            lsun(m)
        );
    }
    if let Some(last) = track.last()
        && let Some(e) = last.globals.energy_check()
    {
        println!(
            "energy check: residual {:.3e} (composition {:.3e}, numerical {:.3e})",
            e.residual, e.composition, e.numerical
        );
    }
}
