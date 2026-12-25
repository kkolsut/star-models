//! Stage 9, physics after the ZAMS: the pieces that can be tested with the
//! analytic physics in seconds, and (ignored, minutes each) regression runs
//! with the full physics (plan P.18).

use stellar_core::physics::options::PhysicsOptions;
use stellar_core::structure::evolve::{X_EXHAUSTED, he_core_mass_interpolated};
use stellar_core::{
    Evolution, EvolutionOptions, EvolutionStep, NoControl, Phase, Physics, StarModel, StarParams, StopCondition,
    solve_model,
};

fn evolve(start: Evolution, physics: &Physics, until: &dyn Fn(&StarModel) -> bool) -> (Vec<StarModel>, String) {
    let mut evo = start;
    let mut models = vec![evo.model.clone()];
    loop {
        if until(&evo.model) {
            return (models, "reached".into());
        }
        match evo.step(physics, &mut NoControl).unwrap() {
            EvolutionStep::Advanced { .. } => models.push(evo.model.clone()),
            EvolutionStep::Finished(r) => return (models, r),
        }
    }
}

/// Plan P.4: a subgiant (analytic physics) followed over 0.4 Gyr of shell
/// burning with the steps of the post-main-sequence options, in which the
/// hydrogen shell burns in its own moving frame, and with steps five times
/// smaller: the same core mass to 2% (first order in the step) and luminosity to 1%.
#[test]
fn moving_shell_allows_long_steps() {
    let physics = Physics::analytic();
    let zams = solve_model(&StarParams { n_points: 400, ..StarParams::sun() }, &physics, None, &mut NoControl).unwrap();
    let opts =
        EvolutionOptions { pulsation: false, ..EvolutionOptions::post_main_sequence(StopCondition::AsFarAsPossible) };
    let (ms, _) = evolve(Evolution::new(zams, opts), &physics, &|m| m.globals.he_core_q > 0.03);
    let start = ms.last().unwrap();
    assert!(start.globals.x_c < X_EXHAUSTED);
    let run = |f: f64| {
        let o = EvolutionOptions {
            stop: StopCondition::Age(start.globals.age_yr + 4e8),
            dx_shell_max: opts.dx_shell_max.map(|v| v * f),
            dlog_target_post_ms: opts.dlog_target_post_ms.map(|v| v * f),
            dm_core_max: opts.dm_core_max * f,
            ..opts
        };
        let e = Evolution::resume(start.clone(), 1e6, ms[0].globals.radius, o);
        let (m, reason) = evolve(e, &physics, &|_| false);
        assert!(reason.contains("target age"), "{reason}");
        (m.len() - 1, m.last().unwrap().clone())
    };
    let ((n1, a), (n2, b)) = (run(1.0), run(0.2));
    let (ma, mb) = (he_core_mass_interpolated(&a), he_core_mass_interpolated(&b));
    let (la, lb) = (a.globals.luminosity, b.globals.luminosity);
    eprintln!("default: {n1} steps, M_c {ma:.5}, L {la:.5}; 1/5: {n2} steps, M_c {mb:.5}, L {lb:.5}");
    assert!((ma / mb - 1.0).abs() < 0.02 && (la / lb - 1.0).abs() < 0.01);
    assert!(n2 > 3 * n1, "{n2} vs {n1}");
}

/// Relative difference within `tol`, printed either way.
fn pin(name: &str, value: f64, expected: f64, tol: f64) {
    let d = value / expected - 1.0;
    eprintln!("  {name}: {value:.6e} (pinned {expected:.6e}, {d:+.2e})");
    assert!(d.abs() < tol, "{name}: {value} against {expected}");
}

/// Regression pin (plan P.18): the helium flash of 1 M☉ (400 points, no
/// overshoot, X = 0.70, Z = 0.02, α_MLT = 2.02) from the model stored at helium
/// ignition (`tests/data/rgb_tip_1msun.json`, L_He = 10 L☉, step 1417 of the
/// validation run of 2026-12-24) over the peak of L_He.
///
/// `cargo test --release -p stellar-core --test post_ms -- --ignored flash --nocapture`
/// (about 10 minutes)
#[test]
#[ignore = "about 10 minutes"]
fn helium_flash_of_one_solar_mass() {
    #[derive(serde::Deserialize)]
    struct Checkpoint {
        model: StarModel,
        solution: Vec<f64>,
        l_scale: f64,
        dt_yr: f64,
        r_zams: f64,
    }
    let c: Checkpoint = serde_json::from_str(include_str!("data/rgb_tip_1msun.json")).unwrap();
    let mut start = c.model;
    start.solution = c.solution;
    start.l_scale = c.l_scale;
    let physics = Physics::from_options(&PhysicsOptions::post_main_sequence());
    let opts =
        EvolutionOptions { pulsation: false, ..EvolutionOptions::post_main_sequence(StopCondition::EndOfCoreHelium) };
    let m_c = he_core_mass_interpolated(&start);
    let mut evo = Evolution::resume(start, c.dt_yr, c.r_zams, opts);
    let (mut peak, mut m_ignition, mut accel, mut shell) = (0.0, 0.0, 0.0_f64, (0.0, 0.0));
    loop {
        let step = evo.step(&physics, &mut NoControl).unwrap();
        assert!(matches!(step, EvolutionStep::Advanced { .. }), "{step:?}");
        let (g, p) = (&evo.model.globals, &evo.model.profile);
        assert_eq!(g.phase, Phase::HeliumFlash);
        accel = accel.max(g.accel_ratio);
        if g.l_he_lsun > peak {
            peak = g.l_he_lsun;
            let k = (0..p.len()).fold(0, |a, k| if p.t[k] > p.t[a] { k } else { a });
            m_ignition = p.q[k] * g.mass;
            // The convective shell above the burning layer.
            let z = evo.model.zones.iter().find(|z| z.q_outer > p.q[k]).unwrap();
            shell = (z.q_inner, z.q_outer);
        } else if g.l_he_lsun < 0.1 * peak {
            break;
        }
    }
    let p = &evo.model.profile;
    let alternating = (1..p.len() - 1).filter(|&k| p.l[k - 1] * p.l[k] < 0.0 && p.l[k] * p.l[k + 1] < 0.0).count();
    eprintln!("{} steps, acceleration {accel:.1e}, convective shell {shell:?}, {alternating} alternating", evo.steps);
    // Ignition off-centre, one convective shell from there almost to the edge of
    // the core, hydrostatic to far better than 10⁻³ (plan P.10).
    assert!(accel < 1e-4, "{accel}");
    assert!(alternating < 3, "L alternates from point to point at {alternating} points");
    pin("helium-core mass [M☉]", m_c, 0.4704, 2e-3);
    pin("peak L_He [L☉]", peak, 3.06e9, 0.05);
    pin("mass of the ignition layer [M☉]", m_ignition, 0.17767, 0.02);
    pin("outer edge of the convective shell [m/M]", shell.1, 0.4443, 0.02);
}

/// Regression pin (plan P.18): 3 M☉ with step overshoot α_ov = 0.2 from the ZAMS
/// to the end of core helium burning (400 points). Reference: MIST v1.2 at the
/// same Z (`docs/measurements/post-ms-validation.md`).
///
/// `cargo test --release -p stellar-core --test post_ms -- --ignored three --nocapture`
/// (about 20 minutes)
#[test]
#[ignore = "about 20 minutes"]
fn three_solar_masses_to_the_end_of_core_helium_burning() {
    let physics = Physics::from_options(&PhysicsOptions::post_main_sequence());
    let params =
        StarParams { mass: 3.0, x: 0.70, z: 0.02, alpha_mlt: 2.02, n_points: 400, alpha_ov: 0.2, ..StarParams::sun() };
    let analytic = solve_model(&params, &Physics::analytic(), None, &mut NoControl).unwrap();
    let zams = solve_model(&params, &physics, Some(&analytic), &mut NoControl).unwrap();
    let opts =
        EvolutionOptions { pulsation: false, ..EvolutionOptions::post_main_sequence(StopCondition::EndOfCoreHelium) };
    let (track, reason) = evolve(Evolution::new(zams, opts), &physics, &|_| false);
    assert!(reason.contains("end of core helium burning"), "{reason}");
    let first = |f: &dyn Fn(&StarModel) -> bool| track.iter().find(|m| f(m)).unwrap().globals.clone();
    let tams = first(&|m| m.globals.x_c < X_EXHAUSTED);
    let ignition = first(&|m| m.globals.l_he_lsun >= 10.0);
    let end = &track.last().unwrap().globals;
    eprintln!("{} models", track.len());
    pin("main-sequence lifetime [yr]", tams.age_yr, 3.773e8, 0.01);
    pin("helium-core mass at ignition [M☉]", ignition.he_core_q * ignition.mass, 0.4136, 0.02);
    pin("L at ignition [L☉]", ignition.luminosity, 511.1, 0.05);
    pin("core-helium-burning lifetime [yr]", end.age_yr - ignition.age_yr, 8.549e7, 0.03);
    pin("X(¹²C) at the end", end.c_c, 0.4185, 0.05);
    pin("helium-core mass at the end [M☉]", end.he_core_q * end.mass, 0.5881, 0.02);
    assert!(end.energy_check().unwrap().residual.abs() < 1e-3);
}
