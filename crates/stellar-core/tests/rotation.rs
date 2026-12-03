//! Plan 5.2: rotation in the structure equations (spherical approximation,
//! `docs/physics/08`).

use stellar_core::constants::{A_RAD, C, FOUR_PI, M_SUN};
use stellar_core::physics::mass_loss::Wind;
use stellar_core::{
    Evolution, EvolutionOptions, EvolutionStep, NoControl, Physics, StarModel, StarParams, StopCondition, solve_model,
};

fn zams(mass: f64, omega: f64) -> StarModel {
    let p = StarParams { mass, omega, n_points: 400, ..StarParams::sun() };
    solve_model(&p, &Physics::analytic(), None, &mut NoControl)
        .unwrap_or_else(|e| panic!("{mass} M☉, ω = {omega}: {e}"))
}

/// ω = 0 gives exactly the non-rotating model.
#[test]
fn no_rotation_is_the_baseline() {
    let p = StarParams { mass: 3.0, n_points: 400, ..StarParams::sun() };
    let a = solve_model(&p, &Physics::analytic(), None, &mut NoControl).unwrap();
    assert!(a.profile.j.iter().all(|&j| j == 0.0));
    assert_eq!(a.globals.j_total, 0.0);
    assert_eq!(a.globals.e_rot, 0.0);
    assert_eq!(a.globals.v_eq_km_s, 0.0);
}

/// The rotating ZAMS: solid rotation at the requested Ω/Ω_crit; L falls
/// monotonically with ω at fixed mass, R grows; the rotating virial check
/// holds to 10⁻³; the temperature equation is the radiative diffusion law
/// dT/dm = −3κL/(64π²acr⁴T³) in radiative layers at any ω.
#[test]
fn rotating_zams() {
    let mut last: Option<StarModel> = None;
    for omega in [0.0, 0.3, 0.6] {
        let m = zams(5.0, omega);
        let g = &m.globals;
        let p = &m.profile;
        eprintln!(
            "ω = {omega}: L = {:.4} L☉, R = {:.4} R☉, T_c = {:.4e} K, v_eq = {:.1} km/s, J = {:.3e}, virial − 1 = {:.1e}",
            g.luminosity,
            g.radius,
            g.tc,
            g.v_eq_km_s,
            g.j_total,
            g.virial_ratio - 1.0
        );
        assert!((g.omega_frac - omega).abs() < 1e-5, "Ω/Ω_crit = {} for ω = {omega}", g.omega_frac);
        assert!((g.virial_ratio - 1.0).abs() < 1e-3);
        // Solid rotation, to the tolerance of the iteration (j comes from the
        // radii of the previous pass).
        let w0 = p.omega[0];
        let spread = p.omega.iter().map(|w| (w - w0).abs() / w0.abs().max(1e-300)).fold(0.0, f64::max);
        assert!(spread < 1e-4, "Ω varies by {spread}");
        if let Some(prev) = &last {
            assert!(g.luminosity < prev.globals.luminosity, "L must fall with ω");
            assert!(g.radius > prev.globals.radius, "R must grow with ω");
        }
        // Diffusion law between radiative neighbours, as differenced by the solver.
        let n = p.len();
        let mut worst: f64 = 0.0;
        for k in n / 3..n - 50 {
            if p.convective[k] || p.convective[k + 1] {
                continue;
            }
            let dm = p.m[k + 1] - p.m[k];
            let lnt = (p.t[k + 1] / p.t[k]).ln() / dm;
            let (r, t) = ((p.r[k] * p.r[k + 1]).sqrt(), (p.t[k] * p.t[k + 1]).sqrt());
            let kappa = (p.kappa[k] * p.kappa[k + 1]).sqrt();
            let l = 0.5 * (p.l[k] + p.l[k + 1]);
            let want = -3.0 * kappa * l / (16.0 * FOUR_PI * FOUR_PI / 4.0 * A_RAD * C * r.powi(4) * t.powi(4));
            worst = worst.max((lnt / want - 1.0).abs());
        }
        eprintln!("  diffusion law: largest relative deviation {worst:.1e}");
        assert!(worst < 2e-2, "temperature gradient departs from the diffusion law by {worst}");
        last = Some(m);
    }
}

fn run(model: StarModel, wind: Wind, steps: usize) -> (StarModel, Vec<StarModel>) {
    let physics = Physics::analytic();
    let opts =
        EvolutionOptions { stop: StopCondition::EndOfMainSequence, pulsation: false, wind, ..Default::default() };
    let mut evo = Evolution::new(model, opts);
    let mut models = Vec::new();
    for _ in 0..steps {
        match evo.step(&physics, &mut NoControl).unwrap() {
            EvolutionStep::Advanced { .. } => models.push(evo.model.clone()),
            EvolutionStep::Finished(r) => panic!("stopped: {r}"),
        }
    }
    (evo.model, models)
}

/// J is conserved without a wind (instant mixing makes mixed zones solid,
/// radiative shells keep their j); remeshing remaps j conservatively.
#[test]
fn angular_momentum_is_conserved_without_wind() {
    let m = zams(3.0, 0.5);
    let j0 = m.globals.j_total;
    let (end, _) = run(m, Wind::Off, 40);
    let dj = end.globals.j_total / j0 - 1.0;
    eprintln!("3 M☉, ω = 0.5, 40 steps to {:.1} Myr: ΔJ/J = {dj:.1e}", end.globals.age_yr / 1e6);
    assert!(dj.abs() < 1e-6, "ΔJ/J = {dj}");
    // The mixed core rotates as a solid body (to the radius change of one step:
    // solid at the start of the step, j then kept while r changes).
    let p = &end.profile;
    let core = p.convective.iter().take_while(|&&c| c).count();
    assert!(core > 2);
    let w0 = p.omega[0];
    let spread = p.omega[..core].iter().map(|w| (w / w0 - 1.0).abs()).fold(0.0, f64::max);
    eprintln!("  convective core: {core} points, Ω spread {spread:.1e}");
    assert!(spread < 1e-2);
}

/// With a wind J falls by the angular momentum of the removed layers.
#[test]
fn wind_carries_its_angular_momentum() {
    let m = zams(20.0, 0.4);
    let j0 = m.globals.j_total;
    let wind = Wind::Standard { efficiency: 1.0, reimers_eta: stellar_core::physics::mass_loss::REIMERS_ETA_DEFAULT };
    let (end, models) = run(m.clone(), wind, 30);
    let mut expected_loss = 0.0;
    let mut prev = &m;
    for model in &models {
        // ∫ j dm over the layers between M_new and M_old of the previous model.
        let lost = prev.mass_g() - model.mass_g();
        let p = &prev.profile;
        let n = p.len();
        expected_loss += p.j[n - 1] * lost.max(0.0);
        prev = model;
    }
    let lost_j = j0 - end.globals.j_total;
    let lost_m = (m.globals.mass - end.globals.mass) * M_SUN;
    eprintln!(
        "20 M☉, ω = 0.4: ΔM = {:.2e} M☉, ΔJ/J = {:.2e}, expected j_s ΔM sum {:.2e}",
        lost_m / M_SUN,
        lost_j / j0,
        expected_loss / j0
    );
    assert!(lost_m > 0.0 && lost_j > 0.0);
    assert!((lost_j / expected_loss - 1.0).abs() < 0.05, "ΔJ = {lost_j:.4e} vs Σ j_s ΔM = {expected_loss:.4e}");
}
