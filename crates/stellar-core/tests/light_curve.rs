//! Light curves and fits to observations (plans O.1–O.3).

use stellar_core::fitting::{FitSetup, ModelPoint, chi2_all, rank};
use stellar_core::lightcurve::{Component, MAG_PER_LN, SurfaceResponse, light_curve, mode_of, phase_grid};
use stellar_core::photometry::{PeriodogramOptions, TimeSeries, periodogram};
use stellar_core::pulsation::radial_mode;
use stellar_core::{
    Evolution, EvolutionOptions, EvolutionStep, NoControl, Physics, StarParams, StopCondition, solve_model,
};

mod common;
use common::polytrope;

/// Polytropes with constant Γ₁ = 5/3 (∇_ad = 0.4): the surface response of
/// the computed eigenfunction obeys the analytic surface relation
/// δL/L = 2 − 4∇_ad(4 + Ω²); for the uniform sphere (n = 0, Ω² = 3Γ₁ − 4)
/// that is 2 − 12(Γ₁ − 1) = −6.
#[test]
fn polytrope_surface_relation() {
    for (n, points) in [(0.0, 800), (1.5, 1200), (3.0, 1600)] {
        let mut model = polytrope(n, points);
        model.profile.nabla_ad = vec![0.4; points];
        for nodes in 0..=2 {
            let mode = radial_mode(&model, nodes, None).unwrap();
            let r = SurfaceResponse::of(&model, &mode).unwrap();
            let expected = SurfaceResponse::analytic_dl(mode.omega2, 0.4);
            assert!((r.dl - expected).abs() < 1e-6 * expected.abs(), "n = {n}, {nodes} nodes: {} vs {expected}", r.dl);
            assert!((r.dteff - 0.4 * r.dp).abs() < 1e-12);
            if n == 0.0 && nodes == 0 {
                assert!((r.dl + 6.0).abs() < 1e-2, "uniform sphere: δL/L = {}", r.dl);
            }
            // Fall-back ∇_ad = (Γ₁ − 1)/Γ₁ = 0.4 without a ∇_ad profile.
            let mut bare = model.clone();
            bare.profile.nabla_ad.clear();
            let r2 = SurfaceResponse::of(&bare, &mode).unwrap();
            assert!((r2.dl - r.dl).abs() < 1e-12);
        }
    }
}

/// The curve of a real model repeats with the mode period: a periodogram of
/// the sampled curve finds that period, and the amplitude is the one asked for.
#[test]
fn curve_period_is_mode_period() {
    let physics = Physics::analytic();
    let params = StarParams { mass: 1.8, n_points: 400, ..StarParams::sun() };
    let model = solve_model(&params, &physics, None, &mut NoControl).unwrap();
    for nodes in [0, 1] {
        let mode = mode_of(&model, nodes).unwrap();
        let r = SurfaceResponse::of(&model, &mode).unwrap();
        assert!(r.dl < 0.0, "brightest at minimum radius: δL/L = {}", r.dl);
        let comp = Component { response: r, xi_amp: r.xi_for_magnitude(0.25), phase0: 0.3 };
        // Phase 0–2: the second cycle repeats the first.
        let pts = light_curve(&[comp], r.period_s, &phase_grid(0.0, 2.0, 401), 1.36);
        for i in 0..200 {
            assert!((pts[i].dmag - pts[i + 200].dmag).abs() < 1e-12);
        }
        let max = pts.iter().map(|p| p.dmag).fold(f64::MIN, f64::max);
        assert!((max - 0.25).abs() < 1e-6);
        assert!((pts[0].dmag + MAG_PER_LN * pts[0].dl_over_l).abs() < 1e-15);
        // Irregular sampling over 300 cycles.
        let phases: Vec<f64> = (0..600).map(|i| i as f64 * 0.5 + 0.37 * ((i * 7919) % 101) as f64 / 101.0).collect();
        let samples = light_curve(&[comp], r.period_s, &phases, 1.36);
        let time: Vec<f64> = samples.iter().map(|p| p.time_s / 86400.0).collect();
        let mag: Vec<f64> = samples.iter().map(|p| 5.0 + p.dmag).collect();
        let ts = TimeSeries::from_arrays(time, mag, Some(vec![1e-3; 600]), "bol");
        let opts = PeriodogramOptions { f_max: Some(2.0 / r.period_days()), ..Default::default() };
        let pg = periodogram(&ts, &opts).unwrap();
        assert!((pg.best_period / r.period_days() - 1.0).abs() < 1e-7, "{} vs {}", pg.best_period, r.period_days());
    }
}

/// Data generated from one model of an evolution track (fundamental mode,
/// and double-mode F + 1O) select that model.
#[test]
fn track_fit_selects_the_model() {
    let physics = Physics::analytic();
    let params = StarParams { mass: 1.8, n_points: 300, ..StarParams::sun() };
    let zams = solve_model(&params, &physics, None, &mut NoControl).unwrap();
    let opts = EvolutionOptions { stop: StopCondition::Age(3e8), overtones: 1, ..Default::default() };
    let mut evo = Evolution::new(zams, opts);
    let mut track = vec![ModelPoint::of(&evo.model)];
    while let EvolutionStep::Advanced { .. } = evo.step(&physics, &mut NoControl).unwrap() {
        track.push(ModelPoint::of(&evo.model));
    }
    assert!(track.len() > 10);
    assert!(track.iter().all(|m| m.periods_days[0].is_some() && m.periods_days[1].is_some()));
    let k = track.len() * 2 / 3;
    let (p0, p1) = (track[k].periods_days[0].unwrap(), track[k].periods_days[1].unwrap());
    assert!((0.74..0.80).contains(&(p1 / p0)), "P₁/P₀ = {}", p1 / p0);
    // 400 points over 200 d with 5 mmag noise (deterministic).
    let mut seed = 12345u64;
    let mut noise = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * 0.01
    };
    let time: Vec<f64> = (0..400).map(|i| i as f64 * 0.5 + 0.2 * ((i * 37) % 11) as f64).collect();
    let single: Vec<f64> =
        time.iter().map(|t| 9.0 + 0.2 * (std::f64::consts::TAU * (t / p0 - 0.1)).cos() + noise()).collect();
    let double: Vec<f64> =
        time.iter().zip(&single).map(|(t, m)| m + 0.1 * (std::f64::consts::TAU * (t / p1 - 0.6)).cos()).collect();
    for (mag, modes) in [(single, vec![0]), (double, vec![0, 1])] {
        let setup = FitSetup {
            data: Some(TimeSeries::from_arrays(time.clone(), mag, Some(vec![0.003; time.len()]), "V")),
            modes: modes.clone(),
            harmonics: 1,
            ..Default::default()
        };
        let chi2 = chi2_all(&setup, &track);
        let order = rank(&chi2);
        assert_eq!(order[0], k, "modes {modes:?}: best {} instead of {k}", order[0]);
        let c = chi2[k].unwrap();
        assert!(c.photometric / (time.len() as f64) < 2.0, "χ²/N = {}", c.photometric / time.len() as f64);
        assert!(chi2[order[1]].unwrap().total > 10.0 * c.total);
    }
}
