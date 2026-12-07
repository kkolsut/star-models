//! Pre-main-sequence contraction (plan 9.4): the n = 1.5 starting model, the
//! total-energy check while gravitational contraction is the only source, the
//! virial relation along the contraction, and the arrival on the ZAMS model of
//! the same mass.

use stellar_core::structure::evolve::{kelvin_helmholtz_yr, nuclear_fraction};
use stellar_core::{
    Evolution, EvolutionOptions, EvolutionStep, NoControl, Phase, Physics, StarModel, StarParams, StopCondition,
    solve_model, solve_pre_main_sequence,
};

fn params(mass: f64) -> StarParams {
    StarParams { mass, n_points: 300, ..StarParams::sun() }
}

/// The run from the pre-main-sequence start to `stop`, every model.
fn contraction(mass: f64, stop: StopCondition, dlog_target: f64) -> Vec<StarModel> {
    let physics = Physics::analytic();
    let start = solve_pre_main_sequence(&params(mass), &physics, &mut NoControl).unwrap();
    let opts = EvolutionOptions { stop, dlog_target, pulsation: false, ..Default::default() };
    let mut evo = Evolution::pre_main_sequence(start, opts);
    let mut models = vec![evo.model.clone()];
    loop {
        match evo.step(&physics, &mut NoControl).unwrap() {
            EvolutionStep::Advanced { .. } => models.push(evo.model.clone()),
            EvolutionStep::Finished(reason) => {
                let expected = if stop == StopCondition::Zams { "zero-age main sequence" } else { "target age" };
                assert!(reason.contains(expected), "{reason}");
                break;
            }
        }
    }
    models
}

#[test]
fn one_solar_mass_contracts_to_the_zams() {
    let models = contraction(1.0, StopCondition::Zams, EvolutionOptions::default().dlog_target);
    let start = &models[0].globals;
    eprintln!(
        "start: R = {:.3} R☉, L = {:.3} L☉, T_eff = {:.0} K, T_c = {:.3e} K, t_KH = {:.3e} yr, virial {:.5}",
        start.radius,
        start.luminosity,
        start.teff,
        start.tc,
        kelvin_helmholtz_yr(&models[0]),
        start.virial_ratio
    );
    // Fully convective, contraction is the only source.
    assert_eq!(start.phase, Phase::PreMainSequence);
    assert!(start.conv_core_q > 0.99, "convective core {}", start.conv_core_q);
    // ε_nuc is not switched off: at T_c = 10⁶ K it gives about 2 × 10⁻⁶ of L.
    assert!((start.frac_grav - 1.0).abs() < 1e-4, "frac_grav {}", start.frac_grav);
    // T_c = 10⁶ K by construction of the radius (to the 2% radius tolerance).
    assert!((start.tc / 1e6 - 1.0).abs() < 0.05, "T_c {}", start.tc);

    // Energy check while ε_nuc is negligible (L_nuc/L < 10⁻⁴): L = −d(E_int + E_grav)/dt.
    let early = models.iter().rev().find(|m| nuclear_fraction(m) < 1e-4).unwrap();
    let check = early.globals.energy_check().unwrap();
    let run = early.globals.run.unwrap();
    eprintln!(
        "ε_nuc ≈ 0 up to {:.3e} yr (R = {:.3} R☉): energy residual {:.2e}, ∫ε_nuc/∫L = {:.1e}",
        early.globals.age_yr,
        early.globals.radius,
        check.residual,
        run.nuc_dt / run.l_dt
    );
    assert!(run.nuc_dt < 1e-4 * run.l_dt);
    // First order in the time step (test below): 2.3e-3 with the default steps.
    assert!(check.residual.abs() < 5e-3, "residual {}", check.residual);

    // Virial relation along the contraction.
    let worst = models.iter().map(|m| (m.globals.virial_ratio - 1.0).abs()).fold(0.0, f64::max);
    eprintln!("virial ratio: worst |ratio − 1| = {worst:.2e} over {} models", models.len());
    assert!(worst < 1e-4, "virial {worst}");

    // Arrival on the ZAMS: compared with the static ZAMS model of the same mass.
    let end = models.last().unwrap();
    let g = &end.globals;
    assert_eq!(g.phase, Phase::Zams);
    let check = g.energy_check().unwrap();
    let zams = solve_model(&params(1.0), &Physics::analytic(), None, &mut NoControl).unwrap();
    let z = &zams.globals;
    let d = |a: f64, b: f64| a / b - 1.0;
    eprintln!(
        "ZAMS at {:.3e} yr after {} steps: L {:+.2e}, R {:+.2e}, T_eff {:+.2e}, X_c {:.5} vs {:.5}; energy residual {:.2e}",
        g.age_yr,
        models.len() - 1,
        d(g.luminosity, z.luminosity),
        d(g.radius, z.radius),
        d(g.teff, z.teff),
        g.x_c,
        z.x_c,
        check.residual
    );
    assert!(d(g.luminosity, z.luminosity).abs() < 0.03);
    assert!(d(g.radius, z.radius).abs() < 0.01);
    assert!(d(g.teff, z.teff).abs() < 0.005);
    assert!(check.residual.abs() < 5e-3, "residual {}", check.residual);
    // Hydrogen burnt before the ZAMS: less than 0.2% of X.
    assert!(g.x_c < z.x_c && g.x_c > 0.998 * z.x_c);
    // The contraction takes some tens of Myr for the Sun (86 Myr here: the
    // analytic opacity puts the Hayashi track near 1900 K, so L is too low).
    assert!(g.age_yr > 3e7 && g.age_yr < 2e8, "age {}", g.age_yr);
}

/// While gravitational contraction is the only source, the total-energy
/// residual is the error of the implicit time step: halving the step target
/// halves it (first order).
#[test]
fn contraction_energy_residual_is_first_order_in_the_step() {
    let target = EvolutionOptions::default().dlog_target;
    let residual = |dlog: f64| {
        let models = contraction(1.0, StopCondition::Age(1e6), dlog);
        let g = &models.last().unwrap().globals;
        let run = g.run.unwrap();
        assert!(run.nuc_dt < 1e-8 * run.l_dt);
        g.energy_check().unwrap().residual
    };
    let (a, b) = (residual(target), residual(0.5 * target));
    eprintln!("energy residual to 1 Myr: {a:.3e} (dlog {target}), {b:.3e} (dlog {})", 0.5 * target);
    assert!(a.abs() < 5e-3);
    let ratio = a / b;
    assert!(ratio > 1.6 && ratio < 2.8, "ratio {ratio}");
}
