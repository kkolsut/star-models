//! Stage 9, physics after the ZAMS: the pieces that can be tested with the
//! analytic physics in seconds, and (ignored, minutes each) regression runs
//! with the full physics (plan P.18).

use stellar_core::structure::evolve::{X_EXHAUSTED, he_core_mass_interpolated};
use stellar_core::{
    Evolution, EvolutionOptions, EvolutionStep, NoControl, Physics, StarModel, StarParams, StopCondition, solve_model,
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
