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

/// Plan P.4: the hydrogen shell burnt in its own frame. A subgiant (analytic
/// physics) followed over the same time with the shell criterion of the
/// post-main-sequence options and with one ten times tighter: the same core
/// mass and luminosity, in far fewer steps.
#[test]
fn moving_shell_allows_long_steps() {
    let physics = Physics::analytic();
    let zams = solve_model(&StarParams { n_points: 400, ..StarParams::sun() }, &physics, None, &mut NoControl).unwrap();
    let opts =
        EvolutionOptions { pulsation: false, ..EvolutionOptions::post_main_sequence(StopCondition::AsFarAsPossible) };
    let (ms, _) = evolve(Evolution::new(zams, opts), &physics, &|m| m.globals.he_core_q > 0.03);
    let start = ms.last().unwrap();
    assert!(start.globals.x_c < X_EXHAUSTED);
    let run = |dx: f64| {
        let age = start.globals.age_yr + 4e8;
        let o = EvolutionOptions {
            stop: StopCondition::Age(age),
            dx_shell_max: Some(dx),
            dm_core_max: f64::INFINITY,
            ..opts
        };
        let e = Evolution::resume(start.clone(), 1e6, ms[0].globals.radius, o);
        let (m, reason) = evolve(e, &physics, &|_| false);
        assert!(reason.contains("target age"), "{reason}");
        (m.len() - 1, m.last().unwrap().clone())
    };
    let ((n1, a), (n2, b)) = (run(0.5), run(0.05));
    let (ma, mb) = (he_core_mass_interpolated(&a), he_core_mass_interpolated(&b));
    let (la, lb) = (a.globals.luminosity, b.globals.luminosity);
    eprintln!("ΔX 0.5: {n1} steps, M_c {ma:.5}, L {la:.5}; ΔX 0.05: {n2} steps, M_c {mb:.5}, L {lb:.5}");
    assert!((ma / mb - 1.0).abs() < 0.01 && (la / lb - 1.0).abs() < 0.01);
    assert!(n2 > n1);
}
