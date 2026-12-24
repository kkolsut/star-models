//! The composition vector (H, He, Z₀, C, O) and ¹²C(α,γ)¹⁶O (plan 9.5), on a
//! pure-helium star: a 1 M☉ helium main-sequence star burns helium in its
//! convective core from the start, so helium burning can be followed without
//! the red-giant phases.

use std::sync::OnceLock;

use stellar_core::{
    Evolution, EvolutionOptions, EvolutionStep, NoControl, Phase, Physics, StarModel, StarParams, StopCondition,
    solve_model,
};

/// A pure-helium ZAMS model does not converge from the default starting guess;
/// it is reached by continuation in X from the solar composition, each model
/// the starting guess of the next. Below X ≈ 10⁻¹⁰ the CNO cycle can no longer
/// supply the luminosity and the core heats to helium ignition.
fn helium_zams(physics: &Physics) -> StarModel {
    let base = StarParams::sun();
    let mut m = solve_model(&base, physics, None, &mut NoControl).unwrap();
    // Half-decades down to X = 10⁻⁹, then decades.
    let half_decades = (1..=17).map(|i| 0.3 * 10f64.powf(-0.5 * (i - 1) as f64));
    let x_chain = half_decades.chain([1e-10, 1e-11, 1e-12, 0.0]);
    for x in x_chain {
        let p = StarParams { x, ..base };
        m = solve_model(&p, physics, Some(&m), &mut NoControl).unwrap_or_else(|e| panic!("X = {x:e}: {e}"));
    }
    m
}

/// The helium star's evolution, computed once for both tests.
fn helium_star() -> &'static (Vec<StarModel>, String) {
    static RUN: OnceLock<(Vec<StarModel>, String)> = OnceLock::new();
    RUN.get_or_init(run_helium_star)
}

fn run_helium_star() -> (Vec<StarModel>, String) {
    let physics = Physics::analytic();
    let zams = helium_zams(&physics);
    let opts = EvolutionOptions {
        stop: StopCondition::AsFarAsPossible,
        pulsation: false,
        max_steps: 400,
        ..Default::default()
    };
    let mut evo = Evolution::new(zams.clone(), opts);
    let mut models = vec![zams];
    loop {
        if models.last().unwrap().globals.y_c < 0.1 {
            return (models, "Y_c below 0.1".into());
        }
        match evo.step(&physics, &mut NoControl).unwrap() {
            EvolutionStep::Advanced { .. } => models.push(evo.model.clone()),
            EvolutionStep::Finished(r) => return (models, r),
        }
    }
}

#[test]
fn helium_burning_makes_carbon_and_oxygen() {
    let (models, reason) = helium_star();
    let (first, last) = (&models[0], models.last().unwrap());
    let g = &last.globals;
    eprintln!(
        "1 M☉ helium star: {} models ({reason}), age {:.1} Myr; centre Y {:.3}, C {:.3}, O {:.3}, C/O {:.3}; \
         L {:.1} L☉; energy 3α {:.3}, ¹²C(α,γ) {:.3}",
        models.len(),
        g.age_yr / 1e6,
        g.y_c,
        g.c_c,
        g.o_c,
        g.c_c / g.o_c,
        g.luminosity,
        g.frac_3a,
        g.frac_ca
    );
    assert_eq!(first.globals.phase, Phase::Zams);
    assert!(models[1..].iter().all(|m| m.globals.phase == Phase::CoreHelium));
    assert!(g.y_c < 0.5, "helium burning did not get far: Y_c = {}", g.y_c);
    // Carbon first, oxygen later: the C/O ratio falls as helium is used up.
    assert!(g.c_c > 0.1 && g.o_c > 0.01, "C {} O {}", g.c_c, g.o_c);
    let mid = models.iter().find(|m| m.globals.y_c < 0.75).unwrap();
    assert!(mid.globals.c_c / mid.globals.o_c > g.c_c / g.o_c);
    // Triple-α dominates while helium is plentiful; ¹²C(α,γ) (∝ Y X_C, against
    // Y³) takes a growing share as helium is used up and carbon builds up.
    assert!(mid.globals.frac_3a > mid.globals.frac_ca && mid.globals.frac_ca > 0.0);
    assert!(g.frac_ca > mid.globals.frac_ca);
    // Z₀ is not changed by burning; mass fractions sum to 1 at every point.
    for m in models {
        let p = &m.profile;
        for k in 0..p.len() {
            let (c, o) = p.c_o_at(k);
            let s = p.x[k] + p.y[k] + p.z[k] + c + o;
            assert!((s - 1.0).abs() < 1e-12, "sum {s} at k = {k}");
            assert!((p.z[k] - 0.02).abs() < 1e-12);
        }
    }
}

/// Fuel accounting per channel: carbon made × Q_He against ∫∫ε_3α dm dt, and
/// carbon burnt to oxygen × Q_Cα against ∫∫ε_Cα dm dt (to the time
/// discretisation: the burning step uses the rates of the previous model).
#[test]
fn fuel_accounting_per_channel() {
    let (models, _) = helium_star();
    let c = models.last().unwrap().globals.energy_check().unwrap();
    let [h, he, ca] = c.fuel_by_channel;
    eprintln!(
        "1 M☉ helium star: fuel × Q / ∫∫ε: H {h:?}, 3α {he:?}, ¹²C(α,γ) {ca:?}; all channels / ∫L dt {:.4}; \
         energy residual {:.2e}",
        c.fuel_ratio, c.residual
    );
    assert!(h.is_none(), "no hydrogen to burn");
    let (he, ca) = (he.unwrap(), ca.unwrap());
    assert!((he - 1.0).abs() < 0.02, "3α {he}");
    assert!((ca - 1.0).abs() < 0.05, "¹²C(α,γ) {ca}");
    assert!((c.fuel_ratio - 1.0).abs() < 0.05, "{}", c.fuel_ratio);
}

/// Plans P.6, P.9: the helium star with the full network and predictive
/// mixing, to the end of core helium burning (the default options fail at
/// Y_c ≈ 6 × 10⁻³). there are no breathing
/// pulses, ¹⁴N becomes ²²Ne and the energy budget closes. Not a realistic
/// lifetime (60 Myr against 11 without predictive mixing): the Kramers terms of
/// the analytic opacity grow with all of C and O, so the core mixes with most
/// of the star.
#[test]
fn helium_star_to_the_end_of_core_helium_burning() {
    let physics = Physics::analytic();
    let zams = helium_zams(&physics);
    let opts = EvolutionOptions {
        pulsation: false,
        max_steps: 1500,
        ..EvolutionOptions::post_main_sequence(StopCondition::EndOfCoreHelium)
    };
    let mut evo = Evolution::new(zams, opts);
    let mut models: Vec<StarModel> = Vec::new();
    let reason = loop {
        match evo.step(&physics, &mut NoControl).unwrap() {
            EvolutionStep::Advanced { .. } => models.push(evo.model.clone()),
            EvolutionStep::Finished(r) => break r,
        }
    };
    let g = &models.last().unwrap().globals;
    let net = evo.model.profile.net[0];
    // C + N of the start, as ¹⁴N (the oxygen of Z₀ has not been through the CNO
    // cycle in this artificial star).
    let m = stellar_core::physics::network::initial_metals(0.02, evo.model.params.f_cno);
    let n14 = m[1] + m[0] * 14.0 / 12.0;
    let at = |y: f64| models.iter().find(|m| m.globals.y_c < y).unwrap().globals.conv_core_q;
    let e = g.energy_check().unwrap();
    eprintln!(
        "{reason}; {} models, {:.2} Myr; X_C {:.3}, X_O {:.3}, ²²Ne {:.4}, ¹⁴N {:.1e}; convective core {:.3} → {:.3} → {:.3}; \
         energy residual {:.1e}, fuel {:?}",
        models.len(),
        g.age_yr / 1e6,
        g.c_c,
        g.o_c,
        net[4],
        net[1],
        at(0.9),
        at(0.5),
        at(0.1),
        e.residual,
        e.fuel_by_channel
    );
    assert!(reason.contains("end of core helium burning"), "{reason}");
    for w in models.windows(2) {
        let (a, b) = (w[0].globals.y_c, w[1].globals.y_c);
        // The convective core may take in more helium than it burns (at most
        // 0.023 in a step here); a breathing pulse raises Y_c by 0.1 and more.
        assert!(b < a + 0.05, "Y_c rose from {a} to {b}");
    }
    assert!(net[1] < 1e-5 && (net[4] / n14 * 14.0 / 22.0 - 1.0).abs() < 0.02, "{net:?}");
    assert!(e.residual.abs() < 1e-3, "{}", e.residual);
}
