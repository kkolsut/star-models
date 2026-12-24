//! Stage 5, red-giant physics: thermal neutrinos (plan 9.6) in the structure
//! equations, the red-giant preset and the stop at helium ignition.

use stellar_core::physics::neutrino::thermal_neutrinos;
use stellar_core::physics::options::PhysicsOptions;
use stellar_core::structure::evolve::{HELIUM_IGNITION_LSUN, helium_luminosity_lsun};
use stellar_core::{
    Composition, Evolution, EvolutionOptions, EvolutionStep, NoControl, Physics, StarParams, StopCondition, solve_model,
};

/// 9.6: negligible on the main sequence. At the centre of the Sun ε_ν (plasma,
/// photo; T ≈ 1.6×10⁷ K) is below 10⁻⁸ of ε_nuc, and switching the losses on
/// changes the solar ZAMS luminosity by less than 10⁻⁶.
#[test]
fn neutrinos_are_negligible_on_the_main_sequence() {
    let params = StarParams { n_points: 400, ..StarParams::sun() };
    let off = Physics::analytic();
    let on = Physics { neutrinos: true, ..Physics::analytic() };
    let a = solve_model(&params, &off, None, &mut NoControl).unwrap();
    let b = solve_model(&params, &on, Some(&a), &mut NoControl).unwrap();
    let p = &b.profile;
    let ratio = p.eps_nu[0] / p.eps[0];
    eprintln!("solar centre: ε_ν = {:.3e}, ε_nuc = {:.3e}, ratio {ratio:.3e}", p.eps_nu[0], p.eps[0]);
    assert!(p.eps_nu[0] > 0.0 && ratio < 1e-8, "{ratio:e}");
    assert!((b.globals.luminosity / a.globals.luminosity - 1.0).abs() < 1e-6);
    assert!(b.globals.e_nu > 0.0 && b.globals.e_nu < 1e-8 * b.globals.e_nuc);
    // The energy check includes ε_ν: the midpoint sum still closes.
    assert!((b.globals.energy_ratio - 1.0).abs() < 1e-6, "{}", b.globals.energy_ratio);
    // A 3 M☉ star (T_c ≈ 2.6×10⁷ K): still below 10⁻⁶.
    let p3 = StarParams { mass: 3.0, n_points: 400, ..StarParams::sun() };
    let m3 = solve_model(&p3, &on, None, &mut NoControl).unwrap();
    assert!(m3.globals.e_nu < 1e-6 * m3.globals.e_nuc, "{:e}", m3.globals.e_nu / m3.globals.e_nuc);
}

/// 9.6: in a degenerate helium core near the tip of the red-giant branch
/// (ρ ≈ 10⁶ g cm⁻³, T ≈ 8×10⁷ K) the losses are of order 1–10 erg g⁻¹ s⁻¹,
/// comparable to the gravothermal energy release: enough to cool the centre
/// below the core's edge (Kippenhahn, Weigert & Weiss 2012, §33.1).
#[test]
fn neutrinos_matter_in_a_degenerate_helium_core() {
    let he = Composition { x: 0.0, y: 0.98, z: 0.02, x_cno: 0.014, x_c: 0.0, x_o: 0.0, x_he3: 0.0, net: [0.0; 5] };
    let centre = thermal_neutrinos(1e6, 8e7, &he).total();
    // Lower density further out in the core: smaller losses at the same T.
    let edge = thermal_neutrinos(1e4, 8e7, &he).total();
    assert!(centre > 0.3 && centre < 100.0, "{centre}");
    assert!(edge < centre, "{edge} vs {centre}");
}

/// The red-giant preset contains every piece of the stage-5 core physics; the
/// stage-4 upgrades without neutrinos do not.
#[test]
fn red_giant_preset() {
    assert!(Physics::from_options(&PhysicsOptions::red_giant()).red_giant_core());
    assert!(!Physics::from_options(&PhysicsOptions::all_upgrades()).red_giant_core());
    assert!(!Physics::analytic().red_giant_core());
    let o = PhysicsOptions { neutrinos: true, ..PhysicsOptions::analytic() };
    assert!(!Physics::from_options(&o).red_giant_core(), "analytic opacity has no conduction");
}

/// Plan 5.V: a 1 M☉ star with the red-giant physics from the ZAMS up the
/// red-giant branch to helium ignition. Expensive (the Fermi–Dirac EOS): many
/// hours, up to `max_steps` models; prints one line per model. Run with
/// `cargo test --release -p stellar-core --test red_giant -- --ignored --nocapture`.
///
/// Checks: the run stops at helium ignition in the degenerate core; the
/// temperature maximum is off-centre (neutrino cooling); the core mass at
/// ignition is 0.45–0.50 M☉ (MESA, Bildsten et al. 2012: M_c ≈ 0.48 M☉;
/// MIST/BaSTI tracks for solar metallicity: 0.47–0.48 M☉); the numerical part
/// of the energy residual is below 2%.
#[test]
#[ignore = "very slow: Fermi–Dirac EOS evolution to helium ignition (hours to days)"]
fn one_solar_mass_to_the_helium_flash() {
    let physics = Physics::from_options(&PhysicsOptions::red_giant());
    let params = StarParams { n_points: 400, ..StarParams::sun_calibrated() };
    let zams = solve_model(&params, &physics, None, &mut NoControl).unwrap();
    let opts = EvolutionOptions {
        stop: StopCondition::AsFarAsPossible,
        pulsation: false,
        max_steps: 20_000,
        ..Default::default()
    };
    let mut evo = Evolution::new(zams, opts);
    let reason = loop {
        match evo.step(&physics, &mut NoControl).unwrap() {
            EvolutionStep::Advanced { dt_yr, .. } => {
                // Progress, one line per model (visible with --nocapture).
                let g = &evo.model.globals;
                eprintln!(
                    "{:5} age {:.4} Gyr dt {:.2e} yr {:?} L {:.3e} Teff {:.0} Xc {:.2e} Mc {:.4} eta_c {:.2} L_He {:.2e} N {}",
                    evo.steps,
                    g.age_yr / 1e9,
                    dt_yr,
                    g.phase,
                    g.luminosity,
                    g.teff,
                    g.x_c,
                    g.he_core_q * g.mass,
                    g.eta_c,
                    helium_luminosity_lsun(&evo.model),
                    evo.model.profile.len()
                );
            }
            EvolutionStep::Finished(r) => break r,
        }
    };
    let m = &evo.model;
    let g = &m.globals;
    let p = &m.profile;
    let k_tmax = (0..p.len()).max_by(|&a, &b| p.t[a].total_cmp(&p.t[b])).unwrap();
    let core = g.he_core_q * g.mass;
    let c = g.energy_check().unwrap();
    eprintln!(
        "{reason}\nage {:.3} Gyr, L = {:.0} L☉, M_c = {core:.4} M☉, T_max at q = {:.4}, residual {:.3e} (numerical {:.3e})",
        g.age_yr / 1e9,
        g.luminosity,
        p.q[k_tmax],
        c.residual,
        c.numerical
    );
    assert!(reason.contains("helium ignited"), "{reason}");
    assert!(helium_luminosity_lsun(m) >= HELIUM_IGNITION_LSUN);
    assert!(k_tmax > 0, "temperature maximum at the centre");
    assert!((0.45..=0.50).contains(&core), "{core}");
    assert!(c.numerical.abs() < 0.02, "{}", c.numerical);
}
