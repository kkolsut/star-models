//! A run with the red-giant physics of stage 5 (`PhysicsOptions::red_giant()`:
//! full EOS, opacity tables with conduction, Krishna Swamy atmosphere, thermal
//! neutrinos, all-regime screening) from the ZAMS "as far as possible": up the
//! red-giant branch to helium ignition in the degenerate core (plan 5.V).
//!
//! `cargo run --release -p stellar-core --example red_giant -- [mass] [n_points]`
//!
//! The calibrated solar composition and α_MLT (plan 7.8) are used. Prints one
//! line per model; at the end, the core mass, luminosity, the position of the
//! temperature maximum and the energy check.

use stellar_core::physics::options::PhysicsOptions;
use stellar_core::structure::evolve::helium_luminosity_lsun;
use stellar_core::{
    Evolution, EvolutionOptions, EvolutionStep, NoControl, Physics, StarParams, StopCondition, solve_model,
};

fn main() {
    let args: Vec<f64> = std::env::args().skip(1).filter_map(|a| a.parse().ok()).collect();
    let mass = args.first().copied().unwrap_or(1.0);
    let n_points = args.get(1).map(|n| *n as usize).unwrap_or(400);
    let physics = Physics::from_options(&PhysicsOptions::red_giant());
    let params = StarParams { mass, n_points, ..StarParams::sun_calibrated() };
    let t0 = std::time::Instant::now();
    let zams = solve_model(&params, &physics, None, &mut NoControl).expect("ZAMS");
    eprintln!(
        "ZAMS in {:.1} s: L = {:.4} L☉, T_eff = {:.0} K",
        t0.elapsed().as_secs_f64(),
        zams.globals.luminosity,
        zams.globals.teff
    );
    let opts = EvolutionOptions {
        stop: StopCondition::AsFarAsPossible,
        pulsation: false,
        max_steps: 20_000,
        ..Default::default()
    };
    let mut evo = Evolution::new(zams, opts);
    let reason = loop {
        let t = std::time::Instant::now();
        match evo.step(&physics, &mut NoControl).expect("step") {
            EvolutionStep::Advanced { dt_yr, attempts } => {
                let g = &evo.model.globals;
                let p = &evo.model.profile;
                let k_tmax = (0..p.len()).max_by(|&a, &b| p.t[a].total_cmp(&p.t[b])).unwrap();
                println!(
                    "{:5} {:.6e} yr dt {:.3e} ({attempts}) {:?} L {:.4e} R {:.4e} Teff {:.0} Xc {:.2e} Mc {:.4} \
                     eta_c {:.2} Tc {:.3e} rhoc {:.3e} q(Tmax) {:.4} L_He {:.3e} L_nu {:.3e} N {} {:.1} s",
                    evo.steps,
                    g.age_yr,
                    dt_yr,
                    g.phase,
                    g.luminosity,
                    g.radius,
                    g.teff,
                    g.x_c,
                    g.he_core_q * g.mass,
                    g.eta_c,
                    g.tc,
                    g.rhoc,
                    p.q[k_tmax],
                    helium_luminosity_lsun(&evo.model),
                    g.e_nu / stellar_core::constants::L_SUN,
                    p.len(),
                    t.elapsed().as_secs_f64(),
                );
            }
            EvolutionStep::Finished(r) => break r,
        }
    };
    let g = &evo.model.globals;
    let p = &evo.model.profile;
    let k_tmax = (0..p.len()).max_by(|&a, &b| p.t[a].total_cmp(&p.t[b])).unwrap();
    let c = g.energy_check();
    println!("finished: {reason}");
    println!(
        "age {:.4} Gyr, L {:.1} L☉, M_He-core {:.4} M☉, T_max at m = {:.4} M☉ (T_max/T_c = {:.4}), \
         energy residual {:?} (numerical {:?}), {:.0} s",
        g.age_yr / 1e9,
        g.luminosity,
        g.he_core_q * g.mass,
        p.m[k_tmax] / stellar_core::constants::M_SUN,
        p.t[k_tmax] / g.tc,
        c.map(|c| c.residual),
        c.map(|c| c.numerical),
        t0.elapsed().as_secs_f64()
    );
}
