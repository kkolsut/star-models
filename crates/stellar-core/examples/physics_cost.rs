//! Cost of the physics calls (plans 6.6, P.1): time per call of the EOS, the
//! opacity, the nuclear rates and the neutrino losses for the analytic and the
//! red-giant physics, over a set of states from a solar model and a
//! red-giant-like core, and the time of one ZAMS solve.
//!
//! `cargo run --release -p stellar-core --example physics_cost [n_points]`

use std::time::Instant;

use stellar_core::physics::options::PhysicsOptions;
use stellar_core::{Composition, NoControl, Physics, StarParams, solve_model};

fn per_call(label: &str, n: usize, mut f: impl FnMut(usize) -> f64) {
    let t0 = Instant::now();
    let mut acc = 0.0;
    for i in 0..n {
        acc += f(i);
    }
    let dt = t0.elapsed().as_secs_f64() / n as f64;
    println!("  {label:<28} {:>10.2} µs/call   (checksum {acc:.3e})", dt * 1e6);
}

fn main() {
    let n_points: usize = std::env::args().nth(1).and_then(|s| s.parse().ok()).unwrap_or(400);
    // `physics_cost <n> zams`: only the red-giant ZAMS solve (for a profiler).
    let only_zams = std::env::args().nth(2).as_deref() == Some("zams");
    let sun =
        solve_model(&StarParams { n_points, ..StarParams::sun() }, &Physics::analytic(), None, &mut NoControl).unwrap();
    let p = &sun.profile;
    let comp = Composition::new(0.70, 0.02, 0.7).unwrap();
    // States: the solar model's (P, T) plus a degenerate helium core.
    let mut states: Vec<(f64, f64, Composition)> = (0..p.len()).map(|k| (p.p[k], p.t[k], comp)).collect();
    let he = Composition::new(0.0, 0.02, 0.7).unwrap();
    for i in 0..100 {
        let lt = 7.0 + 0.01 * i as f64;
        states.push((10f64.powf(22.0 - 0.02 * i as f64), 10f64.powf(lt), he));
    }
    let n = states.len();
    per_call("Fermi–Dirac integrals", 20000, |i| {
        let eta = -20.0 + 40.0 * (i % 1000) as f64 / 1000.0;
        stellar_core::physics::fermi_dirac::fermi_dirac(eta, 1e-3).unwrap().f[1]
    });
    if only_zams {
        let physics = Physics::from_options(&PhysicsOptions::red_giant());
        let t0 = Instant::now();
        let m =
            solve_model(&StarParams { n_points, ..StarParams::sun() }, &physics, Some(&sun), &mut NoControl).unwrap();
        println!("ZAMS solve: {:.1} s, {} iterations", t0.elapsed().as_secs_f64(), m.globals.newton_iterations);
        return;
    }
    for (name, opts) in [("analytic", None), ("red giant", Some(PhysicsOptions::red_giant()))] {
        let physics = opts.map(|o| Physics::from_options(&o)).unwrap_or_else(Physics::analytic);
        println!("{name}: {}", physics.describe());
        let reps = if opts.is_some() { 3 } else { 200 };
        // Warm-up: tables are parsed and quadrature rules built at first use.
        let (p0, t0, c0) = states[0];
        let r0 = physics.eos.eval(p0, t0, &c0).rho;
        physics.opacity.kappa(r0, t0, &c0);
        physics.nuclear.eps_eta(r0, t0, 1.0, &c0);
        // Perturb P slightly each repetition so that no memo hits. Twice: the
        // first pass builds the table rows it visits.
        per_call("EOS (first pass)", reps * n, |i| {
            let (pp, t, c) = states[i % n];
            physics.eos.eval(pp * (1.0 + 2e-9 * (i / n) as f64), t, &c).rho
        });
        per_call("EOS", reps * n, |i| {
            let (pp, t, c) = states[i % n];
            physics.eos.eval(pp * (1.0 + 1e-9 * (i / n) as f64), t, &c).rho
        });
        let rho: Vec<f64> = states.iter().map(|(pp, t, c)| physics.eos.eval(*pp, *t, c).rho).collect();
        per_call("opacity", reps * n, |i| {
            let (_, t, c) = states[i % n];
            physics.opacity.kappa(rho[i % n], t, &c)
        });
        per_call("nuclear", reps * n, |i| {
            let (_, t, c) = states[i % n];
            physics.nuclear.eps_eta(rho[i % n], t, 1.0, &c).total()
        });
        per_call("neutrinos", reps * n, |i| {
            let (_, t, c) = states[i % n];
            physics.neutrino_losses(rho[i % n], t, &c).total()
        });
        let t0 = Instant::now();
        let params = StarParams { n_points, ..StarParams::sun() };
        let m = solve_model(&params, &physics, Some(&sun), &mut NoControl);
        println!(
            "  ZAMS solve ({n_points} points, warm start from analytic): {:.1} s, {} iterations",
            t0.elapsed().as_secs_f64(),
            m.as_ref().map(|m| m.globals.newton_iterations).unwrap_or(0)
        );
    }
}
