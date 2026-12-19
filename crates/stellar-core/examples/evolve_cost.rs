//! CPU time per evolution step with the red-giant physics (plans 6.6, P.1):
//! the calibrated Sun at 400 points, from its ZAMS for `steps` steps.
//!
//! `cargo run --release -p stellar-core --example evolve_cost [steps] [n_points]`

use std::time::Instant;

use stellar_core::physics::options::PhysicsOptions;
use stellar_core::{
    Evolution, EvolutionOptions, EvolutionStep, NoControl, Physics, StarParams, StopCondition, solve_model,
};

fn cpu_s() -> f64 {
    // User + system time of this process from /proc (Linux only; example code).
    let s = std::fs::read_to_string("/proc/self/stat").unwrap_or_default();
    let f: Vec<&str> = s.rsplit(')').next().unwrap_or("").split_whitespace().collect();
    let tick = 100.0;
    (f.get(11).and_then(|v| v.parse::<f64>().ok()).unwrap_or(0.0)
        + f.get(12).and_then(|v| v.parse::<f64>().ok()).unwrap_or(0.0))
        / tick
}

fn main() {
    // `evolve_cost <steps> <n> exact`: Fermi–Dirac integrals by quadrature.
    if std::env::args().nth(3).as_deref() == Some("exact") {
        stellar_core::physics::eos_fd::with_exact_integrals(run);
    } else {
        run();
    }
}

fn run() {
    let steps: usize = std::env::args().nth(1).and_then(|s| s.parse().ok()).unwrap_or(5);
    let n_points: usize = std::env::args().nth(2).and_then(|s| s.parse().ok()).unwrap_or(400);
    let params = StarParams { n_points, ..StarParams::sun_calibrated_no_diffusion() };
    let analytic = solve_model(&params, &Physics::analytic(), None, &mut NoControl).unwrap();
    let physics = Physics::from_options(&PhysicsOptions::red_giant());
    let c0 = cpu_s();
    let zams = solve_model(&params, &physics, Some(&analytic), &mut NoControl).unwrap();
    println!("ZAMS: {:.1} s CPU, {} iterations", cpu_s() - c0, zams.globals.newton_iterations);
    let opts = EvolutionOptions { stop: StopCondition::AsFarAsPossible, pulsation: false, ..Default::default() };
    let mut evo = Evolution::new(zams, opts);
    for _ in 0..steps {
        let (c, w) = (cpu_s(), Instant::now());
        match evo.step(&physics, &mut NoControl).unwrap() {
            EvolutionStep::Advanced { dt_yr, attempts } => {
                let g = &evo.model.globals;
                println!(
                    "step: {:.2} s CPU ({:.1} s wall), Δt = {dt_yr:.3e} yr, {attempts} attempt(s), {} iterations, age {:.3e}, L {:.4}",
                    cpu_s() - c,
                    w.elapsed().as_secs_f64(),
                    g.newton_iterations,
                    g.age_yr,
                    g.luminosity
                );
            }
            EvolutionStep::Finished(r) => {
                println!("finished: {r}");
                break;
            }
        }
    }
}
