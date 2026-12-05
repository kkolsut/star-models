//! Pre-main-sequence contraction (plan 9.4): evolve from the n = 1.5 start to the ZAMS
//! (or to an age) and compare with the static ZAMS model.
//!
//! ```text
//! cargo run --release -p stellar-core --example pre_ms_probe -- [M☉=1] [points=800] [dlog=0.02] [age_yr=0: to the ZAMS]
//! ```

use stellar_core::structure::evolve::{kelvin_helmholtz_yr, nuclear_fraction};
use stellar_core::*;
fn main() {
    let mass: f64 = std::env::args().nth(1).map(|s| s.parse().unwrap()).unwrap_or(1.0);
    let physics = Physics::analytic();
    let arg = |i: usize, d: f64| std::env::args().nth(i).map(|s| s.parse().unwrap()).unwrap_or(d);
    let points = arg(2, 800.0) as usize;
    let dlog = arg(3, 0.02);
    let age = arg(4, 0.0);
    let p = StarParams { mass, n_points: points, ..StarParams::sun() };
    let t0 = std::time::Instant::now();
    let m = solve_pre_main_sequence(&p, &physics, &mut NoControl).unwrap();
    let g = &m.globals;
    println!(
        "start R={:.3} L={:.3} Teff={:.0} Tc={:.3e} frac_grav={:.4} virial={:.5} conv_core={:.3} env={:?} tKH={:.3e}",
        g.radius,
        g.luminosity,
        g.teff,
        g.tc,
        g.frac_grav,
        g.virial_ratio,
        g.conv_core_q,
        g.conv_env_base_q,
        kelvin_helmholtz_yr(&m)
    );
    let stop = if age > 0.0 { StopCondition::Age(age) } else { StopCondition::Zams };
    let opts = EvolutionOptions { stop, dlog_target: dlog, pulsation: false, ..Default::default() };
    let mut evo = Evolution::pre_main_sequence(m, opts);
    loop {
        match evo.step(&physics, &mut NoControl).unwrap() {
            EvolutionStep::Advanced { .. } => {
                let g = &evo.model.globals;
                if evo.steps.is_multiple_of(10) || !evo.on_pre_main_sequence() {
                    let ec = g.energy_check().unwrap();
                    println!(
                        "{:4} age={:.4e} R={:.4} L={:.4} Teff={:.0} Tc={:.3e} fnuc={:.4} fgrav={:.4} vir={:.5} res={:.2e} cc={:.3} {:?}",
                        evo.steps,
                        g.age_yr,
                        g.radius,
                        g.luminosity,
                        g.teff,
                        g.tc,
                        nuclear_fraction(&evo.model),
                        g.frac_grav,
                        g.virial_ratio,
                        ec.residual,
                        g.conv_core_q,
                        g.phase
                    );
                }
            }
            EvolutionStep::Finished(r) => {
                println!("finished: {r}");
                break;
            }
        }
    }
    let z = solve_model(&p, &physics, None, &mut NoControl).unwrap();
    let (a, b) = (&evo.model.globals, &z.globals);
    println!(
        "end vs ZAMS: L {:.4}/{:.4} R {:.4}/{:.4} Teff {:.0}/{:.0} Xc {:.5}/{:.5}  time {:?}",
        a.luminosity,
        b.luminosity,
        a.radius,
        b.radius,
        a.teff,
        b.teff,
        a.x_c,
        b.x_c,
        t0.elapsed()
    );
}
