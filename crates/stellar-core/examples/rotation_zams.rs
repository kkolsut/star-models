//! Plan 5.2: rotating ZAMS models (spherical approximation) at several
//! Ω/Ω_crit; prints L, R, T_eff, T_c, v_eq, J and the virial check.
//!
//! Run: `cargo run --release -p stellar-core --example rotation_zams [mass] [points]`

use stellar_core::{NoControl, Physics, StarParams, solve_model};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mass: f64 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(5.0);
    let n: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(800);
    let physics = Physics::analytic();
    let mut warm = None;
    println!("| ω | L [L☉] | R [R☉] | T_eff [K] | T_c [K] | v_eq [km/s] | J [g cm² s⁻¹] | 1 − f_P(R) | virial − 1 |");
    println!("|---|---|---|---|---|---|---|---|---|");
    for omega in [0.0, 0.2, 0.4, 0.6, 0.8] {
        let p = StarParams { mass, n_points: n, omega, ..StarParams::sun() };
        let m = solve_model(&p, &physics, warm.as_ref(), &mut NoControl).expect("model");
        let g = &m.globals;
        let k = m.profile.len() - 1;
        let pr = &m.profile;
        let fp = 1.0 - 1.5 * pr.j[k] * pr.j[k] / (stellar_core::constants::G * pr.m[k] * pr.r[k]);
        println!(
            "| {omega:.1} | {:.5} | {:.5} | {:.0} | {:.5e} | {:.1} | {:.4e} | {:.4} | {:.1e} |",
            g.luminosity,
            g.radius,
            g.teff,
            g.tc,
            g.v_eq_km_s,
            g.j_total,
            1.0 - fp,
            g.virial_ratio - 1.0
        );
        warm = Some(m);
    }
}
