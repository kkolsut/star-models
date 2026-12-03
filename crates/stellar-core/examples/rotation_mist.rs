//! Plan 5.2 validity: the structural effect of rotation on the ZAMS against the
//! MIST v1.2 grid (Choi et al. 2016; MESA, [Fe/H] = 0, v/v_crit = 0.4 and 0).
//!
//! MIST shifts (rotating − non-rotating, both at the same central hydrogen just
//! after the ZAMS, EEP ≈ 215) were read from the `*.track.eep` files of
//! `MIST_v1.2_feh_p0.00_afe_p0.0_vvcrit{0.0,0.4}_EEPS`. Their surface Ω was
//! converted to ω = Ω/Ω_crit of this code, Ω_crit = √(8GM/27R³), with R the
//! MIST radius. Both codes start from the same composition (X = 0.7154,
//! Z = 0.0142, protosolar Asplund et al. 2009 as in MIST); differences between
//! the shifts, not between the absolute values, measure the approximation.
//!
//! Run: `cargo run --release -p stellar-core --example rotation_mist [analytic|all] [points]`

use stellar_core::physics::options::PhysicsOptions;
use stellar_core::{NoControl, Physics, StarParams, solve_model};

/// (M [M☉], ω of this code, MIST ΔL/L [%], ΔR/R [%], ΔT_c/T_c [%], MIST v_eq [km/s]).
const MIST: [(f64, f64, f64, f64, f64, f64); 5] = [
    (1.5, 0.401, -0.66, 1.35, -0.114, 97.0),
    (3.0, 0.778, -2.38, 5.43, -0.198, 227.0),
    (5.0, 0.765, -2.75, 5.00, -0.202, 251.0),
    (10.0, 0.669, -2.66, 3.55, -0.204, 256.0),
    (20.0, 0.616, -2.36, 3.01, -0.189, 275.0),
];

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let all = args.get(1).map(String::as_str) == Some("all");
    let n: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(400);
    let physics = if all { Physics::from_options(&PhysicsOptions::all_upgrades()) } else { Physics::analytic() };
    println!("physics: {}, {n} points\n", physics.describe());
    println!("| M [M☉] | ω | v_eq [km/s] here / MIST | ΔL/L here / MIST | ΔR/R here / MIST | ΔT_c/T_c here / MIST |");
    println!("|---|---|---|---|---|---|");
    for (mass, omega, dl, dr, dtc, v_mist) in MIST {
        let base = StarParams { mass, x: 0.7154, z: 0.0142, n_points: n, ..StarParams::sun() };
        let m0 = solve_model(&base, &physics, None, &mut NoControl).expect("ω = 0");
        let m1 = solve_model(&StarParams { omega, ..base }, &physics, Some(&m0), &mut NoControl).expect("rotating");
        let (g0, g1) = (&m0.globals, &m1.globals);
        let pct = |a: f64, b: f64| 100.0 * (b / a - 1.0);
        println!(
            "| {mass} | {omega:.3} | {:.0} / {v_mist:.0} | {:+.2}% / {dl:+.2}% | {:+.2}% / {dr:+.2}% | {:+.3}% / {dtc:+.3}% |",
            g1.v_eq_km_s,
            pct(g0.luminosity, g1.luminosity),
            pct(g0.radius, g1.radius),
            pct(g0.tc, g1.tc),
        );
    }
}
