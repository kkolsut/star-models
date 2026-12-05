//! Plan 8.6: final solar calibration with gravitational settling. Adjusts the
//! initial helium Y₀, the initial (Z/X)₀ and α_MLT so that 1 M☉ at 4.57 Gyr
//! has L☉, R☉ and the surface (Z/X)☉ = 0.0245 of the Grevesse & Noels (1993)
//! mixture (the mixture of the opacity tables), with settling of helium and
//! metals (Thoul et al. 1994) and the full stage-4 physics.
//!
//! Newton's method in (Y₀, ln (Z/X)₀, α) with Broyden updates. The starting
//! Jacobian takes the L and R derivatives in Y₀ and α of the provisional
//! calibration (plan 7.8, `docs/measurements/solar-calibration.md`) and one
//! finite difference in (Z/X)₀, to save evaluations of about an hour each.
//!
//! Run: `cargo run --release -p stellar-core --example solar_calibration_settling [points] [dlog] [dx]`
//! (defaults 400, 0.05, 0.05 as for plan 7.8); append `eval Y₀ (Z/X)₀ α` to
//! evaluate one point only.

use stellar_core::mixture::GN93;
use stellar_core::physics::options::PhysicsOptions;
use stellar_core::structure::model::MixingParams;
use stellar_core::{
    Evolution, EvolutionOptions, EvolutionStep, NoControl, Physics, StarModel, StarParams, StopCondition, solve_model,
};

/// Grevesse & Noels (1993) photospheric (Z/X)☉.
const ZX_SUN: f64 = 0.0245;
const AGE: f64 = 4.57e9;

/// Parameters for u = (Y₀, ln (Z/X)₀, α).
fn params(u: [f64; 3], n: usize) -> StarParams {
    let zx = u[1].exp();
    let x = (1.0 - u[0]) / (1.0 + zx);
    StarParams {
        mass: 1.0,
        x,
        z: zx * x,
        alpha_mlt: u[2],
        f_cno: GN93.f_cno,
        n_points: n,
        mixing: MixingParams { settling: true, ..Default::default() },
        ..StarParams::sun()
    }
}

struct Eval {
    f: [f64; 3],
    zams: StarModel,
    end: StarModel,
}

fn evaluate(p: &StarParams, physics: &Physics, warm: Option<&StarModel>, steps: (f64, f64)) -> Eval {
    let t0 = std::time::Instant::now();
    let zams = solve_model(p, physics, warm, &mut NoControl).expect("ZAMS");
    let opts = EvolutionOptions {
        stop: StopCondition::Age(AGE),
        pulsation: false,
        dlog_target: steps.0,
        dx_max: steps.1,
        ..Default::default()
    };
    let mut evo = Evolution::new(zams.clone(), opts);
    loop {
        match evo.step(physics, &mut NoControl).expect("evolution") {
            EvolutionStep::Advanced { .. } => {}
            EvolutionStep::Finished(r) => {
                assert!((evo.model.globals.age_yr / AGE - 1.0).abs() < 1e-6, "stopped early: {r}");
                break;
            }
        }
    }
    let end = evo.model;
    let pr = &end.profile;
    let n = pr.len();
    let zx_s = (pr.z[n - 1] + pr.x_c[n - 1] + pr.x_o[n - 1]) / pr.x[n - 1];
    let g = &end.globals;
    let f = [g.luminosity.ln(), g.radius.ln(), (zx_s / ZX_SUN).ln()];
    eprintln!(
        "  Y₀ = {:.5}, (Z/X)₀ = {:.5}, α = {:.4}: L = {:.5}, R = {:.5}, (Z/X)_s = {:.5}, Y_s = {:.4} ({} steps, {:.0} s)",
        p.y(),
        p.z / p.x,
        p.alpha_mlt,
        g.luminosity,
        g.radius,
        zx_s,
        pr.y[n - 1],
        evo.steps,
        t0.elapsed().as_secs_f64()
    );
    Eval { f, zams, end }
}

fn solve3(a: [[f64; 3]; 3], b: [f64; 3]) -> [f64; 3] {
    let det = |m: [[f64; 3]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let d = det(a);
    std::array::from_fn(|j| {
        let mut m = a;
        for i in 0..3 {
            m[i][j] = b[i];
        }
        det(m) / d
    })
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let n: usize = args.first().map(|s| s.parse().unwrap()).unwrap_or(400);
    let steps: (f64, f64) = (
        args.get(1).map(|s| s.parse().unwrap()).unwrap_or(0.05),
        args.get(2).map(|s| s.parse().unwrap()).unwrap_or(0.05),
    );
    let physics = Physics::from_options(&PhysicsOptions::all_upgrades());
    eprintln!("physics: {}", physics.describe());
    // Start: the provisional calibration, (Z/X)₀ 10% above the surface target;
    // or, with `eval Y₀ (Z/X)₀ α` after the three numbers, only that point.
    let mut u = [0.2834, (1.1 * ZX_SUN).ln(), 2.02];
    let eval_only = args.get(3).map(String::as_str) == Some("eval");
    if eval_only {
        let v: Vec<f64> = args[4..7].iter().map(|s| s.parse().unwrap()).collect();
        u = [v[0], v[1].ln(), v[2]];
    }
    let mut e = evaluate(&params(u, n), &physics, None, steps);
    // Jacobian rows (ln L, ln R, ln (Z/X)_s), columns (Y₀, ln (Z/X)₀, α);
    // Y₀ and α columns from plan 7.8, the (Z/X)₀ column by a difference.
    let mut jac = [[9.4886, 0.0, 0.0260], [2.0109, 0.0, -0.0987], [0.0, 0.0, 0.0]];
    if !eval_only {
        let h = 0.05;
        let mut v = u;
        v[1] += h;
        let ej = evaluate(&params(v, n), &physics, Some(&e.zams), steps);
        for i in 0..3 {
            jac[i][1] = (ej.f[i] - e.f[i]) / h;
        }
        eprintln!("  ∂/∂ln(Z/X)₀: {:+.4} {:+.4} {:+.4}", jac[0][1], jac[1][1], jac[2][1]);
    }
    for it in 0..8 {
        if eval_only || e.f.iter().all(|v| v.abs() < 3e-4) {
            break;
        }
        let du = solve3(jac, e.f.map(|v| -v));
        let du = [du[0].clamp(-0.02, 0.02), du[1].clamp(-0.1, 0.1), du[2].clamp(-0.3, 0.3)];
        let u_new = [u[0] + du[0], u[1] + du[1], u[2] + du[2]];
        let e_new = evaluate(&params(u_new, n), &physics, Some(&e.zams), steps);
        let df: [f64; 3] = std::array::from_fn(|i| e_new.f[i] - e.f[i]);
        let jdu: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| jac[i][j] * du[j]).sum());
        let nn: f64 = du.iter().map(|v| v * v).sum();
        for i in 0..3 {
            for j in 0..3 {
                jac[i][j] += (df[i] - jdu[i]) * du[j] / nn;
            }
        }
        u = u_new;
        e = e_new;
        eprintln!("it {it}: ln L = {:+.2e}, ln R = {:+.2e}, ln (Z/X)_s = {:+.2e}", e.f[0], e.f[1], e.f[2]);
    }
    let p = params(u, n);
    let (z0, z1) = (&e.zams.profile, &e.end.profile);
    let (k0, k) = (z0.len() - 1, z1.len() - 1);
    let g = &e.end.globals;
    println!(
        "Final solar calibration with settling ({}, {} points, time-step targets dlog = {}, dX = {}):\n",
        physics.describe(),
        n,
        steps.0,
        steps.1
    );
    println!(
        "| Y₀ | X₀ | Z₀ | (Z/X)₀ | α_MLT | L [L☉] | R [R☉] | T_eff [K] | (Z/X)_s | Y_s | ΔY_s | ΔZ_s/Z₀ | envelope base [r/R] | T_c [K] | X_c |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|");
    println!(
        "| {:.4} | {:.4} | {:.5} | {:.5} | {:.3} | {:.4} | {:.4} | {:.0} | {:.5} | {:.4} | {:+.4} | {:+.3} | {} | {:.4e} | {:.4} |",
        p.y(),
        p.x,
        p.z,
        p.z / p.x,
        p.alpha_mlt,
        g.luminosity,
        g.radius,
        g.teff,
        (z1.z[k] + z1.x_c[k] + z1.x_o[k]) / z1.x[k],
        z1.y[k],
        z1.y[k] - z0.y[k0],
        z1.z[k] / z0.z[k0] - 1.0,
        g.conv_env_base_r.map(|r| format!("{r:.4}")).unwrap_or_else(|| "–".into()),
        g.tc,
        g.x_c
    );
}
