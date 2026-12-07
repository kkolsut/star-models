//! Polytropes as models for the pulsation tests.
#![allow(dead_code)]

use stellar_core::constants::{FOUR_PI, G, M_SUN, R_SUN};
use stellar_core::structure::model::Profile;
use stellar_core::{NoControl, Physics, StarModel, StarParams, solve_model};

/// Lane–Emden solution θ(ξ) of index n by RK4, up to the first zero ξ₁.
/// Returns (ξ, θ, dθ/dξ) on a fine grid and ξ₁.
pub fn lane_emden(n: f64) -> (Vec<(f64, f64, f64)>, f64) {
    let f = |x: f64, y: [f64; 2]| -> [f64; 2] { [y[1], -y[0].max(0.0).powf(n) - 2.0 * y[1] / x] };
    let h = 1e-5;
    let x0 = 1e-4;
    let mut x = x0;
    let mut y = [1.0 - x0 * x0 / 6.0, -x0 / 3.0];
    let mut out = vec![(x, y[0], y[1])];
    loop {
        let k1 = f(x, y);
        let k2 = f(x + h / 2.0, [y[0] + h / 2.0 * k1[0], y[1] + h / 2.0 * k1[1]]);
        let k3 = f(x + h / 2.0, [y[0] + h / 2.0 * k2[0], y[1] + h / 2.0 * k2[1]]);
        let k4 = f(x + h, [y[0] + h * k3[0], y[1] + h * k3[1]]);
        let next = [
            y[0] + h / 6.0 * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]),
            y[1] + h / 6.0 * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]),
        ];
        if next[0] <= 0.0 {
            let x1 = x + h * y[0] / (y[0] - next[0]);
            return (out, x1);
        }
        x += h;
        y = next;
        out.push((x, y[0], y[1]));
    }
}

pub const THETA_CUT: f64 = 1e-5;

/// A polytrope of index n, 1 M☉ and 1 R☉, with constant Γ₁, as a model the
/// pulsation code accepts. The mesh is dense towards the surface, which is cut
/// at θ = [`THETA_CUT`]. N² is set from the analytic stratification,
/// N² = (g²ρ/P)(n/(n+1) − 1/Γ₁).
pub fn polytrope_g1(n: f64, gamma1: f64, points: usize) -> StarModel {
    let (le, x1) = lane_emden(n);
    let (mass, radius) = (M_SUN, R_SUN);
    let a = radius / x1;
    let dtheta1 = {
        let (xl, _, dl) = le[le.len() - 1];
        dl * (xl / x1).powi(2)
    };
    let rho_c = mass / (FOUR_PI * a.powi(3) * (-x1 * x1 * dtheta1));
    let p_c = FOUR_PI * G * a * a * rho_c * rho_c / (n + 1.0);
    let last = le.iter().rposition(|&(_, t, _)| t > THETA_CUT).unwrap();
    let x_end = le[last].0;
    let mut pr = Profile::default();
    for i in 0..points {
        let s = i as f64 / (points - 1) as f64;
        let x = (x_end * (0.5 * s + 0.5 * (1.0 - (1.0 - s).powi(2)))).max(le[0].0);
        let j = le.partition_point(|&(xx, _, _)| xx < x).min(le.len() - 1);
        let (xx, t, d) = le[j];
        let m = -FOUR_PI * a.powi(3) * rho_c * xx * xx * d;
        let r = a * xx;
        let rho = rho_c * t.powf(n);
        let p = p_c * t.powf(n + 1.0);
        let g = G * m / (r * r);
        pr.q.push(m / mass);
        pr.m.push(m);
        pr.r.push(r);
        pr.rho.push(rho);
        pr.p.push(p);
        pr.gamma1.push(gamma1);
        pr.n2.push(g * g * rho / p * (n / (n + 1.0) - 1.0 / gamma1));
    }
    let mut model =
        solve_model(&StarParams { n_points: 200, ..StarParams::sun() }, &Physics::analytic(), None, &mut NoControl)
            .unwrap();
    model.profile = pr;
    model
}

/// Γ₁ = 5/3.
pub fn polytrope(n: f64, points: usize) -> StarModel {
    polytrope_g1(n, 5.0 / 3.0, points)
}
