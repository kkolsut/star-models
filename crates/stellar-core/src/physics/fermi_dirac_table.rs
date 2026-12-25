//! Tabulated generalised Fermi–Dirac integrals (plan 6.6, `docs/physics/02`).
//!
//! The quadrature of [`super::fermi_dirac`] costs about 25 µs per call, and a
//! Fermi–Dirac EOS state needs some 35 calls (the η root, the derivatives in
//! (η, ln T), the pressure-ionisation inversion). This module interpolates
//! g_k = ln F_k(η, ϑ), k = 1/2, 3/2, 5/2, instead:
//!
//! * coordinates ξ = asinh(η/A) with A = 2 (spacing ≈ 0.04 in η near η = 0,
//!   2% of |η| far from it; ln F_k is nearly linear in η for η ≪ 0 and in ln η
//!   for η ≫ 1) and s = ln ϑ, uniform grids;
//! * bicubic Hermite interpolation with **exact node derivatives**: g, ∂g/∂ξ
//!   and ∂g/∂s from the quadrature's own η and ϑ derivatives, the cross
//!   derivative ∂²g/∂ξ∂s by a central difference of ∂g/∂ξ in s. The
//!   interpolant is C¹ (rule 3) and its error is fourth order in the spacing;
//! * F_k = e^g, ∂F_k/∂η and ∂F_k/∂ϑ from the derivatives of the interpolant
//!   (continuous; they enter only the η root and the pressure-ionisation
//!   term, never a thermodynamic derivative, which the EOS takes by central
//!   differences of interpolated values).
//!
//! The table covers −100 ≤ η ≤ [`ETA_TABLE_MAX`] and 10⁻⁸ ≤ ϑ ≤ 1 inside the
//! quadrature's domain (ϑ·x_b ≤ 10). Rows of constant ϑ are built at first
//! use (about 3 quadratures per node, ~40 ms per row), so a run pays only for
//! the temperatures it visits. Below η = −100 the classical limit
//! F_k ∝ e^η is taken from the table's η = −100 column, as the quadrature
//! module does. Outside the table (or in a cell touching the edge of the
//! quadrature domain) the quadrature is used directly.
//!
//! Accuracy (test `table_matches_quadrature`, 3786 random points): relative
//! error of F_k at most 4.8×10⁻⁸, at ϑ ≈ 0.6 (T ≈ 4×10⁹ K, beyond any model of
//! this code), of the derivatives 7.7×10⁻⁵.

use std::sync::OnceLock;

use super::fermi_dirac::{ETA_MIN, FdError, FdIntegrals, THETA_MAX, THETA_MIN, fermi_dirac};

/// Scale of the η coordinate, η = A sinh ξ.
const A: f64 = 2.0;
/// Largest tabulated η.
pub const ETA_TABLE_MAX: f64 = 500.0;
const D_XI: f64 = 0.02;
const D_S: f64 = 0.1;
/// Step in s of the central difference for the cross derivative.
const S_STEP: f64 = 1e-3;

struct Grid {
    xi0: f64,
    nxi: usize,
    s0: f64,
    ns: usize,
    /// Rows of constant s: per ξ node, per k, [g, g_ξ, g_s, g_ξs] (NaN if
    /// outside the quadrature domain).
    rows: Vec<OnceLock<Vec<[[f64; 4]; 3]>>>,
}

fn grid() -> &'static Grid {
    static G: OnceLock<Grid> = OnceLock::new();
    G.get_or_init(|| {
        let xi0 = (ETA_MIN / A).asinh();
        let xi1 = (ETA_TABLE_MAX / A).asinh();
        let nxi = ((xi1 - xi0) / D_XI).ceil() as usize + 1;
        let s0 = THETA_MIN.ln();
        let s1 = THETA_MAX.ln();
        let ns = ((s1 - s0) / D_S).ceil() as usize + 1;
        Grid { xi0, nxi, s0, ns, rows: (0..ns).map(|_| OnceLock::new()).collect() }
    })
}

/// g_ξ = (∂F/∂η / F) dη/dξ at (η, ϑ), per k.
fn g_xi(a: &FdIntegrals, deta_dxi: f64) -> [f64; 3] {
    [0, 1, 2].map(|k| a.d_eta[k] / a.f[k] * deta_dxi)
}

fn node(xi: f64, s: f64) -> [[f64; 4]; 3] {
    let eta = A * xi.sinh();
    let deta_dxi = A * xi.cosh();
    let theta = s.exp();
    let nan = [[f64::NAN; 4]; 3];
    let Ok(a) = fermi_dirac(eta, theta) else { return nan };
    // The ends of the ϑ range: one-sided difference.
    let (sp, sm) = ((s + S_STEP).min(THETA_MAX.ln()), (s - S_STEP).max(THETA_MIN.ln()));
    let (Ok(p), Ok(m)) = (fermi_dirac(eta, sp.exp()), fermi_dirac(eta, sm.exp())) else { return nan };
    let (gp, gm) = (g_xi(&p, deta_dxi), g_xi(&m, deta_dxi));
    let gx = g_xi(&a, deta_dxi);
    [0, 1, 2].map(|k| [a.f[k].ln(), gx[k], a.d_theta[k] / a.f[k] * theta, (gp[k] - gm[k]) / (sp - sm)])
}

impl Grid {
    fn row(&self, j: usize) -> &[[[f64; 4]; 3]] {
        self.rows[j].get_or_init(|| {
            let s = self.s0 + j as f64 * D_S;
            (0..self.nxi).map(|i| node(self.xi0 + i as f64 * D_XI, s)).collect()
        })
    }
}

/// Cubic Hermite basis on [0, 1] (value at 0, slope at 0, value at 1, slope
/// at 1) and its derivative.
#[inline]
fn basis(t: f64) -> ([f64; 4], [f64; 4]) {
    let t2 = t * t;
    let t3 = t2 * t;
    (
        [2.0 * t3 - 3.0 * t2 + 1.0, t3 - 2.0 * t2 + t, -2.0 * t3 + 3.0 * t2, t3 - t2],
        [6.0 * t2 - 6.0 * t, 3.0 * t2 - 4.0 * t + 1.0, -6.0 * t2 + 6.0 * t, 3.0 * t2 - 2.0 * t],
    )
}

/// (g, ∂g/∂ξ, ∂g/∂s) per k at (ξ, s), or `None` outside the table.
fn interpolate(xi: f64, s: f64) -> Option<[[f64; 3]; 3]> {
    let g = grid();
    let fi = (xi - g.xi0) / D_XI;
    let fj = (s - g.s0) / D_S;
    if !(fi >= 0.0 && fj >= -1e-12) {
        return None;
    }
    let i = (fi.floor() as usize).min(g.nxi - 2);
    let j = (fj.max(0.0).floor() as usize).min(g.ns - 2);
    let (t, u) = (fi - i as f64, fj.max(0.0) - j as f64);
    if t > 1.0 + 1e-12 || u > 1.0 + 1e-12 {
        return None;
    }
    let (bt, dbt) = basis(t);
    let (bu, dbu) = basis(u);
    let (r0, r1) = (g.row(j), g.row(j + 1));
    let corners = [(&r0[i], 0, 0), (&r0[i + 1], 1, 0), (&r1[i], 0, 1), (&r1[i + 1], 1, 1)];
    let mut out = [[0.0; 3]; 3];
    for (c, a, b) in corners {
        // Basis indices: value at a = 2a, slope at a = 2a + 1. Weights of
        // (g, g_ξ, g_s, g_ξs) in the value and in its two derivatives.
        let (va, sa) = (2 * a, 2 * a + 1);
        let (vb, sb) = (2 * b, 2 * b + 1);
        let weights = |x: &[f64; 4], y: &[f64; 4]| {
            [x[va] * y[vb], x[sa] * D_XI * y[vb], x[va] * y[sb] * D_S, x[sa] * D_XI * y[sb] * D_S]
        };
        let (w, wx, ws) = (weights(&bt, &bu), weights(&dbt, &bu), weights(&bt, &dbu));
        for k in 0..3 {
            for (q, &g) in c[k].iter().enumerate() {
                out[k][0] += w[q] * g;
                out[k][1] += wx[q] * g;
                out[k][2] += ws[q] * g;
            }
        }
    }
    // A node outside the domain of the quadrature is NaN in every entry.
    if !out.iter().all(|o| o[0].is_finite()) {
        return None;
    }
    for o in &mut out {
        o[1] /= D_XI;
        o[2] /= D_S;
    }
    Some(out)
}

/// The integrals from the table at (η ≥ −100, ϑ), or `None` outside it.
fn from_table(eta: f64, theta: f64) -> Option<FdIntegrals> {
    let xi = (eta / A).asinh();
    // A cosh(asinh(η/A)).
    let deta_dxi = (A * A + eta * eta).sqrt();
    let g = interpolate(xi, theta.ln())?;
    let mut a = FdIntegrals::default();
    for k in 0..3 {
        let f = g[k][0].exp();
        a.f[k] = f;
        a.d_eta[k] = f * g[k][1] / deta_dxi;
        a.d_theta[k] = f * g[k][2] / theta;
    }
    Some(a)
}

/// Generalised Fermi–Dirac integrals at (η, ϑ): from the table where it
/// covers (η, ϑ), from the quadrature [`fermi_dirac`] elsewhere; same domain
/// and errors as the quadrature.
pub fn fermi_dirac_fast(eta: f64, theta: f64) -> Result<FdIntegrals, FdError> {
    if !(THETA_MIN..=THETA_MAX).contains(&theta) || !eta.is_finite() {
        return fermi_dirac(eta, theta);
    }
    if eta < ETA_MIN {
        // Classical limit from the η = −100 column (see the module comment).
        if let Some(mut a) = from_table(ETA_MIN, theta) {
            let s = (eta - ETA_MIN).exp();
            for k in 0..3 {
                a.f[k] *= s;
                a.d_eta[k] = a.f[k];
                a.d_theta[k] *= s;
            }
            return Ok(a);
        }
        return fermi_dirac(eta, theta);
    }
    if eta <= ETA_TABLE_MAX
        && let Some(a) = from_table(eta, theta)
    {
        return Ok(a);
    }
    fermi_dirac(eta, theta)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Pseudo-random numbers in [0, 1) (no dependency).
    fn lcg(state: &mut u64) -> f64 {
        *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (*state >> 11) as f64 / (1u64 << 53) as f64
    }

    #[test]
    fn table_matches_quadrature() {
        let mut st = 7u64;
        let (mut worst, mut worst_d, mut n) = (0.0f64, 0.0f64, 0);
        let mut at = (0.0, 0.0);
        for _ in 0..4000 {
            let eta = -110.0 + 400.0 * lcg(&mut st).powi(2);
            let theta = (THETA_MIN.ln() * lcg(&mut st)).exp();
            let (Ok(exact), Ok(fast)) = (fermi_dirac(eta, theta), fermi_dirac_fast(eta, theta)) else { continue };
            n += 1;
            for k in 0..3 {
                let e = (fast.f[k] / exact.f[k] - 1.0).abs();
                if e > worst {
                    worst = e;
                    at = (eta, theta);
                }
                worst_d = worst_d.max((fast.d_eta[k] / exact.d_eta[k] - 1.0).abs());
                worst_d = worst_d.max((fast.d_theta[k] / exact.d_theta[k] - 1.0).abs());
            }
        }
        eprintln!(
            "{n} points: largest relative error {worst:.1e} in F_k, {worst_d:.1e} in the derivatives; worst F at η = {:.2}, ϑ = {:.2e}",
            at.0, at.1
        );
        assert!(n > 3000);
        assert!(worst < 1e-7, "{worst:e}");
        assert!(worst_d < 2e-4, "{worst_d:e}");
    }

    /// C¹ across cell edges: value and η-derivative continuous at a node line.
    #[test]
    fn continuous_across_cells() {
        let g = grid();
        let xi = g.xi0 + 300.0 * D_XI;
        let eta = A * xi.sinh();
        let theta = (g.s0 + 50.5 * D_S).exp();
        let e = 1e-10;
        let (l, r) = (fermi_dirac_fast(eta - e, theta).unwrap(), fermi_dirac_fast(eta + e, theta).unwrap());
        for k in 0..3 {
            assert!((l.f[k] / r.f[k] - 1.0).abs() < 1e-9);
            assert!((l.d_eta[k] / r.d_eta[k] - 1.0).abs() < 1e-7);
        }
    }

    #[test]
    fn outside_the_table_uses_the_quadrature() {
        for (eta, theta) in [(800.0, 1e-3), (2000.0, 1e-4)] {
            assert_eq!(fermi_dirac_fast(eta, theta).unwrap(), fermi_dirac(eta, theta).unwrap());
        }
        assert!(fermi_dirac_fast(1.0, 2.0).is_err());
    }
}
