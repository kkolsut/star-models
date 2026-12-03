//! Tridiagonal solver for implicit, conservative transport on a mesh
//! (composition diffusion and settling, angular-momentum diffusion; plans
//! 8.1, 8.4, 8.5).
//!
//! The matrices of a conservative implicit step have off-diagonal elements
//! ≤ 0 and known column sums: each flux between two cells enters both rows
//! with opposite signs, so column k sums to the weight w_k of cell k (its mass,
//! or its moment of inertia). The diagonal is not stored but implied by the
//! column sums, and Thomas elimination is written so that every pivot is a sum
//! of positive terms (no cancellation). This keeps the step exact to rounding
//! when the couplings exceed the weights by many orders of magnitude, as in a
//! convective zone (D ~ 10¹⁵ cm² s⁻¹ against a time step of 10⁶ yr).

/// Solve the tridiagonal system with off-diagonals `sub[k]` (coefficient of
/// x_{k−1} in row k; `sub[0]` unused) and `sup[k]` (coefficient of x_{k+1} in
/// row k; the last unused), both ≤ 0, whose column k sums to `w[k]` > 0. The
/// diagonal is b_k = w_k − sub[k+1] − sup[k−1].
///
/// With pivots p_k = b_k − sub[k] sup[k−1]/p_{k−1}, the quantity
/// e_k = p_k + sub[k+1] obeys e_k = w_k − sup[k−1] e_{k−1}/p_{k−1}, a sum of
/// positive terms, and p_k = e_k − sub[k+1].
pub fn solve_conservative(w: &[f64], sub: &[f64], sup: &[f64], rhs: &[f64]) -> Vec<f64> {
    let n = w.len();
    assert!(sub.len() == n && sup.len() == n && rhs.len() == n);
    if n == 0 {
        return Vec::new();
    }
    let sub_next = |k: usize| if k + 1 < n { sub[k + 1] } else { 0.0 };
    let mut cp = vec![0.0; n];
    let mut dp = vec![0.0; n];
    let mut e = w[0];
    let mut p = e - sub_next(0);
    cp[0] = sup[0] / p;
    dp[0] = rhs[0] / p;
    for k in 1..n {
        e = w[k] - sup[k - 1] * e / p;
        p = e - sub_next(k);
        cp[k] = if k + 1 < n { sup[k] / p } else { 0.0 };
        dp[k] = (rhs[k] - sub[k] * dp[k - 1]) / p;
    }
    let mut x = vec![0.0; n];
    x[n - 1] = dp[n - 1];
    for k in (0..n - 1).rev() {
        x[k] = dp[k] - cp[k] * x[k + 1];
    }
    x
}

#[cfg(test)]
#[allow(clippy::needless_range_loop)]
mod tests {
    use super::*;

    /// Dense residual of the system for a check.
    fn residual(w: &[f64], sub: &[f64], sup: &[f64], rhs: &[f64], x: &[f64]) -> f64 {
        let n = w.len();
        let mut worst: f64 = 0.0;
        for k in 0..n {
            let below = if k + 1 < n { sub[k + 1] } else { 0.0 };
            let above = if k > 0 { sup[k - 1] } else { 0.0 };
            let b = w[k] - below - above;
            let mut r = b * x[k] - rhs[k];
            if k > 0 {
                r += sub[k] * x[k - 1];
            }
            if k + 1 < n {
                r += sup[k] * x[k + 1];
            }
            worst = worst.max(r.abs() / rhs[k].abs().max(1e-300));
        }
        worst
    }

    #[test]
    fn diffusion_conserves_and_solves() {
        let n = 50;
        let w: Vec<f64> = (0..n).map(|k| 1.0 + 0.1 * k as f64).collect();
        let s: Vec<f64> = (0..n).map(|k| if k == 0 { 0.0 } else { -0.5 * (k % 7) as f64 }).collect();
        let sub = s.clone();
        let mut sup = vec![0.0; n];
        sup[..n - 1].copy_from_slice(&s[1..]);
        let v: Vec<f64> = (0..n).map(|k| (k as f64 * 0.3).sin() + 2.0).collect();
        let rhs: Vec<f64> = (0..n).map(|k| w[k] * v[k]).collect();
        let x = solve_conservative(&w, &sub, &sup, &rhs);
        assert!(residual(&w, &sub, &sup, &rhs, &x) < 1e-13);
        let before: f64 = rhs.iter().sum();
        let after: f64 = (0..n).map(|k| w[k] * x[k]).sum();
        assert!((after / before - 1.0).abs() < 1e-14);
    }

    /// Couplings 10²⁰ times the weights: a block mixes to its mean, exactly,
    /// and the uncoupled cells are untouched.
    #[test]
    fn huge_couplings_give_the_mean() {
        let n = 20;
        let w: Vec<f64> = (0..n).map(|k| 1.0 + k as f64).collect();
        let mut sub = vec![0.0; n];
        let mut sup = vec![0.0; n];
        for k in 1..10 {
            sub[k] = -1e20;
            sup[k - 1] = -1e20;
        }
        let v: Vec<f64> = (0..n).map(|k| if k < 5 { 0.1 } else { 0.7 }).collect();
        let rhs: Vec<f64> = (0..n).map(|k| w[k] * v[k]).collect();
        let x = solve_conservative(&w, &sub, &sup, &rhs);
        let mean = (0..10).map(|k| w[k] * v[k]).sum::<f64>() / w[..10].iter().sum::<f64>();
        for k in 0..10 {
            assert!((x[k] - mean).abs() < 1e-14, "{k}: {} vs {mean}", x[k]);
        }
        for k in 10..n {
            assert!((x[k] - v[k]).abs() < 1e-15);
        }
    }

    /// Upwind advection keeps the column sums: total conserved.
    #[test]
    fn advection_conserves() {
        let n = 30;
        let w = vec![2.0; n];
        let mut sub = vec![0.0; n];
        let mut sup = vec![0.0; n];
        // Outward flux u at every face: row k+1 gets −u on x_k.
        for k in 0..n - 1 {
            sub[k + 1] = -3.0;
            sup[k] = -0.1;
        }
        let rhs: Vec<f64> = (0..n).map(|k| 1.0 + k as f64).collect();
        let x = solve_conservative(&w, &sub, &sup, &rhs);
        assert!(residual(&w, &sub, &sup, &rhs, &x) < 1e-12);
        let after: f64 = x.iter().map(|v| 2.0 * v).sum();
        assert!((after / rhs.iter().sum::<f64>() - 1.0).abs() < 1e-14);
    }
}
