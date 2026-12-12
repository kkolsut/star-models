//! MLT++ (plan P.17, `docs/physics/05`): a reduction of the superadiabatic
//! gradient in radiation-dominated convective envelopes near the Eddington
//! limit, after Paxton et al. (2013, ApJS 208, 4, §7.2, read 2026-12-12 from
//! arXiv:1301.0319) as implemented in MESA (`star/private/turb_info.f90`,
//! `set_gradT_excess_alpha` and `adjust_gradT_excess`, with the defaults of
//! `star/defaults/controls.defaults`, read 2026-12-12).
//!
//! A numerical device, not physics: it lets models pass phases where MLT gives
//! density inversions and very small time steps. Per model a boost fraction
//! α ∈ [0, 1] follows from λ_max = max L_rad/L_Edd and β_min = min P_gas/P;
//! where ∇ − ∇_ad > f₁ the gradient becomes a∇ + (1 − a)∇_ad with
//! a = f₂ + (1 − f₂)(1 − α). MESA's time smoothing of α (age fraction 0.9) is
//! not reproduced: α is computed from the previous model each step.

/// MESA defaults.
pub const F1: f64 = 1e-4;
pub const F2: f64 = 1e-3;
pub const LAMBDA1: f64 = 1.0;
pub const BETA1: f64 = 0.35;
pub const LAMBDA2: f64 = 0.5;
pub const BETA2: f64 = 0.25;
pub const DLAMBDA: f64 = 0.1;
pub const DBETA: f64 = 0.1;

/// Boost fraction α(λ_max, β_min) (MESA `set_gradT_excess_alpha`, without the
/// time smoothing). λ is capped at 1.
pub fn boost_fraction(lambda: f64, beta: f64) -> f64 {
    let lambda = lambda.min(1.0);
    let ramp = |limit: f64| {
        if beta <= limit {
            1.0
        } else if beta < limit + DBETA {
            (limit + DBETA - beta) / DBETA
        } else {
            0.0
        }
    };
    let a = if lambda >= LAMBDA1 {
        ramp(BETA1)
    } else if lambda >= LAMBDA2 {
        ramp(BETA2 + (lambda - LAMBDA2) * (BETA1 - BETA2) / (LAMBDA1 - LAMBDA2))
    } else if lambda > LAMBDA2 - DLAMBDA {
        if beta <= BETA2 {
            1.0
        } else if beta < BETA2 + DBETA {
            (lambda - (LAMBDA2 - DLAMBDA)) / DLAMBDA
        } else {
            0.0
        }
    } else {
        0.0
    };
    if a < 1e-4 {
        0.0
    } else if a > 0.9999 {
        1.0
    } else {
        a
    }
}

/// The reduced gradient for boost fraction `alpha` (MESA `adjust_gradT_excess`).
pub fn reduce(nabla: f64, nabla_ad: f64, alpha: f64) -> f64 {
    if !(alpha > 0.0) || nabla - nabla_ad <= F1 {
        return nabla;
    }
    let a = F2 + (1.0 - F2) * (1.0 - alpha);
    a * nabla + (1.0 - a) * nabla_ad
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn boost_fraction_corners() {
        // Near the Eddington limit and radiation-dominated: full boost.
        assert_eq!(boost_fraction(1.0, 0.2), 1.0);
        // Gas-dominated or far from the limit: none.
        assert_eq!(boost_fraction(1.0, 0.9), 0.0);
        assert_eq!(boost_fraction(0.1, 0.1), 0.0);
        // Linear ramps in between, continuous at the edges.
        assert!((boost_fraction(1.0, 0.40) - 0.5).abs() < 1e-12);
        let e = 1e-9;
        assert!((boost_fraction(0.75, 0.30 + 0.05 - e) - boost_fraction(0.75, 0.30 + 0.05 + e)).abs() < 1e-6);
        // Reduction: full boost leaves f₂ of the excess.
        let r = reduce(0.6, 0.25, 1.0);
        assert!((r - (0.25 + F2 * 0.35)).abs() < 1e-12);
        assert_eq!(reduce(0.6, 0.25, 0.0), 0.6);
        assert_eq!(reduce(0.25 + 0.5 * F1, 0.25, 1.0), 0.25 + 0.5 * F1);
    }
}
