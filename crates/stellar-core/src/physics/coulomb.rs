//! Coulomb (non-ideal ion) corrections to the EOS (plan P.2,
//! `docs/physics/02`, "Coulomb corrections").
//!
//! Free energy per ion of the classical one-component plasma (OCP) in the
//! liquid phase, Potekhin & Chabrier (2000, PRE 62, 8554), eq. 16 with the
//! parameters fitted to the Monte Carlo data of DeWitt & Slattery (1999)
//! (their Table I, first row; read from the arXiv version astro-ph/0009261 on
//! 2026-12-12):
//!
//! f(Γ) = A₁[√(Γ(A₂+Γ)) − A₂ ln(√(Γ/A₂) + √(1+Γ/A₂))] + 2A₃[√Γ − arctan √Γ]
//!        + B₁[Γ − B₂ ln(1 + Γ/B₂)] + (B₃/2) ln(1 + Γ²/B₄),
//!
//! A₃ = −√3/2 − A₁/√A₂, and the reduced internal energy u = Γ df/dΓ (their
//! eq. 15). Mixtures by the linear mixing rule, F = kT Σ_j N_j f(Γ_j) with
//! Γ_j = Z_j^{5/3} Γ_e, Γ_e = e²/(a_e kT), a_e = (3/4πn_e)^{1/3}, all ions at
//! their nuclear charge (full ionisation; the metals Z₀ as one species of the
//! mean charge and mass of the GN93 mixture). Electron polarisation (screening
//! of the ions by the electrons) is neglected, as is the solid phase
//! (Γ > 175).
//!
//! *Where it applies.* The term is multiplied by a weight w(T) that rises C¹
//! from 0 at log T = 5.5 to 1 at log T = 6.5, so that it is absent where H and
//! He ionise (the ionisation equilibrium of the EOS does not include it) and
//! complete where the plasma is fully ionised. With w the free energy
//! F = w(T) F_OCP(ρ, T) gives, per unit volume,
//!
//! P = w kT Σ n_j u_j / 3,   E = w kT Σ n_j u_j − T² w′ k Σ n_j f_j,
//!
//! which keeps the EOS thermodynamically consistent (test 6.1).

use crate::composition::Composition;
use crate::constants::{E_CHARGE, FOUR_PI, K_B, M_U};
use crate::mixture::GN93;

const A1: f64 = -0.9070;
const A2: f64 = 0.62954;
const B1: f64 = 4.56e-3;
const B2: f64 = 211.6;
const B3: f64 = -1.0e-4;
const B4: f64 = 4.62e-3;

fn a3() -> f64 {
    -(3f64.sqrt()) / 2.0 - A1 / A2.sqrt()
}

/// Free energy per ion f(Γ) = F/(N kT) of the liquid OCP.
pub fn f_ocp(g: f64) -> f64 {
    let sg = g.sqrt();
    A1 * ((g * (A2 + g)).sqrt() - A2 * ((g / A2).sqrt() + (1.0 + g / A2).sqrt()).ln())
        + 2.0 * a3() * (sg - sg.atan())
        + B1 * (g - B2 * (g / B2).ln_1p())
        + 0.5 * B3 * (g * g / B4).ln_1p()
}

/// Reduced internal energy u(Γ) = Γ df/dΓ (Potekhin & Chabrier 2000, eq. 15).
pub fn u_ocp(g: f64) -> f64 {
    g.powf(1.5) * (A1 / (g + A2).sqrt() + a3() / (g + 1.0)) + B1 * g * g / (g + B2) + B3 * g * g / (g * g + B4)
}

/// log T bounds of the weight w(T).
pub const LOG_T_ON: (f64, f64) = (5.5, 6.5);

/// Weight w(T) and T dw/dT.
fn weight(t: f64) -> (f64, f64) {
    let x = (t.log10() - LOG_T_ON.0) / (LOG_T_ON.1 - LOG_T_ON.0);
    if x <= 0.0 {
        (0.0, 0.0)
    } else if x >= 1.0 {
        (1.0, 0.0)
    } else {
        // smoothstep 3x² − 2x³; T dw/dT = (dw/dx)(dx/d ln T).
        let dwdx = 6.0 * x * (1.0 - x);
        (x * x * (3.0 - 2.0 * x), dwdx / (std::f64::consts::LN_10 * (LOG_T_ON.1 - LOG_T_ON.0)))
    }
}

/// Ion species (number per m_u, charge) at full ionisation.
fn species(c: &Composition) -> [(f64, f64); 5] {
    [(c.x, 1.0), (c.y / 4.0, 2.0), (c.z / GN93.mean_a, GN93.mean_z), (c.x_c / 12.0, 6.0), (c.x_o / 16.0, 8.0)]
}

/// Coulomb pressure and energy per unit volume at (ρ, T) (both ≤ 0 in the
/// liquid): (P_C, E_C) [dyn cm⁻², erg cm⁻³].
pub fn coulomb(rho: f64, t: f64, c: &Composition) -> (f64, f64) {
    let (w, tdw) = weight(t);
    if w == 0.0 && tdw == 0.0 {
        return (0.0, 0.0);
    }
    let n_e = rho / M_U * c.electrons_per_mu();
    if !(n_e > 0.0) {
        return (0.0, 0.0);
    }
    let a_e = (3.0 / (FOUR_PI * n_e)).cbrt();
    let kt = K_B * t;
    let gamma_e = E_CHARGE * E_CHARGE / (a_e * kt);
    let (mut su, mut sf) = (0.0, 0.0);
    for (nu, z) in species(c) {
        if nu > 0.0 {
            let n = nu * rho / M_U;
            let g = z.powf(5.0 / 3.0) * gamma_e;
            su += n * u_ocp(g);
            sf += n * f_ocp(g);
        }
    }
    (w * kt * su / 3.0, w * kt * su - tdw * kt * sf)
}

/// Largest ion coupling Γ_j = Z_j^{5/3} Γ_e at (ρ, T) (diagnostic).
pub fn max_gamma(rho: f64, t: f64, c: &Composition) -> f64 {
    let n_e = rho / M_U * c.electrons_per_mu();
    let gamma_e = E_CHARGE * E_CHARGE / ((3.0 / (FOUR_PI * n_e)).cbrt() * K_B * t);
    species(c).iter().filter(|(nu, _)| *nu > 0.0).map(|(_, z)| z.powf(5.0 / 3.0) * gamma_e).fold(0.0, f64::max)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn limits_of_the_ocp_fit() {
        // Debye–Hückel: f → −Γ^{3/2}/√3, u → −(√3/2) Γ^{3/2} for Γ → 0.
        let g = 1e-6;
        assert!((f_ocp(g) / (-g.powf(1.5) / 3f64.sqrt()) - 1.0).abs() < 1e-2, "{}", f_ocp(g));
        assert!((u_ocp(g) / (-(3f64.sqrt()) / 2.0 * g.powf(1.5)) - 1.0).abs() < 1e-2, "{}", u_ocp(g));
        // Strong coupling: u → A₁Γ ≈ −0.9Γ (Madelung-like term dominates).
        let g = 150.0;
        assert!((u_ocp(g) / g + 0.9).abs() < 0.03, "{}", u_ocp(g) / g);
        // DeWitt & Slattery's corrected value f(Γ = 1) = −0.4368 (quoted in the paper).
        assert!((f_ocp(1.0) + 0.4368).abs() < 2e-3, "{}", f_ocp(1.0));
    }

    /// u = Γ df/dΓ: the two fitted expressions agree (eq. 15 against eq. 16).
    #[test]
    fn energy_is_the_derivative_of_the_free_energy() {
        for g in [0.01, 0.3, 1.0, 5.0, 40.0, 170.0] {
            let h = 1e-6 * g;
            let d = g * (f_ocp(g + h) - f_ocp(g - h)) / (2.0 * h);
            assert!((d / u_ocp(g) - 1.0).abs() < 1e-6, "Γ = {g}: {d} vs {}", u_ocp(g));
        }
    }

    #[test]
    fn off_below_ionisation_and_on_above() {
        let c = Composition::new(0.7, 0.02, 0.7).unwrap();
        assert_eq!(coulomb(1e-6, 1e4, &c), (0.0, 0.0));
        let (p, e) = coulomb(150.0, 1.57e7, &c);
        assert!(p < 0.0 && e < 0.0);
    }
}
