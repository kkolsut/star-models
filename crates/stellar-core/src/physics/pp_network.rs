//! The pp chain with ³He out of equilibrium (plan P.6, first part;
//! `docs/physics/04`, "Reaction network").
//!
//! Species ¹H, ³He, ⁴He; reactions, with the screened Solar Fusion III rates
//! of [`super::nuclear`]:
//!
//! * r₁₁ = ½ n_p² ⟨σv⟩₁₁: p + p → d (+ e⁺ ν), d + p → ³He at once;
//! * r₃₃ = ½ n₃² ⟨σv⟩₃₃: ³He + ³He → ⁴He + 2p;
//! * r₃₄ = n₃ n₄ ⟨σv⟩₃₄: ³He + ⁴He → ⁷Be, completed by the pp II chain
//!   ⁷Be(e⁻,ν)⁷Li(p,α)⁴He at once (pp III, 0.1% in the Sun, folded in).
//!
//! dn₃/dt = r₁₁ − 2r₃₃ − r₃₄,  dn_p/dt = −3r₁₁ + 2r₃₃ − r₃₄,  dn₄/dt = r₃₃ + r₃₄.
//!
//! *Energies.* Q₃₃ = 12.860 MeV (³He(³He,2p)⁴He, AME); per pp I chain the
//! code's E_I (26.20 MeV after neutrinos) = 2Q₁₁ + Q₃₃ gives Q₁₁; per pp II
//! chain E_II = E_I (1 − 0.021) (the factor of the equilibrium treatment,
//! [`super::nuclear::q_pp_eff`]) = Q₁₁ + Q₃₄ gives Q₃₄. In ³He equilibrium the
//! network therefore reproduces the equilibrium ε_pp exactly up to the
//! difference between the equilibrium ³He of the two treatments (test
//! `equilibrium_limit`).
//!
//! *Integration* over a time step at fixed ρ, T, n_p, n₄: backward Euler in
//! n₃, which is a quadratic with one positive root (stable for any Δt, exact
//! in the equilibrium limit); the reaction counts follow from n₃ at the end of
//! the step, so the three species are conserved exactly by construction.

use crate::constants::M_U;

/// Atomic masses [u].
pub const A_H1: f64 = 1.007_825;
pub const A_HE3: f64 = 3.016_029;
pub const A_HE4: f64 = 4.002_603;
/// 1 MeV [erg].
const MEV: f64 = 1.602_176_634e-6;
/// Q of ³He(³He,2p)⁴He [erg].
pub const Q33: f64 = 12.860 * MEV;
/// Energy per pp I chain [erg] (as in the equilibrium rates).
pub const E_I: f64 = super::nuclear::Q_PP_I * 4.0 * A_H1 * M_U;
/// Energy per p + p reaction including d(p,γ)³He [erg].
pub const Q11: f64 = 0.5 * (E_I - Q33);
/// Energy per ³He + ⁴He reaction including the rest of the pp II chain [erg].
pub const Q34: f64 = E_I * (1.0 - 0.021) - Q11;

/// Screened rate coefficients ⟨σv⟩ f [cm³ s⁻¹] of p + p, ³He + ³He, ³He + ⁴He.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PpLambdas {
    pub l11: f64,
    pub l33: f64,
    pub l34: f64,
}

/// Number densities [cm⁻³] of p, ³He and ⁴He from mass fractions (³He is
/// counted inside Y: n₄ uses Y − X₃).
pub fn densities(rho: f64, x: f64, y: f64, x3: f64) -> (f64, f64, f64) {
    let n = |xi: f64, a: f64| rho * xi.max(0.0) / (a * M_U);
    (n(x, A_H1), n(x3, A_HE3), n(y - x3, A_HE4))
}

/// Energy generation [erg g⁻¹ s⁻¹] of the chain at the given ³He abundance.
pub fn eps(rho: f64, x: f64, y: f64, x3: f64, l: &PpLambdas) -> f64 {
    let (np, n3, n4) = densities(rho, x, y, x3);
    let r11 = 0.5 * np * np * l.l11;
    let r33 = 0.5 * n3 * n3 * l.l33;
    let r34 = n3 * n4 * l.l34;
    (r11 * Q11 + r33 * Q33 + r34 * Q34) / rho
}

/// Equilibrium ³He mass fraction: r₁₁ = 2r₃₃ + r₃₄.
pub fn x3_equilibrium(rho: f64, x: f64, y: f64, l: &PpLambdas) -> f64 {
    // l33 n3² + l34 n4 n3 − ½ l11 np² = 0, with n4 from Y − X₃ (fixed point).
    let mut x3 = 0.0;
    for _ in 0..50 {
        let (np, _, n4) = densities(rho, x, y, x3);
        let (a, b, c) = (l.l33, l.l34 * n4, -0.5 * l.l11 * np * np);
        let n3 = if a > 0.0 { 2.0 * -c / (b + (b * b - 4.0 * a * c).sqrt()) } else { -c / b };
        let next = n3 * A_HE3 * M_U / rho;
        if (next - x3).abs() <= 1e-15 * next {
            return next;
        }
        x3 = next;
    }
    x3
}

/// Changes of the mass fractions (ΔX, ΔX₃, ΔY) over Δt [s] at fixed ρ, T
/// (backward Euler in n₃; ΔY includes ΔX₃, since ³He is part of Y). The
/// hydrogen burnt is limited to what is there (the counts are then scaled).
pub fn step(rho: f64, x: f64, y: f64, x3: f64, l: &PpLambdas, dt: f64) -> (f64, f64, f64) {
    let (np, n3_old, n4) = densities(rho, x, y, x3);
    let r11 = 0.5 * np * np * l.l11;
    // l33 dt n3² + (1 + l34 n4 dt) n3 − (n3_old + r11 dt) = 0.
    let (a, b, c) = (l.l33 * dt, 1.0 + l.l34 * n4 * dt, -(n3_old + r11 * dt));
    let n3 = if a > 0.0 { 2.0 * -c / (b + (b * b - 4.0 * a * c).sqrt()) } else { -c / b };
    let mut n11 = r11 * dt;
    let mut n33 = 0.5 * l.l33 * n3 * n3 * dt;
    let mut n34 = l.l34 * n4 * n3 * dt;
    // Protons used: 3 per p + p, −2 per ³He + ³He, 1 per ³He + ⁴He.
    let used = 3.0 * n11 - 2.0 * n33 + n34;
    if used > np {
        let s = np / used;
        n11 *= s;
        n33 *= s;
        n34 *= s;
    }
    let dn3 = n11 - 2.0 * n33 - n34;
    let dnp = -3.0 * n11 + 2.0 * n33 - n34;
    // ⁴He made: n33 + n34 (its mass is the rest of the hydrogen burnt).
    let to_x = |dn: f64, a: f64| dn * a * M_U / rho;
    let dx = to_x(dnp, A_H1);
    let dx3 = to_x(dn3, A_HE3);
    // Y holds both helium isotopes; mass is conserved to the mass defect,
    // which is put into Y (dX + dY = 0 exactly, as in the equilibrium step).
    (dx, dx3, -dx)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lam(t6: f64) -> PpLambdas {
        let [l11, l33, l34, _] = super::super::nuclear::ln_sigma_v(t6 * 1e6);
        PpLambdas { l11: l11.exp(), l33: l33.exp(), l34: l34.exp() }
    }

    /// Q values: pp I chain 26.20 MeV = 2Q₁₁ + Q₃₃, pp II 2.1% less.
    #[test]
    fn energies() {
        assert!(((2.0 * Q11 + Q33) / MEV - 26.2).abs() < 0.05, "{}", (2.0 * Q11 + Q33) / MEV);
        assert!(((Q11 + Q34) / (2.0 * Q11 + Q33) - 0.979).abs() < 1e-12);
    }

    /// In ³He equilibrium the network gives the energy of the equilibrium
    /// treatment: the pp I/II mix at the equilibrium ³He, 2.1% less per ⁴He on
    /// the pp II branch. Checked against r₁₁ (E_I φ'/2) with φ' from the
    /// branching of the network itself.
    #[test]
    fn equilibrium_limit() {
        for (t6, rho, x) in [(15.7, 150.0, 0.34), (13.0, 80.0, 0.7), (20.0, 60.0, 0.7), (8.0, 30.0, 0.7)] {
            let l = lam(t6);
            let y = 0.98 - x;
            let x3 = x3_equilibrium(rho, x, y, &l);
            let (np, n3, n4) = densities(rho, x, y, x3);
            let r11 = 0.5 * np * np * l.l11;
            let (r33, r34) = (0.5 * n3 * n3 * l.l33, n3 * n4 * l.l34);
            assert!(((2.0 * r33 + r34) / r11 - 1.0).abs() < 1e-10);
            // ⁴He made per p + p: (r33 + r34)/r11 = φ/2 with pp I → ½, pp II → 1.
            let he_per_pp = (r33 + r34) / r11;
            let f2 = r34 / (r33 + r34);
            let expected = r11 * he_per_pp * E_I * (1.0 - 0.021 * f2) / rho;
            let e = eps(rho, x, y, x3, &l);
            assert!((e / expected - 1.0).abs() < 1e-10, "T6 {t6}: {e} vs {expected}");
            // Steady: the step leaves an equilibrium abundance unchanged.
            let (_, dx3, _) = step(rho, x, y, x3, &l, 1e10);
            assert!(dx3.abs() < 1e-6 * x3, "{dx3} vs {x3}");
        }
    }

    /// Approach to equilibrium from zero ³He; species and mass conserved.
    #[test]
    fn approach_and_conservation() {
        let l = lam(12.0);
        let (rho, x, y) = (80.0, 0.7, 0.28);
        let eq = x3_equilibrium(rho, x, y, &l);
        let (mut xh, mut yh, mut x3) = (x, y, 0.0);
        let dt = 3.15e13; // 1 Myr
        for _ in 0..2000 {
            let (dx, dx3, dy) = step(rho, xh, yh, x3, &l, dt);
            assert!((dx + dy).abs() < 1e-18);
            xh += dx;
            yh += dy;
            x3 += dx3;
        }
        // Equilibrium for the hydrogen left at the end.
        let eq_end = x3_equilibrium(rho, xh, yh, &l);
        assert!(eq_end < eq);
        assert!((x3 / eq_end - 1.0).abs() < 0.05, "{x3} vs {eq_end}");
        assert!(xh < x && yh > y);
    }
}
