//! Diffusion velocities for gravitational settling (plan 8.5), from Burgers'
//! flow equations with the residual heat flows, as solved by Thoul, Bahcall &
//! Loeb (1994, ApJ 421, 828; arXiv:astro-ph/9304005; "TBL" below).
//!
//! Four species: electrons, ¹H, ⁴He and one representative metal, fully
//! ionised ¹⁶O (TBL §5–6 find the oxygen and iron velocities within ~20% of
//! each other in the Sun). For each species s, in CGS and with the total gas
//! pressure p = n k T of an ideal gas:
//!
//! * momentum (TBL eq. 15):
//!   dp_s/dr + ρ_s g − n_s Z_s e E = Σ_t K_st [(w_t − w_s) + 0.6 (x_st r_s − y_st r_t)]
//! * energy (eq. 16):
//!   (5/2) n_s k dT/dr = Σ_t K_st {(3/2) x_st (w_s − w_t) − y_st [1.6 x_st (r_s + r_t) + Y_st r_s − 4.3 x_st r_t]} − 0.8 K_ss r_s
//! * no current, Σ Z_s n_s w_s = 0, and no mass flux, Σ m_s n_s w_s = 0
//!   (eqs. 21–22),
//!
//! with x_st = μ_st/m_s, y_st = μ_st/m_t, Y_st = 3y_st + 1.3x_st m_t/m_s,
//! μ_st the reduced mass, K_st = (2/3) μ_st (2kT/μ_st)^{1/2} n_s n_t σ_st
//! (eq. 13), σ_st = 2√π e⁴ Z_s² Z_t² (kT)⁻² ln Λ_st (eq. 11) and the Coulomb
//! logarithm of Iben & MacDonald (1985),
//! ln Λ_st = 0.81245 ln[1 + 0.18769 (4kTλ/(Z_s Z_t e²))^1.2], λ = max(λ_D, a₀)
//! (eq. 12 with the exponent 1.2 that the printed equation lacks: a typo
//! corrected in the README of the authors' routine, whose code reads
//! `CL(I,J)=0.81245*LOG(1.+0.18769*XIJ**1.2)`).
//!
//! dp_s/dr is written with p_s = p C_s/C (C_s = n_s/n_e, C = Σ C_s), so it
//! takes d ln p/dr and the concentration gradients. The 2S + 2 unknowns are
//! the velocities w_s, the heat flows r_s, eE and g (TBL §3); g comes out as
//! −(1/ρ) dp/dr, a check of the solution.
//!
//! Radiative forces are neglected (TBL p. 828), as are partial ionisation and
//! electron degeneracy.

use crate::constants::{E_CHARGE, FOUR_PI, K_B, M_E, M_U};

/// Mass numbers and charges of the ions: ¹H, ⁴He, ¹⁶O (the metals).
const A_ION: [f64; 3] = [1.007_825, 4.002_603, 15.994_915];
const Z_ION: [f64; 3] = [1.0, 2.0, 8.0];
/// Species: electrons, then the ions.
const NS: usize = 4;
const NU: usize = 2 * NS + 2;
/// Smallest mass fraction given to a species, to keep the system regular.
const X_FLOOR: f64 = 1e-10;

/// Response of the diffusion velocities [cm s⁻¹] of H, He and the metals to
/// the gradients at one place.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Velocities {
    /// Velocities for the given d ln p/dr, d ln T/dr and no composition gradient.
    pub w: [f64; 3],
    /// Velocities per unit dX_H/dr (helium compensating) [cm s⁻¹ per cm⁻¹].
    pub per_dx: [f64; 3],
    /// Velocities per unit dX_Z/dr (helium compensating).
    pub per_dz: [f64; 3],
    /// Gravity implied by the solution, −(1/ρ) dp/dr [cm s⁻²] (a check).
    pub g: f64,
}

/// The Burgers system at density `rho`, temperature `t` and mass fractions
/// `x` = (X_H, Y, X_Z).
pub struct Burgers {
    n: [f64; NS],
    #[cfg_attr(not(test), allow(dead_code))]
    m: [f64; NS],
    #[cfg_attr(not(test), allow(dead_code))]
    z: [f64; NS],
    rho: f64,
    t: f64,
    /// Ion number per gram over electron number per gram: C_s for unit dX.
    xs: [f64; 3],
    lu: Lu,
}

impl Burgers {
    pub fn new(rho: f64, t: f64, x: [f64; 3]) -> Self {
        let xs = x.map(|v| v.max(X_FLOOR));
        let mut n = [0.0; NS];
        let mut m = [M_E, 0.0, 0.0, 0.0];
        let mut z = [-1.0, 0.0, 0.0, 0.0];
        for i in 0..3 {
            n[i + 1] = rho * xs[i] / (A_ION[i] * M_U);
            m[i + 1] = A_ION[i] * M_U;
            z[i + 1] = Z_ION[i];
            n[0] += Z_ION[i] * n[i + 1];
        }
        let kt = K_B * t;
        // Screening length λ = max(λ_D, a₀); λ_D with all species.
        let sum_nz2: f64 = (0..NS).map(|s| n[s] * z[s] * z[s]).sum();
        let lambda_d = (kt / (FOUR_PI * E_CHARGE * E_CHARGE * sum_nz2)).sqrt();
        let n_ions: f64 = n[1..].iter().sum();
        let a0 = (3.0 / (FOUR_PI * n_ions)).cbrt();
        let lambda = lambda_d.max(a0);
        let e2 = E_CHARGE * E_CHARGE;
        let mut k = [[0.0; NS]; NS];
        for s in 0..NS {
            for t2 in 0..NS {
                let zz = (z[s] * z[t2]).abs();
                let cl = 0.81245 * (1.0 + 0.18769 * (4.0 * kt * lambda / (zz * e2)).powf(1.2)).ln();
                let sigma = 2.0 * std::f64::consts::PI.sqrt() * e2 * e2 * zz * zz / (kt * kt) * cl;
                let mu = m[s] * m[t2] / (m[s] + m[t2]);
                k[s][t2] = 2.0 / 3.0 * mu * (2.0 * kt / mu).sqrt() * n[s] * n[t2] * sigma;
            }
        }
        // The matrix: unknowns w_0..w_3, r_0..r_3, eE, g.
        let mut a = [[0.0; NU]; NU];
        for s in 0..NS {
            let (row_p, row_e) = (s, NS + s);
            for t2 in 0..NS {
                if t2 == s {
                    continue;
                }
                let kst = k[s][t2];
                let mu = m[s] * m[t2] / (m[s] + m[t2]);
                let (x, y) = (mu / m[s], mu / m[t2]);
                let yy = 3.0 * y + 1.3 * x * m[t2] / m[s];
                // Momentum.
                a[row_p][s] -= kst;
                a[row_p][t2] += kst;
                a[row_p][NS + s] += 0.6 * kst * x;
                a[row_p][NS + t2] -= 0.6 * kst * y;
                // Energy.
                a[row_e][s] += 1.5 * kst * x;
                a[row_e][t2] -= 1.5 * kst * x;
                a[row_e][NS + s] -= kst * y * (1.6 * x + yy);
                a[row_e][NS + t2] += 2.7 * kst * x * y;
            }
            a[row_e][NS + s] -= 0.8 * k[s][s];
            a[row_p][2 * NS] = n[s] * z[s];
            a[row_p][2 * NS + 1] = -n[s] * m[s];
            a[2 * NS][s] = z[s] * n[s];
            a[2 * NS + 1][s] = m[s] * n[s];
        }
        let lu = Lu::new(a);
        Self { n, m, z, rho, t, xs, lu }
    }

    /// Concentrations C_s = n_s/n_e (electrons first) and their derivatives
    /// for mass-fraction gradients `dx` [cm⁻¹].
    fn concentrations(&self, dx: [f64; 3]) -> ([f64; NS], [f64; NS]) {
        let s: f64 = (0..3).map(|i| Z_ION[i] * self.xs[i] / A_ION[i]).sum();
        let ds: f64 = (0..3).map(|i| Z_ION[i] * dx[i] / A_ION[i]).sum();
        let mut c = [1.0, 0.0, 0.0, 0.0];
        let mut dc = [0.0; NS];
        for i in 0..3 {
            c[i + 1] = self.xs[i] / A_ION[i] / s;
            dc[i + 1] = dx[i] / A_ION[i] / s - self.xs[i] / A_ION[i] * ds / (s * s);
        }
        (c, dc)
    }

    /// Velocities w_s [cm s⁻¹] (electrons first) and g for the gradients.
    fn solve(&self, dlnp: f64, dlnt: f64, dx: [f64; 3]) -> ([f64; NS], f64) {
        let (c, dc) = self.concentrations(dx);
        let ctot: f64 = c.iter().sum();
        let dctot: f64 = dc.iter().sum();
        let ntot: f64 = self.n.iter().sum();
        let p = ntot * K_B * self.t;
        let mut b = [0.0; NU];
        for s in 0..NS {
            let frac = c[s] / ctot;
            let dfrac = dc[s] / ctot - c[s] * dctot / (ctot * ctot);
            b[s] = p * (frac * dlnp + dfrac);
            b[NS + s] = 2.5 * self.n[s] * K_B * self.t * dlnt;
        }
        let u = self.lu.solve(b);
        let mut w = [0.0; NS];
        w.copy_from_slice(&u[..NS]);
        (w, u[2 * NS + 1])
    }

    /// Diffusion velocities for d ln p/dr and d ln T/dr [cm⁻¹], and their
    /// response to composition gradients.
    pub fn velocities(&self, dlnp: f64, dlnt: f64) -> Velocities {
        let (w, g) = self.solve(dlnp, dlnt, [0.0; 3]);
        let (wx, _) = self.solve(0.0, 0.0, [1.0, -1.0, 0.0]);
        let (wz, _) = self.solve(0.0, 0.0, [0.0, -1.0, 1.0]);
        let ions = |v: [f64; NS]| [v[1], v[2], v[3]];
        Velocities { w: ions(w), per_dx: ions(wx), per_dz: ions(wz), g }
    }

    /// Mass flux Σ ρ_s w_s and charge flux Σ Z_s n_s w_s of a solution, both
    /// zero by construction (a check).
    #[cfg(test)]
    fn fluxes(&self, dlnp: f64, dlnt: f64, dx: [f64; 3]) -> (f64, f64) {
        let (w, _) = self.solve(dlnp, dlnt, dx);
        let mass: f64 = (0..NS).map(|s| self.m[s] * self.n[s] * w[s]).sum();
        let charge: f64 = (0..NS).map(|s| self.z[s] * self.n[s] * w[s]).sum();
        let scale: f64 = (0..NS).map(|s| (self.m[s] * self.n[s] * w[s]).abs()).sum();
        (mass / scale.max(1e-300), charge / scale.max(1e-300) * M_U)
    }

    pub fn rho(&self) -> f64 {
        self.rho
    }
}

/// LU decomposition with partial pivoting of a row-equilibrated matrix.
struct Lu {
    a: [[f64; NU]; NU],
    piv: [usize; NU],
    scale: [f64; NU],
}

impl Lu {
    fn new(mut a: [[f64; NU]; NU]) -> Self {
        let mut scale = [1.0; NU];
        for i in 0..NU {
            let s = a[i].iter().fold(0.0_f64, |m, v| m.max(v.abs()));
            scale[i] = if s > 0.0 { 1.0 / s } else { 1.0 };
            for v in a[i].iter_mut() {
                *v *= scale[i];
            }
        }
        let mut piv = [0; NU];
        for (i, p) in piv.iter_mut().enumerate() {
            *p = i;
        }
        for col in 0..NU {
            let best = (col..NU).max_by(|&i, &j| a[i][col].abs().total_cmp(&a[j][col].abs())).unwrap();
            a.swap(col, best);
            piv.swap(col, best);
            let d = a[col][col];
            if d == 0.0 {
                continue;
            }
            for i in col + 1..NU {
                let f = a[i][col] / d;
                a[i][col] = f;
                for j in col + 1..NU {
                    a[i][j] -= f * a[col][j];
                }
            }
        }
        Self { a, piv, scale }
    }

    fn solve(&self, b: [f64; NU]) -> [f64; NU] {
        let mut x = [0.0; NU];
        for i in 0..NU {
            let r = self.piv[i];
            x[i] = b[r] * self.scale[r];
        }
        for i in 0..NU {
            for j in 0..i {
                x[i] -= self.a[i][j] * x[j];
            }
        }
        for i in (0..NU).rev() {
            for j in i + 1..NU {
                x[i] -= self.a[i][j] * x[j];
            }
            x[i] /= self.a[i][i];
        }
        x
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::constants::{R_SUN, YEAR};

    /// The momentum equations sum to hydrostatic equilibrium: the g of the
    /// solution is −(1/ρ) dp/dr, and the constraints hold.
    #[test]
    fn solution_is_in_hydrostatic_equilibrium() {
        let (rho, t) = (100.0, 1.0e7);
        let b = Burgers::new(rho, t, [0.5, 0.48, 0.02]);
        let ntot: f64 = b.n.iter().sum();
        let p = ntot * K_B * t;
        let dlnp = -1.0 / (0.1 * R_SUN);
        let v = b.velocities(dlnp, 0.3 * dlnp);
        let rho_all: f64 = (0..NS).map(|s| b.m[s] * b.n[s]).sum();
        let g = -p * dlnp / rho_all;
        assert!((v.g / g - 1.0).abs() < 1e-10, "{} vs {g}", v.g);
        let (mass, charge) = b.fluxes(dlnp, 0.3 * dlnp, [1e-11, -2e-11, 1e-11]);
        assert!(mass.abs() < 1e-12 && charge.abs() < 1e-12, "{mass} {charge}");
        // Helium and metals sink, hydrogen rises.
        assert!(v.w[0] > 0.0 && v.w[1] < 0.0 && v.w[2] < 0.0, "{:?}", v.w);
        // Concentration gradients oppose: X increasing outward drives H in.
        assert!(v.per_dx[0] < 0.0);
        assert!(v.per_dz[2] < 0.0);
    }

    /// TBL eqs. 3–4 (fits to the exact solution in the solar core, accurate to
    /// 15%): ξ_H = A_p(H) ∂ln p/∂r + A_T(H) ∂ln T/∂r in units r [R☉],
    /// ρ [100 g cm⁻³], T [10⁷ K], t [6 × 10¹³ yr], w = ξ T^{5/2}/ρ.
    #[test]
    fn hydrogen_velocity_matches_the_tbl_fits() {
        // The fits use constant Coulomb logarithms at their solar-centre values.
        let (rho, t) = (150.0_f64, 1.55e7_f64);
        let unit = R_SUN / (6e13 * YEAR) * (t / 1e7).powf(2.5) / (rho / 100.0);
        for x in [0.35, 0.5, 0.7] {
            let z = 0.02;
            let b = Burgers::new(rho, t, [x, 1.0 - x - z, z]);
            let ap = -2.09 + 3.15 * x - 1.07 * x * x;
            let at = -2.18 + 3.12 * x - 0.96 * x * x;
            let ah = -1.51 + 1.85 * x - 0.85 * x * x;
            let wp = b.velocities(1.0 / R_SUN, 0.0).w[0] / unit;
            let wt = b.velocities(0.0, 1.0 / R_SUN).w[0] / unit;
            // ∂ln C_H/∂r = 1/R☉ with the helium compensating: dX_H from C_H.
            let s = x / A_ION[0] + 2.0 * (1.0 - x - z) / A_ION[1] + 8.0 * z / A_ION[2];
            let c_h = x / A_ION[0] / s;
            // d ln C_H = dX/X − (1 − 2/A_He·A_H... ) dX/s: solve numerically.
            let dlnch_per_dx = 1.0 / x - (1.0 / A_ION[0] - 2.0 / A_ION[1]) / s;
            let dx = 1.0 / (R_SUN * dlnch_per_dx);
            let wh = b.velocities(0.0, 0.0).per_dx[0] * dx / unit;
            let _ = c_h;
            for (name, got, want) in [("A_p", wp, ap), ("A_T", wt, at), ("A_H", wh, ah)] {
                eprintln!("X = {x}: {name} = {got:.3} (TBL fit {want:.3})");
                assert!((got / want - 1.0).abs() < 0.2, "X = {x}: {name} = {got} vs {want}");
            }
        }
    }
}
