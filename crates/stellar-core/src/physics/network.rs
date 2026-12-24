//! The reaction network past hydrogen equilibrium (plan P.6,
//! `docs/physics/04`, "Reaction network"): the pp chain with ³He, the CNO
//! cycle out of equilibrium and the α captures of helium burning.
//!
//! Species (mass fractions): ¹H, ³He, ⁴He, ¹²C, ¹⁴N, ¹⁶O, ²⁰Ne, ²²Ne. The
//! rest of Z₀ is inert. Reactions, each completed at once by the fast ones that
//! follow it:
//!
//! | r | reaction | rate | energy deposited |
//! |---|---|---|---|
//! | 0 | p + p (→ ³He) | Solar Fusion III | Q₁₁ of [`super::pp_network`] |
//! | 1 | ³He + ³He → ⁴He + 2p | Solar Fusion III | 12.860 MeV |
//! | 2 | ³He + ⁴He (+ p) → 2 ⁴He | Solar Fusion III | Q₃₄ of [`super::pp_network`] |
//! | 3 | ¹²C(p,γ)¹³N(β⁺)¹³C(p,γ)¹⁴N | REACLIB `ls09` | 11.715 − 0.707 MeV (ν) |
//! | 4 | ¹⁴N(p,γ)¹⁵O(β⁺)¹⁵N(p,α)¹²C | Solar Fusion III | E_CNO − the row above (14.02 MeV) |
//! | 5 | ¹⁶O(p,γ)¹⁷F(β⁺)¹⁷O(p,α)¹⁴N | REACLIB `ia08` | 4.553 − 0.999 MeV (ν) |
//! | 6 | 3 ⁴He → ¹²C | Kippenhahn & Weigert | Q_He |
//! | 7 | ¹²C(α,γ)¹⁶O | CF88 × f_Cα | Q_Cα |
//! | 8 | ¹⁴N(α,γ)¹⁸F(β⁺)¹⁸O(α,γ)²²Ne | REACLIB `il10` | 15.738 − 0.42 MeV (ν) |
//! | 9 | ¹⁶O(α,γ)²⁰Ne | REACLIB `co10` | 4.730 MeV |
//!
//! In CN equilibrium rows 3 and 4 run at the same rate and give E_CNO per
//! p + ¹⁴N, the energy of the equilibrium treatment. Not included: the leak
//! ¹⁵N(p,γ)¹⁶O (about 1 in 10³ cycles), ¹³C and ¹⁸O as species (their captures
//! are faster than the ones that make them at the temperatures concerned),
//! ²²Ne(α,n) and everything heavier.
//!
//! *Conservation.* Hydrogen-burning reactions move whole nuclei with their
//! atomic masses and put the mass defect into ⁴He (as the equilibrium step
//! does), so the number of CNO nuclei is constant and Σ X is constant to
//! rounding; α captures put it into the product.
//!
//! *Integration* at fixed ρ, T: backward Euler with Newton iterations on the
//! eight mass fractions, in at least [`MIN_SUBSTEPS`] sub-steps, more
//! where a species above 10⁻⁴ would change by more than a fifth in one. A mixed zone burns as one unit: with a
//! uniform composition its mean rate is the mean of the rate coefficients.

use super::nuclear::{Q_C_ALPHA, Q_CNO, Q_HE};
use super::pp_network::{A_H1, A_HE3, A_HE4, Q11, Q33, Q34};
use crate::composition::Composition;
use crate::constants::M_U;
use crate::mixture::{GN93, GN93_ELEMENTS};

/// Number of species and reactions.
pub const NS: usize = 8;
pub const NR: usize = 10;

pub const H1: usize = 0;
pub const HE3: usize = 1;
pub const HE4: usize = 2;
pub const C12: usize = 3;
pub const N14: usize = 4;
pub const O16: usize = 5;
pub const NE20: usize = 6;
pub const NE22: usize = 7;

/// Atomic masses [u] (AME2020) of ¹²C, ¹⁴N, ¹⁶O.
const A_C12: f64 = 12.0;
const A_N14: f64 = 14.003_074;
const A_O16: f64 = 15.994_915;
/// 1 MeV [erg].
const MEV: f64 = 1.602_176_634e-6;

/// ¹²C + 2p → ¹⁴N: 11.715 MeV from the masses less the mean ¹³N neutrino.
const E_C12P: f64 = (11.7146 - 0.707) * MEV;
/// The whole CN cycle, as in the equilibrium rate.
const E_CNO: f64 = Q_CNO * 4.0 * A_H1 * M_U;

/// Energy deposited per reaction [erg].
pub const ENERGY: [f64; NR] = [
    Q11,
    Q33,
    Q34,
    E_C12P,
    E_CNO - E_C12P,
    (4.553 - 0.999) * MEV,
    Q_HE * 3.0 * A_HE4 * M_U,
    Q_C_ALPHA * A_C12 * M_U,
    (15.738 - 0.42) * MEV,
    4.7299 * MEV,
];

/// Reactants of each reaction, with multiplicity.
const REACTANTS: [&[usize]; NR] = [
    &[H1, H1],
    &[HE3, HE3],
    &[HE3, HE4],
    &[H1, C12],
    &[H1, N14],
    &[H1, O16],
    &[HE4, HE4, HE4],
    &[C12, HE4],
    &[N14, HE4],
    &[O16, HE4],
];

/// Change of the mass of each species per reaction [u]; every row sums to 0.
const DELTA: [[f64; NS]; NR] = {
    let mut d = [[0.0; NS]; NR];
    d[0][H1] = -3.0 * A_H1;
    d[0][HE3] = A_HE3;
    d[0][HE4] = 3.0 * A_H1 - A_HE3;
    d[1][HE3] = -2.0 * A_HE3;
    d[1][H1] = 2.0 * A_H1;
    d[1][HE4] = 2.0 * A_HE3 - 2.0 * A_H1;
    d[2][HE3] = -A_HE3;
    d[2][H1] = -A_H1;
    d[2][HE4] = A_HE3 + A_H1;
    d[3][C12] = -A_C12;
    d[3][H1] = -2.0 * A_H1;
    d[3][N14] = A_N14;
    d[3][HE4] = A_C12 + 2.0 * A_H1 - A_N14;
    d[4][N14] = -A_N14;
    d[4][H1] = -2.0 * A_H1;
    d[4][C12] = A_C12;
    d[4][HE4] = A_N14 + 2.0 * A_H1 - A_C12;
    d[5][O16] = -A_O16;
    d[5][H1] = -2.0 * A_H1;
    d[5][N14] = A_N14;
    d[5][HE4] = A_O16 + 2.0 * A_H1 - A_N14;
    d[6][HE4] = -3.0 * A_HE4;
    d[6][C12] = 3.0 * A_HE4;
    d[7][C12] = -A_C12;
    d[7][HE4] = -A_HE4;
    d[7][O16] = A_C12 + A_HE4;
    d[8][N14] = -A_N14;
    d[8][HE4] = -2.0 * A_HE4;
    d[8][NE22] = A_N14 + 2.0 * A_HE4;
    d[9][O16] = -A_O16;
    d[9][HE4] = -A_HE4;
    d[9][NE20] = A_O16 + A_HE4;
    d
};

/// Rate coefficients k_r at one state: reactions per gram and second are
/// k_r Π X over the reactants.
pub type Coefficients = [f64; NR];

/// N_A⟨σv⟩ [cm³ mol⁻¹ s⁻¹] of JINA REACLIB (Cyburt et al. 2010, ApJS 189, 240),
/// default library as distributed with pynucastro (`reaclib_default2_20250330`,
/// read 2026-12-24): Σ over the sets of
/// exp(a₀ + Σ_{i=1}^5 a_i T₉^{(2i−5)/3} + a₆ ln T₉).
pub fn reaclib(sets: &[[f64; 7]], t: f64) -> f64 {
    let t9 = t * 1e-9;
    let t13 = t9.cbrt();
    let (l, p) = (t9.ln(), [1.0 / t9, 1.0 / t13, t13, t9, t9 * t13 * t13]);
    sets.iter().map(|a| (a[0] + (0..5).map(|i| a[i + 1] * p[i]).sum::<f64>() + a[6] * l).exp()).sum()
}

/// ¹²C(p,γ)¹³N, label `ls09`.
pub const C12_PG: [[f64; 7]; 2] = [
    [17.1482, 0.0, -13.6920, -0.230881, 4.44362, -3.15898, -0.666667],
    [17.5428, -3.77849, -5.10735, -2.24111, 0.148883, 0.0, -1.5],
];
/// ¹⁶O(p,γ)¹⁷F, label `ia08`.
pub const O16_PG: [[f64; 7]; 1] = [[19.0904, 0.0, -16.6960, -1.16252, 0.267703, -0.0338411, -0.666667]];
/// ¹⁴N(α,γ)¹⁸F, label `il10`.
pub const N14_AG: [[f64; 7]; 3] = [
    [13.8995, -10.9656, -5.62270, 0.0, 0.0, 0.0, -1.5],
    [0.196838, -5.16034, 0.0, 0.0, 0.0, 0.0, -1.5],
    [21.5339, 0.0, -36.2504, 0.0, 0.0, -5.0, -0.666667],
];
/// ¹⁶O(α,γ)²⁰Ne, label `co10`.
pub const O16_AG: [[f64; 7]; 3] = [
    [3.88571, -10.3585, 0.0, 0.0, 0.0, 0.0, -1.5],
    [23.9030, 0.0, -39.7262, -0.210799, 0.442879, -0.0797753, -0.666667],
    [9.50848, -12.7643, 0.0, -3.65925, 0.714224, -0.00107508, -1.5],
];

/// Smallest number of sub-steps of [`integrate`]. Backward Euler burns at the
/// abundances of the end of a sub-step: over a whole evolution step, with
/// ΔX = 0.01, that is 2% too little hydrogen by the pp chain (∝ X²), which made
/// the main sequence of 1 M☉ as much too long.
pub const MIN_SUBSTEPS: usize = 8;
/// Below this temperature nothing burns [K].
pub const T_MIN: f64 = 1e6;

/// Screened thermal rates the coefficients are made of.
#[derive(Clone, Copy, Debug, Default)]
pub struct Lambdas {
    /// ⟨σv⟩ [cm³ s⁻¹] of p + p, ³He + ³He, ³He + ⁴He, p + ¹⁴N.
    pub sigma_v: [f64; 4],
    /// N_A⟨σv⟩ of ¹²C(p,γ), ¹⁶O(p,γ), ¹²C(α,γ), ¹⁴N(α,γ), ¹⁶O(α,γ).
    pub na_sigma_v: [f64; 5],
    /// ε_3α / Y³ [erg g⁻¹ s⁻¹].
    pub eps_3a: f64,
}

/// k_r from the screened rates at density `rho`.
pub fn coefficients(rho: f64, l: &Lambdas) -> Coefficients {
    let [pp, h33, h34, n14p] = l.sigma_v;
    let [c12p, o16p, c12a, n14a, o16a] = l.na_sigma_v;
    let mu2 = M_U * M_U;
    [
        0.5 * rho * pp / (A_H1 * A_H1 * mu2),
        0.5 * rho * h33 / (A_HE3 * A_HE3 * mu2),
        rho * h34 / (A_HE3 * A_HE4 * mu2),
        rho * c12p / (A_H1 * A_C12 * M_U),
        rho * n14p / (A_H1 * A_N14 * mu2),
        rho * o16p / (A_H1 * A_O16 * M_U),
        l.eps_3a / ENERGY[6],
        // As the equilibrium channel: ε = ρ X_C Y N_A⟨σv⟩ Q_Cα/4.
        rho * c12a / (4.0 * A_C12 * M_U),
        rho * n14a / (A_N14 * A_HE4 * M_U),
        rho * o16a / (A_O16 * A_HE4 * M_U),
    ]
}

/// Reactions per gram and second.
pub fn reactions(k: &Coefficients, x: &[f64; NS]) -> [f64; NR] {
    std::array::from_fn(|r| {
        let f = if r == PP2 { proton_factor(x[H1]).0 } else { 1.0 };
        REACTANTS[r].iter().fold(k[r] * f, |a, &i| a * x[i].max(0.0))
    })
}

/// The pp II branch ³He + ⁴He → ⁷Be → ⁷Li + p → 2 ⁴He needs a proton that is not
/// among the reactants that set its rate.
const PP2: usize = 2;
/// Hydrogen fraction below which the pp II branch lacks protons.
const X_TRACE: f64 = 1e-6;

/// X/(X + 10⁻⁶) and its derivative: switches the pp II branch off smoothly
/// where the hydrogen runs out before the ³He.
fn proton_factor(x: f64) -> (f64, f64) {
    let x = x.max(0.0);
    let d = x + X_TRACE;
    (x / d, X_TRACE / (d * d))
}

/// The species vector of a composition with tracked metals.
pub fn species(c: &Composition) -> [f64; NS] {
    let [c12, n14, o16, ne20, ne22] = c.net;
    [c.x, c.x_he3, (c.y - c.x_he3).max(0.0), c12, n14, o16, ne20, ne22]
}

/// ¹²C, ¹⁴N, ¹⁶O, ²⁰Ne, ²²Ne of unburnt gas with metals `z`: the GN93 shares of
/// C, N and O, scaled to f_CNO Z₀ in sum, and of neon (as ²⁰Ne).
pub fn initial_metals(z: f64, f_cno: f64) -> [f64; 5] {
    let total: f64 = GN93_ELEMENTS.iter().map(|e| e.2 * e.3).sum();
    let share = |i: usize| GN93_ELEMENTS[i].2 * GN93_ELEMENTS[i].3 / total;
    let s = f_cno / GN93.f_cno * z;
    // Neon is limited to what C, N, O leave of Z₀ (f_CNO is a free parameter).
    [share(0) * s, share(1) * s, share(2) * s, (share(3) * z).min((1.0 - f_cno) * z), 0.0]
}

/// Integrate the network for `dt` seconds at fixed coefficients. Returns the
/// new mass fractions and the number of reactions per gram.
pub fn integrate(k: &Coefficients, x0: [f64; NS], dt: f64) -> ([f64; NS], [f64; NR]) {
    integrate_in(k, x0, dt, MIN_SUBSTEPS)
}

/// The network over `dt` seconds with coefficients that change from `start` to
/// `end`, linearly in ln k in time: [`MIN_SUBSTEPS`] stages of constant
/// coefficients. At the end the short-lived species (³He, ¹²C) are close to
/// equilibrium with the state of the end of the step, in which the structure
/// equations use them.
pub fn integrate_changing(start: &Coefficients, end: &Coefficients, x0: [f64; NS], dt: f64) -> ([f64; NS], [f64; NR]) {
    let (mut x, mut counts) = (x0, [0.0; NR]);
    for i in 0..MIN_SUBSTEPS {
        let s = (i as f64 + 0.5) / MIN_SUBSTEPS as f64;
        let k = std::array::from_fn(|r| {
            if start[r] > 0.0 && end[r] > 0.0 { start[r] * (end[r] / start[r]).powf(s) } else { end[r] }
        });
        let (new, n) = integrate_in(&k, x, dt / MIN_SUBSTEPS as f64, 2);
        x = new;
        for (a, b) in counts.iter_mut().zip(&n) {
            *a += b;
        }
    }
    (x, counts)
}

/// [`integrate`] in at least `min_substeps` sub-steps.
pub fn integrate_in(k: &Coefficients, x0: [f64; NS], dt: f64, min_substeps: usize) -> ([f64; NS], [f64; NR]) {
    let h_max = dt / min_substeps as f64;
    let mut x = x0;
    let mut counts = [0.0; NR];
    if k.iter().all(|v| *v == 0.0) {
        return (x, counts);
    }
    let (mut t, mut h) = (0.0, h_max);
    let mut steps = 0;
    while t < dt * (1.0 - 1e-12) {
        h = h.min(dt - t);
        let smallest = h <= dt * 1e-24 || steps > 5000;
        let step = backward_euler(k, &x, h);
        let ok = step.is_some_and(|new| {
            new.iter().zip(&x).all(|(n, o)| *n >= -1e-13 && (n - o).abs() <= 0.2 * o.max(*n).max(1e-4))
        });
        if !ok && !smallest {
            h *= 0.5;
            continue;
        }
        // Out of sub-steps (not seen in any run): take the implicit step if it is
        // physical, however large, and leave the gas as it is otherwise.
        if let Some(new) = step.filter(|new| new.iter().all(|v| *v >= -1e-13)) {
            let r = reactions(k, &new);
            for (c, r) in counts.iter_mut().zip(&r) {
                *c += r * h;
            }
            x = new.map(|v| v.max(0.0));
        }
        t += h;
        h = (2.0 * h).min(h_max);
        steps += 1;
    }
    // Rounding and the clipping of −10⁻¹³: keep the sum exact in ⁴He.
    let drift: f64 = x0.iter().sum::<f64>() - x.iter().sum::<f64>();
    x[HE4] = (x[HE4] + drift).max(0.0);
    (x, counts)
}

/// One backward-Euler step: X − X₀ − h Σ_r ΔX_r k_r Π X = 0 by Newton.
fn backward_euler(k: &Coefficients, x0: &[f64; NS], h: f64) -> Option<[f64; NS]> {
    let mut x = *x0;
    for _ in 0..30 {
        let mut f: [f64; NS] = std::array::from_fn(|i| x0[i] - x[i]);
        let mut jac = [[0.0; NS]; NS];
        for (i, row) in jac.iter_mut().enumerate() {
            row[i] = 1.0;
        }
        for r in 0..NR {
            if k[r] == 0.0 {
                continue;
            }
            let re = REACTANTS[r];
            let (f_p, df_p) = if r == PP2 { proton_factor(x[H1]) } else { (1.0, 0.0) };
            let scale = h * k[r] * M_U * f_p;
            let rate = re.iter().fold(scale, |a, &i| a * x[i]);
            for i in 0..NS {
                f[i] += rate * DELTA[r][i];
            }
            if r == PP2 {
                let d = re.iter().fold(h * k[r] * M_U * df_p, |a, &i| a * x[i]);
                for i in 0..NS {
                    jac[i][H1] -= d * DELTA[r][i];
                }
            }
            for (a, &j) in re.iter().enumerate() {
                let d = re.iter().enumerate().filter(|(b, _)| *b != a).fold(scale, |p, (_, &i)| p * x[i]);
                for i in 0..NS {
                    jac[i][j] -= d * DELTA[r][i];
                }
            }
        }
        solve(&mut jac, &mut f)?;
        let mut worst: f64 = 0.0;
        for i in 0..NS {
            x[i] += f[i];
            worst = worst.max(f[i].abs() / (x[i].abs() + 1e-12));
        }
        if !worst.is_finite() {
            return None;
        }
        if worst < 1e-10 {
            return Some(x);
        }
    }
    None
}

/// Gaussian elimination with partial pivoting; `b` becomes the solution.
fn solve(a: &mut [[f64; NS]; NS], b: &mut [f64; NS]) -> Option<()> {
    for c in 0..NS {
        let p = (c..NS).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        if !(a[p][c].abs() > 0.0) {
            return None;
        }
        a.swap(c, p);
        b.swap(c, p);
        for r in c + 1..NS {
            let m = a[r][c] / a[c][c];
            if m != 0.0 {
                for j in c..NS {
                    a[r][j] -= m * a[c][j];
                }
                b[r] -= m * b[c];
            }
        }
    }
    for c in (0..NS).rev() {
        let s: f64 = (c + 1..NS).map(|j| a[c][j] * b[j]).sum();
        b[c] = (b[c] - s) / a[c][c];
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::physics::Nuclear;
    use crate::physics::nuclear::AnalyticNuclear;

    fn tracked(x: f64, z: f64) -> Composition {
        let mut c = Composition::new(x, z, 0.7).unwrap();
        c.net = initial_metals(z, 0.7);
        c.x_he3 = 1e-5;
        c
    }

    fn coefficients_at(rho: f64, t: f64, c: &Composition) -> Coefficients {
        AnalyticNuclear::default().network_coefficients(rho, t, f64::NAN, c).unwrap()
    }

    #[test]
    fn every_reaction_conserves_mass() {
        for (r, d) in DELTA.iter().enumerate() {
            assert!(d.iter().sum::<f64>().abs() < 1e-14, "reaction {r}");
        }
    }

    /// Energies against the atomic masses: 4p → ⁴He gives 26.731 MeV less the
    /// CNO neutrinos (0.707 + 0.996 MeV).
    #[test]
    fn energies_follow_from_the_masses() {
        assert!((ENERGY[3] + ENERGY[4] - E_CNO).abs() < 1e-12 * E_CNO);
        assert!((E_CNO / MEV - (26.731 - 1.703)).abs() < 0.03, "{}", E_CNO / MEV);
        let u = 931.494_1;
        let o16p = (A_O16 + 2.0 * A_H1 - A_N14 - A_HE4) * u;
        assert!((o16p - 4.553).abs() < 2e-3, "{o16p}");
        let ne22 = (A_N14 + 2.0 * A_HE4 - 21.991_385) * u;
        assert!((ne22 - 15.738).abs() < 2e-3, "{ne22}");
        assert!((ENERGY[6] / MEV - 7.275).abs() < 0.01 && (ENERGY[7] / MEV - 7.162).abs() < 0.01);
    }

    /// The transcribed sets against the values the published fits must give:
    /// ¹²C(p,γ) and ¹⁶O(p,γ) against their S(0) (1.44 and 10.9 keV b are the
    /// Solar Fusion III values; the fits are other evaluations).
    #[test]
    fn reaclib_rates_have_the_size_of_the_s_factors() {
        use crate::physics::nuclear::sf3;
        let na = 1.0 / M_U;
        for (sets, a, z, s0) in [(&C12_PG[..], 12.0, 6.0, 1.44e-3), (&O16_PG[..], A_O16, 8.0, 1.09e-2)] {
            let r = sf3::Reaction { z1z2: z, mu: A_H1 * a / (A_H1 + a), s0, s1: 0.0, s2: 0.0 };
            for t in [1.5e7, 2.5e7, 4e7] {
                let ratio = reaclib(sets, t) / (na * sf3::ln_sigma_v(&r, t).exp());
                assert!((0.7..1.5).contains(&ratio), "Z = {z}, T = {t:e}: {ratio}");
            }
        }
    }

    /// CNO nuclei are conserved by hydrogen burning, Σ X by everything, and the
    /// CN cycle settles to ¹⁴N at its equilibrium with the energy rate of the
    /// equilibrium treatment (plan P.6: within 1%).
    #[test]
    fn cn_equilibrium() {
        let (rho, t) = (100.0, 2.5e7);
        let c = tracked(0.7, 0.02);
        let k = coefficients_at(rho, t, &c);
        // 10 Myr: long against ¹²C and ¹⁴N, short against hydrogen and ¹⁶O.
        let x0 = species(&c);
        let (x, _) = integrate(&k, x0, 3e14);
        let sum = |x: &[f64; NS]| x.iter().sum::<f64>();
        assert!((sum(&x) - sum(&x0)).abs() < 1e-14);
        let nuclei = |x: &[f64; NS]| x[C12] / A_C12 + x[N14] / A_N14 + x[O16] / A_O16;
        assert!((nuclei(&x) / nuclei(&x0) - 1.0).abs() < 1e-9);
        let r = reactions(&k, &x);
        assert!((r[3] / r[4] - 1.0).abs() < 0.05, "{} {}", r[3], r[4]);
        assert!(x[C12] < 0.02 * x[N14], "{:?}", x);
        // ε_CNO of the equilibrium formula with the CN nuclei as ¹⁴N.
        let e = r[3] * ENERGY[3] + r[4] * ENERGY[4] + r[5] * ENERGY[5];
        let eq = Composition { x: x[H1], y: x[HE3] + x[HE4], x_cno: x[N14], net: [0.0; 5], x_he3: 0.0, ..c };
        let e_eq = AnalyticNuclear::default().eps(rho, t, &eq).cno;
        // The same screening for both: the coefficients at the final composition.
        let k_end = coefficients_at(rho, t, &Composition { x: x[H1], y: x[HE3] + x[HE4], ..c });
        let e = e * k_end[4] / k[4];
        assert!((e / e_eq - 1.0).abs() < 0.01, "{e} vs {e_eq}, rates {r:?}, {x:?}");
    }

    /// Helium ignition: all of ¹⁴N becomes ²²Ne before the helium is used up,
    /// ²²Ne = (22/14) × the initial CNO as ¹⁴N.
    #[test]
    fn nitrogen_becomes_neon22() {
        let n14 = 0.0137;
        let c = Composition {
            x: 0.0,
            y: 0.98,
            z: 0.02,
            x_cno: 0.014,
            net: [2e-4, n14, 1e-4, 1.7e-3, 0.0],
            ..Default::default()
        };
        let k = coefficients_at(1e4, 1.8e8, &c);
        let x0 = species(&c);
        // Until a third of the helium is burnt.
        let mut x = x0;
        while x[HE4] > 0.6 {
            x = integrate(&k, x, 1e11).0;
        }
        assert!(x[N14] < 1e-3 * n14, "{}", x[N14]);
        let expected = n14 * (A_N14 + 2.0 * A_HE4) / A_N14;
        assert!((x[NE22] / expected - 1.0).abs() < 2e-3, "{} vs {expected}", x[NE22]);
        assert!(x[C12] > 0.2 && (x.iter().sum::<f64>() - x0.iter().sum::<f64>()).abs() < 1e-14);
    }

    /// First order in the step, and any step size gives non-negative fractions.
    #[test]
    fn stable_for_any_step() {
        for t in [1e7, 3e7, 1e8, 2e8, 4e8] {
            for (x, z) in [(0.7, 0.02), (1e-6, 0.02), (0.0, 0.02)] {
                let c = tracked(x, z);
                let k = coefficients_at(1e3, t, &c);
                for dt in [1.0, 1e6, 1e12, 1e17] {
                    let (y, n) = integrate(&k, species(&c), dt);
                    assert!(y.iter().all(|v| *v >= 0.0 && v.is_finite()), "T {t:e} dt {dt:e}: {y:?}");
                    let drift = y.iter().sum::<f64>() - species(&c).iter().sum::<f64>();
                    assert!(drift.abs() < 1e-12, "T {t:e} X {x} dt {dt:e}: {drift:e} {y:?}");
                    assert!(n.iter().all(|v| *v >= 0.0));
                }
            }
        }
    }
}
