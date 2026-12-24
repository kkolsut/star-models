//! Thermal-neutrino losses ε_ν(ρ, T, composition) (plan 9.6, finding F7,
//! `docs/physics/01`, "Thermal-neutrino losses").
//!
//! The fits of Itoh, Hayashi, Nishikawa & Kohyama (1996, ApJS 102, 411) for
//! the four processes that matter in stellar interiors:
//!
//! | process | Itoh et al. (1996) |
//! |---|---|
//! | pair, e⁺e⁻ → νν̄ | §2, eqs. 2.1–2.10 (fit of Itoh et al. 1989) |
//! | photo, γe → eνν̄ | §3, eqs. 3.1–3.8, Table 2 |
//! | plasma, γ_pl → νν̄ | §4, eqs. 4.1–4.11 (fit of Haft, Raffelt & Weiss 1994) |
//! | bremsstrahlung, eZ → eZνν̄ | §5, eqs. 5.1–5.28 (weakly degenerate gas and liquid metal) |
//!
//! Recombination neutrinos (§6) are left out: they are small wherever the
//! others matter and costly to evaluate (as in MESA's default).
//!
//! The coefficients were transcribed from the reference implementation of
//! F. X. Timmes (`sneut5`) as distributed in MESA (`neu/private/mod_neu.f90`,
//! LGPL; fetched 2026-11-22), which codes the same equations and tables of the
//! paper. Choices taken from that implementation, as there:
//!
//! * the bremsstrahlung switches from the gas fit (T ≥ 0.3 T_F) to the
//!   liquid-metal fit (T ≤ 0.05 T_F) with a cosine blend in between, with the
//!   Fermi temperature T_F = 5.9302×10⁹ K [√(1 + 1.018 (ρ₆Y_e)^{2/3}) − 1] of
//!   Timmes' `sneut5`. (MESA's copy computes 5.9302×10⁹ K [(ρ₆Y_e)^{1/3} − 1],
//!   with the `B + C·U` under the root dropped, which is negative below
//!   ρY_e = 10⁶ g cm⁻³ and so never selects the blend there. The reference
//!   values of the tests come from MESA's code with that line restored.)
//! * the mixture enters through Ā, Z̄ and Y_e = Z̄/Ā (the liquid-metal fit is
//!   for one ion species; Z̄ is used for a mixture);
//! * sin²θ_W = 0.2229 and three neutrino families;
//! * below 10⁷ K every rate is zero, and between 10⁷ and 10^7.5 K the sum is
//!   multiplied by ½[1 − cos(π (log T − 7)/0.5)], so ε_ν is continuous with
//!   continuous first derivative in T. This is below the lower temperature of
//!   the pair, photo and bremsstrahlung fits (10⁷–10⁸ K), and plasma neutrinos
//!   are many orders of magnitude below ε_nuc there (main-sequence cores).
//!
//! What stays discontinuous, as in the paper: the photo fit changes its
//! coefficient set at 10⁸ and 10⁹ K, and the plasma correction f_xy (eq. 4.11)
//! switches to 1 at the edge of its domain (|x| > 0.7 or y < 0), a step of up
//! to 5% in ε_plasma along those lines of the (ρ, T) plane. The Newton
//! iteration differentiates across them only if a point lies within the finite-
//! difference step (10⁻⁶ in ln T) of a line.
//!
//! The rates of the paper are per unit volume; [`thermal_neutrinos`] returns
//! them per gram. They are separate from the reaction neutrinos, which are
//! already removed in the Q values of the nuclear rates.

use crate::composition::Composition;

/// sin²θ_W (MESA `const_def`).
const SIN2_WEINBERG: f64 = 0.2229;
/// Number of neutrino families.
const N_FAMILIES: f64 = 3.0;
/// Below this temperature every rate is zero [K].
pub const T_MIN: f64 = 1e7;
/// log₁₀ T where the smooth cut-off reaches 1.
const LOG_T_FULL: f64 = 7.5;

/// Vector and axial coupling factors (Itoh et al. 1996, eqs. 2.2–2.3).
struct Couplings {
    /// C_V² + (n − 1) C_V'², for the plasma process.
    tfac0: f64,
    /// ½[C_V² + C_A² + (n − 1)(C_V'² + C_A'²)].
    tfac4: f64,
    /// ½[C_V² − C_A² + (n − 1)(C_V'² − C_A'²)].
    tfac5: f64,
    /// tfac5 / tfac4.
    tfac3: f64,
}

fn couplings() -> Couplings {
    let cv = 0.5 + 2.0 * SIN2_WEINBERG;
    let cvp = 1.0 - cv;
    let ca = 0.5;
    let cap = 1.0 - ca;
    let n1 = N_FAMILIES - 1.0;
    let tfac0 = cv * cv + n1 * cvp * cvp;
    let tfac1 = cv * cv + ca * ca + n1 * (cvp * cvp + cap * cap);
    let tfac2 = cv * cv - ca * ca + n1 * (cvp * cvp - cap * cap);
    Couplings { tfac0, tfac4: 0.5 * tfac1, tfac5: 0.5 * tfac2, tfac3: tfac2 / tfac1 }
}

/// Thermal-neutrino losses per process [erg g⁻¹ s⁻¹].
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct NeutrinoLosses {
    pub pair: f64,
    pub photo: f64,
    pub plasma: f64,
    pub brems: f64,
}

impl NeutrinoLosses {
    pub fn total(&self) -> f64 {
        self.pair + self.photo + self.plasma + self.brems
    }
}

/// The state variables shared by the fits.
struct State {
    t: f64,
    log_t: f64,
    rho: f64,
    log_rho: f64,
    abar: f64,
    zbar: f64,
    ye: f64,
    t9: f64,
    /// λ = kT/(m_e c²) = T₉/5.9302.
    xl: f64,
    /// ρ Y_e.
    rm: f64,
    /// ξ = (ρY_e/10⁹)^{1/3}/λ (eq. 2.7).
    zeta: f64,
}

/// Thermal-neutrino losses at (ρ, T) for composition `c` [erg g⁻¹ s⁻¹].
/// Zero below [`T_MIN`] and for unphysical states.
pub fn thermal_neutrinos(rho: f64, t: f64, c: &Composition) -> NeutrinoLosses {
    let ni = c.ions_per_mu();
    if !(ni > 0.0) {
        return NeutrinoLosses::default();
    }
    let abar = 1.0 / ni;
    thermal_neutrinos_mean(rho, t, abar, c.electrons_per_mu() * abar)
}

/// [`thermal_neutrinos`] for a mixture of mean mass number Ā and mean charge Z̄.
pub fn thermal_neutrinos_mean(rho: f64, t: f64, abar: f64, zbar: f64) -> NeutrinoLosses {
    if !(t > T_MIN && rho > 0.0 && t.is_finite() && rho.is_finite() && abar > 0.0 && zbar > 0.0) {
        return NeutrinoLosses::default();
    }
    let ye = zbar / abar;
    let t9 = t * 1e-9;
    let xl = t9 / 5.9302;
    let rm = rho * ye;
    let s = State {
        t,
        log_t: t.log10(),
        rho,
        log_rho: rho.log10(),
        abar,
        zbar,
        ye,
        t9,
        xl,
        rm,
        zeta: (rm * 1e-9).cbrt() / xl,
    };
    let k = couplings();
    // Per volume → per gram, with the smooth cut-off above T_MIN.
    let f = cutoff(s.log_t) / rho;
    let v = |x: f64| if x.is_finite() { (x * f).max(0.0) } else { 0.0 };
    NeutrinoLosses {
        pair: v(pair(&s, &k)),
        photo: v(photo(&s, &k)),
        plasma: v(plasma(&s, &k)),
        brems: v(brems(&s, &k)),
    }
}

/// ½[1 − cos(π (log T − 7)/0.5)] between 10⁷ and 10^7.5 K, 1 above.
fn cutoff(log_t: f64) -> f64 {
    let lo = T_MIN.log10();
    if log_t >= LOG_T_FULL {
        1.0
    } else if log_t <= lo {
        0.0
    } else {
        0.5 * (1.0 - (std::f64::consts::PI * (log_t - lo) / (LOG_T_FULL - lo)).cos())
    }
}

/// Pair annihilation, eqs. 2.1–2.10 [erg cm⁻³ s⁻¹].
fn pair(s: &State, k: &Couplings) -> f64 {
    let (xl, z) = (s.xl, s.zeta);
    let xl2 = xl * xl;
    let gl = 1.0 - 13.04 * xl2 + 133.5 * xl2 * xl2 + 1534.0 * xl2.powi(3) + 918.6 * xl2.powi(4);
    let (b, den) = if s.t9 < 10.0 {
        (-5.5924, 0.9383 / xl - 0.4141 / xl2 + 0.05829 / (xl2 * xl))
    } else {
        (-4.9924, 1.2383 / xl - 0.8141 / xl2)
    };
    let fpair = (6.002e19 + 2.084e20 * z + 1.872e21 * z * z) * (b * z).exp() / (z * z * z + den);
    let qpair = 1.0 / (10.748 * xl2 + 0.3967 * xl.sqrt() + 1.005)
        * (1.0 + s.rm / (7.692e7 * xl2 * xl + 9.715e6 * xl.sqrt())).powf(-0.3);
    k.tfac4 * (1.0 + k.tfac3 * qpair) * gl * (-2.0 / xl).exp() * fpair
}

/// Half-width in log T of the blends between the coefficient sets of the
/// photo fit at 10⁸ and 10⁹ K.
pub const PHOTO_BLEND: f64 = 0.05;

/// Photoneutrinos [erg cm⁻³ s⁻¹]: the fit of each temperature range, blended
/// with a C¹ cosine weight over |log T − 8| < 0.05 and |log T − 9| < 0.05. The
/// published sets do not join: they differ by up to 8% at 10⁸ K (at
/// ρ = 10⁸ g cm⁻³; 2–5% at the 10⁵–10⁶ g cm⁻³ of red-giant cores) and by
/// 3×10⁻⁴ at 10⁹ K. Outside the blends this is eqs. 3.1–3.8 as published.
fn photo(s: &State, k: &Couplings) -> f64 {
    for (set, edge) in [(0, 8.0), (1, 9.0)] {
        let x = s.log_t - (edge - PHOTO_BLEND);
        if x > 0.0 && x < 2.0 * PHOTO_BLEND {
            let w = 0.5 * (1.0 - (std::f64::consts::PI * x / (2.0 * PHOTO_BLEND)).cos());
            return (1.0 - w) * photo_fit(s, k, set) + w * photo_fit(s, k, set + 1);
        }
    }
    let set = if s.t < 1e8 {
        0
    } else if s.t < 1e9 {
        1
    } else {
        2
    };
    photo_fit(s, k, set)
}

/// Photoneutrinos, eqs. 3.1–3.8 with the coefficient set `set` of Table 2
/// (0: 10⁷–10⁸ K, 1: 10⁸–10⁹ K, 2: above 10⁹ K) [erg cm⁻³ s⁻¹].
fn photo_fit(s: &State, k: &Couplings, set: usize) -> f64 {
    // Rows: c_{i0..i6} for i = 0, 1, 2, then d_{i1..i5} for i = 0, 1, 2.
    type Coef = ([[f64; 7]; 3], [[f64; 5]; 3]);
    const LOW: Coef = (
        [
            [1.008e11, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            [8.156e10, 9.728e8, -3.806e9, -4.384e9, -5.774e9, -5.249e9, -5.153e9],
            [1.067e11, -9.782e9, -7.193e9, -6.936e9, -6.893e9, -7.041e9, -7.193e9],
        ],
        [
            [0.0, 0.0, 0.0, 0.0, 0.0],
            [-1.879e10, -9.667e9, -5.602e9, -3.370e9, -1.825e9],
            [-2.919e10, -1.185e10, -7.270e9, -4.222e9, -1.560e9],
        ],
    );
    const MID: Coef = (
        [
            [9.889e10, -4.524e8, -6.088e6, 4.269e7, 5.172e7, 4.910e7, 4.388e7],
            [1.813e11, -7.556e9, -3.304e9, -1.031e9, -1.764e9, -1.851e9, -1.928e9],
            [9.750e10, 3.484e10, 5.199e9, -1.695e9, -2.865e9, -3.395e9, -3.418e9],
        ],
        [
            [-1.135e8, 1.256e8, 5.149e7, 3.436e7, 1.005e7],
            [1.652e9, -3.119e9, -1.839e9, -1.458e9, -8.956e8],
            [-1.548e10, -9.338e9, -5.899e9, -3.035e9, -1.598e9],
        ],
    );
    const HIGH: Coef = (
        [
            [9.581e10, 4.107e8, 2.305e8, 2.236e8, 1.580e8, 2.165e8, 1.721e8],
            [1.459e12, 1.314e11, -1.169e11, -1.765e11, -1.867e11, -1.983e11, -1.896e11],
            [2.424e11, -3.669e9, -8.691e9, -7.967e9, -7.932e9, -7.987e9, -8.333e9],
        ],
        [
            [4.724e8, 2.976e8, 2.242e8, 7.937e7, 4.859e7],
            [-7.094e11, -3.697e11, -2.189e11, -1.273e11, -5.705e10],
            [-2.254e10, -1.551e10, -7.793e9, -4.489e9, -2.185e9],
        ],
    );
    let (tau, cc, (c, d)) = match set {
        0 => {
            let tau = s.log_t - 7.0;
            (tau, 0.5654 + tau, LOW)
        }
        1 => (s.log_t - 8.0, 1.5654, MID),
        _ => (s.log_t - 9.0, 1.5654, HIGH),
    };
    // Eq. 3.7: a_i = ½c_{i0} + Σ_{j=1}^{5} [c_ij cos(5πjτ/3) + d_ij sin(5πjτ/3)] + ½c_{i6} cos(10πτ).
    let w = 5.0 * std::f64::consts::PI / 3.0 * tau;
    let last = (10.0 * std::f64::consts::PI * tau).cos();
    let a: [f64; 3] = std::array::from_fn(|i| {
        let mut sum = 0.5 * c[i][0] + 0.5 * c[i][6] * last;
        for j in 1..=5 {
            let (sn, cs) = (j as f64 * w).sin_cos();
            sum += c[i][j] * cs + d[i][j - 1] * sn;
        }
        sum
    });
    let (xl, z) = (s.xl, s.zeta);
    // Eq. 3.4.
    let fphot = (a[0] + a[1] * z + a[2] * z * z) * (-cc * z).exp()
        / (z * z * z + 6.290e-3 / xl + 7.483e-3 / (xl * xl) + 3.061e-4 / (xl * xl * xl));
    // Eq. 3.3.
    let qphot = 0.666 * (1.0 + 2.045 * xl).powf(-2.066)
        / (1.0 + s.rm / (1.875e8 * xl + 1.653e8 * xl * xl + 8.499e8 * xl.powi(3) - 1.604e8 * xl.powi(4)));
    // Eq. 3.2.
    k.tfac4 * (1.0 - k.tfac3 * qphot) * s.rm * xl.powi(5) * fphot
}

/// Plasma neutrinos, eqs. 4.1–4.11 [erg cm⁻³ s⁻¹].
fn plasma(s: &State, k: &Couplings) -> f64 {
    let a2 = (1.019e-6 * s.rm).powf(2.0 / 3.0);
    // γ² = 1.1095×10¹¹ ρY_e / [T² √(1 + (1.019×10⁻⁶ ρY_e)^{2/3})] (eq. 4.6).
    let gl2 = 1.1095e11 * s.rm / (s.t * s.t * (1.0 + a2).sqrt());
    let gl = gl2.sqrt();
    let gl12 = gl.sqrt();
    let ft = 2.4 + 0.6 * gl12 + 0.51 * gl + 1.25 * gl * gl12;
    let fl = (8.6 * gl2 + 1.35 * gl2 * gl * gl12) / (225.0 - 17.0 * gl + gl2);
    // Eq. 4.11 with x, y of eqs. 4.9–4.10.
    let cc = (2.0 * s.rm).log10();
    let x = (17.5 + cc - 3.0 * s.log_t) / 6.0;
    let y = (-24.5 + cc + 3.0 * s.log_t) / 6.0;
    let fxy = if x.abs() > 0.7 || y < 0.0 {
        1.0
    } else {
        let a1 = 0.39 - 1.25 * x - 0.35 * (4.5 * x).sin();
        let b1 = 0.3 * (-(4.5 * x + 0.9).powi(2)).exp();
        let c = (y - 1.6 + 1.25 * x).min(0.0);
        let a3 = c / (0.57 - 0.25 * x);
        1.05 + (a1 - b1) * (-a3 * a3).exp()
    };
    k.tfac0 * 3.0e21 * s.xl.powi(9) * gl2.powi(3) * (-gl).exp() * (ft + fl) * fxy
}

/// Bremsstrahlung, eqs. 5.1–5.28 [erg cm⁻³ s⁻¹]: the weakly degenerate gas
/// fit for T ≥ 0.3 T_F, the liquid-metal fit for T ≤ 0.05 T_F, a cosine blend
/// in between.
fn brems(s: &State, k: &Couplings) -> f64 {
    const TF_LO: f64 = 0.05;
    const TF_HI: f64 = 0.3;
    let u = (s.rho * 1e-6 * s.ye).powf(2.0 / 3.0);
    let t_fermi = 5.9302e9 * ((1.0 + 1.018 * u).sqrt() - 1.0);
    if s.t >= TF_HI * t_fermi {
        brems_gas(s, k)
    } else if s.t <= TF_LO * t_fermi {
        brems_liquid(s, k)
    } else {
        let frac = (s.t / t_fermi - TF_LO) / (TF_HI - TF_LO);
        let alpha = 0.5 * (1.0 - (std::f64::consts::PI * frac).cos());
        alpha * brems_gas(s, k) + (1.0 - alpha) * brems_liquid(s, k)
    }
}

/// Common prefactor of eqs. 5.1 and 5.16: 0.5738 Z̄ Y_e T₈⁶ ρ.
fn brems_prefactor(s: &State, t8: f64) -> f64 {
    0.5738 * s.zbar * s.ye * t8.powi(6) * s.rho
}

/// Weakly degenerate electrons, eqs. 5.1–5.15.
fn brems_gas(s: &State, k: &Couplings) -> f64 {
    let t8 = s.t * 1e-8;
    let eta = s.rm / (7.05e6 * t8.powf(1.5) + 5.12e4 * t8.powi(3));
    let (em1, em2) = (1.0 / eta, 1.0 / (eta * eta));
    let fbrem = 1.0 / (23.5 + 6.83e4 / (t8 * t8) + 7.81e8 / t8.powi(5))
        + 1.26 * (1.0 + em1) / (1.0 + 1.47 * em1 + 3.29e-2 * em2);
    let gbrem = 1.0 / ((230.0 + 6.7e5 / (t8 * t8) + 7.66e9 / t8.powi(5)) * (1.0 + s.rm * 1e-9))
        + 1.0
            / ((7.75e5 * t8.powf(1.5) + 247.0 * t8.powf(3.85)) / s.rm
                + 4.07
                + 0.0240 * t8.powf(1.4)
                + 4.59e-5 * t8.powf(-0.110) * s.rho.powf(0.656));
    brems_prefactor(s, t8) * (k.tfac4 * fbrem - k.tfac5 * gbrem)
}

/// Liquid metal, eqs. 5.16–5.28.
fn brems_liquid(s: &State, k: &Couplings) -> f64 {
    let t8 = s.t * 1e-8;
    let u = std::f64::consts::PI / 5.0 * (s.log_rho - 3.0);
    let cs: [(f64, f64); 5] = std::array::from_fn(|j| ((j + 1) as f64 * u).sin_cos());
    // Fourier series a₀/2 + a u + b + Σ (c_j cos ju + d_j sin ju), eq. 5.21
    // (the d₅ terms are zero in the table).
    let series = |half: f64, lin: f64, b: f64, c: [f64; 5], d: [f64; 4]| {
        let mut v = half + lin * u + b;
        for j in 0..5 {
            v += c[j] * cs[j].1;
            if j < 4 {
                v += d[j] * cs[j].0;
            }
        }
        v
    };
    let fb = series(
        0.5 * 0.17946,
        0.00945,
        0.34529,
        [-0.05821, -0.01089, -0.01147, -0.00656, -0.00519],
        [-0.04969, -0.01584, -0.00504, -0.00281],
    );
    let ft = series(
        0.5 * 0.06781,
        -0.02342,
        0.24819,
        [-0.00944, -0.01289, -0.00589, -0.00404, -0.00330],
        [-0.02213, -0.01136, -0.00467, -0.00131],
    );
    let gb = series(
        0.5 * 0.00766,
        -0.01259,
        0.07917,
        [-0.00710, -0.00028, 0.00232, 0.00044, 0.00158],
        [0.02300, -0.01078, 0.00118, -0.00089],
    );
    let gt = series(
        -0.5 * 0.00769,
        -0.00829,
        0.05211,
        [0.00356, -0.00184, 0.00146, 0.00031, 0.00069],
        [0.01052, -0.00354, -0.00014, -0.00018],
    );
    // Ion coupling Γ = 0.2275 Z̄² (ρ₆/Ā)^{1/3} / T₈ (eq. 5.25).
    let gamma = 0.2275 * s.zbar * s.zbar / t8 * (s.rho * 1e-6 / s.abar).cbrt();
    let g1 = 1.0 / gamma;
    let g13 = g1.cbrt();
    let g23 = g13 * g13;
    let v = -0.05483 - 0.01946 * g13 + 1.86310 * g23 - 0.78873 * g1;
    let w = -0.06711 + 0.06859 * g13 + 1.74360 * g23 - 0.74498 * g1;
    let fliq = v * fb + (1.0 - v) * ft;
    let gliq = w * gb + (1.0 - w) * gt;
    brems_prefactor(s, t8) * (k.tfac4 * fliq - k.tfac5 * gliq)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn helium() -> Composition {
        Composition { x: 0.0, y: 0.98, z: 0.02, x_cno: 0.014, x_c: 0.0, x_o: 0.0, x_he3: 0.0, net: [0.0; 5] }
    }

    /// The port agrees with the reference implementation (MESA `neu`, see
    /// `tools/reference/neutrino/`) process by process, on a grid of
    /// ρ = 1–10⁹ g cm⁻³, T = 10^7.2–10^9.5 K and three mixtures.
    #[test]
    fn matches_the_reference_implementation() {
        const REFERENCE: &[(f64, f64, f64, f64, [f64; 4])] = &include!("neutrino_reference.in");
        let mut worst: f64 = 0.0;
        for &(rho, t, abar, zbar, r) in REFERENCE {
            let nu = thermal_neutrinos_mean(rho, t, abar, zbar);
            let total: f64 = r.iter().sum();
            // The photo blends of this port (not in the reference) are skipped.
            let in_blend = [8.0, 9.0].iter().any(|e| (t.log10() - e).abs() < PHOTO_BLEND);
            for (i, (v, r)) in [nu.pair, nu.photo, nu.plasma, nu.brems].into_iter().zip(r).enumerate() {
                if i == 1 && in_blend {
                    continue;
                }
                // Relative agreement, except for terms below 10⁻¹² of the total
                // (exp(−2/λ) and friends underflow differently).
                let err = (v - r).abs() / r.abs().max(1e-12 * total).max(1e-300);
                worst = worst.max(err);
                assert!(err < 1e-9, "ρ = {rho:e}, T = {t:e}, Ā = {abar}: {v:e} vs {r:e}");
            }
        }
        assert!(worst < 1e-9, "{worst:e}");
    }

    /// Zero at and below 10⁷ K; the cut-off is C¹ at both ends.
    #[test]
    fn cutoff_is_smooth() {
        let c = helium();
        assert_eq!(thermal_neutrinos(1e5, 1e7, &c).total(), 0.0);
        assert_eq!(cutoff(7.0), 0.0);
        assert_eq!(cutoff(7.5), 1.0);
        let h = 1e-6;
        assert!((cutoff(7.0 + h) / h).abs() < 1e-4);
        assert!(((1.0 - cutoff(7.5 - h)) / h).abs() < 1e-4);
    }

    /// Plasma neutrinos dominate in a degenerate helium core near the tip of
    /// the red-giant branch (ρ ≈ 10⁶, T ≈ 8×10⁷ K), with ε_ν of order
    /// 1–10 erg g⁻¹ s⁻¹ (e.g. Kippenhahn, Weigert & Weiss 2012, Fig. 18.7;
    /// Itoh et al. 1996, Fig. 9).
    #[test]
    fn plasma_dominates_in_a_degenerate_helium_core() {
        let nu = thermal_neutrinos(1e6, 8e7, &helium());
        assert!(nu.plasma > 3.0 * (nu.pair + nu.photo + nu.brems), "{nu:?}");
        assert!(nu.total() > 0.3 && nu.total() < 100.0, "{nu:?}");
    }

    /// Pair neutrinos dominate at high T, low ρ (ρ = 10⁴, T = 3×10⁹ K).
    #[test]
    fn pair_dominates_hot_and_thin() {
        let nu = thermal_neutrinos(1e4, 3e9, &helium());
        assert!(nu.pair > nu.plasma + nu.photo + nu.brems, "{nu:?}");
    }

    /// The bremsstrahlung blend is continuous at both edges.
    #[test]
    fn bremsstrahlung_blend_is_continuous() {
        let c = Composition { x: 0.0, y: 0.0, z: 0.0, x_cno: 0.0, x_c: 0.5, x_o: 0.5, x_he3: 0.0, net: [0.0; 5] };
        let rho = 1e9;
        let ye = c.electrons_per_mu();
        let tf = 5.9302e9 * ((1.018 * (rho * 1e-6 * ye).powf(2.0 / 3.0) + 1.0).sqrt() - 1.0);
        for edge in [0.05, 0.3] {
            let t = edge * tf;
            let a = thermal_neutrinos(rho, t * (1.0 - 1e-9), &c).brems;
            let b = thermal_neutrinos(rho, t * (1.0 + 1e-9), &c).brems;
            assert!(a > 0.0 && (a / b - 1.0).abs() < 1e-6, "edge {edge}: {a} {b}");
        }
    }

    /// The photo fit changes coefficient sets at 10⁸ and 10⁹ K: the blend is
    /// continuous at its edges and the result has no jump anywhere across it.
    #[test]
    fn photo_blend_is_continuous() {
        let c = helium();
        for edge in [8.0, 9.0] {
            for rho in [1e0, 1e2, 1e4, 1e5, 1e6, 1e7, 1e8] {
                // Continuity at the edges of the blend and inside it.
                for x in [edge - PHOTO_BLEND, edge, edge + PHOTO_BLEND] {
                    let t = 10f64.powf(x);
                    let a = thermal_neutrinos(rho, t * (1.0 - 1e-10), &c).photo;
                    let b = thermal_neutrinos(rho, t * (1.0 + 1e-10), &c).photo;
                    // (The published fit is negative, hence clamped to 0, in places.)
                    assert!((a - b).abs() <= 1e-7 * a.max(b), "log T = {x}, ρ = {rho:e}: {a:e} {b:e}");
                }
            }
        }
    }
}
