//! Mixing by diffusion (plans 8.1–8.5, `docs/physics/05` and `08`).
//!
//! The composition step of an evolution run solves, for each species,
//!
//!   ∂X_i/∂t = ∂/∂m [(4πr²ρ)² D ∂X_i/∂m] − ∂/∂m (4πr²ρ X_i w_i)
//!
//! implicitly (backward Euler) on the mass mesh with zero-flux boundaries, in
//! conservative form: every species mass Σ X_i Δm is kept to rounding. The
//! second term is gravitational settling (8.5, off by default) with the
//! diffusion velocities w_i of [`crate::physics::settling`].
//!
//! The diffusion coefficient D, from the previous model, is the sum of
//!
//! * convection, D_conv = ⅓ v_conv ℓ with ℓ = α_MLT H̃_P (8.1; Langer, El Eid &
//!   Fricke 1985, p. 180);
//! * step overshoot of a convective core (2.1) if α_ov > 0: the extension gets
//!   the mean D_conv of the core;
//! * exponential overshoot (8.2; Herwig 2000, eq. 2, with the reference point
//!   of Paxton et al. 2011, eq. 2) at every convective boundary:
//!   D_ov = D₀ exp(−2|r − r₀|/(f H̃_P,0)), r₀ a distance f₀ H̃_P(r_b) inside the
//!   zone, D₀ = D_conv(r₀), cut off below `d_ov_min`;
//! * semiconvection (8.3; Langer et al. 1983 as written by Heger, Langer &
//!   Woosley 2000, eq. 15) where ∇_ad < ∇_rad ≤ ∇_L:
//!   D_sc = α_sc K/(6 c_P ρ) (∇_rad − ∇_ad)/(∇_L − ∇_rad), K = 4acT³/(3κρ);
//! * rotational mixing (8.4; Heger et al. 2000, §2.3, eqs. 20–22, 26–40, 53):
//!   f_c (D_DSI + D_SSI + D_ES), with ∇_μ replaced by f_μ ∇_μ.
//!
//! With the Ledoux criterion (8.3) only layers with ∇_rad > ∇_L count as
//! convective for D_conv and the burning of mixed zones.
//!
//! Angular momentum (plan 5.2 and 8.4) diffuses with the viscosity
//! ν = D_conv + D_ov + D_sc + D_DSI + D_SSI + D_ES (Heger et al. 2000, eqs. 46,
//! 54): ∂Ω/∂t = (1/i) ∂/∂m[(4πr²ρ)² i ν ∂Ω/∂m], i = ⅔r², which conserves
//! J = ∫iΩ dm exactly and makes convective zones rotate as solid bodies.

use super::evolve::{X_EXHAUSTED, core_overshoot, point_masses};
use super::model::{ConvectiveZone, Profile, StarParams};
use crate::composition::Composition;
use crate::constants::{A_RAD, C, E_CHARGE, FOUR_PI, G, K_B, M_U};
use crate::physics::settling::Burgers;
use crate::solver::tridiagonal::solve_conservative;

/// Critical Richardson number (Heger et al. 2000, eq. 20).
const RI_CRIT: f64 = 0.25;
/// Critical Reynolds number of the secular shear instability (ibid., p. 8).
const RE_CRIT: f64 = 2500.0;

/// Diffusion coefficients at every point of a model [cm² s⁻¹].
#[derive(Clone, Debug, Default)]
pub struct MixingCoefficients {
    /// D of the composition.
    pub d: Vec<f64>,
    /// Viscosity ν for the angular momentum.
    pub nu: Vec<f64>,
    /// The parts: convection, overshoot (step and exponential),
    /// semiconvection and the rotational instabilities before f_c
    /// (D_DSI + D_SSI + D_ES).
    pub d_conv: Vec<f64>,
    pub d_ov: Vec<f64>,
    pub d_sc: Vec<f64>,
    pub d_rot: Vec<f64>,
    /// Thermohaline mixing (plan P.14).
    pub d_th: Vec<f64>,
}

/// Mean molecular weight of a fully ionised gas with ³He counted on its own
/// (one particle per mass unit, against ¾ for ⁴He; plan P.14): 1/μ = 2X +
/// ¾(Y − X₃) + X₃ + ½Z₀ + 7/12 X_C + 9/16 X_O.
pub fn mu_with_he3(p: &Profile, k: usize) -> f64 {
    let x3 = p.x_he3.get(k).copied().unwrap_or(0.0);
    let (xc, xo) = p.c_o_at(k);
    1.0 / (2.0 * p.x[k] + 0.75 * (p.y[k] - x3) + x3 + 0.5 * p.z[k] + 7.0 / 12.0 * xc + 9.0 / 16.0 * xo)
}

/// Thermohaline diffusion coefficient (plan P.14; Kippenhahn, Ruschenplatt &
/// Thomas 1980 in the form of MESA's `thermohaline_option = 'Kippenhahn'`),
/// D_th = α_th (3K/(2ρc_P)) (−∇_μ)/(∇_ad − ∇), K = 4acT³/(3κρ), in radiative
/// points where ∇_μ = d ln μ/d ln P < 0 (central differences); 0 elsewhere.
pub fn thermohaline(p: &Profile, conv: &[bool], alpha_th: f64) -> Vec<f64> {
    let n = p.len();
    let mut d = vec![0.0; n];
    if !(alpha_th > 0.0) || p.cp.len() != n || n < 3 {
        return d;
    }
    let mu: Vec<f64> = (0..n).map(|k| mu_with_he3(p, k)).collect();
    for k in 1..n - 1 {
        if conv[k] {
            continue;
        }
        let dlnp = p.p[k + 1].ln() - p.p[k - 1].ln();
        let grad_mu = (mu[k + 1].ln() - mu[k - 1].ln()) / dlnp;
        if !(grad_mu < 0.0) {
            continue;
        }
        let kcond = 4.0 * A_RAD * C * p.t[k].powi(3) / (3.0 * p.kappa[k] * p.rho[k]);
        let margin = (p.nabla_ad[k] - p.nabla[k]).max(1e-6);
        d[k] = alpha_th * 3.0 * kcond / (2.0 * p.rho[k] * p.cp[k]) * (-grad_mu) / margin;
    }
    d
}

/// Convective flags of the mixing step: Schwarzschild (the model's flags) or,
/// with the Ledoux criterion, ∇_rad > ∇_L.
pub fn mixing_flags(p: &Profile, params: &StarParams) -> Vec<bool> {
    if params.mixing.ledoux && p.nabla_l.len() == p.len() {
        (0..p.len()).map(|k| p.ledoux_convective(k)).collect()
    } else {
        p.convective.clone()
    }
}

/// Bounded scale height H̃_P = min(H_P, √(P/(Gρ²))) (plan 1.4).
fn bounded_hp(p: &Profile, k: usize) -> f64 {
    p.hp[k].min((p.p[k] / (G * p.rho[k] * p.rho[k])).sqrt())
}

/// Linear interpolation of `v` in r.
fn at_r(p: &Profile, v: &[f64], r: f64) -> f64 {
    let n = p.len();
    let i = p.r.partition_point(|&x| x < r).clamp(1, n - 1);
    let w = ((r - p.r[i - 1]) / (p.r[i] - p.r[i - 1])).clamp(0.0, 1.0);
    v[i - 1] + w * (v[i] - v[i - 1])
}

/// Diffusion coefficients of the next mixing step of a model with profile
/// `p`, zones `zones` and parameters `params`. `core_end`: last point of the
/// convective core as extended by predictive mixing (plan P.9), which then
/// mixes with the mean D_conv of the core.
pub fn coefficients(
    p: &Profile,
    zones: &[ConvectiveZone],
    params: &StarParams,
    core_end: Option<usize>,
) -> MixingCoefficients {
    let n = p.len();
    let mix = &params.mixing;
    let conv = mixing_flags(p, params);
    let hpb: Vec<f64> = (0..n).map(|k| bounded_hp(p, k)).collect();
    let mut d_conv: Vec<f64> =
        (0..n).map(|k| if conv[k] { p.v_conv[k] * params.alpha_mlt * hpb[k] / 3.0 } else { 0.0 }).collect();
    let mut d_ov = vec![0.0_f64; n];

    // Step overshoot and predictive mixing of the core: the extension gets the
    // core's mean D_conv.
    let k_ov = core_overshoot(p, zones, params.alpha_ov).map(|ov| ov.k_ov);
    if let Some(end) = k_ov.max(core_end) {
        let core = conv.iter().take_while(|&&c| c).count();
        if core > 0 {
            let mean = d_conv[..core].iter().sum::<f64>() / core as f64;
            for d in d_ov.iter_mut().take(end + 1).skip(core) {
                *d = (*d).max(mean);
            }
        }
    }

    // Exponential overshoot at every convective boundary.
    // The base of the envelope: the last boundary, radiative inside it.
    let env_base = (0..n - 1).rev().find(|&k| conv[k] != conv[k + 1]).filter(|&k| !conv[k]);
    // The base of the convective zone of a thermal pulse: inside the envelope,
    // hydrogen-free, around a C/O core.
    let pulse_base = |k: usize| env_base != Some(k) && !conv[k] && conv[k + 1] && p.x[k + 1] < 1e-3 && p.y[0] < 1e-3;
    if mix.f_ov > 0.0 || mix.f_ov_env > 0.0 || mix.f_ov_pulse > 0.0 {
        let criterion: Vec<f64> = (0..n)
            .map(|k| {
                let reference =
                    if mix.ledoux { p.nabla_l.get(k).copied().unwrap_or(p.nabla_ad[k]) } else { p.nabla_ad[k] };
                p.nabla_rad[k] - reference
            })
            .collect();
        let d_conv0 = d_conv.clone();
        for k in 0..n.saturating_sub(2) {
            if conv[k] == conv[k + 1] {
                continue;
            }
            // Boundary between k and k+1; +1 if the radiative side is outward.
            let outward = if conv[k] { 1.0 } else { -1.0 };
            let (w0, w1) = (criterion[k], criterion[k + 1]);
            let f = if (w1 - w0).abs() > 0.0 { (w0 / (w0 - w1)).clamp(0.0, 1.0) } else { 0.5 };
            let r_b = p.r[k] + f * (p.r[k + 1] - p.r[k]);
            let r0 = (r_b - outward * mix.f0_ov * at_r(p, &hpb, r_b)).max(p.r[0]);
            let d0 = at_r(p, &d_conv0, r0);
            let f_ov = if env_base == Some(k) {
                mix.f_ov.max(mix.f_ov_env)
            } else if pulse_base(k) {
                mix.f_ov.max(mix.f_ov_pulse)
            } else {
                mix.f_ov
            };
            let h0 = f_ov * at_r(p, &hpb, r0);
            if !(d0 > mix.d_ov_min && h0 > 0.0) {
                continue;
            }
            for (j, &r) in p.r.iter().enumerate() {
                if (r - r0) * outward <= 0.0 {
                    continue;
                }
                let d = d0 * (-2.0 * (r - r0).abs() / h0).exp();
                if d < mix.d_ov_min {
                    continue;
                }
                if (r - r_b) * outward < 0.0 {
                    // Between r₀ and the boundary: replaces D_conv.
                    d_conv[j] = d_conv[j].min(d);
                } else {
                    d_ov[j] = d_ov[j].max(d);
                }
            }
        }
    }

    // Semiconvection.
    let mut d_sc = vec![0.0; n];
    if mix.ledoux && mix.alpha_sc > 0.0 && p.nabla_l.len() == n && p.cp.len() == n {
        for k in 0..n {
            if p.semiconvective(k) {
                let kcond = 4.0 * A_RAD * C * p.t[k].powi(3) / (3.0 * p.kappa[k] * p.rho[k]);
                let excess = p.nabla_rad[k] - p.nabla_ad[k];
                let margin = (p.nabla_l[k] - p.nabla_rad[k]).max(1e-6);
                d_sc[k] = mix.alpha_sc * kcond / (6.0 * p.cp[k] * p.rho[k]) * excess / margin;
            }
        }
    }

    let d_rot = if mix.rotational && p.rotating() { rotational(p, &conv, mix.f_mu) } else { vec![0.0; n] };
    let d_th = thermohaline(p, &conv, mix.alpha_th);
    let d = (0..n).map(|k| d_conv[k] + d_ov[k] + d_sc[k] + mix.f_c * d_rot[k] + d_th[k]).collect();
    let nu = (0..n).map(|k| d_conv[k] + d_ov[k] + d_sc[k] + d_rot[k]).collect();
    MixingCoefficients { d, nu, d_conv, d_ov, d_sc, d_rot, d_th }
}

/// Radial extent of each contiguous run of points with `on` set, per point
/// (from the midpoints to the neighbours outside the run).
fn run_extent(r: &[f64], on: &[bool]) -> Vec<f64> {
    let n = r.len();
    let mut ext = vec![0.0; n];
    let mut k = 0;
    while k < n {
        if !on[k] {
            k += 1;
            continue;
        }
        let a = k;
        while k < n && on[k] {
            k += 1;
        }
        let b = k - 1;
        let lo = if a == 0 { 0.0 } else { 0.5 * (r[a - 1] + r[a]) };
        let hi = if b + 1 == n { r[b] } else { 0.5 * (r[b] + r[b + 1]) };
        ext[a..=b].iter_mut().for_each(|e| *e = hi - lo);
    }
    ext
}

/// Velocity scale height |dr/d ln v| by centred differences (∞ where a
/// neighbour has v = 0).
fn velocity_scale_height(r: &[f64], v: &[f64], k: usize) -> f64 {
    let n = r.len();
    let (a, b) = (k.saturating_sub(1), (k + 1).min(n - 1));
    if !(v[a] > 0.0 && v[b] > 0.0) || a == b {
        return f64::INFINITY;
    }
    let dlnv = (v[b] / v[a]).ln();
    if dlnv == 0.0 { f64::INFINITY } else { ((r[b] - r[a]) / dlnv).abs() }
}

/// D_DSI + D_SSI + D_ES of Heger, Langer & Woosley (2000, §2.3) in the
/// radiative layers, with ∇_μ → f_μ ∇_μ. B, the composition term of the
/// model (= φ∇_μ for the ideal EOS), stands for φ∇_μ.
///
/// The Richardson numbers are written dimensionally, Ri = N²/(dΩ/d ln r)²
/// with N² = (ρg²/P)[δ(∇_ad − ∇) + f_μ B] (eqs. 20, 26, 27).
fn rotational(p: &Profile, conv: &[bool], f_mu: f64) -> Vec<f64> {
    let n = p.len();
    let ln_r: Vec<f64> = p.r.iter().map(|r| r.ln()).collect();
    let shear: Vec<f64> = (0..n)
        .map(|k| {
            let (a, b) = (k.saturating_sub(1), (k + 1).min(n - 1));
            if a == b { 0.0 } else { (p.omega[b] - p.omega[a]) / (ln_r[b] - ln_r[a]) }
        })
        .collect();
    let g: Vec<f64> = p.gravity();
    let b_comp = |k: usize| p.b_comp.get(k).copied().unwrap_or(0.0).max(0.0) * f_mu;
    let delta = |k: usize| p.delta.get(k).copied().unwrap_or(1.0);
    let radiative = |k: usize| !conv[k] && k + 1 < n;
    // Thermal and composition parts of ρg²/P (δ(∇_ad − ∇)), (B f_μ).
    let thermal = |k: usize| p.rho[k] * g[k] * g[k] / p.p[k] * delta(k) * (p.nabla_ad[k] - p.nabla[k]);
    let chemical = |k: usize| p.rho[k] * g[k] * g[k] / p.p[k] * b_comp(k);

    // Dynamical shear instability, eqs. 20–22.
    let ri: Vec<f64> = (0..n)
        .map(|k| if shear[k] == 0.0 { f64::INFINITY } else { (thermal(k) + chemical(k)) / (shear[k] * shear[k]) })
        .collect();
    let dsi_on: Vec<bool> = (0..n).map(|k| radiative(k) && ri[k] < RI_CRIT).collect();
    let dsi_ext = run_extent(&p.r, &dsi_on);
    let mut d_dsi = vec![0.0; n];
    for k in 0..n {
        if dsi_on[k] {
            let l = dsi_ext[k].min(p.hp[k]);
            let tau_dyn = (p.r[k].powi(3) / (G * p.m[k])).sqrt();
            d_dsi[k] = l * l * (1.0 - (ri[k] / RI_CRIT).max(0.0)).powi(2) / tau_dyn;
        }
    }

    // Secular shear instability, eqs. 26–34.
    let mut v_ssi = vec![0.0; n];
    let mut fac_ssi = vec![0.0; n];
    for k in 0..n {
        if !radiative(k) || shear[k] == 0.0 {
            continue;
        }
        let (rho, t) = (p.rho[k], p.t[k]);
        let c = Composition { x: p.x[k], y: p.y[k], z: p.z[k], ..Default::default() };
        let ni = c.ions_per_mu().max(1e-30);
        let (a_i, z_i) = (1.0 / ni, c.electrons_per_mu() / ni);
        let m_i = a_i * M_U;
        let kt = K_B * t;
        let lambda =
            2.0 / (3.0 * E_CHARGE.powi(3)) * (m_i * kt.powi(3) / (std::f64::consts::PI * rho * z_i.powi(5))).sqrt();
        let mu_p = 0.406 * (m_i * kt.powi(5)).sqrt() / ((z_i * E_CHARGE).powi(4) * lambda.ln().max(1.0));
        let mu_r = 4.0 * A_RAD * t.powi(4) / (15.0 * C * p.kappa[k] * rho);
        let chi = 4.0 * A_RAD * C * t.powi(3) / (3.0 * p.kappa[k] * rho);
        // c_V ≈ c_P/Γ₁ (exact for an ideal gas; the Prandtl number is an
        // order-of-magnitude estimate).
        let cv = p.cp.get(k).copied().unwrap_or(0.0) / p.gamma1[k];
        let pr = cv * (mu_p + mu_r) / chi;
        let nu = (mu_p + mu_r) / rho;
        let s2 = shear[k] * shear[k];
        let ri1 = pr * RE_CRIT / 8.0 * thermal(k) / s2;
        let ri2 = chemical(k) / s2;
        if ri1 < RI_CRIT && ri2 < RI_CRIT {
            v_ssi[k] = (nu / RE_CRIT * shear[k].abs()).sqrt().min(p.cs[k]);
            fac_ssi[k] = (1.0 - ri1.max(ri2) / RI_CRIT).powi(2);
        }
    }
    let d_ssi: Vec<f64> = (0..n)
        .map(|k| {
            if v_ssi[k] > 0.0 {
                v_ssi[k] * velocity_scale_height(&p.r, &v_ssi, k).min(p.hp[k]) * fac_ssi[k]
            } else {
                0.0
            }
        })
        .collect();

    // Eddington–Sweet circulation, eqs. 35–40.
    let v_es: Vec<f64> = (0..n)
        .map(|k| {
            let (r, m, l) = (p.r[k], p.m[k], p.l[k]);
            let w = p.omega[k];
            let excess = p.nabla_ad[k] - p.nabla[k];
            if !radiative(k) || w == 0.0 || !(l > 0.0) || !(excess > 0.0) {
                return 0.0;
            }
            let eps = p.eps[k] - p.eps_nu_at(k);
            let gm = G * m;
            let ve = p.nabla_ad[k] / (delta(k) * excess) * w * w * r.powi(3) * l / (gm * gm)
                * (2.0 * eps * r * r / l - 2.0 * r * r / m - 3.0 / (FOUR_PI * p.rho[k] * r));
            let tau_kh = gm * m / (r * (l + m * p.eps_nu_at(k)));
            let vmu = p.hp[k] / tau_kh * b_comp(k) / (delta(k) * excess);
            (ve.abs() - vmu.abs()).max(0.0).min(p.cs[k])
        })
        .collect();
    let es_on: Vec<bool> = v_es.iter().map(|&v| v > 0.0).collect();
    let es_ext = run_extent(&p.r, &es_on);
    (0..n)
        .map(|k| {
            let d_es = if es_on[k] { es_ext[k].min(velocity_scale_height(&p.r, &v_es, k)) * v_es[k] } else { 0.0 };
            d_dsi[k] + d_ssi[k] + d_es
        })
        .collect()
}

/// The mesh of the mixing step: point masses and face quantities from the
/// previous model's profile.
struct Faces {
    /// Point masses (column weights) [g].
    dm: Vec<f64>,
    /// (4πr²ρ)² / Δm at every face k+½ [g cm⁻⁴ … per unit D, times Δt].
    geom: Vec<f64>,
}

impl Faces {
    fn new(p: &Profile) -> Self {
        let n = p.len();
        let a: Vec<f64> = (0..n).map(|k| FOUR_PI * p.r[k] * p.r[k] * p.rho[k]).collect();
        let geom = (0..n.saturating_sub(1)).map(|k| a[k] * a[k + 1] / (p.m[k + 1] - p.m[k])).collect();
        Self { dm: point_masses(&p.m), geom }
    }

    /// Couplings Δt (4πr²ρ)² D_face / Δm with the harmonic mean of the D of
    /// the two points (zero if either is zero, as instant mixing of a zone
    /// does not reach its first stable point).
    fn couplings(&self, d: &[f64], dt: f64) -> Vec<f64> {
        self.geom
            .iter()
            .enumerate()
            .map(|(k, g)| {
                let (a, b) = (d[k], d[k + 1]);
                let h = if a > 0.0 && b > 0.0 { 2.0 * a * b / (a + b) } else { 0.0 };
                dt * g * h
            })
            .collect()
    }
}

/// Off-diagonals of the implicit diffusion step from face couplings `s`.
fn diffusion_bands(n: usize, s: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let (mut sub, mut sup) = (vec![0.0; n], vec![0.0; n]);
    for k in 0..n - 1 {
        sup[k] = -s[k];
        sub[k + 1] = -s[k];
    }
    (sub, sup)
}

/// One implicit diffusion step of every species with the coefficients `d`
/// [cm² s⁻¹] at the points, for Δt = `dt_s` (no burning). With settling on,
/// helium and the metals Z₀ also move with the diffusion velocities of
/// Thoul et al. (1994) on faces between hydrogen-bearing cells. Hydrogen
/// takes the remainder.
pub fn diffuse(p: &Profile, params: &StarParams, d: &[f64], dt_s: f64) -> Vec<Composition> {
    diffuse_with_barrier(p, params, d, dt_s, None)
}

/// Close one face to all species, including the settling fluxes, for the
/// zero-ingestion solution. Transport on either side remains implicit.
pub(super) fn diffuse_with_barrier(
    p: &Profile,
    params: &StarParams,
    d: &[f64],
    dt_s: f64,
    barrier: Option<usize>,
) -> Vec<Composition> {
    let n = p.len();
    let faces = Faces::new(p);
    let mut s = faces.couplings(d, dt_s);
    if let Some(k) = barrier {
        s[k] = 0.0;
    }
    let (sub, sup) = diffusion_bands(n, &s);
    let (x_c, x_o): (Vec<f64>, Vec<f64>) = (0..n).map(|k| p.c_o_at(k)).unzip();
    let step = |v: &[f64]| {
        let rhs: Vec<f64> = (0..n).map(|k| faces.dm[k] * v[k]).collect();
        solve_conservative(&faces.dm, &sub, &sup, &rhs)
    };
    let (xc, xo) = (step(&x_c), step(&x_o));
    let x3_old: Vec<f64> = (0..n).map(|k| p.x_he3.get(k).copied().unwrap_or(0.0)).collect();
    let x3 = if x3_old.iter().any(|v| *v > 0.0) { step(&x3_old) } else { x3_old };
    // The metals tracked by the full network (plan P.6) diffuse like the rest;
    // with settling each moves as the mean metal Z₀ does.
    let tracked = p.net.iter().any(|v| v.iter().any(|x| *x > 0.0));
    let mut net: [Vec<f64>; 5] = if tracked {
        std::array::from_fn(|i| step(&(0..n).map(|k| p.net_at(k)[i]).collect::<Vec<f64>>()))
    } else {
        Default::default()
    };
    let (x, y, z) = if params.mixing.settling {
        let (y, z) = settle(p, &faces, &s, dt_s, barrier);
        if tracked {
            let z_mixed = step(&p.z);
            for v in &mut net {
                for k in 0..n {
                    v[k] *= z[k] / z_mixed[k].max(f64::MIN_POSITIVE);
                }
            }
        }
        let x = (0..n).map(|k| 1.0 - y[k] - z[k] - xc[k] - xo[k]).collect();
        (x, y, z)
    } else {
        (step(&p.x), step(&p.y), step(&p.z))
    };
    let f_cno = params.f_cno;
    (0..n)
        .map(|k| {
            let net = if tracked { std::array::from_fn(|i| net[i][k]) } else { [0.0; 5] };
            super::evolve::carried([x[k], y[k], z[k], xc[k], xo[k], x3[k]], net, f_cno)
        })
        .collect()
}

/// Settling and mixing of helium and the metals (hydrogen takes the
/// remainder): the face fluxes 4πr²ρ X w with w = w₀ + (∂w/∂Y') Y' +
/// (∂w/∂Z') Z' (primes: radial gradients, hydrogen compensating). The pressure
/// and temperature part w₀ is advection, upwinded and implicit, which keeps
/// Y and Z ≥ 0 where they drain away; the self-gradient part is implicit
/// diffusion with the face value of Y or Z frozen; the cross-gradient part is
/// explicit.
fn settle(p: &Profile, faces: &Faces, s: &[f64], dt: f64, barrier: Option<usize>) -> (Vec<f64>, Vec<f64>) {
    let n = p.len();
    let mut adv = [vec![0.0; n - 1], vec![0.0; n - 1]];
    let mut dif = [s.to_vec(), s.to_vec()];
    let mut src = [vec![0.0; n], vec![0.0; n]];
    let v = [&p.y, &p.z];
    for k in 0..n - 1 {
        // This three-ion settling closure uses H as the compensating
        // species and transports Z₀, while newly made C/O is immobile.
        // Across an H-free He/C jump it would interpret dY as -dX even
        // when X is zero on both sides. Retain ordinary diffusion there.
        if barrier == Some(k) || p.x[k].min(p.x[k + 1]) < X_EXHAUSTED {
            continue;
        }
        let dr = p.r[k + 1] - p.r[k];
        let rho = (p.rho[k] * p.rho[k + 1]).sqrt();
        let t = (p.t[k] * p.t[k + 1]).sqrt();
        let (xf, yf, zf) = (0.5 * (p.x[k] + p.x[k + 1]), 0.5 * (p.y[k] + p.y[k + 1]), 0.5 * (p.z[k] + p.z[k + 1]));
        let (xcf, xof) = {
            let (a, b) = (p.c_o_at(k), p.c_o_at(k + 1));
            (0.5 * (a.0 + b.0), 0.5 * (a.1 + b.1))
        };
        let b = Burgers::new(rho, t, [xf, yf, zf + xcf + xof]);
        let w = b.velocities((p.p[k + 1] / p.p[k]).ln() / dr, (p.t[k + 1] / p.t[k]).ln() / dr);
        // Responses to dY/dr and dZ/dr with hydrogen compensating, from those
        // with helium compensating: (−1, 1, 0) = −e_X, (−1, 0, 1) = e_Z − e_X.
        let per_dy = w.per_dx.map(|v| -v);
        let per_dz: [f64; 3] = std::array::from_fn(|i| w.per_dz[i] - w.per_dx[i]);
        let area = FOUR_PI * (0.5 * (p.r[k] + p.r[k + 1])).powi(2) * rho;
        let grad = [(p.y[k + 1] - p.y[k]) / dr, (p.z[k + 1] - p.z[k]) / dr];
        // Primary species 0 = helium (ion 1), 1 = metals (ion 2).
        for (i, (ion, face_v)) in [(1usize, yf), (2usize, zf)].into_iter().enumerate() {
            adv[i][k] = dt * area * w.w[ion];
            let (self_d, cross_d) = if i == 0 { (per_dy[ion], per_dz[ion]) } else { (per_dz[ion], per_dy[ion]) };
            // Self-gradient part: flux area·X·b·∂X/∂r with ∂X/∂r ≈ area ΔX/Δm;
            // b < 0 is diffusion (implicit), otherwise explicit.
            let d_self = -area * face_v * self_d * area / (p.m[k + 1] - p.m[k]) * dt;
            if d_self > 0.0 {
                dif[i][k] += d_self;
            }
            let explicit =
                dt * area * face_v * (cross_d * grad[1 - i] + if d_self > 0.0 { 0.0 } else { self_d * grad[i] });
            src[i][k] -= explicit;
            src[i][k + 1] += explicit;
        }
    }
    let solve = |i: usize| {
        let (mut sub, mut sup) = diffusion_bands(n, &dif[i]);
        for k in 0..n - 1 {
            let u = adv[i][k];
            // Outward flux u X_k (u > 0) or u X_{k+1} (u < 0): row k loses it,
            // row k+1 gains it; the diagonal follows from the column sums.
            if u > 0.0 {
                sub[k + 1] -= u;
            } else {
                sup[k] += u;
            }
        }
        let rhs: Vec<f64> = (0..n).map(|k| faces.dm[k] * v[i][k] + src[i][k]).collect();
        solve_conservative(&faces.dm, &sub, &sup, &rhs)
    };
    (solve(0), solve(1))
}

/// Angular momentum after a mixing step with the viscosity `nu` [cm² s⁻¹]:
/// implicit diffusion of Ω with weights i Δm, i = ⅔r² of the previous model.
/// Returns the specific angular momentum j = iΩ at every point.
pub fn transport_j(p: &Profile, nu: &[f64], dt_s: f64) -> Vec<f64> {
    let n = p.len();
    let faces = Faces::new(p);
    let inertia: Vec<f64> = p.r.iter().map(|r| 2.0 / 3.0 * r * r).collect();
    let w: Vec<f64> = (0..n).map(|k| inertia[k] * faces.dm[k]).collect();
    let mut s = faces.couplings(nu, dt_s);
    for (k, v) in s.iter_mut().enumerate() {
        *v *= 0.5 * (inertia[k] + inertia[k + 1]);
    }
    let (sub, sup) = diffusion_bands(n, &s);
    let rhs: Vec<f64> = (0..n).map(|k| w[k] * p.omega[k]).collect();
    let omega = solve_conservative(&w, &sub, &sup, &rhs);
    (0..n).map(|k| inertia[k] * omega[k]).collect()
}

/// Solid rotation of each run [a, b] of points (instant mixing, plan 5.2):
/// Ω_zone = Σ j Δm / Σ ⅔r² Δm, j = ⅔ Ω_zone r².
pub fn solid_runs(p: &Profile, runs: &[(usize, usize)]) -> Vec<f64> {
    let dm = point_masses(&p.m);
    let mut j = p.j.clone();
    for &(a, b) in runs {
        let jm: f64 = (a..=b).map(|k| p.j[k] * dm[k]).sum();
        let im: f64 = (a..=b).map(|k| 2.0 / 3.0 * p.r[k] * p.r[k] * dm[k]).sum();
        if im > 0.0 {
            let omega = jm / im;
            for k in a..=b {
                j[k] = 2.0 / 3.0 * omega * p.r[k] * p.r[k];
            }
        }
    }
    j
}
