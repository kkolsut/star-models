//! Evaluate all the local physics at one (m, r, P, T, L) state.

use crate::composition::Composition;
use crate::constants::{A_RAD, C, FOUR_PI, G};
use crate::physics::convection::{MltInput, MltResult, mlt};
use crate::physics::neutrino::NeutrinoLosses;
use crate::physics::{EosState, NuclearRates, Physics};

#[derive(Clone, Copy, Debug)]
pub struct LocalState {
    pub m: f64,
    pub r: f64,
    pub p: f64,
    pub t: f64,
    pub l: f64,
    pub eos: EosState,
    pub kappa: f64,
    pub nuc: NuclearRates,
    /// Thermal-neutrino losses (zero when they are off).
    pub nu: NeutrinoLosses,
    /// Effective local gravity G m f_P / r² (f_P = 1 without rotation).
    pub g: f64,
    /// Centrifugal factor f_P = 1 − 3j²/(2Gmr) of the spherical
    /// approximation (plan 5.2); 1 without rotation.
    pub f_p: f64,
    /// Pressure scale height P / (ρ g).
    pub hp: f64,
    /// Radiative gradient ∇_rad = 3 κ L P / (16 π a c G m T⁴ f_P).
    pub nabla_rad: f64,
    pub mlt: MltResult,
}

impl LocalState {
    pub fn rho(&self) -> f64 {
        self.eos.rho
    }
    /// Nuclear energy generation ε_nuc.
    pub fn eps(&self) -> f64 {
        self.nuc.total()
    }
    /// Thermal-neutrino loss ε_ν.
    pub fn eps_nu(&self) -> f64 {
        self.nu.total()
    }
    /// Actual temperature gradient d ln T / d ln P.
    pub fn nabla(&self) -> f64 {
        self.mlt.nabla
    }
}

/// Centrifugal factor of the spherical approximation, f_P = 1 − 3j²/(2Gmr)
/// for a shell of specific angular momentum `j` (`docs/physics/08`, plan 5.2).
pub fn centrifugal_factor(j: f64, m: f64, r: f64) -> f64 {
    if j == 0.0 { 1.0 } else { 1.0 - 1.5 * j * j / (G * m * r) }
}

/// Evaluate EOS, opacity, nuclear rates and convection at one point
/// (non-rotating).
#[allow(clippy::too_many_arguments)]
pub fn evaluate(
    phys: &Physics,
    alpha_mlt: f64,
    comp: &Composition,
    m: f64,
    r: f64,
    p: f64,
    t: f64,
    l: f64,
) -> LocalState {
    evaluate_rotating(phys, alpha_mlt, comp, m, r, p, t, l, 1.0)
}

/// Evaluate EOS, opacity, nuclear rates and convection at one point with the
/// centrifugal factor `f_p` (plan 5.2): ∇_rad is divided by f_P, as spherical
/// radiative diffusion requires, and the convection formulas see g f_P.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_rotating(
    phys: &Physics,
    alpha_mlt: f64,
    comp: &Composition,
    m: f64,
    r: f64,
    p: f64,
    t: f64,
    l: f64,
    f_p: f64,
) -> LocalState {
    let eos = phys.eos.eval(p, t, comp);
    let kappa = phys.opacity.kappa(eos.rho, t, comp);
    let nuc = phys.nuclear.eps_eta(eos.rho, t, eos.eta, comp);
    let nu = phys.neutrino_losses(eos.rho, t, comp);
    let g = G * m / (r * r) * f_p;
    let hp = p / (eos.rho * g);
    let nabla_rad = 3.0 * kappa * l * p / (4.0 * FOUR_PI * A_RAD * C * G * m * t.powi(4) * f_p);
    let mlt = mlt(&MltInput {
        nabla_rad,
        nabla_ad: eos.nabla_ad,
        t,
        rho: eos.rho,
        p,
        kappa,
        cp: eos.cp,
        delta: eos.delta,
        g,
        alpha: alpha_mlt,
        hopf_a: 1.0,
        thin_elements: phys.atmosphere.thin_elements(),
    });
    LocalState { m, r, p, t, l, eos, kappa, nuc, nu, g, f_p, hp, nabla_rad, mlt }
}
