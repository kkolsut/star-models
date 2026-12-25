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

/// Key of the microphysics memo: ρ, T, η and the composition.
type MicroKey = [u64; 15];
pub(crate) type MicroValue = (f64, NuclearRates, NeutrinoLosses);

const MICRO_MEMO: usize = 8;

/// The last few (κ, ε_nuc, ε_ν) for one physics bundle (plan P.1). The
/// finite-difference Jacobian perturbs ln r and L, which leave the midpoint
/// (ρ, T) unchanged, as often as ln P and ln T: half of its microphysics calls
/// are exact repeats. A hit returns the stored values, so results are
/// unchanged. Owned by a structure problem, whose physics is fixed.
#[derive(Default)]
pub struct MicroMemo(std::cell::RefCell<Vec<(MicroKey, MicroValue)>>);

/// Opacity, nuclear rates and neutrino losses at (ρ, T), memoised in `memo`.
fn microphysics(
    phys: &Physics,
    memo: Option<&MicroMemo>,
    rho: f64,
    t: f64,
    eta: f64,
    comp: &Composition,
) -> MicroValue {
    let compute = || {
        (phys.opacity.kappa(rho, t, comp), phys.nuclear.eps_eta(rho, t, eta, comp), phys.neutrino_losses(rho, t, comp))
    };
    let Some(memo) = memo else { return compute() };
    let key: MicroKey = [
        rho.to_bits(),
        t.to_bits(),
        eta.to_bits(),
        comp.x.to_bits(),
        comp.y.to_bits(),
        comp.z.to_bits(),
        comp.x_cno.to_bits(),
        comp.x_c.to_bits(),
        comp.x_o.to_bits(),
        comp.x_he3.to_bits(),
        comp.net[0].to_bits(),
        comp.net[1].to_bits(),
        comp.net[2].to_bits(),
        comp.net[3].to_bits(),
        comp.net[4].to_bits(),
    ];
    if let Some(v) = memo.0.borrow().iter().find(|(k, _)| *k == key).map(|(_, v)| *v) {
        return v;
    }
    let v = compute();
    let mut m = memo.0.borrow_mut();
    if m.len() >= MICRO_MEMO {
        m.remove(0);
    }
    m.push((key, v));
    v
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
    evaluate_memo(phys, None, 0.0, alpha_mlt, comp, m, r, p, t, l, f_p)
}

/// [`evaluate_rotating`] with the microphysics memoised in `memo`.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_memo(
    phys: &Physics,
    memo: Option<&MicroMemo>,
    mltpp_alpha: f64,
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
    let micro = microphysics(phys, memo, eos.rho, t, eos.eta, comp);
    transport(phys, eos, micro, mltpp_alpha, alpha_mlt, m, r, p, t, l, f_p)
}

/// The state from the EOS, (κ, ε_nuc, ε_ν) and the convection at (m, r, L).
#[allow(clippy::too_many_arguments)]
pub(crate) fn transport(
    phys: &Physics,
    eos: EosState,
    (kappa, nuc, nu): MicroValue,
    mltpp_alpha: f64,
    alpha_mlt: f64,
    m: f64,
    r: f64,
    p: f64,
    t: f64,
    l: f64,
    f_p: f64,
) -> LocalState {
    let g = G * m / (r * r) * f_p;
    let hp = p / (eos.rho * g);
    let nabla_rad = 3.0 * kappa * l * p / (4.0 * FOUR_PI * A_RAD * C * G * m * t.powi(4) * f_p);
    let mut mlt = mlt(&MltInput {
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
    // MLT++ (plan P.17): reduce the superadiabatic excess near the Eddington limit.
    if mltpp_alpha > 0.0 && mlt.convective {
        mlt.nabla = crate::physics::mltpp::reduce(mlt.nabla, eos.nabla_ad, mltpp_alpha);
    }
    LocalState { m, r, p, t, l, eos, kappa, nuc, nu, g, f_p, hp, nabla_rad, mlt }
}
