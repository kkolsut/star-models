//! The stellar structure equations as a Henyey boundary-value problem.
//!
//! Independent variable: mass m. Unknowns per point:
//! `y = (ln r, ln P, ln T, L / L_scale)`.
//!
//! * d ln r / dm = 1 / (4π r³ ρ)                    (mass continuity)
//! * d ln P / dm = −G m f_P / (4π r⁴ P)              (hydrostatic equilibrium)
//! * dL / dm     = ε_nuc + ε_grav − ε_ν              (energy generation)
//! * d ln T / dm = ∇ · d ln P / dm                   (energy transport)
//!
//! With rotation (plan 5.2; spherical approximation, `docs/physics/08`) every
//! point carries a specific angular momentum j and f_P = 1 − 3j²/(2Gmr); the
//! radiative gradient is divided by f_P, so the temperature equation stays the
//! diffusion law, and the convection formulas use g f_P. Without rotation
//! f_P = 1.
//!
//! Here ∇ = ∇_rad in radiative layers. In convective layers
//! (Schwarzschild: ∇_rad > ∇_ad), ∇ comes from mixing-length theory.
//!
//! During evolution, ε_grav = −T ds/dt = −c_P T (d ln T/dt − ∇_ad d ln P/dt)
//! is evaluated implicitly against the previous model on the same mass mesh.
//! For a static (ZAMS) model, ε_grav = 0. The starting model of a
//! pre-main-sequence run (plan 9.4) has no previous model; it contracts
//! homologously at a given rate 1/τ = −d ln R/dt (ln P, ln T change by 4/τ, 1/τ
//! at fixed m), so ε_grav = c_P T (4∇_ad − 1)/τ. ε_ν is the thermal-neutrino loss
//! (plan 9.6; zero unless [`Physics::neutrinos`] is on).
//!
//! Boundary conditions:
//! * inner (first point, m₀ ≪ M): r₀³ = 3 m₀ / (4π ρ₀) and L₀ = (ε₀ + ε_grav,0 − ε_ν,0) m₀
//! * outer, grey closed form (default): the last point is the photosphere,
//!   L = 4π R² σ T⁴ and P = ⅔ G M / (R² κ) + a T⁴ / 6
//! * outer, integrated atmosphere: the last point is the fitting point τ_fit,
//!   T = T_atm(τ_fit) and P = P_atm(τ_fit) for T_eff from L = 4πR²σT_eff⁴ with
//!   the photospheric radius R = r_N + Δr (see [`crate::physics::atmosphere`])

use super::local::{LocalState, centrifugal_factor, evaluate_rotating};
use crate::composition::Composition;
use crate::constants::{FOUR_PI, G, SIGMA_SB};
use crate::physics::atmosphere::{Atmosphere, AtmosphereSolution, photosphere_pressure, surface};
use crate::physics::{EosState, Physics};
use crate::solver::BvpProblem;

pub const NVAR: usize = 4;
pub const I_LNR: usize = 0;
pub const I_LNP: usize = 1;
pub const I_LNT: usize = 2;
pub const I_L: usize = 3;

/// State of the previous time step, on the same mass mesh.
#[derive(Clone, Debug)]
pub struct PrevStep {
    pub ln_p: Vec<f64>,
    pub ln_t: Vec<f64>,
    /// Time step [s].
    pub dt: f64,
}

pub struct StructureProblem<'a> {
    pub physics: &'a Physics,
    /// Total mass [g].
    pub mass: f64,
    /// Mass coordinate of every mesh point [g].
    pub m: Vec<f64>,
    /// Composition at every mesh point (uniform for ZAMS models).
    pub comp: Vec<Composition>,
    pub alpha_mlt: f64,
    /// Luminosity scale [erg/s], used to keep the L unknown of order unity.
    pub l_scale: f64,
    /// Previous time step, for ε_grav (None for a static model).
    pub prev: Option<PrevStep>,
    /// Specific angular momentum at every mesh point [cm² s⁻¹] (plan 5.2);
    /// empty for a non-rotating star.
    pub j: Vec<f64>,
    /// Homologous contraction rate 1/τ = −d ln R/dt [s⁻¹] of a model without a
    /// previous step (pre-main-sequence starting model, plan 9.4); 0 otherwise.
    pub contraction: f64,
    /// The last atmosphere integrated, keyed on (r_N, L): the outer boundary
    /// condition does not depend on P_N, T_N, so the Jacobian columns of those
    /// reuse it.
    atm_cache: std::cell::RefCell<Option<([u64; 2], AtmosphereSolution)>>,
}

impl<'a> StructureProblem<'a> {
    pub fn new(physics: &'a Physics, mass: f64, q: &[f64], comp: Composition, alpha_mlt: f64, l_scale: f64) -> Self {
        Self {
            physics,
            mass,
            m: q.iter().map(|&q| q * mass).collect(),
            comp: vec![comp; q.len()],
            alpha_mlt,
            l_scale,
            prev: None,
            j: Vec::new(),
            contraction: 0.0,
            atm_cache: std::cell::RefCell::new(None),
        }
    }

    /// Specific angular momentum at mesh point `k` (0 without rotation).
    pub fn j_at(&self, k: usize) -> f64 {
        self.j.get(k).copied().unwrap_or(0.0)
    }

    /// Whether the star rotates.
    pub fn rotating(&self) -> bool {
        self.j.iter().any(|&j| j != 0.0)
    }

    /// Evaluate the full local physics at mesh point `k` for unknowns `y`.
    pub fn local_at(&self, k: usize, y: &[f64]) -> LocalState {
        let r = y[I_LNR].exp();
        evaluate_rotating(
            self.physics,
            self.alpha_mlt,
            &self.comp[k],
            self.m[k],
            r,
            y[I_LNP].exp(),
            y[I_LNT].exp(),
            y[I_L] * self.l_scale,
            centrifugal_factor(self.j_at(k), self.m[k], r),
        )
    }

    /// Mass for the surface gravity of the outer boundary, G M f_P / R²
    /// (= M without rotation).
    fn surface_mass(&self, r: f64) -> f64 {
        let k = self.m.len() - 1;
        self.mass * centrifugal_factor(self.j_at(k), self.mass, r)
    }

    /// ε_grav = −c_P T (Δ ln T − ∇_ad Δ ln P) / Δt for a state against the
    /// previous model's (ln P, ln T) at the same mass; without a previous model
    /// the homologous-contraction term c_P T (4∇_ad − 1)/τ (0 when static).
    fn eps_grav(&self, eos: &EosState, t: f64, ln_p: f64, ln_t: f64, old: Option<(f64, f64)>) -> f64 {
        match (&self.prev, old) {
            (Some(prev), Some((old_ln_p, old_ln_t))) => {
                -eos.cp * t * ((ln_t - old_ln_t) - eos.nabla_ad * (ln_p - old_ln_p)) / prev.dt
            }
            _ if self.contraction == 0.0 => 0.0,
            _ => eos.cp * t * (4.0 * eos.nabla_ad - 1.0) * self.contraction,
        }
    }

    /// Local physics and ε_grav at the midpoint of interval k (between points
    /// with unknowns `a` and `b`), exactly as used by the difference equations.
    pub fn interval_state(&self, k: usize, a: &[f64], b: &[f64]) -> (LocalState, f64) {
        let m = 0.5 * (self.m[k] + self.m[k + 1]);
        let comp = self.comp[k].lerp(&self.comp[k + 1], 0.5);
        let mid = |i: usize| 0.5 * (a[i] + b[i]);
        let r = mid(I_LNR).exp();
        let j = 0.5 * (self.j_at(k) + self.j_at(k + 1));
        let s = evaluate_rotating(
            self.physics,
            self.alpha_mlt,
            &comp,
            m,
            r,
            mid(I_LNP).exp(),
            mid(I_LNT).exp(),
            mid(I_L) * self.l_scale,
            centrifugal_factor(j, m, r),
        );
        let old = self
            .prev
            .as_ref()
            .map(|prev| (0.5 * (prev.ln_p[k] + prev.ln_p[k + 1]), 0.5 * (prev.ln_t[k] + prev.ln_t[k + 1])));
        let eps_grav = self.eps_grav(&s.eos, s.t, mid(I_LNP), mid(I_LNT), old);
        (s, eps_grav)
    }

    /// ε_grav at mesh point `k` for unknowns `y` (for output).
    pub fn eps_grav_at(&self, k: usize, y: &[f64]) -> f64 {
        if self.prev.is_none() && self.contraction == 0.0 {
            return 0.0;
        }
        let t = y[I_LNT].exp();
        let eos = self.physics.eos.eval(y[I_LNP].exp(), t, &self.comp[k]);
        let old = self.prev.as_ref().map(|prev| (prev.ln_p[k], prev.ln_t[k]));
        self.eps_grav(&eos, t, y[I_LNP], y[I_LNT], old)
    }
}

impl StructureProblem<'_> {
    /// The atmosphere above the last point `yn` (`None` for the grey closed
    /// form, whose last point is the photosphere itself).
    pub fn atmosphere_at(&self, yn: &[f64]) -> Option<AtmosphereSolution> {
        let Atmosphere::Integrated(a) = &self.physics.atmosphere else { return None };
        let key = [yn[I_LNR].to_bits(), yn[I_L].to_bits()];
        if let Some((k, s)) = &*self.atm_cache.borrow()
            && *k == key
        {
            return Some(s.clone());
        }
        let k = self.m.len() - 1;
        let r = yn[I_LNR].exp();
        let s =
            surface(self.physics, a, self.alpha_mlt, &self.comp[k], self.surface_mass(r), r, yn[I_L] * self.l_scale);
        *self.atm_cache.borrow_mut() = Some((key, s.clone()));
        Some(s)
    }
}

impl BvpProblem for StructureProblem<'_> {
    fn nvar(&self) -> usize {
        NVAR
    }

    fn n_inner(&self) -> usize {
        2
    }

    fn npts(&self) -> usize {
        self.m.len()
    }

    fn inner_bc(&self, y0: &[f64], out: &mut [f64]) {
        let comp = &self.comp[0];
        let (p, t) = (y0[I_LNP].exp(), y0[I_LNT].exp());
        let eos = self.physics.eos.eval(p, t, comp);
        let m0 = self.m[0];
        out[0] = y0[I_LNR] - (3.0 * m0 / (FOUR_PI * eos.rho)).ln() / 3.0;
        let mut eps = self.physics.nuclear.eps_eta(eos.rho, t, eos.eta, comp).total()
            - self.physics.neutrino_losses(eos.rho, t, comp).total();
        let old = self.prev.as_ref().map(|prev| (prev.ln_p[0], prev.ln_t[0]));
        eps += self.eps_grav(&eos, t, y0[I_LNP], y0[I_LNT], old);
        out[1] = y0[I_L] - eps * m0 / self.l_scale;
    }

    fn interval(&self, k: usize, a: &[f64], b: &[f64], out: &mut [f64]) {
        let dm = self.m[k + 1] - self.m[k];
        let (s, eps_grav) = self.interval_state(k, a, b);
        let r = s.r;
        let dlnp_dm = -G * s.m * s.f_p / (FOUR_PI * r.powi(4) * s.p);
        out[0] = (b[I_LNR] - a[I_LNR]) - dm / (FOUR_PI * r.powi(3) * s.rho());
        out[1] = (b[I_LNP] - a[I_LNP]) - dm * dlnp_dm;
        out[2] = (b[I_L] - a[I_L]) - dm * (s.eps() - s.eps_nu() + eps_grav) / self.l_scale;
        out[3] = (b[I_LNT] - a[I_LNT]) - dm * s.nabla() * dlnp_dm;
    }

    fn outer_bc(&self, yn: &[f64], out: &mut [f64]) {
        let k = self.m.len() - 1;
        let comp = &self.comp[k];
        let (r, p, t) = (yn[I_LNR].exp(), yn[I_LNP].exp(), yn[I_LNT].exp());
        let l = yn[I_L] * self.l_scale;
        match &self.physics.atmosphere {
            Atmosphere::GreyClosedForm => {
                let rho = self.physics.eos.eval(p, t, comp).rho;
                let kappa = self.physics.opacity.kappa(rho, t, comp);
                out[0] = yn[I_LNP] - photosphere_pressure(self.surface_mass(r), r, t, kappa).ln();
                out[1] = l / (FOUR_PI * SIGMA_SB * r * r * t.powi(4)) - 1.0;
            }
            Atmosphere::Integrated(_) => {
                let s = self.atmosphere_at(yn).expect("integrated atmosphere");
                out[0] = yn[I_LNP] - s.p_fit.ln();
                out[1] = yn[I_LNT] - s.t_fit.ln();
            }
        }
    }

    fn max_correction(&self, var: usize) -> f64 {
        match var {
            I_LNR => 0.2,
            I_LNP => 0.5,
            I_LNT => 0.2,
            _ => 0.5,
        }
    }

    fn fd_step(&self, var: usize, value: f64) -> f64 {
        match var {
            I_L => 1e-6 * value.abs().max(1e-6),
            _ => 1e-6,
        }
    }
}
