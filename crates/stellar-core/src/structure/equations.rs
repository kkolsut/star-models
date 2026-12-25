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
//! is evaluated implicitly against the previous model on the same mass mesh;
//! optionally (plan P.5) in the energy form ε_grav = −du/dt − P d(1/ρ)/dt,
//! which includes the composition term.
//! For a static (ZAMS) model, ε_grav = 0. The starting model of a
//! pre-main-sequence run (plan 9.4) has no previous model; it contracts
//! homologously at a given rate 1/τ = −d ln R/dt (ln P, ln T change by 4/τ, 1/τ
//! at fixed m), so ε_grav = c_P T (4∇_ad − 1)/τ. ε_ν is the thermal-neutrino loss
//! (plan 9.6; zero unless [`Physics::neutrinos`] is on).
//!
//! *Staggered form* ([`PrevStep::staggered`], post-main-sequence options). The
//! scheme above evaluates every source at interval midpoints, where a pattern
//! that alternates in sign from point to point averages to zero: nothing damps
//! it. With the short steps of a helium flash (Δt far below the time heat takes
//! to cross a cell) the energy equation fixes T at the midpoints only, and L
//! and ∇ − ∇_ad alternate over the whole core, with every second point
//! "convective" (1 M☉, plan P.10). In the staggered form L_k is the luminosity
//! at the face between the points k and k+1 and the energy equation is the
//! balance of the cell around a point, L_k − L_{k−1} = Δm_k (ε_nuc − ε_ν + ε_grav)_k
//! with Δm_k from midpoint to midpoint (the point masses of the composition
//! step); the temperature equation between k and k+1 uses L_k. The last L is
//! that of the surface. The other two equations are unchanged.
//!
//! Boundary conditions:
//! * inner (first point, m₀ ≪ M): r₀³ = 3 m₀ / (4π ρ₀) and L₀ = (ε₀ + ε_grav,0 − ε_ν,0) m₀
//! * outer, grey closed form (default): the last point is the photosphere,
//!   L = 4π R² σ T⁴ and P = ⅔ G M / (R² κ) + a T⁴ / 6
//! * outer, integrated atmosphere: the last point is the fitting point τ_fit,
//!   T = T_atm(τ_fit) and P = P_atm(τ_fit) for T_eff from L = 4πR²σT_eff⁴ with
//!   the photospheric radius R = r_N + Δr (see [`crate::physics::atmosphere`])

use super::local::{LocalState, MicroMemo, centrifugal_factor, evaluate_memo, transport};
use crate::composition::Composition;
use crate::constants::{FOUR_PI, G, SIGMA_SB};
use crate::physics::atmosphere::{Atmosphere, AtmosphereSolution, photosphere_pressure, surface_from};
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
    /// Composition of the previous model (before this step's mixing and
    /// burning) on the same mesh. Non-empty selects the energy form of ε_grav
    /// (plan P.5): ε_grav = −Δu/Δt − P Δ(1/ρ)/Δt, which contains the
    /// composition term that the c_P form drops (D17). Empty: the c_P form.
    pub comp_old: Vec<Composition>,
    /// MLT++ boost fraction of this step (plan P.17; 0 = plain MLT).
    pub mltpp_alpha: f64,
    /// Ranges of m/M that were mixed in this step, for the energy form (plan
    /// P.5): the composition part of Δh is spread over each (see
    /// [`StructureProblem`]'s `mixing_heat`).
    pub mixed: Vec<(f64, f64)>,
    /// Largest |L(m)| of the previous model [erg s⁻¹], the measure of
    /// corrections of L in the noise-floor test of the solver (0 = the
    /// luminosity scale).
    pub l_peak: f64,
    /// Luminosity at cell faces, energy balance per cell (module docs).
    pub staggered: bool,
    /// Derivatives of the atmosphere, kept from step to step by the run (plan
    /// P.1).
    pub atm_slopes: SharedSlopes,
}

/// Derivatives of ln P and ln T at the fitting point of an integrated
/// atmosphere with respect to ln r_N and ln L, and where they were taken. They
/// vary slowly, and the Newton iteration needs them only for its direction:
/// the boundary condition itself always comes from a full integration.
#[derive(Clone, Copy, Debug)]
pub struct AtmosphereSlopes {
    ln_r: f64,
    ln_l: f64,
    /// [∂ln P/∂ln r, ∂ln P/∂ln L, ∂ln T/∂ln r, ∂ln T/∂ln L].
    d: [f64; 4],
}

/// Slopes shared by the steps of a run.
pub type SharedSlopes = std::sync::Arc<std::sync::Mutex<Option<AtmosphereSlopes>>>;

/// Weight of corrections of L in the noise-floor test. In the convective core
/// of a red-clump star ∇ − ∇_ad ≈ 10⁻¹⁰: the last digit of ln T there stands for
/// 10⁻⁴ of L, and the correction of L stays at that size while r, P and T have
/// converged to 10⁻¹¹. The energy equation itself holds to the residual limit of
/// the same test, which is what fixes L.
const L_NOISE: f64 = 1e-3;

/// Largest change of ln r_N or ln L over which [`AtmosphereSlopes`] are kept.
const SLOPE_RANGE: f64 = 0.01;

impl PrevStep {
    /// Previous step for the c_P form of ε_grav.
    pub fn new(ln_p: Vec<f64>, ln_t: Vec<f64>, dt: f64) -> Self {
        Self {
            ln_p,
            ln_t,
            dt,
            comp_old: Vec::new(),
            mltpp_alpha: 0.0,
            mixed: Vec::new(),
            l_peak: 0.0,
            staggered: false,
            atm_slopes: SharedSlopes::default(),
        }
    }

    /// Whether ε_grav takes the energy form (plan P.5).
    pub fn energy_form(&self) -> bool {
        !self.comp_old.is_empty()
    }
}

/// Specific internal energy u and specific volume 1/ρ of the previous model
/// at every point and interval midpoint, at its own composition (energy form
/// of ε_grav, plan P.5).
#[derive(Clone, Debug, Default)]
struct OldEnergy {
    u_pt: Vec<f64>,
    v_pt: Vec<f64>,
    u_mid: Vec<f64>,
    v_mid: Vec<f64>,
    /// Heat carried by mixing [erg g⁻¹] (see [`StructureProblem::mixing_heat`]).
    heat_pt: Vec<f64>,
    heat_mid: Vec<f64>,
}

/// The previous model's reference values for ε_grav at one point.
#[derive(Clone, Copy, Debug)]
enum Old {
    /// (ln P, ln T): c_P form.
    Pt(f64, f64),
    /// (u, 1/ρ), and the heat brought by mixing: energy form.
    Energy(f64, f64, f64),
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
    /// u and 1/ρ of the previous model, computed at first use (energy form).
    old_energy: std::cell::OnceCell<OldEnergy>,
    /// Memo of the opacity, rates and neutrino losses (plan P.1).
    micro: MicroMemo,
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
            old_energy: std::cell::OnceCell::new(),
            micro: MicroMemo::default(),
        }
    }

    /// MLT++ boost fraction of the step (0 without a previous step).
    fn mltpp_alpha(&self) -> f64 {
        self.prev.as_ref().map_or(0.0, |p| p.mltpp_alpha)
    }

    /// Largest luminosity in the star, at least the scale.
    fn l_peak(&self) -> f64 {
        self.prev.as_ref().map_or(self.l_scale, |p| p.l_peak.max(self.l_scale))
    }

    /// Whether the staggered form of the energy equation is used.
    pub fn staggered(&self) -> bool {
        self.prev.as_ref().is_some_and(|p| p.staggered)
    }

    /// Mass of the cell around point `k` [g], from midpoint to midpoint.
    pub fn cell_mass(&self, k: usize) -> f64 {
        let (m, n) = (&self.m, self.m.len());
        let lo = if k == 0 { 0.0 } else { 0.5 * (m[k - 1] + m[k]) };
        let hi = if k + 1 == n { m[k] } else { 0.5 * (m[k] + m[k + 1]) };
        hi - lo
    }

    /// (ε_nuc, ε_ν, ε_grav) at mesh point `k` for unknowns `y`.
    pub fn sources_at(&self, k: usize, y: &[f64]) -> (f64, f64, f64) {
        let (p, t, comp) = (y[I_LNP].exp(), y[I_LNT].exp(), &self.comp[k]);
        let eos = self.physics.eos.eval(p, t, comp);
        (
            self.physics.nuclear.eps_eta(eos.rho, t, eos.eta, comp).total(),
            self.physics.neutrino_losses(eos.rho, t, comp).total(),
            self.eps_grav(&eos, t, y[I_LNP], y[I_LNT], self.old_at(k, false)),
        )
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
        evaluate_memo(
            self.physics,
            Some(&self.micro),
            self.mltpp_alpha(),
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

    /// u and 1/ρ of the previous model at its points and midpoints (the same
    /// midpoint definition as the difference equations: mean of ln P, ln T and
    /// of the composition).
    fn old_energy(&self) -> &OldEnergy {
        self.old_energy.get_or_init(|| {
            let Some(prev) = self.prev.as_ref().filter(|p| p.energy_form()) else { return OldEnergy::default() };
            let eos = &self.physics.eos;
            let at = |ln_p: f64, ln_t: f64, c: &Composition| {
                let s = eos.eval(ln_p.exp(), ln_t.exp(), c);
                (s.u, 1.0 / s.rho)
            };
            let n = prev.ln_p.len();
            let (u_pt, v_pt) = (0..n).map(|k| at(prev.ln_p[k], prev.ln_t[k], &prev.comp_old[k])).unzip();
            let (u_mid, v_mid) = (0..n.saturating_sub(1))
                .map(|k| {
                    at(
                        0.5 * (prev.ln_p[k] + prev.ln_p[k + 1]),
                        0.5 * (prev.ln_t[k] + prev.ln_t[k + 1]),
                        &prev.comp_old[k].lerp(&prev.comp_old[k + 1], 0.5),
                    )
                })
                .unzip();
            let (heat_pt, heat_mid) = self.mixing_heat(prev);
            OldEnergy { u_pt, v_pt, u_mid, v_mid, heat_pt, heat_mid }
        })
    }

    /// Heat that mixing brings to each gram during the step [erg g⁻¹], at the
    /// points and at the interval midpoints (energy form of ε_grav, plan P.5).
    ///
    /// Mixing helium into a carbon–oxygen core changes the enthalpy of every
    /// layer at fixed P, T: the layers that receive helium gain, those that lose
    /// it lose. Convection, which does the mixing, exchanges this energy within
    /// the zone. Booked layer by layer it would be a source −Δh_comp/Δt with
    /// opposite signs across the edge of the core, without limit for small Δt,
    /// that radiation would have to carry: no model exists then, and shorter
    /// steps make it worse (the 3, 5 and 15 M☉ runs stopped there). So each
    /// mixed zone shares its mean, Δh_k → ⟨Δh⟩: the heat Δh_comp,k − ⟨Δh_comp⟩ is
    /// added, which sums to zero over the zone.
    fn mixing_heat(&self, prev: &PrevStep) -> (Vec<f64>, Vec<f64>) {
        let n = prev.ln_p.len();
        let (mut pt, mut mid) = (vec![0.0; n], vec![0.0; n.saturating_sub(1)]);
        let eos = &self.physics.eos;
        let dh = |ln_p: f64, ln_t: f64, new: &Composition, old: &Composition| {
            let (p, t) = (ln_p.exp(), ln_t.exp());
            eos.eval(p, t, new).h() - eos.eval(p, t, old).h()
        };
        for &(lo, hi) in &prev.mixed {
            let (lo, hi) = (lo * self.mass, hi * self.mass);
            // Intervals that touch the zone.
            let inside: Vec<usize> = (0..n - 1).filter(|&k| self.m[k + 1] > lo && self.m[k] < hi).collect();
            let (mut sum, mut weight) = (0.0, 0.0);
            for &k in &inside {
                let new = self.comp[k].lerp(&self.comp[k + 1], 0.5);
                let old = prev.comp_old[k].lerp(&prev.comp_old[k + 1], 0.5);
                mid[k] =
                    dh(0.5 * (prev.ln_p[k] + prev.ln_p[k + 1]), 0.5 * (prev.ln_t[k] + prev.ln_t[k + 1]), &new, &old);
                let dm = self.m[k + 1] - self.m[k];
                sum += mid[k] * dm;
                weight += dm;
            }
            if !(weight > 0.0) {
                continue;
            }
            let mean = sum / weight;
            for &k in &inside {
                mid[k] -= mean;
            }
            // At the points, with the cell masses of the staggered form.
            let points: Vec<usize> = (0..n).filter(|&k| self.m[k] >= lo && self.m[k] <= hi).collect();
            for &k in &points {
                pt[k] = dh(prev.ln_p[k], prev.ln_t[k], &self.comp[k], &prev.comp_old[k]);
            }
            let mass: f64 = points.iter().map(|&k| self.cell_mass(k)).sum();
            let mean = points.iter().map(|&k| pt[k] * self.cell_mass(k)).sum::<f64>() / mass.max(f64::MIN_POSITIVE);
            for &k in &points {
                pt[k] -= mean;
            }
        }
        (pt, mid)
    }

    /// ε_grav for a state against the previous model at the same mass.
    ///
    /// * c_P form (default): −c_P T (Δ ln T − ∇_ad Δ ln P) / Δt, against the
    ///   previous (ln P, ln T);
    /// * energy form (plan P.5, [`PrevStep::energy_form`]):
    ///   −(u − u_old)/Δt − P (1/ρ − 1/ρ_old)/Δt, u and ρ at the new
    ///   composition, `old` = (u_old, 1/ρ_old) at the old one;
    /// * without a previous model: the homologous-contraction term
    ///   c_P T (4∇_ad − 1)/τ (0 when static).
    fn eps_grav(&self, eos: &EosState, t: f64, ln_p: f64, ln_t: f64, old: Option<Old>) -> f64 {
        match (&self.prev, old) {
            (Some(prev), Some(Old::Energy(u_old, v_old, heat))) => {
                let p = eos.p_gas + eos.p_rad;
                -((eos.u - u_old) + p * (1.0 / eos.rho - v_old) - heat) / prev.dt
            }
            (Some(prev), Some(Old::Pt(old_ln_p, old_ln_t))) => {
                -eos.cp * t * ((ln_t - old_ln_t) - eos.nabla_ad * (ln_p - old_ln_p)) / prev.dt
            }
            _ if self.contraction == 0.0 => 0.0,
            _ => eos.cp * t * (4.0 * eos.nabla_ad - 1.0) * self.contraction,
        }
    }

    /// Reference state of the previous model at point `k` (`mid`: interval k).
    fn old_at(&self, k: usize, mid: bool) -> Option<Old> {
        let prev = self.prev.as_ref()?;
        Some(if prev.energy_form() {
            let o = self.old_energy();
            if mid {
                Old::Energy(o.u_mid[k], o.v_mid[k], o.heat_mid[k])
            } else {
                Old::Energy(o.u_pt[k], o.v_pt[k], o.heat_pt[k])
            }
        } else if mid {
            Old::Pt(0.5 * (prev.ln_p[k] + prev.ln_p[k + 1]), 0.5 * (prev.ln_t[k] + prev.ln_t[k + 1]))
        } else {
            Old::Pt(prev.ln_p[k], prev.ln_t[k])
        })
    }

    /// Local physics and ε_grav at the midpoint of interval k (between points
    /// with unknowns `a` and `b`), exactly as used by the difference equations.
    pub fn interval_state(&self, k: usize, a: &[f64], b: &[f64]) -> (LocalState, f64) {
        let m = 0.5 * (self.m[k] + self.m[k + 1]);
        let comp = self.comp[k].lerp(&self.comp[k + 1], 0.5);
        let mid = |i: usize| 0.5 * (a[i] + b[i]);
        let l = if self.staggered() { a[I_L] } else { mid(I_L) };
        let r = mid(I_LNR).exp();
        let j = 0.5 * (self.j_at(k) + self.j_at(k + 1));
        let s = evaluate_memo(
            self.physics,
            Some(&self.micro),
            self.mltpp_alpha(),
            self.alpha_mlt,
            &comp,
            m,
            r,
            mid(I_LNP).exp(),
            mid(I_LNT).exp(),
            l * self.l_scale,
            centrifugal_factor(j, m, r),
        );
        let old = self.old_at(k, true);
        let eps_grav = self.eps_grav(&s.eos, s.t, mid(I_LNP), mid(I_LNT), old);
        (s, eps_grav)
    }

    /// The rows of ln r, ln P and ln T of the staggered form without the
    /// differences between the ends, −Δm G, at the midpoint state (ln r, ln P,
    /// ln T) of interval k and the face luminosity `l` (in units of the scale).
    /// `eos`, `kappa`: [`Self::mid_micro`] at that ln P, ln T.
    fn transport_terms(&self, k: usize, (eos, kappa): (EosState, f64), ln: [f64; 3], l: f64) -> [f64; 3] {
        let dm = self.m[k + 1] - self.m[k];
        let m = 0.5 * (self.m[k] + self.m[k + 1]);
        let (r, p, t) = (ln[0].exp(), ln[1].exp(), ln[2].exp());
        let f_p = centrifugal_factor(0.5 * (self.j_at(k) + self.j_at(k + 1)), m, r);
        // The energy equation is that of the points: no rates here.
        let micro = (kappa, Default::default(), Default::default());
        let l = l * self.l_scale;
        let s = transport(self.physics, eos, micro, self.mltpp_alpha(), self.alpha_mlt, m, r, p, t, l, f_p);
        let dlnp_dm = -G * m * f_p / (FOUR_PI * r.powi(4) * p);
        [-dm / (FOUR_PI * r.powi(3) * s.rho()), -dm * dlnp_dm, -dm * s.nabla() * dlnp_dm]
    }

    /// EOS and opacity for [`Self::transport_terms`]; they depend on P and T only.
    fn mid_micro(&self, comp: &Composition, ln: &[f64; 3]) -> (EosState, f64) {
        let t = ln[2].exp();
        let eos = self.physics.eos.eval(ln[1].exp(), t, comp);
        (eos, self.physics.opacity.kappa(eos.rho, t, comp))
    }

    /// Composition and (ln r, ln P, ln T) at the midpoint of interval k, and the
    /// luminosity of its face.
    fn mid_state(&self, k: usize, a: &[f64], b: &[f64]) -> (Composition, [f64; 3], f64) {
        let mid = |i: usize| 0.5 * (a[i] + b[i]);
        (self.comp[k].lerp(&self.comp[k + 1], 0.5), [mid(I_LNR), mid(I_LNP), mid(I_LNT)], a[I_L])
    }

    /// ε_grav at mesh point `k` for unknowns `y` (for output).
    pub fn eps_grav_at(&self, k: usize, y: &[f64]) -> f64 {
        if self.prev.is_none() && self.contraction == 0.0 {
            return 0.0;
        }
        let t = y[I_LNT].exp();
        let eos = self.physics.eos.eval(y[I_LNP].exp(), t, &self.comp[k]);
        self.eps_grav(&eos, t, y[I_LNP], y[I_LNT], self.old_at(k, false))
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
        // The height of the last atmosphere, scaled with R, as the first guess.
        let dr = self.atm_cache.borrow().as_ref().map_or(0.0, |(_, s)| s.dr / (s.r_phot - s.dr) * r);
        let s = surface_from(
            self.physics,
            a,
            self.alpha_mlt,
            &self.comp[k],
            self.surface_mass(r),
            r,
            yn[I_L] * self.l_scale,
            dr,
        );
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
        eps += self.eps_grav(&eos, t, y0[I_LNP], y0[I_LNT], self.old_at(0, false));
        let mass = if self.staggered() { self.cell_mass(0) } else { m0 };
        out[1] = y0[I_L] - eps * mass / self.l_scale;
    }

    fn interval(&self, k: usize, a: &[f64], b: &[f64], out: &mut [f64]) {
        if self.staggered() {
            let (comp, ln, l) = self.mid_state(k, a, b);
            let g = self.transport_terms(k, self.mid_micro(&comp, &ln), ln, l);
            let (nuc, nu, grav) = self.sources_at(k + 1, b);
            out[0] = (b[I_LNR] - a[I_LNR]) + g[0];
            out[1] = (b[I_LNP] - a[I_LNP]) + g[1];
            out[2] = (b[I_L] - a[I_L]) - self.cell_mass(k + 1) * (nuc - nu + grav) / self.l_scale;
            out[3] = (b[I_LNT] - a[I_LNT]) + g[2];
            return;
        }
        let dm = self.m[k + 1] - self.m[k];
        let (s, eps_grav) = self.interval_state(k, a, b);
        let r = s.r;
        let dlnp_dm = -G * s.m * s.f_p / (FOUR_PI * r.powi(4) * s.p);
        out[0] = (b[I_LNR] - a[I_LNR]) - dm / (FOUR_PI * r.powi(3) * s.rho());
        out[1] = (b[I_LNP] - a[I_LNP]) - dm * dlnp_dm;
        out[2] = (b[I_L] - a[I_L]) - dm * (s.eps() - s.eps_nu() + eps_grav) / self.l_scale;
        out[3] = (b[I_LNT] - a[I_LNT]) - dm * s.nabla() * dlnp_dm;
    }

    fn noise_weight(&self, var: usize) -> f64 {
        if var == I_L { L_NOISE * self.l_scale / self.l_peak() } else { 1.0 }
    }

    fn midpoint_rows(&self) -> Option<&[usize]> {
        // Not the staggered energy equation.
        (!self.staggered()).then_some(&[I_LNR, I_LNP, I_L, I_LNT])
    }

    /// Staggered form: three rows depend on the midpoint state and L_k, the
    /// fourth on point k+1, so 9 distinct states serve where perturbing each
    /// end of the interval evaluates 32.
    fn interval_jacobian(&self, k: usize, a: &[f64], b: &[f64], da: &mut [f64], db: &mut [f64]) -> bool {
        if !self.staggered() {
            return false;
        }
        const ROWS: [usize; 3] = [0, 1, 3];
        da.fill(0.0);
        db.fill(0.0);
        for (row, var) in [(0, I_LNR), (1, I_LNP), (2, I_L), (3, I_LNT)] {
            da[NVAR * row + var] = -1.0;
            db[NVAR * row + var] = 1.0;
        }
        let (comp, ln, l) = self.mid_state(k, a, b);
        let base = self.mid_micro(&comp, &ln);
        let h = self.fd_step(I_L, l);
        let (up, down) = (self.transport_terms(k, base, ln, l + h), self.transport_terms(k, base, ln, l - h));
        for (q, row) in ROWS.into_iter().enumerate() {
            da[NVAR * row + I_L] += (up[q] - down[q]) / (2.0 * h);
        }
        for (i, var) in [(0, I_LNR), (1, I_LNP), (2, I_LNT)] {
            let h = self.fd_step(var, ln[i]);
            let at = |h: f64| {
                let mut x = ln;
                x[i] += h;
                self.transport_terms(k, if var == I_LNR { base } else { self.mid_micro(&comp, &x) }, x, l)
            };
            let (up, down) = (at(h), at(-h));
            for (q, row) in ROWS.into_iter().enumerate() {
                // Each end moves the midpoint by half.
                let half = 0.5 * (up[q] - down[q]) / (2.0 * h);
                da[NVAR * row + var] += half;
                db[NVAR * row + var] += half;
            }
        }
        let cell = self.cell_mass(k + 1) / self.l_scale;
        for var in [I_LNP, I_LNT] {
            let h = self.fd_step(var, b[var]);
            let at = |h: f64| {
                let mut y = [b[0], b[1], b[2], b[3]];
                y[var] += h;
                let (nuc, nu, grav) = self.sources_at(k + 1, &y);
                nuc - nu + grav
            };
            db[NVAR * 2 + var] -= cell * (at(h) - at(-h)) / (2.0 * h);
        }
        true
    }

    /// Integrated atmosphere: P and T at the fitting point depend on r_N and L
    /// only, through four integrations; their derivatives are kept while r_N
    /// and L stay close.
    fn outer_jacobian(&self, yn: &[f64], d: &mut [f64]) -> bool {
        let (Some(prev), Atmosphere::Integrated(_)) = (&self.prev, &self.physics.atmosphere) else { return false };
        let (ln_r, l) = (yn[I_LNR], yn[I_L]);
        if !(l > 0.0) {
            return false;
        }
        let ln_l = (l * self.l_scale).ln();
        let Ok(mut shared) = prev.atm_slopes.lock() else { return false };
        let kept = shared.filter(|s| (s.ln_r - ln_r).abs() < SLOPE_RANGE && (s.ln_l - ln_l).abs() < SLOPE_RANGE);
        let slopes = kept.unwrap_or_else(|| {
            let mut d = [0.0; 4];
            let h = 1e-6;
            for (i, var) in [(0, I_LNR), (1, I_L)] {
                let at = |h: f64| {
                    let mut y = [yn[0], yn[1], yn[2], yn[3]];
                    y[var] = if var == I_L { l * h.exp() } else { y[var] + h };
                    let s = self.atmosphere_at(&y).expect("integrated atmosphere");
                    [s.p_fit.ln(), s.t_fit.ln()]
                };
                let (up, down) = (at(h), at(-h));
                d[i] = (up[0] - down[0]) / (2.0 * h);
                d[2 + i] = (up[1] - down[1]) / (2.0 * h);
            }
            AtmosphereSlopes { ln_r, ln_l, d }
        });
        if slopes.d.iter().any(|v| !v.is_finite()) {
            return false;
        }
        *shared = Some(slopes);
        d.fill(0.0);
        for (row, var) in [(0, I_LNP), (1, I_LNT)] {
            d[NVAR * row + var] = 1.0;
            d[NVAR * row + I_LNR] = -slopes.d[2 * row];
            d[NVAR * row + I_L] = -slopes.d[2 * row + 1] / l;
        }
        true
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
            // Half the largest luminosity in the star (in a flash L in the core is
            // far above the scale).
            _ => 0.5 * self.l_peak() / self.l_scale,
        }
    }

    fn fd_step(&self, var: usize, value: f64) -> f64 {
        match var {
            I_L => 1e-6 * value.abs().max(1e-6),
            _ => 1e-6,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solver::{HenyeyNewton, NewtonOptions};
    use crate::{NoControl, StarParams, solve_model};

    /// The structure problem without the midpoint shortcut.
    struct Plain<'a, 'b>(&'a StructureProblem<'b>);

    impl BvpProblem for Plain<'_, '_> {
        fn nvar(&self) -> usize {
            self.0.nvar()
        }
        fn n_inner(&self) -> usize {
            self.0.n_inner()
        }
        fn npts(&self) -> usize {
            self.0.npts()
        }
        fn inner_bc(&self, y: &[f64], out: &mut [f64]) {
            self.0.inner_bc(y, out)
        }
        fn outer_bc(&self, y: &[f64], out: &mut [f64]) {
            self.0.outer_bc(y, out)
        }
        fn interval(&self, k: usize, a: &[f64], b: &[f64], out: &mut [f64]) {
            self.0.interval(k, a, b, out)
        }
        fn max_correction(&self, var: usize) -> f64 {
            self.0.max_correction(var)
        }
        fn fd_step(&self, var: usize, value: f64) -> f64 {
            self.0.fd_step(var, value)
        }
    }

    /// Plan P.1: the Jacobian from the midpoint derivatives gives the same
    /// Newton path as the one that perturbs each end of an interval.
    #[test]
    fn midpoint_jacobian_is_the_jacobian() {
        let physics = Physics::analytic();
        let params = StarParams { n_points: 200, ..StarParams::sun() };
        let m = solve_model(&params, &physics, None, &mut NoControl).unwrap();
        let comp = params.composition().unwrap();
        let problem = StructureProblem::new(&physics, m.mass_g(), &m.profile.q, comp, params.alpha_mlt, m.l_scale);
        let mut y = m.solution.clone();
        for (i, v) in y.iter_mut().enumerate() {
            *v += 1e-2 * (0.05 * i as f64).sin();
        }
        let run = |p: &dyn BvpProblem| {
            let mut nr = HenyeyNewton::new(p, y.clone(), NewtonOptions::new(30, 1e-10));
            nr.step();
            let first = nr.solution().to_vec();
            nr.run().unwrap();
            (first, nr.iterations(), nr.into_solution())
        };
        let ((a1, na, a), (b1, nb, b)) = (run(&problem), run(&Plain(&problem)));
        assert_eq!(na, nb);
        for (u, v) in a1.iter().zip(&b1) {
            assert!((u - v).abs() < 1e-5, "{u} vs {v}");
        }
        for (u, v) in a.iter().zip(&b) {
            assert!((u - v).abs() < 1e-9, "{u} vs {v}");
        }
    }

    /// Plan P.1: in the staggered form the blocks built from the distinct
    /// states, and the kept derivatives of the atmosphere, equal the ones from
    /// perturbing every unknown.
    #[test]
    fn staggered_jacobian_is_the_jacobian() {
        let mut physics = Physics::analytic();
        physics.atmosphere =
            Atmosphere::Integrated(crate::physics::atmosphere::IntegratedAtmosphere::new(Default::default(), true));
        let params = StarParams { n_points: 200, ..StarParams::sun() };
        let m = solve_model(&params, &physics, None, &mut NoControl).unwrap();
        let comp = params.composition().unwrap();
        let mut problem = StructureProblem::new(&physics, m.mass_g(), &m.profile.q, comp, params.alpha_mlt, m.l_scale);
        let column = |i: usize| m.solution.iter().skip(i).step_by(NVAR).map(|v| v - 1e-3).collect::<Vec<f64>>();
        let mut prev = PrevStep::new(column(I_LNP), column(I_LNT), 1e14);
        prev.comp_old = problem.comp.clone();
        prev.staggered = true;
        problem.prev = Some(prev);
        let mut y = m.solution.clone();
        for (i, v) in y.iter_mut().enumerate() {
            *v += 1e-3 * (0.05 * i as f64).sin();
        }
        let step = |p: &dyn BvpProblem| {
            let mut nr = HenyeyNewton::new(p, y.clone(), NewtonOptions::new(30, 1e-10));
            nr.step();
            nr.solution().to_vec()
        };
        let (a, b) = (step(&problem), step(&Plain(&problem)));
        let moved = a.iter().zip(&y).fold(0.0_f64, |m, (u, v)| m.max((u - v).abs()));
        assert!(moved > 1e-4, "no step taken");
        for (u, v) in a.iter().zip(&b) {
            assert!((u - v).abs() < 1e-5 * moved.max(1.0), "{u} vs {v}");
        }
    }
}
