//! Input parameters and the converged stellar model (profiles + global properties).

use serde::{Deserialize, Serialize};

use super::equations::{I_L, I_LNP, I_LNR, I_LNT, NVAR, StructureProblem};
use crate::composition::{Composition, CompositionError};
use crate::constants::{C, FOUR_PI, G, L_SUN, M_SUN, R_SUN, TEFF_SUN};
use crate::physics::atmosphere::effective_temperature;
use crate::physics::eos::classical_eta;
use crate::seismic::{self, GCavity};
use crate::solver::ResidualSummary;

/// User-facing model parameters.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StarParams {
    /// Total mass [M☉]. For an evolution run with a wind this is the initial
    /// mass; the current mass is [`Globals::mass`].
    pub mass: f64,
    /// Hydrogen mass fraction X.
    pub x: f64,
    /// Metallicity Z (Y = 1 − X − Z).
    pub z: f64,
    /// Mixing-length parameter α_MLT.
    pub alpha_mlt: f64,
    /// Fraction of Z in C, N and O (feeds the CNO cycle).
    pub f_cno: f64,
    /// Number of mesh points.
    pub n_points: usize,
    /// Step overshoot of a convective core, in units of min(H_P, r_cc) at the
    /// Schwarzschild boundary r_cc. Mixing only: the temperature gradient in the
    /// overshoot region stays radiative. Used by evolution runs only; 0 = off.
    #[serde(default)]
    pub alpha_ov: f64,
    /// Initial rotation on the ZAMS, ω = Ω/Ω_crit with Ω_crit² = 8GM/(27R³)
    /// (plan 5.2): solid rotation, spherical approximation. 0 = no rotation.
    #[serde(default)]
    pub omega: f64,
    /// Composition mixing by diffusion and what it enables (plans 8.1–8.5).
    /// Used by evolution runs only; the default is instant mixing.
    #[serde(default)]
    pub mixing: MixingParams,
}

/// Mixing by diffusion (plan 8.1) and its options. Every option is off by
/// default; any of them switches the evolution from instant mixing of
/// convective zones to the diffusion step of [`super::mixing`].
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct MixingParams {
    /// Mix by diffusion with D_conv = ⅓ v_conv ℓ instead of instantly (8.1).
    pub diffusion: bool,
    /// Exponential overshoot f (Herwig 2000) at every convective boundary;
    /// 0 = off (8.2).
    pub f_ov: f64,
    /// Distance f₀ H_P of the reference point r₀ inside the convective zone (8.2).
    pub f0_ov: f64,
    /// Cut-off of the overshoot diffusion coefficient [cm² s⁻¹] (8.2).
    pub d_ov_min: f64,
    /// Ledoux criterion with semiconvective mixing (8.3).
    pub ledoux: bool,
    /// Semiconvection efficiency α_sc of Langer et al. (1983) (8.3).
    pub alpha_sc: f64,
    /// Rotational mixing (8.4): Eddington–Sweet circulation, secular and
    /// dynamical shear (Heger, Langer & Woosley 2000). Needs ω > 0.
    pub rotational: bool,
    /// f_c = D/ν, efficiency of rotational mixing of composition (8.4); default
    /// 0.01 (with f_μ = 0, the second set of Heger et al. 2000).
    pub f_c: f64,
    /// f_μ, sensitivity of rotational mixing to μ-gradients (8.4).
    pub f_mu: f64,
    /// Gravitational settling of helium and metals (Thoul et al. 1994) (8.5).
    pub settling: bool,
    /// Thermohaline mixing efficiency α_th (plan P.14, Kippenhahn et al.
    /// 1980); 0 = off. Acts where μ increases outwards in radiative layers,
    /// as after the red-giant bump with the ³He network (plan P.6).
    pub alpha_th: f64,
    /// Exponential overshoot f below the convective envelope only, at least
    /// `f_ov` (plan P.16); 0 = as `f_ov`. Third dredge-up on the AGB depends on
    /// it: a choice (0.016 of Herwig 2000, 0.0174 in MIST).
    #[serde(default)]
    pub f_ov_env: f64,
    /// Exponential overshoot f at the base of the convective zone of a thermal
    /// pulse only, at least `f_ov` (plan P.16); 0 = as `f_ov`. Makes the pulses
    /// stronger and the dredge-up after them deeper: a choice (0.008 in the
    /// NuGrid models, Ritter et al. 2018).
    #[serde(default)]
    pub f_ov_pulse: f64,
}

impl Default for MixingParams {
    fn default() -> Self {
        Self {
            diffusion: false,
            f_ov: 0.0,
            f0_ov: 0.005,
            d_ov_min: 1e-2,
            ledoux: false,
            alpha_sc: 0.04,
            rotational: false,
            f_c: 0.01,
            f_mu: 0.0,
            settling: false,
            alpha_th: 0.0,
            f_ov_env: 0.0,
            f_ov_pulse: 0.0,
        }
    }
}

impl MixingParams {
    pub const F_OV_RANGE: (f64, f64) = (0.0, 0.1);
    /// Below the envelope larger values are in use (0.126 during dredge-up in
    /// the NuGrid models).
    pub const F_OV_ENV_RANGE: (f64, f64) = (0.0, 0.15);
    pub const F0_OV_RANGE: (f64, f64) = (0.0, 0.05);
    pub const ALPHA_SC_RANGE: (f64, f64) = (0.0, 1.0);
    pub const F_C_RANGE: (f64, f64) = (0.0, 1.0);
    pub const F_MU_RANGE: (f64, f64) = (0.0, 1.0);
    pub const ALPHA_TH_RANGE: (f64, f64) = (0.0, 2000.0);

    /// Whether the evolution uses the diffusion step (any option on).
    pub fn diffusive(&self) -> bool {
        self.diffusion
            || self.f_ov > 0.0
            || self.ledoux
            || self.rotational
            || self.settling
            || self.alpha_th > 0.0
            || self.f_ov_env > 0.0
            || self.f_ov_pulse > 0.0
    }

    pub fn validate(&self) -> Result<(), String> {
        let check = |name: &str, v: f64, (lo, hi): (f64, f64)| {
            if (lo..=hi).contains(&v) { Ok(()) } else { Err(format!("{name} must be in [{lo}, {hi}]")) }
        };
        check("f_ov", self.f_ov, Self::F_OV_RANGE)?;
        check("f_ov,env", self.f_ov_env, Self::F_OV_ENV_RANGE)?;
        check("f_ov,pulse", self.f_ov_pulse, Self::F_OV_RANGE)?;
        check("f₀", self.f0_ov, Self::F0_OV_RANGE)?;
        check("α_sc", self.alpha_sc, Self::ALPHA_SC_RANGE)?;
        check("f_c", self.f_c, Self::F_C_RANGE)?;
        check("f_μ", self.f_mu, Self::F_MU_RANGE)?;
        check("α_th", self.alpha_th, Self::ALPHA_TH_RANGE)?;
        if !(self.d_ov_min >= 0.0 && self.d_ov_min.is_finite()) {
            return Err("the overshoot cut-off D_min must be ≥ 0".into());
        }
        Ok(())
    }

    fn interpolate(&self, other: &Self, t: f64) -> Self {
        let l = |a: f64, b: f64| a + (b - a) * t;
        Self {
            f_ov: l(self.f_ov, other.f_ov),
            f0_ov: l(self.f0_ov, other.f0_ov),
            d_ov_min: l(self.d_ov_min, other.d_ov_min),
            alpha_sc: l(self.alpha_sc, other.alpha_sc),
            f_c: l(self.f_c, other.f_c),
            f_mu: l(self.f_mu, other.f_mu),
            alpha_th: l(self.alpha_th, other.alpha_th),
            f_ov_env: l(self.f_ov_env, other.f_ov_env),
            f_ov_pulse: l(self.f_ov_pulse, other.f_ov_pulse),
            ..*other
        }
    }
}

impl Default for StarParams {
    fn default() -> Self {
        Self::sun()
    }
}

impl StarParams {
    pub const MASS_RANGE: (f64, f64) = (0.1, 100.0);
    pub const POINTS_RANGE: (usize, usize) = (100, 5000);
    pub const ALPHA_OV_RANGE: (f64, f64) = (0.0, 0.5);
    /// Range of the initial Ω/Ω_crit. The spherical approximation is not
    /// meant for rotation near break-up.
    pub const OMEGA_RANGE: (f64, f64) = (0.0, 0.8);

    /// The Sun with the classic composition X = 0.70, Y = 0.28, Z = 0.02.
    pub fn sun() -> Self {
        Self {
            mass: 1.0,
            x: 0.70,
            z: 0.02,
            alpha_mlt: 1.8,
            f_cno: 0.7,
            n_points: 800,
            alpha_ov: 0.0,
            omega: 0.0,
            mixing: MixingParams::default(),
        }
    }

    /// The solar calibration of the full physics set
    /// (`PhysicsOptions::all_upgrades()`, plan 8.6) with gravitational settling
    /// of helium and metals (Thoul et al. 1994): Y₀ = 0.2929,
    /// (Z/X)₀ = 0.02862, α_MLT = 2.225, CNO fraction of the GN93 mixture. At
    /// 4.57 Gyr L☉, R☉ and the surface (Z/X)☉ = 0.0245 of Grevesse & Noels
    /// (1993). Calibrated at 400 points with time-step targets 0.05.
    pub fn sun_calibrated() -> Self {
        Self {
            x: 0.6874,
            z: 0.01967,
            alpha_mlt: 2.225,
            f_cno: crate::mixture::GN93.f_cno,
            mixing: MixingParams { settling: true, ..Default::default() },
            ..Self::sun()
        }
    }

    /// The provisional solar calibration without diffusion (plan 7.8):
    /// Y₀ = 0.2834, (Z/X) = 0.0245, α_MLT = 2.020; L☉ and R☉ at 4.57 Gyr.
    pub fn sun_calibrated_no_diffusion() -> Self {
        Self { x: 0.6994, z: 0.01714, alpha_mlt: 2.020, f_cno: crate::mixture::GN93.f_cno, ..Self::sun() }
    }

    /// The Sun with AGSS09 protosolar composition (Asplund et al. 2009).
    pub fn sun_agss09() -> Self {
        Self { x: 0.7154, z: 0.0142, ..Self::sun() }
    }

    pub fn y(&self) -> f64 {
        1.0 - self.x - self.z
    }

    pub fn composition(&self) -> Result<Composition, CompositionError> {
        Composition::new(self.x, self.z, self.f_cno)
    }

    pub fn validate(&self) -> Result<(), String> {
        let (mlo, mhi) = Self::MASS_RANGE;
        if !(mlo..=mhi).contains(&self.mass) {
            return Err(format!("mass must be in [{mlo}, {mhi}] M☉"));
        }
        self.composition().map_err(|e| e.to_string())?;
        if !(self.alpha_mlt > 0.0 && self.alpha_mlt <= 5.0) {
            return Err("α_MLT must be in (0, 5]".into());
        }
        let (plo, phi) = Self::POINTS_RANGE;
        if !(plo..=phi).contains(&self.n_points) {
            return Err(format!("mesh points must be in [{plo}, {phi}]"));
        }
        let (olo, ohi) = Self::ALPHA_OV_RANGE;
        if !(olo..=ohi).contains(&self.alpha_ov) {
            return Err(format!("α_ov must be in [{olo}, {ohi}]"));
        }
        let (wlo, whi) = Self::OMEGA_RANGE;
        if !(wlo..=whi).contains(&self.omega) {
            return Err(format!("Ω/Ω_crit must be in [{wlo}, {whi}]"));
        }
        self.mixing.validate()
    }

    /// Path through parameter space for continuation: geometric in mass,
    /// linear in everything else.
    pub fn interpolate(&self, other: &Self, t: f64) -> Self {
        let l = |a: f64, b: f64| a + (b - a) * t;
        Self {
            mass: (self.mass.ln() + (other.mass.ln() - self.mass.ln()) * t).exp(),
            x: l(self.x, other.x),
            z: l(self.z, other.z),
            alpha_mlt: l(self.alpha_mlt, other.alpha_mlt),
            f_cno: l(self.f_cno, other.f_cno),
            n_points: other.n_points,
            alpha_ov: l(self.alpha_ov, other.alpha_ov),
            omega: l(self.omega, other.omega),
            mixing: self.mixing.interpolate(&other.mixing, t),
        }
    }

    /// Mass below which the ideal-gas EOS is a poor approximation.
    pub fn ideal_gas_warning(&self) -> Option<&'static str> {
        (self.mass < 0.4).then_some(
            "below ~0.4 M☉ electron degeneracy and non-ideal effects matter; \
             the ideal-gas EOS is inaccurate",
        )
    }
}

/// Radial profiles at every mesh point, in CGS units.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Profile {
    /// m / M.
    pub q: Vec<f64>,
    pub m: Vec<f64>,
    pub r: Vec<f64>,
    pub p: Vec<f64>,
    pub t: Vec<f64>,
    pub rho: Vec<f64>,
    pub l: Vec<f64>,
    pub kappa: Vec<f64>,
    pub eps_pp: Vec<f64>,
    pub eps_cno: Vec<f64>,
    pub eps_3a: Vec<f64>,
    /// ¹²C(α,γ)¹⁶O [erg g⁻¹ s⁻¹] (plan 9.5); empty in older saved models.
    #[serde(default)]
    pub eps_ca: Vec<f64>,
    /// ¹⁴N(α,γ)…²²Ne and ¹⁶O(α,γ)²⁰Ne of the full network [erg g⁻¹ s⁻¹] (plan P.6).
    #[serde(default)]
    pub eps_aa: Vec<f64>,
    pub eps: Vec<f64>,
    /// Thermal-neutrino loss ε_ν [erg g⁻¹ s⁻¹] (plan 9.6); empty in older saved
    /// models (read as 0).
    #[serde(default)]
    pub eps_nu: Vec<f64>,
    /// Gravitational energy release ε_grav = −T ds/dt [erg g⁻¹ s⁻¹] (0 on the ZAMS).
    pub eps_grav: Vec<f64>,
    pub nabla_rad: Vec<f64>,
    pub nabla_ad: Vec<f64>,
    pub nabla: Vec<f64>,
    pub convective: Vec<bool>,
    pub v_conv: Vec<f64>,
    pub f_conv: Vec<f64>,
    pub hp: Vec<f64>,
    pub mu: Vec<f64>,
    pub beta: Vec<f64>,
    /// First adiabatic exponent Γ₁.
    pub gamma1: Vec<f64>,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    /// Initial heavy elements Z₀ (helium-burning products are in `x_c`, `x_o`).
    pub z: Vec<f64>,
    /// Carbon and oxygen made by helium burning (plan 9.5); empty in older
    /// saved models (read as 0).
    #[serde(default)]
    pub x_c: Vec<f64>,
    #[serde(default)]
    pub x_o: Vec<f64>,
    /// ³He mass fraction tracked by the pp-chain network (plan P.6); empty or
    /// 0 where ³He is in equilibrium.
    #[serde(default)]
    pub x_he3: Vec<f64>,
    /// ¹²C, ¹⁴N, ¹⁶O, ²⁰Ne, ²²Ne tracked by the full network (plan P.6); empty or
    /// 0 without it.
    #[serde(default)]
    pub net: Vec<[f64; 5]>,
    /// pp branching factor φ (helium nuclei per pp I chain, 1 to 2); empty in
    /// models saved before it existed (read as 1).
    #[serde(default)]
    pub pp_phi: Vec<f64>,
    /// Adiabatic sound speed c_s = √(Γ₁ P / ρ) [cm s⁻¹].
    #[serde(default)]
    pub cs: Vec<f64>,
    /// Buoyancy (Brunt–Väisälä) frequency squared N² [s⁻²], from
    /// (g²ρ/P)[δ(∇_ad − ∇) + φ∇_μ]. Negative where the layer is Ledoux-unstable.
    #[serde(default)]
    pub n2: Vec<f64>,
    /// Composition term B of N² and the Ledoux criterion (= ∇_μ for the ideal EOS).
    #[serde(default)]
    pub b_comp: Vec<f64>,
    /// Electron degeneracy parameter η (classical value for EOSs without
    /// Fermi–Dirac electrons).
    #[serde(default)]
    pub eta: Vec<f64>,
    /// Coulomb coupling Γ_C = ⟨Z²⟩e²/(a_i kT) of the ions (full ionisation charges).
    #[serde(default)]
    pub gamma_c: Vec<f64>,
    /// Ionisation fractions H⁺/H, He⁺/He, He²⁺/He and the fraction of H in H₂
    /// (1, 0, 1, 0 for a fully ionised EOS).
    #[serde(default)]
    pub x_h: Vec<f64>,
    #[serde(default)]
    pub x_he1: Vec<f64>,
    #[serde(default)]
    pub x_he2: Vec<f64>,
    #[serde(default)]
    pub x_h2: Vec<f64>,
    /// Specific heat c_P [erg g⁻¹ K⁻¹] and δ = −(∂ln ρ/∂ln T)_P (for the
    /// mixing coefficients).
    #[serde(default)]
    pub cp: Vec<f64>,
    #[serde(default)]
    pub delta: Vec<f64>,
    /// Ledoux gradient ∇_L = ∇_ad + B/δ (plan 8.3).
    #[serde(default)]
    pub nabla_l: Vec<f64>,
    /// Specific angular momentum j [cm² s⁻¹] and angular velocity
    /// Ω = 3j/(2r²) [rad s⁻¹] (plan 5.2); zero without rotation.
    #[serde(default)]
    pub j: Vec<f64>,
    #[serde(default)]
    pub omega: Vec<f64>,
    /// Diffusion coefficient of the composition D [cm² s⁻¹] and turbulent
    /// viscosity ν [cm² s⁻¹] of the next mixing step (plans 8.1–8.5); empty
    /// with instant mixing.
    #[serde(default)]
    pub d_mix: Vec<f64>,
    #[serde(default)]
    pub nu_mix: Vec<f64>,
}

impl Profile {
    pub fn len(&self) -> usize {
        self.q.len()
    }

    pub fn is_empty(&self) -> bool {
        self.q.is_empty()
    }

    /// Local gravity G m / r² at every point [cm s⁻²].
    pub fn gravity(&self) -> Vec<f64> {
        self.m.iter().zip(&self.r).map(|(m, r)| G * m / (r * r)).collect()
    }

    /// Schwarzschild instability at point `k`: ∇_rad > ∇_ad (the convective flag
    /// of the model, which ignores composition).
    pub fn schwarzschild_unstable(&self, k: usize) -> bool {
        self.nabla_rad[k] > self.nabla_ad[k]
    }

    /// Ledoux instability at point `k`: N² < 0 (composition gradient included).
    pub fn ledoux_unstable(&self, k: usize) -> bool {
        self.n2[k] < 0.0
    }

    /// Convective by the Ledoux criterion at point `k`: ∇_rad > ∇_L (plan 8.3).
    pub fn ledoux_convective(&self, k: usize) -> bool {
        self.convective[k] && self.nabla_rad[k] > self.nabla_l.get(k).copied().unwrap_or(self.nabla_ad[k])
    }

    /// Semiconvective at point `k`: ∇_ad < ∇_rad ≤ ∇_L (plan 8.3).
    pub fn semiconvective(&self, k: usize) -> bool {
        self.convective[k] && !self.ledoux_convective(k)
    }

    /// Specific angular momentum at point `k` (0 if not stored).
    pub fn j_at(&self, k: usize) -> f64 {
        self.j.get(k).copied().unwrap_or(0.0)
    }

    /// Whether the model rotates.
    pub fn rotating(&self) -> bool {
        self.j.iter().any(|&j| j != 0.0)
    }

    /// pp branching factor φ at point `k` (1 if not stored).
    pub fn phi_at(&self, k: usize) -> f64 {
        self.pp_phi.get(k).copied().unwrap_or(1.0)
    }

    /// Produced carbon and oxygen at point `k` (0 if not stored).
    pub fn c_o_at(&self, k: usize) -> (f64, f64) {
        (self.x_c.get(k).copied().unwrap_or(0.0), self.x_o.get(k).copied().unwrap_or(0.0))
    }

    /// Tracked ¹²C, ¹⁴N, ¹⁶O, ²⁰Ne, ²²Ne at point `k` (0 without the full network).
    pub fn net_at(&self, k: usize) -> [f64; 5] {
        self.net.get(k).copied().unwrap_or([0.0; 5])
    }

    /// ¹⁴N(α,γ) and ¹⁶O(α,γ) at point `k` (0 if not stored).
    pub fn eps_aa_at(&self, k: usize) -> f64 {
        self.eps_aa.get(k).copied().unwrap_or(0.0)
    }

    /// Thermal-neutrino loss at point `k` (0 if not stored).
    pub fn eps_nu_at(&self, k: usize) -> f64 {
        self.eps_nu.get(k).copied().unwrap_or(0.0)
    }

    /// ¹²C(α,γ)¹⁶O rate at point `k` (0 if not stored).
    pub fn eps_ca_at(&self, k: usize) -> f64 {
        self.eps_ca.get(k).copied().unwrap_or(0.0)
    }

    /// Composition at point `k`, with the CNO catalysts f_CNO Z₀ + X_C.
    pub fn composition_at(&self, k: usize, f_cno: f64) -> Composition {
        let (x_c, x_o) = self.c_o_at(k);
        Composition {
            x: self.x[k],
            y: self.y[k],
            z: self.z[k],
            x_cno: Composition::cno_catalysts(f_cno, self.z[k], x_c),
            x_c,
            x_o,
            x_he3: self.x_he3.get(k).copied().unwrap_or(0.0),
            net: self.net_at(k),
        }
    }
}

/// Largest screening exponent of a model, over the channels that supply at
/// least 1% of the nuclear luminosity and the points where such a channel burns
/// at more than 1% of its peak rate.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct ScreeningDiagnostic {
    /// Largest exponent, before the cap.
    pub max_exponent: f64,
    /// Reaction with the largest exponent (empty if nothing burns).
    pub reaction: String,
    /// m/M where it occurs.
    pub q: f64,
    /// Cap applied to the exponent by the rates, if any.
    pub cap: Option<f64>,
}

/// Exponent above which screening is no longer weak.
pub const SCREENING_WEAK_LIMIT: f64 = 0.3;

impl ScreeningDiagnostic {
    /// Whether the exponent reached the cap of the rates.
    pub fn cap_hit(&self) -> bool {
        self.cap.is_some_and(|c| self.max_exponent >= c)
    }

    /// Warning for an exponent outside the weak regime, if any.
    pub fn warning(&self) -> Option<&'static str> {
        screening_warning(self.max_exponent, self.cap)
    }
}

/// Warning for a screening exponent: at a cap (rates that cap it) the rates
/// are unreliable; above 0.3 screening is outside the weak regime. The
/// all-regime prescription (plan 9.7) has no cap; the warning then marks the
/// states where it matters, whose helium ignition is not yet validated.
pub fn screening_warning(exponent: f64, cap: Option<f64>) -> Option<&'static str> {
    if cap.is_some_and(|c| exponent >= c) {
        Some("screening exponent at the cap: nuclear rates unreliable")
    } else if exponent > SCREENING_WEAK_LIMIT {
        Some(
            "screening exponent above 0.3: outside the weak regime (intermediate/strong screening, \
             Chugunov & DeWitt); helium ignition not validated",
        )
    } else {
        None
    }
}

/// Totals accumulated along an evolution run, for the total-energy check and
/// the fuel accounting. Carried from model to model; `None` for a static model.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct RunTotals {
    /// ∫ L dt [erg].
    pub l_dt: f64,
    /// ∫∫ ε_nuc dm dt over the structure models [erg] (end-of-step values, as
    /// in the implicit structure step).
    pub nuc_dt: f64,
    /// ∫∫ ε_ν dm dt, thermal neutrinos [erg] (plan 9.6).
    #[serde(default)]
    pub nu_dt: f64,
    /// E_int + E_grav of the first model [erg].
    pub e_start: f64,
    /// Composition term omitted from ε_grav (D17): Σ ∫ Δh|_{P,T} dm over the
    /// composition steps, h = u + P/ρ [erg].
    pub comp_term: f64,
    /// Fuel accounting: Σ (hydrogen burnt × Q_H^eff) over the steps [erg].
    pub fuel: f64,
    /// Fuel accounting of helium burning (plan 9.5): carbon made by triple-α
    /// × Q_He and carbon burnt to oxygen × Q_Cα, from the abundances [erg].
    #[serde(default)]
    pub fuel_3a: f64,
    #[serde(default)]
    pub fuel_ca: f64,
    /// ∫∫ε dm dt per channel: hydrogen burning (pp + CNO), triple-α, ¹²C(α,γ) [erg].
    #[serde(default)]
    pub nuc_dt_h: f64,
    #[serde(default)]
    pub nuc_dt_3a: f64,
    #[serde(default)]
    pub nuc_dt_ca: f64,
    /// Largest screening exponent of any model of the run (see [`ScreeningDiagnostic`]).
    pub max_screening: f64,
    /// Mass lost to the wind [g].
    #[serde(default)]
    pub wind_mass: f64,
    /// Hydrogen lost to the wind, Σ X_s |ΔM| [g].
    #[serde(default)]
    pub wind_hydrogen: f64,
    /// Thermal plus gravitational energy of the layers removed by the wind,
    /// Σ ∫_{M'}^{M} (u − G m / r) dm over the steps [erg] (negative: bound gas).
    #[serde(default)]
    pub wind_energy: f64,
}

impl RunTotals {
    /// Start a run at a model with total energy E_int + E_grav = `e_start`.
    pub fn start(g: &Globals) -> Self {
        Self { e_start: g.e_int + g.e_grav + g.e_rot, max_screening: g.screening.max_exponent, ..Default::default() }
    }
}

/// Total-energy check of an evolution run up to a model.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct EnergyCheck {
    /// (∫L dt − ∫∫(ε_nuc − ε_ν) dm dt + Δ(E_int + E_grav) + E_wind) / ∫L dt, E_wind being
    /// the energy of the layers removed by the wind (0 without a wind).
    pub residual: f64,
    /// Part of the residual from the composition term omitted from ε_grav (D17).
    /// It does not shrink with the time step.
    pub composition: f64,
    /// The rest: time and mesh discretisation, shrinks with the time step.
    pub numerical: f64,
    /// Fuel accounting: fuel burnt × Q / ∫L dt, all channels (≈ 1 while the
    /// star is near thermal equilibrium). With a wind the hydrogen burnt is the
    /// loss of ∫X dm less the hydrogen carried off by the wind, X_s |ΔM|.
    pub fuel_ratio: f64,
    /// Fuel accounting per channel (hydrogen, triple-α, ¹²C(α,γ)): fuel burnt
    /// × Q from the abundance changes over ∫∫ε dm dt of that channel; `None`
    /// for a channel that has not burnt.
    pub fuel_by_channel: [Option<f64>; 3],
    /// Part of the residual from the energy of the gas removed by the wind,
    /// E_wind / ∫L dt (0 without a wind).
    pub wind: f64,
}

/// A convective region. Radii are in units of the stellar radius.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct ConvectiveZone {
    pub q_inner: f64,
    pub q_outer: f64,
    pub r_inner: f64,
    pub r_outer: f64,
}

/// Evolutionary phase of a model.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Phase {
    /// Pre-main-sequence contraction (plan 9.4): gravitational contraction,
    /// before the nuclear luminosity reaches the ZAMS criterion.
    PreMainSequence,
    /// Zero-age main sequence: homogeneous, just started burning hydrogen.
    #[default]
    Zams,
    /// Core hydrogen burning.
    MainSequence,
    /// Hydrogen exhausted in the centre, burning in a shell (subgiant / Hertzsprung gap).
    ShellHydrogen,
    /// Shell burning, expanded to more than 5× the ZAMS radius and cooler than 5000 K.
    RedGiant,
    /// Helium burning in the core.
    CoreHelium,
    /// Helium ignited in a degenerate core (η_c > 3, L_He ≥ 10 L☉) until the
    /// centre burns quiescently (plan P.8; followed with plan P.10).
    HeliumFlash,
    /// Core helium exhausted, helium-shell burning: early AGB (plan P.8).
    EarlyAgb,
    /// After the first helium-shell flash (thermal pulse) on the AGB (plan P.8).
    ThermallyPulsingAgb,
}

impl Phase {
    pub fn label(self) -> &'static str {
        match self {
            Phase::PreMainSequence => "pre-main sequence (contraction)",
            Phase::Zams => "zero-age main sequence",
            Phase::MainSequence => "main sequence (core H burning)",
            Phase::ShellHydrogen => "H-shell burning (subgiant / Hertzsprung gap)",
            Phase::RedGiant => "red giant (H-shell burning)",
            Phase::CoreHelium => "core He burning",
            Phase::HeliumFlash => "helium flash (degenerate ignition)",
            Phase::EarlyAgb => "early AGB (He-shell burning)",
            Phase::ThermallyPulsingAgb => "thermally pulsing AGB",
        }
    }
}

/// Helium abundance at the edge of the C/O core. The helium-burning shell of an
/// AGB star leaves a wide layer with about 1% of helium behind, which burns away
/// slowly: a limit of 10⁻³ stays inside it for millions of years while the shell
/// moves on.
pub const CO_CORE_EDGE_Y: f64 = 0.1;

/// Global properties of a converged model.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Globals {
    /// Age since the ZAMS [yr]; in a run started on the pre-main sequence
    /// (plan 9.4), since the start of the contraction.
    #[serde(default)]
    pub age_yr: f64,
    #[serde(default)]
    pub phase: Phase,
    /// Central hydrogen and helium mass fractions.
    #[serde(default)]
    pub x_c: f64,
    #[serde(default)]
    pub y_c: f64,
    /// Central carbon and oxygen made by helium burning (plan 9.5); with the
    /// full network (plan P.6) the total ¹²C and ¹⁶O.
    #[serde(default)]
    pub c_c: f64,
    #[serde(default)]
    pub o_c: f64,
    /// Mass fraction of the hydrogen-exhausted core (X < 10⁻³), 0 on the main sequence.
    #[serde(default)]
    pub he_core_q: f64,
    /// Mass fraction of the C/O core (plan P.8): contiguous points from the
    /// centre with X < 10⁻³ and Y < [`CO_CORE_EDGE_Y`], 0 before the end of core
    /// helium burning (Y < 10⁻³ at the centre).
    #[serde(default)]
    pub co_core_q: f64,
    /// Helium-burning luminosity ∫(ε_3α + ε_Cα + other α captures) dm [L☉] (plan P.8).
    #[serde(default)]
    pub l_he_lsun: f64,
    /// Hydrogen-burning luminosity ∫(ε_pp + ε_CNO) dm [L☉] (plan P.8).
    #[serde(default)]
    pub l_h_lsun: f64,
    /// Largest neglected acceleration relative to gravity, max |r̈| r²/(G m),
    /// estimated at fixed m from this and the two previous models of an
    /// evolution run (plan P.10; 0 until three models exist).
    #[serde(default)]
    pub accel_ratio: f64,
    /// Mean density 3M / (4πR³) [g cm⁻³].
    #[serde(default)]
    pub mean_density: f64,
    /// Asteroseismic scaling: frequency of maximum oscillation power [μHz].
    #[serde(default)]
    pub nu_max_uhz: f64,
    /// Asteroseismic scaling: large frequency separation [μHz].
    #[serde(default)]
    pub delta_nu_uhz: f64,
    /// Asymptotic large frequency separation [2∫dr/c_s]⁻¹ from the interior [μHz].
    #[serde(default)]
    pub delta_nu_asym_uhz: f64,
    /// Candidate g-mode cavities (connected N² > 0 regions), centre to surface,
    /// each with its own asymptotic ΔΠ₁. Not summed.
    #[serde(default)]
    pub g_cavities: Vec<GCavity>,
    /// Fraction of the luminosity supplied by gravitational contraction (∫ε_grav dm / L).
    #[serde(default)]
    pub frac_grav: f64,
    /// Nuclear power ∫ε_nuc dm with the solver's midpoint rule, including the
    /// central point mass [erg s⁻¹].
    #[serde(default)]
    pub e_nuc: f64,
    /// Thermal-neutrino luminosity L_ν = ∫ε_ν dm, same quadrature as `e_nuc`
    /// [erg s⁻¹] (plan 9.6).
    #[serde(default)]
    pub e_nu: f64,
    /// Thermal energy E_int = ∫u dm [erg].
    #[serde(default)]
    pub e_int: f64,
    /// Gravitational energy E_grav = −∫G m/r dm [erg].
    #[serde(default)]
    pub e_grav: f64,
    /// Gravitational redshift of light from the surface, v_z = G M / (R c) [m s⁻¹].
    #[serde(default)]
    pub grav_redshift_m_s: f64,
    /// Largest screening exponent and where it occurs.
    #[serde(default)]
    pub screening: ScreeningDiagnostic,
    /// Totals of the evolution run up to this model (`None` for a static model).
    #[serde(default)]
    pub run: Option<RunTotals>,
    /// Mass-loss rate Ṁ ≤ 0 of the run's wind at this model [M☉ yr⁻¹]; 0 for a
    /// static model or without a wind.
    #[serde(default)]
    pub mdot_msun_yr: f64,
    /// Current mass [M☉]. Equal to `params.mass` except in an evolution run
    /// with a wind, where `params.mass` is the initial mass.
    pub mass: f64,
    /// [R☉]
    pub radius: f64,
    /// [L☉]
    pub luminosity: f64,
    /// [K]
    pub teff: f64,
    /// log₁₀ g [cgs]
    pub log_g: f64,
    /// Central temperature [K].
    pub tc: f64,
    /// Central density [g cm^-3].
    pub rhoc: f64,
    /// Central pressure [dyn cm^-2].
    pub pc: f64,
    /// Mass fraction of the convective core (0 if radiative core).
    pub conv_core_q: f64,
    /// Mass fraction of the mixed core: the convective core extended by step
    /// overshoot (equal to `conv_core_q` when α_ov = 0).
    #[serde(default)]
    pub mixed_core_q: f64,
    /// Radius of the mixed core [r/R].
    #[serde(default)]
    pub mixed_core_r: f64,
    /// Radius of the convective core [r/R].
    pub conv_core_r: f64,
    /// Base of the convective envelope [r/R], if any.
    pub conv_env_base_r: Option<f64>,
    /// Mass coordinate of the base of the convective envelope [m/M], if any.
    pub conv_env_base_q: Option<f64>,
    /// Fractions of the luminosity from pp, CNO, 3α and ¹²C(α,γ)¹⁶O.
    pub frac_pp: f64,
    pub frac_cno: f64,
    pub frac_3a: f64,
    #[serde(default)]
    pub frac_ca: f64,
    /// ¹⁴N(α,γ) and ¹⁶O(α,γ) of the full network (plan P.6).
    #[serde(default)]
    pub frac_aa: f64,
    /// Virial check: (∫3P/ρ dm + ∫⅔Ω²r² dm) / ∫G m/r dm (should be ≈ 1; the
    /// rotational term is zero without rotation).
    pub virial_ratio: f64,
    /// Energy check: (Σ Δm (ε_nuc − ε_ν + ε_grav) + L₀) / L_surface with the solver's midpoint rule (≈ 1).
    /// This is a discretisation consistency check: it integrates the same
    /// difference equation the solver satisfies, so it holds by construction
    /// for a converged model. It is not an independent energy-conservation test.
    pub energy_ratio: f64,
    pub newton_iterations: usize,
    /// Largest Newton correction in the last iteration (the convergence test).
    pub max_correction: f64,
    /// Largest residuals of the discretised equations of the converged model.
    #[serde(default)]
    pub residuals: Residuals,
    /// The atmosphere above the last mesh point.
    #[serde(default)]
    pub surface: SurfaceInfo,
    /// Central electron degeneracy parameter η_c.
    #[serde(default)]
    pub eta_c: f64,
    /// Rotation (plan 5.2): surface angular velocity Ω_s [rad s⁻¹], Ω_s/Ω_crit
    /// with Ω_crit² = 8GM/(27R³), equatorial velocity Ω_s R [km s⁻¹], total
    /// angular momentum J = ∫j dm [g cm² s⁻¹] and rotational energy
    /// E_rot = ∫½ jΩ dm [erg]. All zero without rotation.
    #[serde(default)]
    pub omega_s: f64,
    #[serde(default)]
    pub omega_frac: f64,
    #[serde(default)]
    pub v_eq_km_s: f64,
    #[serde(default)]
    pub j_total: f64,
    #[serde(default)]
    pub e_rot: f64,
}

/// Outer boundary of a model: where the last mesh point sits relative to the
/// photosphere.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct SurfaceInfo {
    /// Optical depth of the last mesh point (the fitting point).
    pub tau_fit: f64,
    /// Optical depth of the photosphere (T = T_eff).
    pub tau_ph: f64,
    /// Height of the photosphere above the last mesh point [cm]; the model
    /// radius is r_N + Δr.
    pub dr: f64,
    /// Pressure at the photosphere [dyn cm⁻²].
    pub p_phot: f64,
    /// Whether the integrated atmosphere has a convective layer.
    pub convective: bool,
    /// Integrated atmosphere (false: grey closed form).
    pub integrated: bool,
}

/// Largest absolute residual of each discretised structure equation over the
/// mesh. All residuals are dimensionless (differences of ln r, ln P, ln T, and
/// of L in units of the luminosity scale).
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Residuals {
    pub continuity: f64,
    pub hydrostatic: f64,
    pub energy: f64,
    pub transport: f64,
    /// Inner and outer boundary conditions.
    pub boundary: f64,
}

impl Globals {
    /// Total-energy check and fuel accounting of the run up to this model.
    pub fn energy_check(&self) -> Option<EnergyCheck> {
        let run = self.run?;
        if !(run.l_dt > 0.0) {
            return None;
        }
        let delta_e = self.e_int + self.e_grav + self.e_rot - run.e_start;
        let residual = (run.l_dt - run.nuc_dt + run.nu_dt + delta_e + run.wind_energy) / run.l_dt;
        let composition = run.comp_term / run.l_dt;
        Some(EnergyCheck {
            residual,
            composition,
            numerical: residual - composition,
            fuel_ratio: (run.fuel + run.fuel_3a + run.fuel_ca) / run.l_dt,
            fuel_by_channel: [(run.fuel, run.nuc_dt_h), (run.fuel_3a, run.nuc_dt_3a), (run.fuel_ca, run.nuc_dt_ca)]
                .map(|(f, e)| (e > 1e-6 * run.l_dt).then(|| f / e)),
            wind: run.wind_energy / run.l_dt,
        })
    }
}

/// Coulomb coupling parameter of the ions, Γ_C = ⟨Z²⟩ e² / (a_i k T) with
/// a_i = (3 / 4π n_i)^{1/3} (`docs/physics/11`), for full ionisation charges.
pub fn coulomb_coupling(rho: f64, t: f64, c: &Composition) -> f64 {
    use crate::constants::{E_CHARGE, K_B, M_U};
    let ni = c.ions_per_mu();
    if !(ni > 0.0) {
        return 0.0;
    }
    let z2 = c.z2_per_mu() / ni;
    let a_i = (3.0 / (FOUR_PI * ni * rho / M_U)).cbrt();
    z2 * E_CHARGE * E_CHARGE / (a_i * K_B * t)
}

/// Gravitational redshift velocity v_z = G M / (R c) [m s⁻¹] for M, R in CGS.
pub fn grav_redshift_m_s(mass_g: f64, radius_cm: f64) -> f64 {
    G * mass_g / (radius_cm * C) * 1e-2
}

impl Residuals {
    pub fn from_summary(s: &ResidualSummary) -> Self {
        let at = |i: usize| s.interval.get(i).copied().unwrap_or(0.0);
        Self {
            continuity: at(I_LNR),
            hydrostatic: at(I_LNP),
            energy: at(I_L),
            transport: at(I_LNT),
            boundary: s.boundary,
        }
    }

    /// Largest of all residuals.
    pub fn max(&self) -> f64 {
        [self.continuity, self.hydrostatic, self.energy, self.transport, self.boundary].into_iter().fold(0.0, f64::max)
    }
}

/// A converged stellar model.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct StarModel {
    pub params: StarParams,
    pub physics: String,
    pub globals: Globals,
    pub zones: Vec<ConvectiveZone>,
    pub profile: Profile,
    /// Raw solution vector (ln r, ln P, ln T, L/L_scale per point), kept for warm starts.
    #[serde(skip)]
    pub solution: Vec<f64>,
    #[serde(skip)]
    pub l_scale: f64,
    /// Fundamental radial pulsation mode, if computed.
    #[serde(default)]
    pub pulsation: Option<crate::pulsation::RadialMode>,
    /// Radial overtones 1, 2, … if computed (plan O.3,
    /// [`crate::EvolutionOptions::overtones`]); `None` where not found.
    #[serde(default)]
    pub overtones: Vec<Option<crate::pulsation::RadialMode>>,
    /// Last point of the convective core as extended by predictive mixing
    /// (plan P.9), set by the evolution step before the composition step;
    /// `None`: the point-wise criterion alone.
    #[serde(skip)]
    pub mix_core_end: Option<usize>,
    /// Partial mixing of a helium-burning core with what overshoot, predictive
    /// mixing or a neighbouring zone add to it (plan P.9,
    /// [`super::evolve::helium_ingestion_limit`]), set like `mix_core_end`;
    /// `None`: they mix completely.
    #[serde(skip)]
    pub partial_core: Option<super::evolve::PartialCore>,
    /// d ln ρ/dt and d ln T/dt [s⁻¹] at fixed mass at every point, from this and
    /// the previous model of a run, while the core burns quietly: the burning
    /// step then lets the rates change through the step (plan P.6).
    #[serde(skip)]
    pub drift: Option<Vec<[f64; 2]>>,
}

impl StarModel {
    /// Current mass [g] (see [`Globals::mass`]).
    pub fn mass_g(&self) -> f64 {
        self.globals.mass * M_SUN
    }
}

/// Evaluate the profiles and global quantities from a converged solution.
pub(crate) fn build_model(
    params: &StarParams,
    problem: &StructureProblem<'_>,
    q: &[f64],
    y: Vec<f64>,
    newton_iterations: usize,
    max_correction: f64,
    residuals: Residuals,
) -> StarModel {
    let n = q.len();
    let mut pr = Profile::default();
    let mut delta = Vec::with_capacity(n);
    let mut u = Vec::with_capacity(n);
    for k in 0..n {
        let s = problem.local_at(k, &y[k * NVAR..(k + 1) * NVAR]);
        let c = &problem.comp[k];
        pr.q.push(q[k]);
        pr.m.push(problem.m[k]);
        pr.r.push(s.r);
        pr.p.push(s.p);
        pr.t.push(s.t);
        pr.rho.push(s.rho());
        pr.l.push(s.l);
        pr.kappa.push(s.kappa);
        pr.eps_pp.push(s.nuc.pp);
        pr.eps_cno.push(s.nuc.cno);
        pr.eps_3a.push(s.nuc.triple_alpha);
        pr.eps_ca.push(s.nuc.c_alpha);
        pr.eps_aa.push(s.nuc.other_alpha);
        pr.eps.push(s.eps());
        pr.eps_nu.push(s.eps_nu());
        pr.eps_grav.push(problem.eps_grav_at(k, &y[k * NVAR..(k + 1) * NVAR]));
        pr.nabla_rad.push(s.nabla_rad);
        pr.nabla_ad.push(s.eos.nabla_ad);
        pr.nabla.push(s.nabla());
        pr.convective.push(s.mlt.convective);
        pr.v_conv.push(s.mlt.v_conv);
        pr.f_conv.push(s.mlt.f_conv);
        pr.hp.push(s.hp);
        pr.mu.push(s.eos.mu);
        pr.beta.push(s.eos.beta);
        pr.gamma1.push(s.eos.gamma1);
        pr.x.push(c.x);
        pr.y.push(c.y);
        pr.z.push(c.z);
        pr.x_c.push(c.x_c);
        pr.x_o.push(c.x_o);
        pr.x_he3.push(c.x_he3);
        pr.net.push(c.net);
        pr.pp_phi.push(s.nuc.pp_phi);
        u.push(s.eos.u);
        pr.cs.push(seismic::sound_speed(s.eos.gamma1, s.p, s.rho()));
        pr.eta.push(if s.eos.eta.is_finite() { s.eos.eta } else { classical_eta(s.rho(), s.t, c.mu_e()) });
        pr.gamma_c.push(coulomb_coupling(s.rho(), s.t, c));
        pr.x_h.push(s.eos.x_h);
        pr.x_he1.push(s.eos.x_he1);
        pr.x_he2.push(s.eos.x_he2);
        pr.x_h2.push(s.eos.x_h2);
        delta.push(s.eos.delta);
        pr.cp.push(s.eos.cp);
        pr.delta.push(s.eos.delta);
        let j = problem.j_at(k);
        pr.j.push(j);
        pr.omega.push(1.5 * j / (s.r * s.r));
    }
    // The outermost point sits on the photosphere; there the local ∇ is
    // dominated by the boundary condition, not by transport, so classify it
    // like its neighbour.
    if n >= 2 {
        pr.convective[n - 1] = pr.convective[n - 2];
    }
    let gravity = pr.gravity();
    // Buoyancy with the general composition term B (plan 6.2); for the ideal
    // EOS B = φ∇_μ.
    let comps = &problem.comp;
    let eos = problem.physics.eos.as_ref();
    let b_term = seismic::composition_term(&pr.p, &|a, b| comps[a] == comps[b], &|k, j| {
        eos.eval(pr.p[k], pr.t[k], &comps[j]).rho.ln()
    });
    pr.n2 = seismic::buoyancy_n2_general(&gravity, &pr.rho, &pr.p, &delta, &pr.nabla_ad, &pr.nabla, &b_term);
    pr.nabla_l = (0..n).map(|k| pr.nabla_ad[k] + b_term[k] / delta[k]).collect();
    pr.b_comp = b_term;
    let g_cavities = seismic::g_cavities(&pr, &gravity);

    let lum = pr.l[n - 1];
    let mass = problem.mass;
    // Photospheric radius and T_eff. With the grey closed form the last point
    // is the photosphere; with an integrated atmosphere it is the fitting
    // point, Δr below the photosphere, and T_eff follows from L and R.
    let atm = problem.atmosphere_at(&y[(n - 1) * NVAR..]);
    let surface = match &atm {
        None => SurfaceInfo {
            tau_fit: 2.0 / 3.0,
            tau_ph: 2.0 / 3.0,
            dr: 0.0,
            p_phot: pr.p[n - 1],
            convective: false,
            integrated: false,
        },
        Some(a) => SurfaceInfo {
            tau_fit: *a.tau.last().unwrap(),
            tau_ph: a.tau_ph,
            dr: a.dr,
            p_phot: {
                // ln P interpolated linearly in ln τ (diagnostic only).
                let s = a.tau_ph.ln();
                let i = a.tau.partition_point(|t| t.ln() < s).clamp(1, a.tau.len() - 1);
                let (s0, s1) = (a.tau[i - 1].ln(), a.tau[i].ln());
                let w = (s - s0) / (s1 - s0);
                (a.p[i - 1].ln() + w * (a.p[i].ln() - a.p[i - 1].ln())).exp()
            },
            convective: a.convective,
            integrated: true,
        },
    };
    let radius = pr.r[n - 1] + surface.dr;
    let teff = if atm.is_some() { effective_temperature(lum, radius) } else { pr.t[n - 1] };

    let zones = find_zones(&pr, radius);
    let (conv_core_q, conv_core_r) =
        zones.first().filter(|z| z.q_inner <= q[0]).map(|z| (z.q_outer, z.r_outer)).unwrap_or((0.0, 0.0));
    let (mixed_core_q, mixed_core_r) = match super::evolve::core_overshoot(&pr, &zones, params.alpha_ov) {
        Some(ov) => (ov.q_ov, ov.r_ov / radius),
        None => (conv_core_q, conv_core_r),
    };
    let env = zones.last().filter(|z| z.q_outer >= 1.0 - 1e-6 && z.q_inner > q[0]);

    // Integrals with the trapezoid rule over mass.
    let trap = |f: &dyn Fn(usize) -> f64| -> f64 {
        (1..n).map(|k| 0.5 * (f(k) + f(k - 1)) * (pr.m[k] - pr.m[k - 1])).sum::<f64>()
    };
    let e_pp = trap(&|k| pr.eps_pp[k]);
    let e_cno = trap(&|k| pr.eps_cno[k]);
    let e_3a = trap(&|k| pr.eps_3a[k]);
    let e_ca = trap(&|k| pr.eps_ca[k]);
    let e_aa = trap(&|k| pr.eps_aa[k]);
    let e_tot = (e_pp + e_cno + e_3a + e_ca + e_aa).max(f64::MIN_POSITIVE);
    // Energy generated, with the solver's own midpoint rule: this verifies
    // that the converged solution conserves energy globally. (A point-based
    // quadrature would mostly measure how well thin burning shells are sampled.)
    let (mut e_nuc_mid, mut e_nu_mid, mut e_grav) = (0.0, 0.0, 0.0);
    for k in 0..n - 1 {
        if problem.staggered() {
            // Its cells: here those of the points 1 to n − 1.
            let (nuc, nu, grav) = problem.sources_at(k + 1, &y[(k + 1) * NVAR..(k + 2) * NVAR]);
            let dm = problem.cell_mass(k + 1);
            e_nuc_mid += dm * nuc;
            e_nu_mid += dm * nu;
            e_grav += dm * grav;
            continue;
        }
        let (s, eg) = problem.interval_state(k, &y[k * NVAR..(k + 1) * NVAR], &y[(k + 1) * NVAR..(k + 2) * NVAR]);
        let dm = problem.m[k + 1] - problem.m[k];
        e_nuc_mid += dm * s.eps();
        e_nu_mid += dm * s.eps_nu();
        e_grav += dm * eg;
    }
    let thermal = trap(&|k| 3.0 * pr.p[k] / pr.rho[k]);
    // Rotation: ∫⅔Ω²r² dm = 2 E_rot in the virial check; J and E_rot with the
    // point masses of the mixing step, which conserves J exactly.
    let rot2 = trap(&|k| 2.0 / 3.0 * (pr.omega[k] * pr.r[k]).powi(2));
    let dm_points = super::evolve::point_masses(&pr.m);
    let j_total: f64 = (0..n).map(|k| dm_points[k] * pr.j[k]).sum();
    let e_rot: f64 = (0..n).map(|k| dm_points[k] * 0.5 * pr.j[k] * pr.omega[k]).sum();
    let omega_s = pr.omega[n - 1];
    let grav = trap(&|k| G * pr.m[k] / pr.r[k]);
    // Energies for the total-energy check; the central point mass m₀ is taken
    // as a uniform sphere.
    let e_int = trap(&|k| u[k]) + u[0] * pr.m[0];
    let e_grav_total = -grav - 0.6 * G * pr.m[0] * pr.m[0] / pr.r[0];
    let m_centre = if problem.staggered() { problem.cell_mass(0) } else { pr.m[0] };
    let e_nuc = e_nuc_mid + pr.eps[0] * m_centre;
    let e_nu = e_nu_mid + pr.eps_nu[0] * m_centre;
    let screening = screening_diagnostic(problem.physics, &problem.comp, &pr, [e_pp, e_cno, e_3a, e_ca]);

    // Hydrogen-exhausted core: contiguous points from the centre with X < 10⁻³.
    let he_core_q = pr.x.iter().zip(&pr.q).take_while(|(x, _)| **x < 1e-3).last().map(|(_, q)| *q).unwrap_or(0.0);
    let co_core_q = if pr.y[0] < 1e-3 {
        (0..pr.len()).take_while(|&k| pr.x[k] < 1e-3 && pr.y[k] < CO_CORE_EDGE_Y).last().map_or(0.0, |k| pr.q[k])
    } else {
        0.0
    };
    let mean_density = mass / (FOUR_PI / 3.0 * radius.powi(3));
    let g_surf = G * mass / (radius * radius);
    let g_sun = G * M_SUN / (R_SUN * R_SUN);
    let rho_sun = M_SUN / (FOUR_PI / 3.0 * R_SUN.powi(3));

    let globals = Globals {
        age_yr: 0.0,
        phase: Phase::Zams,
        x_c: pr.x[0],
        y_c: pr.y[0],
        // With the full network all ¹²C and ¹⁶O, without it what burning made.
        c_c: if problem.comp[0].tracked() { pr.net[0][0] } else { pr.x_c[0] },
        o_c: if problem.comp[0].tracked() { pr.net[0][2] } else { pr.x_o[0] },
        he_core_q,
        co_core_q,
        l_he_lsun: (e_3a + e_ca + e_aa) / L_SUN,
        l_h_lsun: (e_pp + e_cno) / L_SUN,
        accel_ratio: 0.0,
        mean_density,
        nu_max_uhz: 3090.0 * (g_surf / g_sun) * (teff / TEFF_SUN).powf(-0.5),
        delta_nu_uhz: 135.1 * (mean_density / rho_sun).sqrt(),
        delta_nu_asym_uhz: seismic::delta_nu_asymptotic_uhz(&pr.r, &pr.cs),
        g_cavities,
        frac_grav: e_grav / lum,
        e_nuc,
        e_nu,
        e_int,
        e_grav: e_grav_total,
        grav_redshift_m_s: grav_redshift_m_s(mass, radius),
        screening,
        run: None,
        mdot_msun_yr: 0.0,
        mass: mass / M_SUN,
        radius: radius / R_SUN,
        luminosity: lum / L_SUN,
        teff,
        surface,
        eta_c: pr.eta[0],
        log_g: (G * mass / (radius * radius)).log10(),
        tc: pr.t[0],
        rhoc: pr.rho[0],
        pc: pr.p[0],
        conv_core_q,
        conv_core_r,
        mixed_core_q,
        mixed_core_r,
        conv_env_base_r: env.map(|z| z.r_inner),
        conv_env_base_q: env.map(|z| z.q_inner),
        frac_pp: e_pp / e_tot,
        frac_cno: e_cno / e_tot,
        frac_3a: e_3a / e_tot,
        frac_ca: e_ca / e_tot,
        frac_aa: e_aa / e_tot,
        virial_ratio: (thermal + rot2) / grav,
        energy_ratio: (e_nuc_mid - e_nu_mid + e_grav + pr.l[0]) / lum,
        newton_iterations,
        max_correction,
        residuals,
        omega_s,
        omega_frac: omega_s / crate::rotation::critical_omega(mass, radius),
        v_eq_km_s: omega_s * radius * 1e-5,
        j_total,
        e_rot,
    };
    if params.mixing.diffusive() {
        let c = super::mixing::coefficients(&pr, &zones, params, None);
        pr.d_mix = c.d;
        pr.nu_mix = c.nu;
    }

    StarModel {
        params: params.clone(),
        physics: problem.physics.describe(),
        globals,
        zones,
        profile: pr,
        solution: y,
        l_scale: problem.l_scale,
        pulsation: None,
        overtones: Vec::new(),
        mix_core_end: None,
        partial_core: None,
        drift: None,
    }
}

/// Largest screening exponent over the burning channels and points (see
/// [`ScreeningDiagnostic`]). `lum` are the luminosities of pp, CNO, 3α and
/// ¹²C(α,γ)¹⁶O. The electrons screen as in the EOS (its η).
fn screening_diagnostic(
    physics: &crate::physics::Physics,
    comp: &[Composition],
    pr: &Profile,
    lum: [f64; 4],
) -> ScreeningDiagnostic {
    const NAMES: [&str; 4] = ["³He + ³He (pp chain)", "p + ¹⁴N (CNO)", "triple-α (both stages)", "¹²C + α"];
    let total: f64 = lum.iter().sum();
    let eps = [&pr.eps_pp, &pr.eps_cno, &pr.eps_3a, &pr.eps_ca];
    let mut diag = ScreeningDiagnostic { cap: physics.nuclear.screening_cap(), ..Default::default() };
    if !(total > 0.0) {
        return diag;
    }
    for ch in 0..4 {
        if !(lum[ch] >= 0.01 * total) {
            continue;
        }
        let peak = eps[ch].iter().copied().fold(0.0, f64::max);
        for k in 0..pr.len() {
            if !(eps[ch][k] >= 0.01 * peak) {
                continue;
            }
            let eta = physics.eos.eval(pr.p[k], pr.t[k], &comp[k]).eta;
            let Some(s) = physics.nuclear.screening_eta(pr.rho[k], pr.t[k], eta, &comp[k]) else { continue };
            let e = [s.pp, s.cno, s.triple_alpha, s.c_alpha][ch];
            if e > diag.max_exponent {
                diag.max_exponent = e;
                diag.reaction = NAMES[ch].to_string();
                diag.q = pr.q[k];
            }
        }
    }
    diag
}

/// Locate convective zones and interpolate their boundaries linearly in
/// ∇_rad − ∇_ad.
fn find_zones(pr: &Profile, radius: f64) -> Vec<ConvectiveZone> {
    let n = pr.len();
    let w = |k: usize| pr.nabla_rad[k] - pr.nabla_ad[k];
    let boundary = |k: usize| -> (f64, f64) {
        // Transition lies between k−1 and k.
        let (w0, w1) = (w(k - 1), w(k));
        let f = if (w1 - w0).abs() > 0.0 { (-w0 / (w1 - w0)).clamp(0.0, 1.0) } else { 0.5 };
        let qb = pr.q[k - 1] + f * (pr.q[k] - pr.q[k - 1]);
        let rb = pr.r[k - 1] + f * (pr.r[k] - pr.r[k - 1]);
        (qb, rb / radius)
    };
    let mut zones = Vec::new();
    let mut start: Option<(f64, f64)> = None;
    for k in 0..n {
        let c = pr.convective[k];
        match (c, start) {
            (true, None) => {
                start = Some(if k == 0 { (pr.q[0], 0.0) } else { boundary(k) });
            }
            (false, Some((qi, ri))) => {
                let (qo, ro) = boundary(k);
                zones.push(ConvectiveZone { q_inner: qi, q_outer: qo, r_inner: ri, r_outer: ro });
                start = None;
            }
            _ => {}
        }
    }
    if let Some((qi, ri)) = start {
        zones.push(ConvectiveZone { q_inner: qi, q_outer: 1.0, r_inner: ri, r_outer: 1.0 });
    }
    zones
}

/// Basic physical sanity checks on a converged model.
pub(crate) fn sanity_check(model: &StarModel) -> Result<(), String> {
    let p = &model.profile;
    let finite = p.r.iter().chain(&p.p).chain(&p.t).chain(&p.rho).chain(&p.l).all(|v| v.is_finite());
    if !finite {
        return Err("non-finite values in converged model".into());
    }
    if !p.r.windows(2).all(|w| w[1] > w[0]) {
        return Err("radius is not monotonic".into());
    }
    if !p.p.windows(2).all(|w| w[1] < w[0]) {
        return Err("pressure does not decrease outward".into());
    }
    if !(model.globals.luminosity > 0.0) {
        return Err("non-positive surface luminosity".into());
    }
    if p.beta.iter().any(|&b| b <= crate::physics::eos::MIN_BETA * 1.0001) {
        return Err("radiation pressure exceeds total pressure somewhere".into());
    }
    Ok(())
}

/// Extract (ln r, ln P, ln T, l) from the raw solution of mesh point `k`.
pub fn unknowns_at(model: &StarModel, k: usize) -> [f64; 4] {
    let y = &model.solution[k * NVAR..(k + 1) * NVAR];
    [y[I_LNR], y[I_LNP], y[I_LNT], y[I_L]]
}
