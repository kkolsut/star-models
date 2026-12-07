//! Synthetic light and radial-velocity curves of radial modes (plan O.1).
//!
//! A linear adiabatic radial mode with surface displacement ξ_s = δR/R and
//! Lagrangian pressure perturbation δP/P changes the surface temperature by
//!
//!   δT_eff/T_eff = ∇_ad δP/P            (adiabatic, at the outer mesh point)
//!
//! and, from L = 4πR²σT_eff⁴, the bolometric luminosity by
//!
//!   δL/L = 2 ξ_s + 4 δT_eff/T_eff.
//!
//! With the reflecting surface condition δP/P = −(4 + Ω²) ξ_s, so for the
//! eigenfunction normalised to ξ_s = 1, δL/L = 2 − 4∇_ad(4 + Ω²): luminosity
//! is largest when the star is smallest. A mode is a standing wave,
//! ξ_s(t) = a cos 2π(t/P − φ₀), and the bolometric magnitude changes by
//! Δm = −(2.5/ln 10) δL/L (linear in the amplitude).
//!
//! Linear theory fixes neither the amplitude a nor the zero phase φ₀; both are
//! inputs. Adiabatic modes have δL/L exactly in phase (or antiphase) with ξ,
//! so the observed phase lag between light and radius (which comes from the
//! strongly non-adiabatic outer layers) is not reproduced, and the curve is a
//! sinusoid per mode. The pulsation velocity is dR/dt; the observed radial
//! velocity is v_rad = −(dR/dt)/p with the projection factor p (limb darkening
//! and the geometry of the disc; p ≈ 1.36 for Cepheids, Nardetto et al. 2004),
//! positive when the surface recedes from the observer.

use crate::pulsation::RadialMode;
use crate::structure::model::StarModel;

/// 2.5 / ln 10: magnitudes per unit relative flux change.
pub const MAG_PER_LN: f64 = 1.085_736_204_758_129_6;

/// Default projection factor p of radial velocities (Nardetto et al. 2004).
pub const P_FACTOR_DEFAULT: f64 = 1.36;

/// Surface response of a radial mode, per unit surface displacement ξ_s.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SurfaceResponse {
    /// Period [s].
    pub period_s: f64,
    /// Nodes of ξ (0 = fundamental).
    pub nodes: usize,
    /// Ω² = ω² R³/(G M).
    pub omega2: f64,
    /// δP/P at the surface for ξ_s = 1.
    pub dp: f64,
    /// ∇_ad at the surface.
    pub nabla_ad: f64,
    /// δT_eff/T_eff for ξ_s = 1.
    pub dteff: f64,
    /// δL/L for ξ_s = 1.
    pub dl: f64,
    /// Radius [cm] (outer mesh point).
    pub radius_cm: f64,
}

impl SurfaceResponse {
    /// Response from the surface values of an eigenfunction (ξ_s, δP/P at the
    /// surface, any normalisation) and ∇_ad there.
    pub fn from_surface(
        period_s: f64,
        nodes: usize,
        omega2: f64,
        xi_s: f64,
        dp_s: f64,
        nabla_ad: f64,
        radius_cm: f64,
    ) -> Self {
        let dp = dp_s / xi_s;
        let dteff = nabla_ad * dp;
        Self { period_s, nodes, omega2, dp, nabla_ad, dteff, dl: 2.0 + 4.0 * dteff, radius_cm }
    }

    /// Response of a mode of `model`. ∇_ad is that of the profile at the outer
    /// mesh point, or (Γ₁ − 1)/Γ₁ when the profile has none (test profiles).
    pub fn of(model: &StarModel, mode: &RadialMode) -> Result<Self, String> {
        let pr = &model.profile;
        let n = pr.len();
        if n == 0 || mode.xi.len() != n || mode.dp.len() != n {
            return Err("the mode does not belong to this model (or its δP/P was not kept)".into());
        }
        let k = n - 1;
        let nabla_ad = pr.nabla_ad.get(k).copied().unwrap_or((pr.gamma1[k] - 1.0) / pr.gamma1[k]);
        Ok(Self::from_surface(mode.period_s, mode.nodes, mode.omega2, mode.xi[k], mode.dp[k], nabla_ad, pr.r[k]))
    }

    /// The analytic surface relation δL/L = 2 − 4∇_ad(4 + Ω²) for ξ_s = 1.
    pub fn analytic_dl(omega2: f64, nabla_ad: f64) -> f64 {
        2.0 - 4.0 * nabla_ad * (4.0 + omega2)
    }

    pub fn period_days(&self) -> f64 {
        self.period_s / 86400.0
    }

    /// Bolometric semi-amplitude [mag] per unit ξ_s.
    pub fn mag_per_xi(&self) -> f64 {
        MAG_PER_LN * self.dl.abs()
    }

    /// ξ_s that gives a bolometric semi-amplitude of `amp_mag`.
    pub fn xi_for_magnitude(&self, amp_mag: f64) -> f64 {
        amp_mag / self.mag_per_xi().max(f64::MIN_POSITIVE)
    }

    /// Semi-amplitude of the pulsation velocity dR/dt per unit ξ_s [km s⁻¹].
    pub fn velocity_per_xi_km_s(&self) -> f64 {
        std::f64::consts::TAU / self.period_s * self.radius_cm / 1e5
    }
}

/// The radial mode with `nodes` nodes of a model: the stored one when it
/// still carries its δP/P (`RadialMode::dp` is not serialised), otherwise
/// solved now.
pub fn mode_of(model: &StarModel, nodes: usize) -> Result<RadialMode, String> {
    let n = model.profile.len();
    let stored =
        if nodes == 0 { model.pulsation.as_ref() } else { model.overtones.get(nodes - 1).and_then(Option::as_ref) };
    match stored.filter(|m| m.xi.len() == n && m.dp.len() == n) {
        Some(m) => Ok(m.clone()),
        None => crate::pulsation::radial_mode(model, nodes, None),
    }
}

/// One mode in a synthetic curve.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Component {
    pub response: SurfaceResponse,
    /// Surface displacement semi-amplitude ξ_s = δR/R.
    pub xi_amp: f64,
    /// Phase of maximum radius, in cycles of this mode.
    pub phase0: f64,
}

/// A point of a synthetic curve.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct CurvePoint {
    /// Phase in units of the reference period.
    pub phase: f64,
    /// Time from phase 0 [s].
    pub time_s: f64,
    /// Bolometric magnitude change (positive = fainter).
    pub dmag: f64,
    pub dl_over_l: f64,
    pub dteff_over_teff: f64,
    pub dr_over_r: f64,
    /// Pulsation velocity dR/dt [km s⁻¹] (positive outward).
    pub v_puls_km_s: f64,
    /// Observed radial velocity relative to the centre of mass,
    /// −(dR/dt)/p [km s⁻¹] (positive receding).
    pub v_rad_km_s: f64,
}

/// Curve of the sum of `components` at the given phases, in units of the
/// reference period `p_ref_s` (usually the period of the first component).
pub fn light_curve(components: &[Component], p_ref_s: f64, phases: &[f64], p_factor: f64) -> Vec<CurvePoint> {
    phases
        .iter()
        .map(|&phase| {
            let t = phase * p_ref_s;
            let mut pt = CurvePoint { phase, time_s: t, ..Default::default() };
            for c in components {
                let r = &c.response;
                let w = std::f64::consts::TAU / r.period_s;
                let arg = std::f64::consts::TAU * (t / r.period_s - c.phase0);
                let (s, co) = arg.sin_cos();
                let xi = c.xi_amp * co;
                pt.dr_over_r += xi;
                pt.dl_over_l += r.dl * xi;
                pt.dteff_over_teff += r.dteff * xi;
                pt.v_puls_km_s += -c.xi_amp * w * s * r.radius_cm / 1e5;
            }
            pt.dmag = -MAG_PER_LN * pt.dl_over_l;
            pt.v_rad_km_s = -pt.v_puls_km_s / p_factor;
            pt
        })
        .collect()
}

/// `n` evenly spaced phases from `from` to `to` (both included).
pub fn phase_grid(from: f64, to: f64, n: usize) -> Vec<f64> {
    let n = n.max(2);
    (0..n).map(|i| from + (to - from) * i as f64 / (n - 1) as f64).collect()
}

/// Light curve as CSV.
pub fn curve_csv(points: &[CurvePoint]) -> String {
    use std::fmt::Write as _;
    let mut s = String::from("phase,time_d,dmag_bol,dL_over_L,dTeff_over_Teff,dR_over_R,v_puls_km_s,v_rad_km_s\n");
    for p in points {
        let _ = writeln!(
            s,
            "{:.6},{:.8e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}",
            p.phase,
            p.time_s / 86400.0,
            p.dmag,
            p.dl_over_l,
            p.dteff_over_teff,
            p.dr_over_r,
            p.v_puls_km_s,
            p.v_rad_km_s
        );
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    fn response() -> SurfaceResponse {
        SurfaceResponse::from_surface(86400.0, 0, 1.0, 1.0, -5.0, 0.4, 7e10)
    }

    #[test]
    fn surface_relation() {
        let r = response();
        assert!((r.dteff - -2.0).abs() < 1e-12);
        assert!((r.dl - SurfaceResponse::analytic_dl(1.0, 0.4)).abs() < 1e-12);
        // Normalisation does not matter.
        let r2 = SurfaceResponse::from_surface(86400.0, 0, 1.0, -0.5, 2.5, 0.4, 7e10);
        assert!((r2.dl - r.dl).abs() < 1e-12);
    }

    #[test]
    fn amplitude_and_phase() {
        let r = response();
        let c = Component { response: r, xi_amp: r.xi_for_magnitude(0.3), phase0: 0.25 };
        let pts = light_curve(&[c], r.period_s, &phase_grid(0.0, 1.0, 401), 1.36);
        let max = pts.iter().map(|p| p.dmag).fold(f64::MIN, f64::max);
        let min = pts.iter().map(|p| p.dmag).fold(f64::MAX, f64::min);
        assert!((max - 0.3).abs() < 1e-9 && (min + 0.3).abs() < 1e-9);
        // Maximum radius at phase 0.25; δL/L < 0, so the star is faintest there.
        let at = pts.iter().max_by(|a, b| a.dr_over_r.total_cmp(&b.dr_over_r)).unwrap();
        assert!((at.phase - 0.25).abs() < 1e-9 && (at.dmag - 0.3).abs() < 1e-9);
        // Velocity is zero at maximum radius; v_rad has the opposite sign to dR/dt.
        assert!(at.v_puls_km_s.abs() < 1e-6 * r.velocity_per_xi_km_s());
        let p = &pts[0];
        assert!((p.v_rad_km_s + p.v_puls_km_s / 1.36).abs() < 1e-12);
    }
}
