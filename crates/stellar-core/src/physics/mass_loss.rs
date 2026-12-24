//! Stellar winds: mass-loss rates (plan 4.1, `docs/physics/07-evolution.md`, "Mass loss").
//!
//! * Hot stars (T_eff ≥ 8000 K): the linear form of the de Jager, Nieuwenhuijzen
//!   & van der Hucht (1988) fit, §4 remark 3, p. 264,
//!   log(−Ṁ) = −8.158 + 1.769 log(L/L☉) − 1.676 log T_eff  [M☉ yr⁻¹],
//!   times the metallicity factor (Z/0.019)^0.69 of Vink, de Koter & Lamers
//!   (2001), §7 eqs. 21–22 (O-star side). Combining the two is a choice made
//!   here, not a prescription of either paper.
//! * Cool stars (T_eff < 8000 K): Reimers (1975) as confirmed by Reimers (1977,
//!   p. 217) and McDonald & Zijlstra (2015, eq. 1),
//!   −Ṁ = 4 × 10⁻¹³ η L R / M  [M☉ yr⁻¹, solar units], default η = 0.477
//!   (McDonald & Zijlstra 2015, median over 56 globular clusters). No
//!   metallicity factor (they find η varies by less than about 30% over a
//!   factor 200 in iron abundance).
//!
//! The switch between the two is a step at 8000 K.
//!
//! All functions return the *loss rate* −Ṁ ≥ 0 in M☉ yr⁻¹; [`Wind::mdot`] returns
//! the signed Ṁ ≤ 0.

use serde::{Deserialize, Serialize};

/// T_eff [K] at and above which the hot-star (de Jager) rate is used.
pub const T_SWITCH: f64 = 8000.0;
/// Default Reimers η (McDonald & Zijlstra 2015).
pub const REIMERS_ETA_DEFAULT: f64 = 0.477;
/// Reference metallicity of the Vink et al. (2001) factor (their Z☉).
pub const Z_REF: f64 = 0.019;
/// Metallicity exponent of the Vink et al. (2001) factor (T_eff ≳ 25 000 K).
pub const Z_EXPONENT: f64 = 0.69;

/// de Jager et al. (1988), linear form: −Ṁ [M☉ yr⁻¹] for L [L☉] and T_eff [K].
pub fn de_jager(l_lsun: f64, teff: f64) -> f64 {
    10f64.powf(-8.158 + 1.769 * l_lsun.log10() - 1.676 * teff.log10())
}

/// Metallicity factor (Z / 0.019)^0.69 of Vink et al. (2001).
pub fn metallicity_factor(z: f64) -> f64 {
    (z.max(0.0) / Z_REF).powf(Z_EXPONENT)
}

/// Reimers: −Ṁ = 4 × 10⁻¹³ η L R / M [M☉ yr⁻¹] for L [L☉], R [R☉], M [M☉].
pub fn reimers(l_lsun: f64, r_rsun: f64, m_msun: f64, eta: f64) -> f64 {
    4e-13 * eta * l_lsun * r_rsun / m_msun
}

/// Which formula applies at a given T_eff.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WindRegime {
    /// de Jager et al. (1988) with the Vink et al. (2001) metallicity factor.
    Hot,
    /// Reimers (1975).
    Cool,
}

impl WindRegime {
    pub fn of(teff: f64) -> Self {
        if teff >= T_SWITCH { WindRegime::Hot } else { WindRegime::Cool }
    }

    pub fn label(self) -> &'static str {
        match self {
            WindRegime::Hot => "de Jager et al. (1988) × (Z/0.019)^0.69",
            WindRegime::Cool => "Reimers (1975)",
        }
    }
}

/// Combined rate: −Ṁ [M☉ yr⁻¹] for a star with L [L☉], R [R☉], M [M☉],
/// T_eff [K] and surface metallicity Z, with Reimers parameter η.
pub fn loss_rate(l_lsun: f64, r_rsun: f64, m_msun: f64, teff: f64, z: f64, eta: f64) -> f64 {
    match WindRegime::of(teff) {
        WindRegime::Hot => de_jager(l_lsun, teff) * metallicity_factor(z),
        WindRegime::Cool => reimers(l_lsun, r_rsun, m_msun, eta),
    }
}

/// Vink, de Koter & Lamers (2001) rate −Ṁ [M☉ yr⁻¹] for L [L☉], M [M☉],
/// T_eff [K] and metallicity Z (plan P.12): their eq. 24 on the hot side and
/// eq. 25 on the cool side of the bi-stability jump, with v∞/v_esc = 2.6 and
/// 1.3 scaled by (Z/Z☉)^0.13, the jump temperature from their eqs. 14–15 and a
/// linear blend over ±100 K; Z☉ = 0.019. Transcribed as implemented in MESA
/// (`star/private/winds.f90`, `eval_Vink_wind`, read 2026-12-12); the paper
/// itself was not read **[check source]**.
pub fn vink(l_lsun: f64, m_msun: f64, teff: f64, z: f64) -> f64 {
    let zr = (z.max(1e-10) / Z_REF).log10();
    let alfa = if teff > 27500.0 {
        1.0
    } else if teff < 22500.0 {
        0.0
    } else {
        let t_jump = 1e3 * (61.2 + 2.59 * (-13.636 + 0.889 * zr));
        let dt = 100.0;
        ((teff - (t_jump - dt)) / (2.0 * dt)).clamp(0.0, 1.0)
    };
    let hot = || {
        let v = 2.6 * 10f64.powf(0.13 * zr);
        10f64.powf(
            -6.697 + 2.194 * (l_lsun / 1e5).log10() - 1.313 * (m_msun / 30.0).log10() - 1.226 * (v / 2.0).log10()
                + 0.933 * (teff / 4e4).log10()
                - 10.92 * (teff / 4e4).log10().powi(2)
                + 0.85 * zr,
        )
    };
    let cool = || {
        let v = 1.3 * 10f64.powf(0.13 * zr);
        10f64.powf(
            -6.688 + 2.210 * (l_lsun / 1e5).log10() - 1.339 * (m_msun / 30.0).log10() - 1.601 * (v / 2.0).log10()
                + 1.07 * (teff / 2e4).log10()
                + 0.85 * zr,
        )
    };
    let w1 = if alfa > 0.0 { hot() } else { 0.0 };
    let w2 = if alfa < 1.0 { cool() } else { 0.0 };
    alfa * w1 + (1.0 - alfa) * w2
}

/// Nugis & Lamers (2000) rate for helium-rich (Wolf–Rayet) surfaces,
/// −Ṁ = 10⁻¹¹ L^1.29 Y^1.7 Z^0.5 [M☉ yr⁻¹] (plan P.12; as in MESA's
/// `eval_highT_Dutch`, read 2026-12-12; paper not read **[check source]**).
pub fn nugis_lamers(l_lsun: f64, y_surf: f64, z: f64) -> f64 {
    1e-11 * l_lsun.powf(1.29) * y_surf.max(0.0).powf(1.7) * z.max(0.0).sqrt()
}

/// Blöcker (1995) AGB rate, −Ṁ = η_B · 4.83×10⁻⁹ M^−2.1 L^2.7 · 4×10⁻¹³ L R / M
/// [M☉ yr⁻¹, solar units] (plan P.16; as in MESA's `eval_blocker_wind`, read
/// 2026-12-12; paper not read **[check source]**).
pub fn blocker(l_lsun: f64, r_rsun: f64, m_msun: f64, eta_b: f64) -> f64 {
    eta_b * 4.83e-9 * m_msun.powf(-2.1) * l_lsun.powf(2.7) * reimers(l_lsun, r_rsun, m_msun, 1.0)
}

/// Pulsation period [d] of the fundamental mode of an AGB star, Vassiliadis &
/// Wood (1993), eq. 4: log P = −2.07 + 1.94 log R − 0.9 log M (solar units).
pub fn vw_period(r_rsun: f64, m_msun: f64) -> f64 {
    10f64.powf(-2.07 + 1.94 * r_rsun.log10() - 0.9 * m_msun.log10())
}

/// Vassiliadis & Wood (1993) AGB rate −Ṁ [M☉ yr⁻¹] (plan P.16):
/// log(−Ṁ) = −11.4 + 0.0123 P, limited by the radiation-driven superwind
/// −Ṁ = L/(c v_exp) with v_exp = −13.5 + 0.056 P km/s kept between 3 and
/// 15 km/s. The formulas are taken from Marigo (2001, arXiv:astro-ph/0109168,
/// eqs. for ΔM_agb) and from arXiv:2410.21972, which quote the paper; the second
/// gives 0.0125 for the coefficient. The paper's own variant for M > 2.5 M☉
/// (its eq. 5, a later onset of the superwind) is not included.
pub fn vassiliadis_wood(l_lsun: f64, r_rsun: f64, m_msun: f64) -> f64 {
    let p = vw_period(r_rsun, m_msun);
    let v = (-13.5 + 0.056 * p).clamp(3.0, 15.0) * 1e5;
    let l = l_lsun * crate::constants::L_SUN;
    let superwind = l / (crate::constants::C * v) * crate::constants::YEAR / crate::constants::M_SUN;
    10f64.powf(-11.4 + 0.0123 * p).min(superwind)
}

/// Surface and evolutionary state needed by the evolved-star wind.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WindState {
    pub l_lsun: f64,
    pub r_rsun: f64,
    pub m_msun: f64,
    pub teff: f64,
    /// Initial (iron-group proxy) metallicity Z₀ of the surface.
    pub z: f64,
    pub x_surf: f64,
    pub y_surf: f64,
    /// Core helium exhausted (on the AGB).
    pub agb: bool,
}

/// The evolved-star scheme (plans P.12, P.16), the "Dutch" combination of
/// MESA with an AGB branch: above 11 000 K Vink et al. (2001), or Nugis &
/// Lamers (2000) where the surface X < 0.4; below 10 000 K the larger of
/// Reimers and, on the AGB, Blöcker (1995) or (`vassiliadis_wood_agb`)
/// Vassiliadis & Wood (1993); linear in T_eff between.
pub fn evolved_rate(s: &WindState, reimers_eta: f64, blocker_eta: f64, vassiliadis_wood_agb: bool) -> f64 {
    let hot = || {
        if s.x_surf < 0.4 { nugis_lamers(s.l_lsun, s.y_surf, s.z) } else { vink(s.l_lsun, s.m_msun, s.teff, s.z) }
    };
    let cool = || {
        let r = reimers(s.l_lsun, s.r_rsun, s.m_msun, reimers_eta);
        match (s.agb, vassiliadis_wood_agb) {
            (false, _) => r,
            (true, false) => r.max(blocker(s.l_lsun, s.r_rsun, s.m_msun, blocker_eta)),
            (true, true) => r.max(vassiliadis_wood(s.l_lsun, s.r_rsun, s.m_msun)),
        }
    };
    let (t_low, t_high) = (10000.0, 11000.0);
    if s.teff >= t_high {
        hot()
    } else if s.teff <= t_low {
        cool()
    } else {
        let a = (s.teff - t_low) / (t_high - t_low);
        (1.0 - a) * cool() + a * hot()
    }
}

/// Mass loss of an evolution run.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub enum Wind {
    /// Constant mass (the default).
    #[default]
    Off,
    /// de Jager (hot) / Reimers (cool) rates, multiplied by `efficiency`.
    Standard {
        /// Factor applied to both rates (1 = the published rates).
        efficiency: f64,
        /// Reimers η.
        reimers_eta: f64,
    },
    /// A fixed loss rate −Ṁ [M☉ yr⁻¹], for tests and experiments.
    Constant { loss_msun_yr: f64 },
    /// Evolved-star scheme (plans P.12, P.16, [`evolved_rate`]), multiplied
    /// by `efficiency`.
    Evolved {
        efficiency: f64,
        reimers_eta: f64,
        /// Blöcker η_B (MESA's test suite uses 0.02–0.1; a choice).
        blocker_eta: f64,
        /// Vassiliadis & Wood (1993) instead of Blöcker on the AGB (plan P.16).
        vassiliadis_wood: bool,
    },
}

impl Wind {
    /// The published rates (efficiency 1, η = 0.477).
    pub fn standard() -> Self {
        Wind::Standard { efficiency: 1.0, reimers_eta: REIMERS_ETA_DEFAULT }
    }

    pub fn is_off(&self) -> bool {
        match *self {
            Wind::Off => true,
            Wind::Standard { efficiency, .. } => !(efficiency > 0.0),
            Wind::Constant { loss_msun_yr } => !(loss_msun_yr > 0.0),
            Wind::Evolved { efficiency, .. } => !(efficiency > 0.0),
        }
    }

    /// Signed rate Ṁ ≤ 0 [M☉ yr⁻¹] from the full surface state (the
    /// evolved-star scheme needs X, Y and whether the star is on the AGB; the
    /// other winds use [`Wind::mdot`]).
    pub fn mdot_state(&self, s: &WindState) -> f64 {
        match *self {
            Wind::Evolved { efficiency, reimers_eta, blocker_eta, vassiliadis_wood } => {
                let loss = efficiency.max(0.0) * evolved_rate(s, reimers_eta, blocker_eta, vassiliadis_wood);
                if loss.is_finite() { -loss } else { 0.0 }
            }
            _ => self.mdot(s.l_lsun, s.r_rsun, s.m_msun, s.teff, s.z),
        }
    }

    /// Signed rate Ṁ ≤ 0 [M☉ yr⁻¹] for a star with L [L☉], R [R☉], M [M☉],
    /// T_eff [K] and surface metallicity Z.
    pub fn mdot(&self, l_lsun: f64, r_rsun: f64, m_msun: f64, teff: f64, z: f64) -> f64 {
        let loss = match *self {
            Wind::Off => 0.0,
            Wind::Standard { efficiency, reimers_eta } => {
                efficiency.max(0.0) * loss_rate(l_lsun, r_rsun, m_msun, teff, z, reimers_eta)
            }
            Wind::Constant { loss_msun_yr } => loss_msun_yr.max(0.0),
            Wind::Evolved { efficiency, reimers_eta, blocker_eta, vassiliadis_wood } => {
                let s = WindState { l_lsun, r_rsun, m_msun, teff, z, x_surf: 0.7, y_surf: 1.0 - 0.7 - z, agb: false };
                efficiency.max(0.0) * evolved_rate(&s, reimers_eta, blocker_eta, vassiliadis_wood)
            }
        };
        if loss.is_finite() { -loss } else { 0.0 }
    }

    /// Check the parameters.
    pub fn validate(&self) -> Result<(), String> {
        match *self {
            Wind::Off => Ok(()),
            Wind::Standard { efficiency, reimers_eta } => {
                if !(0.0..=10.0).contains(&efficiency) {
                    return Err("wind efficiency must be in [0, 10]".into());
                }
                if !(0.0..=5.0).contains(&reimers_eta) {
                    return Err("Reimers η must be in [0, 5]".into());
                }
                Ok(())
            }
            Wind::Evolved { efficiency, reimers_eta, blocker_eta, .. } => {
                Wind::Standard { efficiency, reimers_eta }.validate()?;
                if !(0.0..=1.0).contains(&blocker_eta) {
                    return Err("Blöcker η must be in [0, 1]".into());
                }
                Ok(())
            }
            Wind::Constant { loss_msun_yr } => {
                if !(loss_msun_yr >= 0.0 && loss_msun_yr.is_finite()) {
                    return Err("constant mass-loss rate must be ≥ 0".into());
                }
                Ok(())
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Plans P.12, P.16: the evolved-star rates at points worked out by hand
    /// from the formulas (as transcribed from MESA).
    #[test]
    fn evolved_star_rates() {
        // Vink hot side at its reference point (L = 10⁵, M = 30, T = 40 kK, Z☉):
        // log Ṁ = −6.697 − 1.226 log(2.6/2).
        let v = vink(1e5, 30.0, 4e4, Z_REF);
        assert!((v.log10() - (-6.697 - 1.226 * 1.3f64.log10())).abs() < 1e-12, "{}", v.log10());
        // Cool side at 20 kK: −6.688 − 1.601 log(1.3/2).
        let c = vink(1e5, 30.0, 2e4, Z_REF);
        assert!((c.log10() - (-6.688 - 1.601 * 0.65f64.log10())).abs() < 1e-12);
        // The jump at solar Z sits near 25 kK; the rate rises across it to the cool side.
        assert!(vink(1e5, 30.0, 24000.0, Z_REF) > vink(1e5, 30.0, 26000.0, Z_REF));
        // Nugis & Lamers: 10⁻¹¹ (10⁵)^1.29 0.98^1.7 0.02^0.5.
        let n = nugis_lamers(1e5, 0.98, 0.02);
        assert!((n / (1e-11 * 1e5f64.powf(1.29) * 0.98f64.powf(1.7) * 0.02f64.sqrt()) - 1.0).abs() < 1e-12);
        // Blöcker at L = 10⁴, R = 300, M = 1, η_B = 0.05.
        let b = blocker(1e4, 300.0, 1.0, 0.05);
        assert!((b / (0.05 * 4.83e-9 * 1e4f64.powf(2.7) * 4e-13 * 1e4 * 300.0) - 1.0).abs() < 1e-12);
        // The scheme: Blöcker only on the AGB, Nugis & Lamers for X_s < 0.4,
        // continuous through 10–11 kK.
        let mut s = WindState {
            l_lsun: 1e4,
            r_rsun: 300.0,
            m_msun: 1.0,
            teff: 3000.0,
            z: 0.02,
            x_surf: 0.7,
            y_surf: 0.28,
            agb: false,
        };
        assert_eq!(evolved_rate(&s, 0.5, 0.05, false), reimers(1e4, 300.0, 1.0, 0.5));
        s.agb = true;
        assert_eq!(evolved_rate(&s, 0.5, 0.05, false), b);
        // Vassiliadis & Wood: P = 543 d here, above the 508 d where the
        // expansion velocity reaches 15 km/s: the superwind L/(c v).
        assert!((vw_period(300.0, 1.0) - 10f64.powf(-2.07 + 1.94 * 300f64.log10())).abs() < 1e-9);
        let vw = vassiliadis_wood(1e4, 300.0, 1.0);
        // L/(c v) = 6.07023e−3 L/(299792 × 15) M☉/yr (the number of Marigo 2001).
        let superwind = 6.07023e-3 * 1e4 / (299_792.458 * 15.0);
        assert!((vw / superwind - 1.0).abs() < 2e-2, "{vw:e} vs {superwind:e}");
        assert_eq!(evolved_rate(&s, 0.5, 0.05, true), vw.max(reimers(1e4, 300.0, 1.0, 0.5)));
        // P = 100 d or so: the exponential rate.
        let p = vw_period(130.0, 1.0);
        assert!((vassiliadis_wood(3e3, 130.0, 1.0) / 10f64.powf(-11.4 + 0.0123 * p) - 1.0).abs() < 1e-12);
        let hot = WindState { l_lsun: 1e5, m_msun: 20.0, r_rsun: 20.0, teff: 3e4, x_surf: 0.2, y_surf: 0.78, ..s };
        assert_eq!(evolved_rate(&hot, 0.5, 0.05, false), nugis_lamers(1e5, 0.78, 0.02));
        let e = 1e-6;
        let at = |t: f64| evolved_rate(&WindState { teff: t, ..hot }, 0.5, 0.05, false);
        assert!((at(10000.0 + e) / at(10000.0 - e) - 1.0).abs() < 1e-6);
        assert!((at(11000.0 + e) / at(11000.0 - e) - 1.0).abs() < 1e-6);
    }

    #[test]
    fn de_jager_central_point_of_the_paper() {
        // de Jager et al. (1988), p. 264: log(−Ṁ) = −6.81 at log T_eff = 4.05, log L = 4.6.
        let r = de_jager(10f64.powf(4.6), 10f64.powf(4.05));
        assert!((r.log10() + 6.81).abs() < 0.005, "{}", r.log10());
    }

    #[test]
    fn metallicity_factor_is_one_at_reference() {
        assert!((metallicity_factor(Z_REF) - 1.0).abs() < 1e-15);
        assert!((metallicity_factor(0.0019) - 0.1f64.powf(0.69)).abs() < 1e-12);
    }

    #[test]
    fn reimers_solar_units() {
        // A 1 M☉ giant with L = 1000 L☉, R = 100 R☉, η = 0.477.
        let r = reimers(1000.0, 100.0, 1.0, 0.477);
        assert!((r - 4e-13 * 0.477 * 1e5).abs() < 1e-20);
    }

    #[test]
    fn switch_at_8000_k() {
        assert_eq!(WindRegime::of(7999.0), WindRegime::Cool);
        assert_eq!(WindRegime::of(8000.0), WindRegime::Hot);
        let hot = loss_rate(1e4, 10.0, 10.0, 8000.0, 0.019, 0.5);
        assert!((hot - de_jager(1e4, 8000.0)).abs() < 1e-20);
        let cool = loss_rate(1e4, 10.0, 10.0, 7999.0, 0.019, 0.5);
        assert!((cool - reimers(1e4, 10.0, 10.0, 0.5)).abs() < 1e-24);
    }

    #[test]
    fn wind_signs_and_off() {
        assert_eq!(Wind::Off.mdot(1e5, 10.0, 30.0, 3e4, 0.02), 0.0);
        assert!(Wind::standard().mdot(1e5, 10.0, 30.0, 3e4, 0.02) < 0.0);
        let half = Wind::Standard { efficiency: 0.5, reimers_eta: 0.477 }.mdot(1e5, 10.0, 30.0, 3e4, 0.02);
        assert!((half / Wind::standard().mdot(1e5, 10.0, 30.0, 3e4, 0.02) - 0.5).abs() < 1e-14);
        assert_eq!(Wind::Constant { loss_msun_yr: 1e-7 }.mdot(1.0, 1.0, 1.0, 5800.0, 0.02), -1e-7);
        assert!(Wind::Standard { efficiency: 0.0, reimers_eta: 0.477 }.is_off());
    }
}
