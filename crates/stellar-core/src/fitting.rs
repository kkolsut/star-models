//! Which model fits the observations (plans O.3, O.5).
//!
//! For each candidate model the folded photometry is fitted at the model's
//! period(s) with free mean, amplitude and phase (linear theory fixes neither,
//! [`crate::lightcurve`]), and χ² of that fit is the photometric term. Optional
//! constraints on T_eff, log L and log g add ((x − x_obs)/σ)² each:
//!
//!   χ² = Σ_i ((m_i − m_fit(t_i; P_model))/σ_i)² + Σ_c ((x_c − x_c,obs)/σ_c)².
//!
//! Which model periods the observed signals are is chosen by the user: the
//! fundamental mode, an overtone, or two modes at once for double-mode data.
//! A model lacking a needed period (not computed or not found) is skipped.
//!
//! Because the χ² of a long time series changes on the scale of a period
//! change P²/T_span, the minimum along a track or a grid is only as good as
//! the sampling of the models in period; no interpolation between models is
//! done.

use serde::{Deserialize, Serialize};

use crate::photometry::{TimeSeries, fit_harmonics};

/// Number of radial modes a model can carry for the fit: fundamental, first and second overtone.
pub const MAX_MODES: usize = 3;

/// An observed value with its error.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Constraint {
    pub value: f64,
    pub sigma: f64,
}

impl Constraint {
    pub fn new(value: f64, sigma: f64) -> Self {
        Self { value, sigma }
    }

    pub fn chi2(&self, x: f64) -> f64 {
        ((x - self.value) / self.sigma).powi(2)
    }

    /// Parse "value:sigma" or "value±sigma".
    pub fn parse(s: &str) -> Result<Self, String> {
        let (v, e) = s
            .split_once(':')
            .or_else(|| s.split_once('±'))
            .or_else(|| s.split_once(','))
            .ok_or_else(|| format!("expected value:sigma, got {s}"))?;
        let value: f64 = v.trim().parse().map_err(|_| format!("bad value in {s}"))?;
        let sigma: f64 = e.trim().parse().map_err(|_| format!("bad sigma in {s}"))?;
        if !(sigma > 0.0) {
            return Err(format!("sigma must be > 0 in {s}"));
        }
        Ok(Self { value, sigma })
    }
}

/// Constraints from other observations.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Constraints {
    /// T_eff [K].
    pub teff: Option<Constraint>,
    /// log₁₀ L/L☉.
    pub log_l: Option<Constraint>,
    /// log₁₀ g [cgs].
    pub log_g: Option<Constraint>,
}

impl Constraints {
    pub fn count(&self) -> usize {
        [self.teff, self.log_l, self.log_g].iter().filter(|c| c.is_some()).count()
    }
}

/// The data and assumptions of a fit.
#[derive(Clone, Debug, Default)]
pub struct FitSetup {
    /// Photometry (errors set; see [`TimeSeries::assign_errors`]).
    pub data: Option<TimeSeries>,
    /// Model modes the observed signals belong to: 0 = fundamental, 1 = first
    /// overtone, … ; two entries for double-mode data.
    pub modes: Vec<usize>,
    /// Harmonics per period in the photometric fit.
    pub harmonics: usize,
    pub constraints: Constraints,
}

impl FitSetup {
    /// Whether there is anything to fit.
    pub fn is_empty(&self) -> bool {
        self.data.is_none() && self.constraints.count() == 0
    }
}

/// What the fit needs of a model.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct ModelPoint {
    pub age_yr: f64,
    /// Current mass [M☉].
    pub mass: f64,
    pub teff: f64,
    /// [L☉]
    pub lum: f64,
    pub log_g: f64,
    /// Periods [d] of the fundamental mode and the first two overtones.
    pub periods_days: [Option<f64>; MAX_MODES],
}

impl ModelPoint {
    pub fn of(m: &crate::StarModel) -> Self {
        let g = &m.globals;
        let mut periods_days = [None; MAX_MODES];
        periods_days[0] = m.pulsation.as_ref().map(|p| p.period_days());
        for (i, o) in m.overtones.iter().take(MAX_MODES - 1).enumerate() {
            periods_days[i + 1] = o.as_ref().map(|p| p.period_days());
        }
        Self { age_yr: g.age_yr, mass: g.mass, teff: g.teff, lum: g.luminosity, log_g: g.log_g, periods_days }
    }
}

/// χ² of one model.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ModelChi2 {
    pub total: f64,
    /// Photometric χ² (0 without data).
    pub photometric: f64,
    /// Sum of the constraint terms.
    pub constraints: f64,
    /// Number of data points plus constraints.
    pub n_data: usize,
    /// Fitted semi-amplitude of the first signal [mag] (NaN without data).
    pub amplitude: f64,
}

/// χ² of a model, or `None` when a needed period is missing or the fit fails.
pub fn model_chi2(setup: &FitSetup, m: &ModelPoint) -> Option<ModelChi2> {
    let c = &setup.constraints;
    let mut cons = 0.0;
    if let Some(k) = c.teff {
        cons += k.chi2(m.teff);
    }
    if let Some(k) = c.log_l {
        cons += k.chi2(m.lum.log10());
    }
    if let Some(k) = c.log_g {
        cons += k.chi2(m.log_g);
    }
    let (phot, n, amp) = match &setup.data {
        Some(ts) => {
            let periods: Option<Vec<f64>> =
                setup.modes.iter().map(|&i| m.periods_days.get(i).copied().flatten()).collect();
            let periods = periods.filter(|p| !p.is_empty())?;
            let fit = fit_harmonics(ts, &periods, setup.harmonics, ts.first_time()).ok()?;
            (fit.chi2, ts.len(), fit.amplitude(0, 1).0)
        }
        None => (0.0, 0, f64::NAN),
    };
    Some(ModelChi2 { total: phot + cons, photometric: phot, constraints: cons, n_data: n + c.count(), amplitude: amp })
}

/// χ² of every model; `None` where it cannot be computed.
pub fn chi2_all(setup: &FitSetup, models: &[ModelPoint]) -> Vec<Option<ModelChi2>> {
    models.iter().map(|m| model_chi2(setup, m)).collect()
}

/// Indices of the models sorted by increasing χ² (models without χ² left out).
pub fn rank(chi2: &[Option<ModelChi2>]) -> Vec<usize> {
    let mut idx: Vec<usize> = (0..chi2.len()).filter(|&i| chi2[i].is_some_and(|c| c.total.is_finite())).collect();
    idx.sort_by(|&a, &b| chi2[a].unwrap().total.total_cmp(&chi2[b].unwrap().total));
    idx
}

/// Range of a quantity among the acceptable models.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Spread {
    pub min: f64,
    pub max: f64,
}

impl Spread {
    fn of(v: impl Iterator<Item = f64>) -> Self {
        let mut s = Self { min: f64::INFINITY, max: f64::NEG_INFINITY };
        for x in v {
            s.min = s.min.min(x);
            s.max = s.max.max(x);
        }
        s
    }
}

/// How degenerate a fit is: the models within Δχ² of the best and the spread
/// of mass, age and Z among them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Degeneracy {
    pub delta_chi2: f64,
    pub count: usize,
    /// Number of distinct grid points (tracks) among them.
    pub tracks: usize,
    pub mass: Spread,
    pub age_yr: Spread,
    pub z: Spread,
}

/// A model of a set of tracks (a grid): track index, model, Z of the track.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TrackModel {
    pub track: usize,
    pub z: f64,
    pub point: ModelPoint,
}

/// Degeneracy among `models` with χ² ≤ χ²_min + `delta_chi2`.
pub fn degeneracy(models: &[TrackModel], chi2: &[Option<ModelChi2>], delta_chi2: f64) -> Option<Degeneracy> {
    let order = rank(chi2);
    let best = chi2[*order.first()?]?.total;
    let ok: Vec<usize> = order.into_iter().take_while(|&i| chi2[i].unwrap().total <= best + delta_chi2).collect();
    let mut tracks: Vec<usize> = ok.iter().map(|&i| models[i].track).collect();
    tracks.sort_unstable();
    tracks.dedup();
    Some(Degeneracy {
        delta_chi2,
        count: ok.len(),
        tracks: tracks.len(),
        mass: Spread::of(ok.iter().map(|&i| models[i].point.mass)),
        age_yr: Spread::of(ok.iter().map(|&i| models[i].point.age_yr)),
        z: Spread::of(ok.iter().map(|&i| models[i].z)),
    })
}

/// Δχ² of a confidence region for `params` parameters jointly at 68.3%
/// (1σ): 1, 2.30, 3.53 for 1, 2, 3 parameters.
pub fn delta_chi2_1sigma(params: usize) -> f64 {
    match params {
        0 | 1 => 1.0,
        2 => 2.30,
        3 => 3.53,
        _ => 4.72,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn point(p: f64, teff: f64) -> ModelPoint {
        ModelPoint {
            age_yr: p * 1e8,
            mass: 2.0,
            teff,
            lum: 20.0,
            log_g: 3.8,
            periods_days: [Some(p), Some(0.773 * p), None],
        }
    }

    fn data(p: f64) -> TimeSeries {
        let time: Vec<f64> = (0..200).map(|i| i as f64 * 0.173).collect();
        let mag = time.iter().map(|t| 0.2 * (std::f64::consts::TAU * t / p).cos()).collect();
        TimeSeries::from_arrays(time, mag, Some(vec![0.01; 200]), "V")
    }

    #[test]
    fn selects_the_matching_period() {
        let models: Vec<ModelPoint> = (0..20).map(|i| point(0.1 + 0.01 * i as f64, 7000.0)).collect();
        let setup = FitSetup {
            data: Some(data(models[7].periods_days[0].unwrap())),
            modes: vec![0],
            harmonics: 1,
            ..Default::default()
        };
        let chi2 = chi2_all(&setup, &models);
        assert_eq!(rank(&chi2)[0], 7);
        assert!(chi2[7].unwrap().photometric < 1e-10);
        // As first overtone instead.
        let setup = FitSetup { modes: vec![1], ..setup };
        let chi2 = chi2_all(&setup, &models);
        assert_ne!(rank(&chi2)[0], 7);
        // Missing second overtone: no χ².
        let setup = FitSetup { modes: vec![2], ..setup };
        assert!(chi2_all(&setup, &models).iter().all(Option::is_none));
    }

    #[test]
    fn constraints_only() {
        let models: Vec<ModelPoint> = (0..5).map(|i| point(0.2, 6000.0 + 500.0 * i as f64)).collect();
        let setup = FitSetup {
            constraints: Constraints { teff: Some(Constraint::new(7000.0, 100.0)), ..Default::default() },
            ..Default::default()
        };
        let chi2 = chi2_all(&setup, &models);
        assert_eq!(rank(&chi2)[0], 2);
        let tm: Vec<TrackModel> =
            models.iter().enumerate().map(|(i, p)| TrackModel { track: i, z: 0.02, point: *p }).collect();
        let d = degeneracy(&tm, &chi2, 30.0).unwrap();
        assert_eq!(d.count, 3);
        assert_eq!(Constraint::parse("7000:120").unwrap(), Constraint::new(7000.0, 120.0));
    }
}
