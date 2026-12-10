//! Observed photometry of a pulsating star (plan O.2): import of a time
//! series, folding, a linear least-squares fit of a harmonic series at given
//! periods, and the generalised Lomb–Scargle periodogram.
//!
//! * Folding: φ = frac((t − T₀)/P).
//! * Fit: m(t) = m₀ + Σ_j Σ_{k=1..H} [a_jk cos 2πk(t − T₀)/P_j + b_jk sin 2πk(t − T₀)/P_j],
//!   weighted by 1/σ²; linear in m₀, a, b for fixed periods, solved by the
//!   normal equations (Cholesky). The first harmonic of each period is
//!   reported as A cos 2π((t − T₀)/P − φ₁) with A = √(a² + b²), 2πφ₁ = atan2(b, a),
//!   errors from the covariance matrix.
//! * Periodogram: the generalised (floating-mean, weighted) Lomb–Scargle
//!   power of Zechmeister & Kürster (2009, A&A 496, 577), eqs. 4–15, between
//!   0 and 1. The highest peak is refined by minimising χ² of the one-harmonic
//!   fit in P; σ_P from the curvature of χ²(P), Δχ² = 1 (errors rescaled by
//!   χ²_ν when the data carry no errors).
//!
//! No file access here: the text is read by the caller.

use serde::{Deserialize, Serialize};

use crate::lightcurve::MAG_PER_LN;

/// What the second column of a time series holds.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum ValueKind {
    /// Magnitudes (errors in magnitudes).
    #[default]
    Magnitude,
    /// Fluxes (any unit; errors in the same unit). Converted to magnitudes,
    /// m = −2.5 log₁₀ f, σ_m = (2.5/ln 10) σ_f/f.
    Flux,
}

/// A photometric time series, in magnitudes.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct TimeSeries {
    /// Band label (free text; the model curves are bolometric).
    pub band: String,
    /// What the input held.
    pub kind: ValueKind,
    /// Time [d] (HJD or BJD as given).
    pub time: Vec<f64>,
    /// Magnitude.
    pub mag: Vec<f64>,
    /// Magnitude errors. Without an error column every error is 1 until
    /// [`TimeSeries::assign_errors`] sets them.
    pub err: Vec<f64>,
    /// Whether the input had an error column.
    pub has_errors: bool,
    /// Lines that held data but could not be used.
    pub skipped: usize,
}

impl TimeSeries {
    pub fn len(&self) -> usize {
        self.time.len()
    }

    pub fn is_empty(&self) -> bool {
        self.time.is_empty()
    }

    /// Time span [d].
    pub fn span_days(&self) -> f64 {
        let lo = self.time.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = self.time.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        (hi - lo).max(0.0)
    }

    /// Earliest time [d].
    pub fn first_time(&self) -> f64 {
        self.time.iter().copied().fold(f64::INFINITY, f64::min)
    }

    /// Weighted mean magnitude.
    pub fn mean(&self) -> f64 {
        let (mut s, mut w) = (0.0, 0.0);
        for (m, e) in self.mag.iter().zip(&self.err) {
            let wi = 1.0 / (e * e);
            s += wi * m;
            w += wi;
        }
        s / w
    }

    /// Set every error to `sigma` (data without an error column).
    pub fn assign_errors(&mut self, sigma: f64) {
        let sigma = if sigma > 0.0 && sigma.is_finite() { sigma } else { 1.0 };
        self.err.iter_mut().for_each(|e| *e = sigma);
    }

    /// A series from arrays (tests, synthetic data).
    pub fn from_arrays(time: Vec<f64>, mag: Vec<f64>, err: Option<Vec<f64>>, band: &str) -> Self {
        let has_errors = err.is_some();
        let err = err.unwrap_or_else(|| vec![1.0; time.len()]);
        Self { band: band.into(), kind: ValueKind::Magnitude, time, mag, err, has_errors, skipped: 0 }
    }
}

/// Parse a time series: one observation per line, columns time, value and
/// optionally error, separated by commas, semicolons, tabs or spaces. Empty
/// lines and lines starting with `#`, `%` or `//` are ignored; lines before
/// the first numeric line are taken as a header. Fluxes are converted to
/// magnitudes; non-positive fluxes and non-positive errors are skipped.
pub fn parse_time_series(text: &str, kind: ValueKind, band: &str) -> Result<TimeSeries, String> {
    let mut ts = TimeSeries { band: band.into(), kind, ..Default::default() };
    let mut columns: Option<usize> = None;
    for line in text.lines() {
        let l = line.trim();
        if l.is_empty() || l.starts_with('#') || l.starts_with('%') || l.starts_with("//") {
            continue;
        }
        let fields: Vec<&str> =
            l.split(|c: char| c == ',' || c == ';' || c.is_whitespace()).filter(|s| !s.is_empty()).collect();
        let nums: Vec<Option<f64>> = fields.iter().take(3).map(|s| s.parse::<f64>().ok()).collect();
        let (Some(&Some(t)), Some(&Some(v))) = (nums.first(), nums.get(1)) else {
            if columns.is_some() {
                ts.skipped += 1;
            }
            continue;
        };
        let e = nums.get(2).copied().flatten();
        let ncol = if e.is_some() { 3 } else { 2 };
        let ncol = *columns.get_or_insert(ncol);
        let e = if ncol == 3 { e } else { None };
        if ncol == 3 && e.is_none() {
            ts.skipped += 1;
            continue;
        }
        let (m, me) = match kind {
            ValueKind::Magnitude => (v, e),
            ValueKind::Flux => {
                if !(v > 0.0) {
                    ts.skipped += 1;
                    continue;
                }
                (-2.5 * v.log10(), e.map(|e| MAG_PER_LN * e / v))
            }
        };
        if !t.is_finite() || !m.is_finite() || me.is_some_and(|e| !(e > 0.0) || !e.is_finite()) {
            ts.skipped += 1;
            continue;
        }
        ts.time.push(t);
        ts.mag.push(m);
        ts.err.push(me.unwrap_or(1.0));
    }
    ts.has_errors = columns == Some(3);
    if ts.len() < 5 {
        return Err(format!("only {} usable observations (at least 5 needed)", ts.len()));
    }
    Ok(ts)
}

/// Phase φ = frac((t − T₀)/P) in [0, 1).
pub fn fold(t: f64, period_days: f64, t0: f64) -> f64 {
    ((t - t0) / period_days).rem_euclid(1.0)
}

/// Least-squares fit of a harmonic series at fixed periods.
#[derive(Clone, Debug, Default)]
pub struct HarmonicFit {
    pub periods_days: Vec<f64>,
    pub harmonics: usize,
    pub t0: f64,
    /// m₀, then (a, b) for each period j and harmonic k = 1..H.
    pub coef: Vec<f64>,
    /// Covariance matrix of `coef` (row-major), for the errors as given.
    pub cov: Vec<f64>,
    pub chi2: f64,
    /// Degrees of freedom N − (1 + 2 n_P H).
    pub dof: usize,
    /// Observed minus fitted, in data order.
    pub residuals: Vec<f64>,
}

impl HarmonicFit {
    pub fn mean(&self) -> f64 {
        self.coef[0]
    }

    pub fn chi2_nu(&self) -> f64 {
        if self.dof > 0 { self.chi2 / self.dof as f64 } else { f64::NAN }
    }

    fn n_par(&self) -> usize {
        self.coef.len()
    }

    fn index(&self, j: usize, k: usize) -> usize {
        1 + 2 * (j * self.harmonics + (k - 1))
    }

    /// Semi-amplitude A of harmonic k of period j and its error.
    pub fn amplitude(&self, j: usize, k: usize) -> (f64, f64) {
        let i = self.index(j, k);
        let (a, b) = (self.coef[i], self.coef[i + 1]);
        let n = self.n_par();
        let (vaa, vbb, vab) = (self.cov[i * n + i], self.cov[(i + 1) * n + i + 1], self.cov[i * n + i + 1]);
        let amp = a.hypot(b);
        let var = (a * a * vaa + b * b * vbb + 2.0 * a * b * vab) / (amp * amp).max(f64::MIN_POSITIVE);
        (amp, var.max(0.0).sqrt())
    }

    /// Phase φ_k [cycles of harmonic k, in [0, 1)] of harmonic k of period j,
    /// term A cos 2π(k(t − T₀)/P − φ_k), and its error.
    pub fn phase(&self, j: usize, k: usize) -> (f64, f64) {
        let i = self.index(j, k);
        let (a, b) = (self.coef[i], self.coef[i + 1]);
        let n = self.n_par();
        let (vaa, vbb, vab) = (self.cov[i * n + i], self.cov[(i + 1) * n + i + 1], self.cov[i * n + i + 1]);
        let a2 = (a * a + b * b).max(f64::MIN_POSITIVE);
        let var = (b * b * vaa + a * a * vbb - 2.0 * a * b * vab) / (a2 * a2);
        let phi = (b.atan2(a) / std::f64::consts::TAU).rem_euclid(1.0);
        (phi, var.max(0.0).sqrt() / std::f64::consts::TAU)
    }

    /// Fitted magnitude at time t.
    pub fn eval(&self, t: f64) -> f64 {
        let mut m = self.coef[0];
        for (j, p) in self.periods_days.iter().enumerate() {
            for k in 1..=self.harmonics {
                let arg = std::f64::consts::TAU * k as f64 * (t - self.t0) / p;
                let i = self.index(j, k);
                m += self.coef[i] * arg.cos() + self.coef[i + 1] * arg.sin();
            }
        }
        m
    }

    /// Fitted magnitude at phase φ of period j alone (mean plus the harmonics of j).
    pub fn eval_phase(&self, j: usize, phase: f64) -> f64 {
        let mut m = self.coef[0];
        for k in 1..=self.harmonics {
            let arg = std::f64::consts::TAU * k as f64 * phase;
            let i = self.index(j, k);
            m += self.coef[i] * arg.cos() + self.coef[i + 1] * arg.sin();
        }
        m
    }

    /// Peak-to-peak amplitude of the fitted curve of period j [mag].
    pub fn peak_to_peak(&self, j: usize) -> f64 {
        let v: Vec<f64> = (0..400).map(|i| self.eval_phase(j, i as f64 / 400.0)).collect();
        v.iter().copied().fold(f64::MIN, f64::max) - v.iter().copied().fold(f64::MAX, f64::min)
    }
}

/// Solve the symmetric positive-definite system A x = b in place by Cholesky;
/// returns the inverse of A as well. `None` when A is singular.
fn cholesky_solve_inverse(a: &[f64], b: &[f64], n: usize) -> Option<(Vec<f64>, Vec<f64>)> {
    let mut l = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = a[i * n + j];
            for k in 0..j {
                s -= l[i * n + k] * l[j * n + k];
            }
            if i == j {
                if !(s > 1e-300) {
                    return None;
                }
                l[i * n + i] = s.sqrt();
            } else {
                l[i * n + j] = s / l[j * n + j];
            }
        }
    }
    let solve = |rhs: &[f64]| -> Vec<f64> {
        let mut y = rhs.to_vec();
        for i in 0..n {
            for k in 0..i {
                y[i] -= l[i * n + k] * y[k];
            }
            y[i] /= l[i * n + i];
        }
        for i in (0..n).rev() {
            for k in i + 1..n {
                y[i] -= l[k * n + i] * y[k];
            }
            y[i] /= l[i * n + i];
        }
        y
    };
    let x = solve(b);
    let mut inv = vec![0.0; n * n];
    let mut e = vec![0.0; n];
    for c in 0..n {
        e.iter_mut().for_each(|v| *v = 0.0);
        e[c] = 1.0;
        let col = solve(&e);
        for r in 0..n {
            inv[r * n + c] = col[r];
        }
    }
    Some((x, inv))
}

/// Fit mean, amplitudes and phases at fixed periods [d] with `harmonics`
/// harmonics each (≥ 1), weighted by the errors of the series.
pub fn fit_harmonics(ts: &TimeSeries, periods_days: &[f64], harmonics: usize, t0: f64) -> Result<HarmonicFit, String> {
    let harmonics = harmonics.max(1);
    if periods_days.is_empty() || periods_days.iter().any(|p| !(*p > 0.0) || !p.is_finite()) {
        return Err("the periods must be positive".into());
    }
    let n_par = 1 + 2 * periods_days.len() * harmonics;
    if ts.len() <= n_par {
        return Err(format!("{} observations are too few for {n_par} parameters", ts.len()));
    }
    let mut ata = vec![0.0; n_par * n_par];
    let mut atb = vec![0.0; n_par];
    let mut row = vec![0.0; n_par];
    let fill = |t: f64, row: &mut [f64]| {
        row[0] = 1.0;
        let mut i = 1;
        for p in periods_days {
            let (s1, c1) = (std::f64::consts::TAU * (t - t0) / p).sin_cos();
            let (mut s, mut c) = (s1, c1);
            for _ in 0..harmonics {
                row[i] = c;
                row[i + 1] = s;
                i += 2;
                (s, c) = (s * c1 + c * s1, c * c1 - s * s1);
            }
        }
    };
    for i in 0..ts.len() {
        fill(ts.time[i], &mut row);
        let w = 1.0 / (ts.err[i] * ts.err[i]);
        for r in 0..n_par {
            atb[r] += w * row[r] * ts.mag[i];
            for c in 0..=r {
                ata[r * n_par + c] += w * row[r] * row[c];
            }
        }
    }
    for r in 0..n_par {
        for c in r + 1..n_par {
            ata[r * n_par + c] = ata[c * n_par + r];
        }
    }
    let (coef, cov) = cholesky_solve_inverse(&ata, &atb, n_par)
        .ok_or("the fit is singular (periods too close, or too few distinct phases)")?;
    let mut residuals = Vec::with_capacity(ts.len());
    let mut chi2 = 0.0;
    for i in 0..ts.len() {
        fill(ts.time[i], &mut row);
        let model: f64 = row.iter().zip(&coef).map(|(r, c)| r * c).sum();
        let res = ts.mag[i] - model;
        chi2 += (res / ts.err[i]).powi(2);
        residuals.push(res);
    }
    Ok(HarmonicFit {
        periods_days: periods_days.to_vec(),
        harmonics,
        t0,
        coef,
        cov,
        chi2,
        dof: ts.len() - n_par,
        residuals,
    })
}

/// Frequency grid of the periodogram.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PeriodogramOptions {
    /// Lowest and highest frequency [d⁻¹]; `None` chooses from the data:
    /// 0.5/T_span and min(0.5/median Δt, 50 d⁻¹).
    pub f_min: Option<f64>,
    pub f_max: Option<f64>,
    /// Frequency step as a fraction of 1/T_span.
    pub oversampling: f64,
    /// Largest number of frequencies (the step is widened beyond it).
    pub max_freqs: usize,
}

impl Default for PeriodogramOptions {
    fn default() -> Self {
        Self { f_min: None, f_max: None, oversampling: 10.0, max_freqs: 300_000 }
    }
}

#[derive(Clone, Debug, Default)]
pub struct Periodogram {
    /// Frequency [d⁻¹].
    pub freq: Vec<f64>,
    /// Normalised power, 0–1.
    pub power: Vec<f64>,
    /// Refined best period [d] and its error.
    pub best_period: f64,
    pub best_period_err: f64,
    /// Power at the best frequency.
    pub best_power: f64,
}

/// Generalised Lomb–Scargle power at frequencies f₀ + i Δf, i < n.
fn gls_power(ts: &TimeSeries, f0: f64, df: f64, n: usize) -> Vec<f64> {
    let wsum: f64 = ts.err.iter().map(|e| 1.0 / (e * e)).sum();
    let w: Vec<f64> = ts.err.iter().map(|e| 1.0 / (e * e) / wsum).collect();
    let tref = ts.first_time();
    let ybar: f64 = w.iter().zip(&ts.mag).map(|(w, y)| w * y).sum();
    let yy: f64 = w.iter().zip(&ts.mag).map(|(w, y)| w * (y - ybar).powi(2)).sum();
    let m = ts.len();
    // cos/sin of 2π f t by rotation from f₀ (re-seeded every 1000 steps).
    let mut c = vec![0.0; m];
    let mut s = vec![0.0; m];
    let mut dc = vec![0.0; m];
    let mut ds = vec![0.0; m];
    for i in 0..m {
        let t = ts.time[i] - tref;
        (ds[i], dc[i]) = (std::f64::consts::TAU * df * t).sin_cos();
    }
    let mut out = Vec::with_capacity(n);
    for k in 0..n {
        if k % 1000 == 0 {
            let f = f0 + k as f64 * df;
            for i in 0..m {
                (s[i], c[i]) = (std::f64::consts::TAU * f * (ts.time[i] - tref)).sin_cos();
            }
        }
        let (mut sc, mut ss, mut yc, mut ys, mut ccs, mut scs) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        for i in 0..m {
            let (wi, ci, si) = (w[i], c[i], s[i]);
            let y = ts.mag[i] - ybar;
            sc += wi * ci;
            ss += wi * si;
            yc += wi * y * ci;
            ys += wi * y * si;
            ccs += wi * ci * ci;
            scs += wi * ci * si;
        }
        let cc = ccs - sc * sc;
        let sss = (1.0 - ccs) - ss * ss;
        let cs = scs - sc * ss;
        let d = cc * sss - cs * cs;
        let p = if d > 0.0 && yy > 0.0 { (sss * yc * yc + cc * ys * ys - 2.0 * cs * yc * ys) / (yy * d) } else { 0.0 };
        out.push(p.clamp(0.0, 1.0));
        for i in 0..m {
            (c[i], s[i]) = (c[i] * dc[i] - s[i] * ds[i], s[i] * dc[i] + c[i] * ds[i]);
        }
    }
    out
}

/// Median time step [d].
fn median_step(ts: &TimeSeries) -> f64 {
    let mut t = ts.time.clone();
    t.sort_by(f64::total_cmp);
    let mut d: Vec<f64> = t.windows(2).map(|w| w[1] - w[0]).filter(|d| *d > 0.0).collect();
    if d.is_empty() {
        return 1.0;
    }
    d.sort_by(f64::total_cmp);
    d[d.len() / 2]
}

/// χ² of the one-harmonic fit at period p (∞ when it fails).
fn chi2_at(ts: &TimeSeries, p: f64, harmonics: usize) -> f64 {
    fit_harmonics(ts, &[p], harmonics, ts.first_time()).map(|f| f.chi2).unwrap_or(f64::INFINITY)
}

/// Minimise χ²(P) of the fit with `harmonics` harmonics around `p0`, within
/// ±`half_width`, by golden-section search; returns P and σ_P from the
/// curvature (Δχ² = 1, errors rescaled by χ²_ν without an error column).
pub fn refine_period(ts: &TimeSeries, p0: f64, half_width: f64, harmonics: usize) -> (f64, f64) {
    let (mut a, mut b) = (p0 - half_width, p0 + half_width);
    let g = 0.5 * (5f64.sqrt() - 1.0);
    let mut x1 = b - g * (b - a);
    let mut x2 = a + g * (b - a);
    let (mut f1, mut f2) = (chi2_at(ts, x1, harmonics), chi2_at(ts, x2, harmonics));
    for _ in 0..80 {
        if f1 < f2 {
            b = x2;
            x2 = x1;
            f2 = f1;
            x1 = b - g * (b - a);
            f1 = chi2_at(ts, x1, harmonics);
        } else {
            a = x1;
            x1 = x2;
            f1 = f2;
            x2 = a + g * (b - a);
            f2 = chi2_at(ts, x2, harmonics);
        }
        if (b - a).abs() < 1e-13 * p0 {
            break;
        }
    }
    let p = 0.5 * (a + b);
    let fit = fit_harmonics(ts, &[p], harmonics, ts.first_time());
    let scale = match (&fit, ts.has_errors) {
        (Ok(f), false) => f.chi2_nu().max(f64::MIN_POSITIVE),
        _ => 1.0,
    };
    // Curvature from a step where χ² changes by O(1): h ~ σ_P estimate.
    let mut h = 1e-4 * half_width;
    let c0 = chi2_at(ts, p, harmonics);
    let mut sigma = f64::NAN;
    for _ in 0..40 {
        let d2 = (chi2_at(ts, p + h, harmonics) - 2.0 * c0 + chi2_at(ts, p - h, harmonics)) / (h * h);
        if d2 > 0.0 {
            sigma = (2.0 * scale / d2).sqrt();
            if (0.1..10.0).contains(&(h / sigma)) {
                break;
            }
            h = sigma;
        } else {
            h *= 4.0;
        }
    }
    (p, sigma)
}

/// Generalised Lomb–Scargle periodogram; the highest peak is refined (see
/// [`refine_period`]).
pub fn periodogram(ts: &TimeSeries, opts: &PeriodogramOptions) -> Result<Periodogram, String> {
    let span = ts.span_days();
    if !(span > 0.0) {
        return Err("the observations span no time".into());
    }
    let f_min = opts.f_min.unwrap_or(0.5 / span).max(1e-6);
    let f_max = opts.f_max.unwrap_or_else(|| (0.5 / median_step(ts)).min(50.0)).max(f_min * 1.01);
    let mut df = 1.0 / (opts.oversampling.max(1.0) * span);
    let mut n = ((f_max - f_min) / df).ceil() as usize + 1;
    if n > opts.max_freqs.max(10) {
        n = opts.max_freqs.max(10);
        df = (f_max - f_min) / (n - 1) as f64;
    }
    let power = gls_power(ts, f_min, df, n);
    let freq: Vec<f64> = (0..n).map(|i| f_min + i as f64 * df).collect();
    let (ibest, &pbest) = power.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1)).ok_or("no frequencies")?;
    let fbest = freq[ibest];
    let p0 = 1.0 / fbest;
    // ±1 frequency step around the peak.
    let half = p0 * p0 * df;
    let (best_period, best_period_err) = refine_period(ts, p0, half, 1);
    Ok(Periodogram { freq, power, best_period, best_period_err, best_power: pbest })
}

/// Periodogram of the data. Without an error column, every error is first set
/// to the rms residual of a fit with `harmonics` harmonics at the best period
/// of the periodogram (so χ²_ν = 1 there by construction), and the best period
/// is refined again with those errors.
pub fn analyse(ts: &mut TimeSeries, opts: &PeriodogramOptions, harmonics: usize) -> Result<Periodogram, String> {
    let mut pg = periodogram(ts, opts)?;
    if !ts.has_errors {
        let fit = fit_harmonics(ts, &[pg.best_period], harmonics, ts.first_time())?;
        ts.assign_errors(fit.chi2_nu().sqrt());
        let df = 1.0 / (opts.oversampling.max(1.0) * ts.span_days());
        let p0 = pg.best_period;
        (pg.best_period, pg.best_period_err) = refine_period(ts, p0, p0 * p0 * df, 1);
    }
    Ok(pg)
}

/// The strongest period left after prewhitening: the fit with `harmonics`
/// harmonics at `period` is subtracted and the periodogram of the residuals
/// taken (for double-mode stars). Returns the period, its error and the power.
pub fn prewhitened_peak(
    ts: &TimeSeries,
    period: f64,
    harmonics: usize,
    opts: &PeriodogramOptions,
) -> Result<(f64, f64, f64), String> {
    let fit = fit_harmonics(ts, &[period], harmonics, ts.first_time())?;
    let res = TimeSeries { mag: fit.residuals.clone(), ..ts.clone() };
    let pg = periodogram(&res, opts)?;
    Ok((pg.best_period, pg.best_period_err, pg.best_power))
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// Deterministic normal deviates (xorshift + Box–Muller).
    pub struct Rng(u64);
    impl Rng {
        pub fn new(seed: u64) -> Self {
            Self(seed.max(1))
        }
        pub fn uniform(&mut self) -> f64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }
        pub fn normal(&mut self) -> f64 {
            let u1 = self.uniform().max(1e-300);
            let u2 = self.uniform();
            (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
        }
    }

    fn synthetic(p: f64, amp: f64, phi: f64, sigma: f64, n: usize, seed: u64) -> TimeSeries {
        let mut rng = Rng::new(seed);
        let t0 = 2_460_000.0;
        let mut time: Vec<f64> = (0..n).map(|_| t0 + 120.0 * rng.uniform()).collect();
        time.sort_by(f64::total_cmp);
        let mag: Vec<f64> = time
            .iter()
            .map(|t| 8.0 + amp * (std::f64::consts::TAU * ((t - t0) / p - phi)).cos() + sigma * rng.normal())
            .collect();
        TimeSeries::from_arrays(time, mag, Some(vec![sigma; n]), "V")
    }

    #[test]
    fn parse_formats() {
        let text = "# star\nHJD mag err\n2460000.1, 8.10, 0.01\n2460000.2 8.20 0.01\n2460000.3;8.3;0.02\n\
                    2460000.4\t8.1\t0.01\nbad line\n2460000.5 8.0 0.01\n";
        let ts = parse_time_series(text, ValueKind::Magnitude, "V").unwrap();
        assert_eq!(ts.len(), 5);
        assert!(ts.has_errors);
        assert_eq!(ts.skipped, 1);
        let flux = "1 100\n2 200\n3 50\n4 -1\n5 100\n6 100\n";
        let ts = parse_time_series(flux, ValueKind::Flux, "TESS").unwrap();
        assert_eq!(ts.len(), 5);
        assert!(!ts.has_errors);
        assert!((ts.mag[1] - (-2.5 * 200f64.log10())).abs() < 1e-12);
    }

    #[test]
    fn folding() {
        assert!((fold(10.25, 1.0, 0.0) - 0.25).abs() < 1e-12);
        assert!((fold(-0.25, 1.0, 0.0) - 0.75).abs() < 1e-12);
    }

    /// A noisy sinusoid: the periodogram and the fit recover P, A and φ within
    /// three standard errors.
    #[test]
    fn recovers_sinusoid() {
        let (p, amp, phi, sigma) = (0.734_21, 0.31, 0.2, 0.02);
        let ts = synthetic(p, amp, phi, sigma, 400, 7);
        let pg = periodogram(&ts, &PeriodogramOptions::default()).unwrap();
        assert!(
            (pg.best_period - p).abs() < 3.0 * pg.best_period_err,
            "P = {} ± {}",
            pg.best_period,
            pg.best_period_err
        );
        assert!(pg.best_period_err < 1e-4 && pg.best_power > 0.9);
        let fit = fit_harmonics(&ts, &[pg.best_period], 1, 2_460_000.0).unwrap();
        let (a, sa) = fit.amplitude(0, 1);
        let (ph, sph) = fit.phase(0, 1);
        assert!((a - amp).abs() < 3.0 * sa, "A = {a} ± {sa}");
        let dphi = (ph - phi + 0.5).rem_euclid(1.0) - 0.5;
        // The phase error includes that of the period over the time span.
        let s_tot = sph.hypot(pg.best_period_err * 120.0 / (p * p));
        assert!(dphi.abs() < 3.0 * s_tot, "φ = {ph} ± {s_tot}");
        assert!((fit.chi2_nu() - 1.0).abs() < 0.25, "χ²_ν = {}", fit.chi2_nu());
    }

    #[test]
    fn two_periods() {
        let mut ts = synthetic(0.5, 0.2, 0.1, 0.01, 500, 3);
        let p1 = 0.5 * 0.7728;
        for (t, m) in ts.time.iter().zip(ts.mag.iter_mut()) {
            *m += 0.1 * (std::f64::consts::TAU * (t / p1 - 0.3)).cos();
        }
        let pg = periodogram(&ts, &PeriodogramOptions::default()).unwrap();
        assert!((pg.best_period - 0.5).abs() < 1e-4);
        let (p2, _, _) = prewhitened_peak(&ts, pg.best_period, 1, &PeriodogramOptions::default()).unwrap();
        assert!((p2 - p1).abs() < 1e-4, "{p2}");
        let fit = fit_harmonics(&ts, &[0.5, p1], 1, 0.0).unwrap();
        assert!((fit.amplitude(1, 1).0 - 0.1).abs() < 0.005);
        assert!((fit.chi2_nu() - 1.0).abs() < 0.3);
    }
}
