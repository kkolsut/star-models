//! Light curve of the shown model and observed photometry (plans O.1–O.3).
//!
//! * Synthetic bolometric light and radial-velocity curve of the radial
//!   mode(s) of the shown model over phase 0–2. The modes are recomputed on
//!   a background thread when the model changes (δP/P is not kept with the
//!   models of a run).
//! * Observed photometry: import, folding at the model period, harmonic fit,
//!   Lomb–Scargle periodogram (on a background thread).
//! * Fit along the evolution track: χ² against age, best model, Petersen diagram.

use std::sync::Arc;
use std::sync::mpsc::{Receiver, TryRecvError, channel};

use egui::{Color32, RichText};
use egui_plot::{Legend, Line, MarkerShape, Plot, PlotPoints, Points, VLine};
use stellar_core::fitting::{Constraint, Constraints, FitSetup, ModelChi2, chi2_all, rank};
use stellar_core::lightcurve::{Component, SurfaceResponse, light_curve, mode_of, phase_grid};
use stellar_core::photometry::{
    HarmonicFit, Periodogram, PeriodogramOptions, TimeSeries, ValueKind, analyse, fit_harmonics, fold,
    parse_time_series, prewhitened_peak,
};
use stellar_core::{StarModel, fmt_age};

use super::ViewCtx;
use crate::evolution::fmt_period;
use crate::theme;

/// Radial modes offered: fundamental and two overtones.
const N_MODES: usize = 3;

fn mode_name(n: usize) -> &'static str {
    match n {
        0 => "fundamental",
        1 => "1st overtone",
        _ => "2nd overtone",
    }
}

#[derive(Clone, Copy, PartialEq)]
struct ModelKey {
    model: usize,
    age: u64,
}

type Responses = Vec<Result<SurfaceResponse, String>>;

/// Imported observations with their periodogram.
pub struct Observations {
    pub name: String,
    pub ts: TimeSeries,
    pub periodogram: Periodogram,
    /// Strongest period after prewhitening the first one (period, error, power).
    pub second: Option<(f64, f64, f64)>,
}

/// Which model modes the observed signal(s) are.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ObsModes {
    Fundamental,
    FirstOvertone,
    SecondOvertone,
    /// Double-mode: fundamental and first overtone.
    DoubleF1,
}

impl ObsModes {
    const ALL: [ObsModes; 4] =
        [ObsModes::Fundamental, ObsModes::FirstOvertone, ObsModes::SecondOvertone, ObsModes::DoubleF1];

    fn modes(self) -> Vec<usize> {
        match self {
            ObsModes::Fundamental => vec![0],
            ObsModes::FirstOvertone => vec![1],
            ObsModes::SecondOvertone => vec![2],
            ObsModes::DoubleF1 => vec![0, 1],
        }
    }

    fn label(self) -> &'static str {
        match self {
            ObsModes::Fundamental => "fundamental",
            ObsModes::FirstOvertone => "1st overtone",
            ObsModes::SecondOvertone => "2nd overtone",
            ObsModes::DoubleF1 => "double-mode F + 1O",
        }
    }
}

/// An optional constraint in the UI.
#[derive(Clone, Copy, PartialEq)]
struct UiConstraint {
    on: bool,
    value: f64,
    sigma: f64,
}

impl UiConstraint {
    fn get(&self) -> Option<Constraint> {
        (self.on && self.sigma > 0.0).then(|| Constraint::new(self.value, self.sigma))
    }
}

#[derive(Clone, Copy, PartialEq)]
struct TrackKey {
    len: usize,
    first: u64,
    last: u64,
    version: u64,
}

pub struct LightCurveState {
    /// Mode of the curve and an optional second mode.
    primary: usize,
    second: Option<usize>,
    /// Bolometric semi-amplitude [mag] and phase of maximum radius [cycles] per mode.
    amp: [f64; 2],
    phase0: [f64; 2],
    p_factor: f64,
    computed: Option<(ModelKey, Responses)>,
    pending: Option<(ModelKey, Receiver<Responses>)>,
    // Observations (kept for the session, whatever model is shown).
    pub obs: Option<Observations>,
    import_kind: ValueKind,
    import_band: String,
    importing: Option<(String, Receiver<Result<Observations, String>>)>,
    import_error: Option<String>,
    harmonics: usize,
    obs_modes: ObsModes,
    teff: UiConstraint,
    log_l: UiConstraint,
    log_g: UiConstraint,
    /// Bumped whenever the fit setup changes.
    version: u64,
    last_setup: Option<(ObsModes, usize, [UiConstraint; 3], usize)>,
    track_fit: Option<(TrackKey, Vec<Option<ModelChi2>>)>,
}

impl Default for LightCurveState {
    fn default() -> Self {
        let c = |value, sigma| UiConstraint { on: false, value, sigma };
        Self {
            primary: 0,
            second: None,
            amp: [0.2, 0.1],
            phase0: [0.0, 0.0],
            p_factor: stellar_core::lightcurve::P_FACTOR_DEFAULT,
            computed: None,
            pending: None,
            obs: None,
            import_kind: ValueKind::Magnitude,
            import_band: "V".into(),
            importing: None,
            import_error: None,
            harmonics: 1,
            obs_modes: ObsModes::Fundamental,
            teff: c(7000.0, 150.0),
            log_l: c(1.3, 0.05),
            log_g: c(3.8, 0.1),
            version: 0,
            last_setup: None,
            track_fit: None,
        }
    }
}

pub enum LightCurveAction {
    /// Show the model of the run closest to this age.
    SelectAge(f64),
    /// Save a CSV file (name, content).
    Export(String, String),
}

impl LightCurveState {
    /// The fit setup from the observations and the settings (plans O.3, O.5).
    pub fn setup(&self) -> FitSetup {
        FitSetup {
            data: self.obs.as_ref().map(|o| o.ts.clone()),
            modes: self.obs_modes.modes(),
            harmonics: self.harmonics,
            constraints: Constraints { teff: self.teff.get(), log_l: self.log_l.get(), log_g: self.log_g.get() },
        }
    }

    /// A number that changes whenever [`Self::setup`] changes.
    pub fn setup_version(&self) -> u64 {
        self.version
    }

    fn track_setup_changed(&mut self) {
        let obs_len = self.obs.as_ref().map(|o| o.ts.len()).unwrap_or(0);
        let now = (self.obs_modes, self.harmonics, [self.teff, self.log_l, self.log_g], obs_len);
        if self.last_setup != Some(now) {
            self.last_setup = Some(now);
            self.version += 1;
        }
    }
}

fn compute_modes(model: &StarModel) -> Responses {
    (0..N_MODES).map(|n| mode_of(model, n).and_then(|m| SurfaceResponse::of(model, &m))).collect()
}

fn warning(dark: bool) -> Color32 {
    if dark { Color32::from_rgb(240, 170, 70) } else { Color32::from_rgb(170, 90, 0) }
}

/// Read and analyse a file on a background thread.
fn start_import(state: &mut LightCurveState, ctx: &egui::Context) {
    let Some(path) = rfd::FileDialog::new().add_filter("time series", &["txt", "csv", "dat", "tsv"]).pick_file() else {
        return;
    };
    let (tx, rx) = channel();
    let (kind, band) = (state.import_kind, state.import_band.clone());
    let harmonics = state.harmonics;
    let name = path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let ctx = ctx.clone();
    let name2 = name.clone();
    std::thread::spawn(move || {
        let result = std::fs::read_to_string(&path)
            .map_err(|e| format!("could not read {}: {e}", path.display()))
            .and_then(|text| parse_time_series(&text, kind, &band))
            .and_then(|mut ts| {
                let opts = PeriodogramOptions::default();
                let pg = analyse(&mut ts, &opts, harmonics)?;
                let second = prewhitened_peak(&ts, pg.best_period, harmonics, &opts).ok();
                Ok(Observations { name: name2, ts, periodogram: pg, second })
            });
        let _ = tx.send(result);
        ctx.request_repaint();
    });
    state.importing = Some((name, rx));
    state.import_error = None;
}

pub fn show(
    ui: &mut egui::Ui,
    v: &ViewCtx<'_>,
    state: &mut LightCurveState,
    run_points: Option<&[crate::evolution::TrackPoint]>,
) -> Option<LightCurveAction> {
    let dark = v.dark;
    let model = v.model;
    let key = ModelKey { model: Arc::as_ptr(model) as usize, age: model.globals.age_yr.to_bits() };
    if let Some((_, rx)) = &state.pending {
        match rx.try_recv() {
            Ok(done) => {
                let (k, _) = state.pending.take().unwrap();
                state.computed = Some((k, done));
            }
            Err(TryRecvError::Disconnected) => state.pending = None,
            Err(TryRecvError::Empty) => {}
        }
    }
    let up_to_date = state.computed.as_ref().is_some_and(|(k, _)| *k == key);
    if !up_to_date && state.pending.is_none() {
        let (tx, rx) = channel();
        let m = model.clone();
        let ctx = ui.ctx().clone();
        std::thread::spawn(move || {
            let _ = tx.send(compute_modes(&m));
            ctx.request_repaint();
        });
        state.pending = Some((key, rx));
    }
    if let Some((name, rx)) = &state.importing {
        match rx.try_recv() {
            Ok(Ok(obs)) => {
                state.obs = Some(obs);
                state.importing = None;
            }
            Ok(Err(e)) => {
                state.import_error = Some(format!("{name}: {e}"));
                state.importing = None;
            }
            Err(TryRecvError::Disconnected) => state.importing = None,
            Err(TryRecvError::Empty) => {}
        }
    }
    state.track_setup_changed();
    let mut action = None;

    egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
        ui.add(
            egui::Label::new(
                RichText::new(
                    "Linear adiabatic radial modes: δL/L = 2ξ + 4δT_eff/T_eff with δT_eff/T_eff = ∇_ad δP/P at the \
                     surface. Amplitude and zero phase are free (linear theory fixes neither); the curve is a \
                     sinusoid per mode, bolometric, and has no phase lag between light and radius (the real outer \
                     layers are non-adiabatic).",
                )
                .color(theme::secondary(dark)),
            )
            .wrap(),
        );
        let Some((_, responses)) = &state.computed else {
            ui.spinner();
            return;
        };
        let responses = responses.clone();
        curve_section(ui, state, &responses, up_to_date, dark);
        ui.separator();
        observations_section(ui, state, &responses, dark, &mut action);
        if let Some(track) = run_points {
            ui.separator();
            track_section(ui, state, track, model, dark, &mut action);
        }
    });
    action
}

/// Mode controls and the synthetic light and radial-velocity curves.
fn curve_section(ui: &mut egui::Ui, state: &mut LightCurveState, responses: &Responses, up_to_date: bool, dark: bool) {
    ui.horizontal_wrapped(|ui| {
        ui.label(RichText::new("Synthetic curve").strong());
        ui.label("mode:");
        for n in 0..N_MODES {
            ui.radio_value(&mut state.primary, n, mode_name(n));
        }
        ui.separator();
        ui.label("second mode:");
        ui.radio_value(&mut state.second, None, "none");
        for n in 0..N_MODES {
            if n != state.primary {
                ui.radio_value(&mut state.second, Some(n), mode_name(n));
            }
        }
        if state.second == Some(state.primary) {
            state.second = None;
        }
        if !up_to_date {
            ui.spinner();
        }
    });
    ui.horizontal_wrapped(|ui| {
        ui.label(format!("{}: A_bol", mode_name(state.primary)));
        ui.add(egui::DragValue::new(&mut state.amp[0]).range(0.0..=2.0).speed(0.005).suffix(" mag"));
        ui.label("max. radius at φ");
        ui.add(egui::DragValue::new(&mut state.phase0[0]).range(0.0..=1.0).speed(0.005));
        if let Some(n) = state.second {
            ui.separator();
            ui.label(format!("{}: A_bol", mode_name(n)));
            ui.add(egui::DragValue::new(&mut state.amp[1]).range(0.0..=2.0).speed(0.005).suffix(" mag"));
            ui.label("φ");
            ui.add(egui::DragValue::new(&mut state.phase0[1]).range(0.0..=1.0).speed(0.005));
        }
        ui.separator();
        ui.label("projection factor p");
        ui.add(egui::DragValue::new(&mut state.p_factor).range(1.0..=1.6).speed(0.005))
            .on_hover_text("v_rad = −(dR/dt)/p; p ≈ 1.36 for Cepheids (Nardetto et al. 2004)");
    });
    let mut comps = Vec::new();
    let wanted: Vec<(usize, usize)> = std::iter::once((state.primary, 0)).chain(state.second.map(|n| (n, 1))).collect();
    for (n, slot) in wanted {
        match &responses[n] {
            Ok(r) => {
                let xi = r.xi_for_magnitude(state.amp[slot]);
                ui.label(format!(
                    "{}: P = {} ({:.6} d), P/P₀ = {}; per unit ξ = δR/R: δL/L = {:.2}, δT_eff/T_eff = {:.2} (∇_ad = {:.3}); \
                     A_bol = {:.3} mag needs ξ = {:.4}, 2K = {:.1} km/s",
                    mode_name(n),
                    fmt_period(r.period_days()),
                    r.period_days(),
                    responses[0].as_ref().map(|f| format!("{:.4}", r.period_s / f.period_s)).unwrap_or("–".into()),
                    r.dl,
                    r.dteff,
                    r.nabla_ad,
                    state.amp[slot],
                    xi,
                    2.0 * xi * r.velocity_per_xi_km_s() / state.p_factor
                ));
                comps.push(Component { response: *r, xi_amp: xi, phase0: state.phase0[slot] });
            }
            Err(e) => {
                ui.label(RichText::new(format!("{}: not found ({e})", mode_name(n))).color(warning(dark)));
            }
        }
    }
    let Some(first) = comps.first() else { return };
    let p_ref = first.response.period_s;
    let pts = light_curve(&comps, p_ref, &phase_grid(0.0, 2.0, 401), state.p_factor);
    // Folded observations at the period of the curve's first mode.
    let p_days = p_ref / 86400.0;
    let folded: Option<(Vec<[f64; 2]>, HarmonicFit)> = state.obs.as_ref().and_then(|o| {
        let t0 = o.ts.first_time();
        let fit = fit_harmonics(&o.ts, &[p_days], state.harmonics, t0).ok()?;
        let mut pts = Vec::with_capacity(2 * o.ts.len());
        for (t, m) in o.ts.time.iter().zip(&o.ts.mag) {
            let ph = fold(*t, p_days, t0);
            pts.push([ph, m - fit.mean()]);
            pts.push([ph + 1.0, m - fit.mean()]);
        }
        Some((pts, fit))
    });
    let h = 260.0;
    let w = (ui.available_width() - 20.0) / 2.0;
    ui.horizontal(|ui| {
        ui.vertical(|ui| {
            ui.label("Bolometric magnitude Δm (brighter up)");
            Plot::new("lc_mag")
                .height(h)
                .width(w)
                .invert_y(true)
                .legend(Legend::default())
                .x_axis_label("phase")
                .y_axis_label("Δm [mag]")
                .include_x(0.0)
                .include_x(2.0)
                .show(ui, |pu| {
                    if let Some((obs, fit)) = &folded {
                        pu.points(
                            Points::new("observed − mean, folded at P_model", PlotPoints::from(obs.clone()))
                                .radius(1.5)
                                .color(theme::muted(dark)),
                        );
                        let f: Vec<[f64; 2]> =
                            phase_grid(0.0, 2.0, 401).iter().map(|&p| [p, fit.eval_phase(0, p) - fit.mean()]).collect();
                        pu.line(
                            Line::new("harmonic fit at P_model", PlotPoints::from(f)).color(theme::series(2, dark)),
                        );
                    }
                    let line: Vec<[f64; 2]> = pts.iter().map(|p| [p.phase, p.dmag]).collect();
                    pu.line(Line::new("model", PlotPoints::from(line)).color(theme::series(0, dark)).width(2.0));
                });
        });
        ui.vertical(|ui| {
            ui.label("Radial velocity and radius");
            Plot::new("lc_rv")
                .height(h)
                .width(w)
                .legend(Legend::default())
                .x_axis_label("phase")
                .y_axis_label("v_rad [km/s]  ·  δR/R × 100")
                .include_x(0.0)
                .include_x(2.0)
                .show(ui, |pu| {
                    let rv: Vec<[f64; 2]> = pts.iter().map(|p| [p.phase, p.v_rad_km_s]).collect();
                    let dr: Vec<[f64; 2]> = pts.iter().map(|p| [p.phase, 100.0 * p.dr_over_r]).collect();
                    pu.line(
                        Line::new("v_rad (receding > 0)", PlotPoints::from(rv))
                            .color(theme::series(1, dark))
                            .width(2.0),
                    );
                    pu.line(Line::new("δR/R × 100", PlotPoints::from(dr)).color(theme::muted(dark)));
                });
        });
    });
    // Align the model with the fit (single mode).
    if let Some((_, fit)) = &folded
        && state.second.is_none()
    {
        ui.horizontal_wrapped(|ui| {
            let (a, _) = fit.amplitude(0, 1);
            let (ph, _) = fit.phase(0, 1);
            if ui
                .button("Match amplitude and phase to the data")
                .on_hover_text("set A_bol and the phase of maximum radius from the first harmonic of the fit")
                .clicked()
            {
                state.amp[0] = a;
                // Δm = −1.086 δL/L ξ cos 2π(φ − φ₀): faintest at maximum radius when δL/L < 0.
                state.phase0[0] = if first.response.dl < 0.0 { ph } else { (ph + 0.5).rem_euclid(1.0) };
            }
        });
    }
}

/// Import, fold, fit, periodogram.
fn observations_section(
    ui: &mut egui::Ui,
    state: &mut LightCurveState,
    responses: &Responses,
    dark: bool,
    action: &mut Option<LightCurveAction>,
) {
    ui.horizontal_wrapped(|ui| {
        ui.label(RichText::new("Observations").strong());
        ui.radio_value(&mut state.import_kind, ValueKind::Magnitude, "magnitudes");
        ui.radio_value(&mut state.import_kind, ValueKind::Flux, "fluxes");
        ui.label("band");
        ui.add(egui::TextEdit::singleline(&mut state.import_band).desired_width(50.0));
        if ui
            .add_enabled(state.importing.is_none(), egui::Button::new("Import time series…"))
            .on_hover_text(
                "text or CSV, one observation per line: time [d] (HJD or BJD), magnitude or flux, optional error. \
                 Separators: comma, semicolon, tab or space; # comments and a header line are skipped.",
            )
            .clicked()
        {
            start_import(state, ui.ctx());
        }
        if state.obs.is_some() && ui.button("Clear").clicked() {
            state.obs = None;
        }
        if let Some((name, _)) = &state.importing {
            ui.spinner();
            ui.label(format!("reading {name}…"));
        }
    });
    if let Some(e) = &state.import_error {
        ui.label(RichText::new(e).color(warning(dark)));
    }
    let Some(obs) = &state.obs else {
        ui.label(RichText::new("No observations imported.").color(theme::muted(dark)));
        return;
    };
    let ts = &obs.ts;
    let pg = &obs.periodogram;
    ui.label(format!(
        "{}: {} points over {:.2} d{}{}; periodogram peak P_obs = {:.7} ± {:.1e} d (power {:.3})",
        obs.name,
        ts.len(),
        ts.span_days(),
        if ts.band.is_empty() { String::new() } else { format!(", band {}", ts.band) },
        if ts.skipped > 0 { format!(", {} lines skipped", ts.skipped) } else { String::new() },
        pg.best_period,
        pg.best_period_err,
        pg.best_power
    ));
    if let Some((p2, e2, pow)) = obs.second {
        let (long, short) = if p2 > pg.best_period { (p2, pg.best_period) } else { (pg.best_period, p2) };
        ui.label(format!(
            "after prewhitening: P₂ = {p2:.7} ± {e2:.1e} d (power {pow:.3}); period ratio short/long = {:.5} \
             (≈ 0.70–0.78 for F + 1O double-mode pulsators)",
            short / long
        ));
    }
    if !ts.has_errors {
        ui.label(
            RichText::new(format!(
                "No error column: every error set to the rms residual at P_obs ({:.4} mag), so χ²_ν = 1 there.",
                ts.err[0]
            ))
            .color(theme::secondary(dark)),
        );
    }
    ui.horizontal_wrapped(|ui| {
        ui.label("harmonics in the fit");
        ui.add(egui::DragValue::new(&mut state.harmonics).range(1..=10));
        ui.separator();
        ui.label("observed signal is the model's");
        for m in ObsModes::ALL {
            ui.radio_value(&mut state.obs_modes, m, m.label());
        }
    });
    // Fit at the model period(s).
    let periods: Option<Vec<f64>> =
        state.obs_modes.modes().iter().map(|&n| responses[n].as_ref().ok().map(|r| r.period_days())).collect();
    match periods.as_deref().map(|p| (p, fit_harmonics(ts, p, state.harmonics, ts.first_time()))) {
        Some((p, Ok(fit))) => {
            for (j, pj) in p.iter().enumerate() {
                let (a, sa) = fit.amplitude(j, 1);
                let (ph, sph) = fit.phase(j, 1);
                ui.label(format!(
                    "at P_model = {pj:.7} d (P_obs/P_model = {:.5}): A = {a:.4} ± {sa:.4} mag, φ₁ = {ph:.4} ± {sph:.4}, \
                     peak-to-peak {:.3} mag",
                    pg.best_period / pj,
                    fit.peak_to_peak(j)
                ));
            }
            ui.horizontal_wrapped(|ui| {
                ui.label(format!(
                    "mean {:.4} mag; χ² = {:.1} for {} degrees of freedom, χ²_ν = {:.3}",
                    fit.mean(),
                    fit.chi2,
                    fit.dof,
                    fit.chi2_nu()
                ));
                if ui.button("Export folded CSV").clicked() {
                    use std::fmt::Write as _;
                    let mut s = String::from("time,phase,mag,err,fit,residual\n");
                    for i in 0..ts.len() {
                        let _ = writeln!(
                            s,
                            "{},{:.6},{:.6},{:.6},{:.6},{:.6}",
                            ts.time[i],
                            fold(ts.time[i], p[0], ts.first_time()),
                            ts.mag[i],
                            ts.err[i],
                            fit.eval(ts.time[i]),
                            fit.residuals[i]
                        );
                    }
                    *action = Some(LightCurveAction::Export("folded.csv".into(), s));
                }
            });
        }
        Some((_, Err(e))) => {
            ui.label(RichText::new(format!("fit failed: {e}")).color(warning(dark)));
        }
        None => {
            ui.label(RichText::new("the model lacks a mode needed for this fit").color(warning(dark)));
        }
    }
    // Periodogram with the model frequencies.
    ui.label("Generalised Lomb–Scargle periodogram");
    let step = (pg.freq.len() / 20_000).max(1);
    let line: Vec<[f64; 2]> = pg.freq.iter().zip(&pg.power).step_by(step).map(|(f, p)| [*f, *p]).collect();
    Plot::new("periodogram")
        .height(200.0)
        .legend(Legend::default())
        .x_axis_label("frequency [d⁻¹]")
        .y_axis_label("power")
        .include_y(0.0)
        .include_y(1.0)
        .show(ui, |pu| {
            pu.line(Line::new("power", PlotPoints::from(line)).color(theme::series(0, dark)));
            pu.vline(VLine::new("P_obs", 1.0 / pg.best_period).color(theme::muted(dark)));
            for (n, r) in responses.iter().enumerate() {
                if let Ok(r) = r {
                    pu.vline(
                        VLine::new(format!("model {}", mode_name(n)), 1.0 / r.period_days())
                            .color(theme::series(n + 2, dark))
                            .style(egui_plot::LineStyle::dashed_dense()),
                    );
                }
            }
        });
}

fn constraint_ui(ui: &mut egui::Ui, c: &mut UiConstraint, label: &str, speed: f64, decimals: usize) {
    ui.checkbox(&mut c.on, label);
    ui.add_enabled(c.on, egui::DragValue::new(&mut c.value).speed(speed).max_decimals(decimals));
    ui.label("±");
    ui.add_enabled(
        c.on,
        egui::DragValue::new(&mut c.sigma).speed(speed * 0.1).range(1e-6..=1e6).max_decimals(decimals),
    );
}

/// χ² along the track, best model, Petersen diagram.
fn track_section(
    ui: &mut egui::Ui,
    state: &mut LightCurveState,
    track: &[crate::evolution::TrackPoint],
    model: &StarModel,
    dark: bool,
    action: &mut Option<LightCurveAction>,
) {
    ui.label(RichText::new("Fit along the evolution track").strong());
    ui.horizontal_wrapped(|ui| {
        ui.label("constraints:");
        constraint_ui(ui, &mut state.teff, "T_eff [K]", 10.0, 0);
        ui.separator();
        constraint_ui(ui, &mut state.log_l, "log L/L☉", 0.005, 3);
        ui.separator();
        constraint_ui(ui, &mut state.log_g, "log g", 0.005, 3);
    });
    state.track_setup_changed();
    let setup = state.setup();
    if setup.is_empty() {
        ui.label(RichText::new("Import observations or switch on a constraint to fit.").color(theme::muted(dark)));
    }
    let key = TrackKey {
        len: track.len(),
        first: track.first().map(|t| t.age_yr.to_bits()).unwrap_or(0),
        last: track.last().map(|t| t.age_yr.to_bits()).unwrap_or(0),
        version: state.version,
    };
    if !setup.is_empty() && state.track_fit.as_ref().is_none_or(|(k, _)| *k != key) {
        let points: Vec<_> = track.iter().map(|t| t.fit_point()).collect();
        state.track_fit = Some((key, chi2_all(&setup, &points)));
    }
    let needs = setup.modes.iter().copied().max().unwrap_or(0);
    if setup.data.is_some() && needs > 0 && track.iter().all(|t| t.overtone_days[needs - 1].is_none()) {
        ui.label(
            RichText::new(
                "The track has no overtone periods: choose \"store overtone periods\" under Evolution in the left \
                 panel and run again.",
            )
            .color(warning(dark)),
        );
    }
    if let Some((_, chi2)) = state.track_fit.as_ref().filter(|_| !setup.is_empty()) {
        let order = rank(chi2);
        if let Some(&best) = order.first() {
            let (t, c) = (&track[best], chi2[best].unwrap());
            ui.horizontal_wrapped(|ui| {
                ui.label(format!(
                    "best: step {best}, age {}, T_eff = {:.0} K, L = {:.3} L☉, log g = {:.3}, P₀ = {}; χ² = {:.2} \
                     (photometric {:.2}, constraints {:.2}; {} data)",
                    fmt_age(t.age_yr),
                    t.teff,
                    t.lum,
                    t.log_g,
                    t.period_days.map(|p| format!("{p:.6} d")).unwrap_or("–".into()),
                    c.total,
                    c.photometric,
                    c.constraints,
                    c.n_data
                ));
                if ui
                    .button("Show best model")
                    .on_hover_text("move the timeline to the stored model closest in age to the best one")
                    .clicked()
                {
                    *action = Some(LightCurveAction::SelectAge(t.age_yr));
                }
            });
            ui.label(
                RichText::new(
                    "χ² of a long time series changes on the scale P²/T_span in period: the minimum is only as \
                     sharp as the spacing of the models of the track (no interpolation between models).",
                )
                .small()
                .color(theme::muted(dark)),
            );
        }
        let pts: Vec<[f64; 2]> = track
            .iter()
            .zip(chi2)
            .filter_map(|(t, c)| c.map(|c| [t.age_yr / 1e6, c.total.max(1e-3).log10()]))
            .collect();
        let best: Vec<[f64; 2]> = order
            .first()
            .map(|&i| vec![[track[i].age_yr / 1e6, chi2[i].unwrap().total.max(1e-3).log10()]])
            .unwrap_or_default();
        let shown = [[model.globals.age_yr / 1e6, f64::NAN]];
        let w = (ui.available_width() - 20.0) / 2.0;
        ui.horizontal(|ui| {
            ui.vertical(|ui| {
                ui.label("χ² against age");
                Plot::new("chi2_age")
                    .height(240.0)
                    .width(w)
                    .legend(Legend::default())
                    .x_axis_label("age [Myr]")
                    .y_axis_label("log₁₀ χ²")
                    .show(ui, |pu| {
                        pu.line(Line::new("χ²", PlotPoints::from(pts)).color(theme::series(0, dark)));
                        pu.points(
                            Points::new("best", PlotPoints::from(best))
                                .shape(MarkerShape::Diamond)
                                .radius(6.0)
                                .color(theme::series(2, dark)),
                        );
                        pu.vline(VLine::new("shown model", shown[0][0]).color(theme::muted(dark)));
                    });
            });
            ui.vertical(|ui| {
                ui.label("Petersen diagram");
                petersen(ui, track, chi2, state.obs.as_ref(), w, dark);
            });
        });
    }
}

/// P₁/P₀ against P₀ along the track, with the observed ratio when the data
/// are fitted as double-mode.
fn petersen(
    ui: &mut egui::Ui,
    track: &[crate::evolution::TrackPoint],
    _chi2: &[Option<ModelChi2>],
    obs: Option<&Observations>,
    w: f32,
    dark: bool,
) {
    let line: Vec<[f64; 2]> =
        track.iter().filter_map(|t| Some([t.period_days?.log10(), t.overtone_days[0]? / t.period_days?])).collect();
    if line.is_empty() {
        ui.label(
            RichText::new("needs first-overtone periods (\"store overtone periods\" in the evolution settings)")
                .color(theme::muted(dark)),
        );
        return;
    }
    Plot::new("petersen")
        .height(240.0)
        .width(w)
        .legend(Legend::default())
        .x_axis_label("log₁₀ P₀ [d]")
        .y_axis_label("P₁ / P₀")
        .show(ui, |pu| {
            pu.line(Line::new("track", PlotPoints::from(line)).color(theme::series(0, dark)).width(2.0));
            if let Some(o) = obs {
                let p = o.periodogram.best_period;
                match o.second {
                    Some((p2, _, _)) => {
                        let (long, short) = if p2 > p { (p2, p) } else { (p, p2) };
                        pu.points(
                            Points::new(
                                "observed (two strongest periods)",
                                PlotPoints::from(vec![[long.log10(), short / long]]),
                            )
                            .shape(MarkerShape::Square)
                            .radius(6.0)
                            .color(theme::series(2, dark)),
                        );
                    }
                    None => pu.vline(VLine::new("P_obs", p.log10()).color(theme::muted(dark))),
                }
            }
        });
}
