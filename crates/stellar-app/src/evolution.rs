//! Evolution run state in the app: the evolutionary track (every step), a
//! thinned list of full models for the timeline, playback, and the controls.
//!
//! Runs can take thousands of steps. Every step adds a small track point
//! (for the HR diagram). A full model (~200 kB) is kept only when it differs
//! noticeably from the previous kept one, so memory stays bounded while the
//! timeline still resolves every phase.

use std::sync::Arc;

use egui::RichText;
use stellar_core::physics::mass_loss::REIMERS_ETA_DEFAULT;
use stellar_core::pulsation::{self, PulsatorType};
use stellar_core::{EvolutionOptions, Globals, Phase, StarModel, StopCondition, Wind, fmt_age};

use crate::{theme, ui_kit};

/// One point of the evolutionary track.
#[derive(Clone, Copy, Debug)]
pub struct TrackPoint {
    pub age_yr: f64,
    /// Current mass [M☉].
    pub mass: f64,
    /// Mass-loss rate Ṁ ≤ 0 [M☉ yr⁻¹] (0 without a wind).
    pub mdot: f64,
    pub teff: f64,
    pub lum: f64,
    pub radius: f64,
    pub log_g: f64,
    pub tc: f64,
    pub rhoc: f64,
    pub x_c: f64,
    pub y_c: f64,
    pub he_core_q: f64,
    pub conv_core_q: f64,
    /// Convective core plus step overshoot.
    pub mixed_core_q: f64,
    pub conv_env_base_r: Option<f64>,
    /// Shares of the surface luminosity from pp, CNO, 3α and gravitational energy.
    pub l_pp: f64,
    pub l_cno: f64,
    pub l_3a: f64,
    pub l_grav: f64,
    /// Thermal-neutrino luminosity L_ν / L (plan 9.6; 0 when neutrinos are off).
    pub l_nu: f64,
    pub nu_max: f64,
    pub delta_nu: f64,
    /// Asymptotic Δν from the interior [μHz].
    pub delta_nu_asym: f64,
    /// ΔΠ₁ of the largest candidate g-mode cavity [s], if any.
    pub delta_pi1: Option<f64>,
    pub phase: Phase,
    pub period_days: Option<f64>,
    /// Periods of the first two radial overtones [d], when the run stores
    /// them (plan O.3, [`EvolutionSettings::overtones`]).
    pub overtone_days: [Option<f64>; 2],
    pub pulsator: Option<PulsatorType>,
    /// Total-energy residual and fuel accounting of the run up to this model.
    pub energy_residual: Option<f64>,
    pub fuel_ratio: Option<f64>,
    /// Largest screening exponent of the model.
    pub screening: f64,
}

impl TrackPoint {
    /// What a fit to observations needs of this model (plan O.3).
    pub fn fit_point(&self) -> stellar_core::fitting::ModelPoint {
        stellar_core::fitting::ModelPoint {
            age_yr: self.age_yr,
            mass: self.mass,
            teff: self.teff,
            lum: self.lum,
            log_g: self.log_g,
            periods_days: [self.period_days, self.overtone_days[0], self.overtone_days[1]],
        }
    }

    pub fn of(m: &StarModel) -> Self {
        let g = &m.globals;
        // frac_pp/cno/3a are shares of the nuclear luminosity;
        // L = L_nuc + L_grav − L_ν.
        let l_erg = g.luminosity * stellar_core::constants::L_SUN;
        let l_nu = g.e_nu / l_erg;
        let nuc = 1.0 - g.frac_grav + l_nu;
        Self {
            age_yr: g.age_yr,
            mass: g.mass,
            mdot: g.mdot_msun_yr,
            teff: g.teff,
            lum: g.luminosity,
            radius: g.radius,
            log_g: g.log_g,
            tc: g.tc,
            rhoc: g.rhoc,
            x_c: g.x_c,
            y_c: g.y_c,
            he_core_q: g.he_core_q,
            conv_core_q: g.conv_core_q,
            mixed_core_q: g.mixed_core_q,
            conv_env_base_r: g.conv_env_base_r,
            l_pp: g.frac_pp * nuc,
            l_cno: g.frac_cno * nuc,
            l_3a: g.frac_3a * nuc,
            l_grav: g.frac_grav,
            l_nu,
            nu_max: g.nu_max_uhz,
            delta_nu: g.delta_nu_uhz,
            delta_nu_asym: g.delta_nu_asym_uhz,
            delta_pi1: stellar_core::seismic::main_cavity(&g.g_cavities).map(|c| c.delta_pi1_s),
            phase: g.phase,
            period_days: m.pulsation.as_ref().map(|p| p.period_days()),
            overtone_days: [0, 1].map(|i| m.overtones.get(i).and_then(Option::as_ref).map(|p| p.period_days())),
            pulsator: pulsation::classify(g.teff, g.luminosity),
            energy_residual: g.energy_check().map(|c| c.residual),
            fuel_ratio: g.energy_check().map(|c| c.fuel_ratio),
            screening: g.screening.max_exponent,
        }
    }
}

/// Every step of a run as CSV (the full history, not only the timeline models).
pub fn history_csv(track: &[TrackPoint]) -> String {
    use std::fmt::Write as _;
    let mut s = String::from(
        "step,age_yr,phase,M_msun,Mdot_msun_yr,L_lsun,R_rsun,Teff_K,log_g,Tc_K,rhoc_g_cm3,Xc,Yc,he_core_q,conv_core_q,mixed_core_q,\
         conv_env_base_r,L_pp_frac,L_cno_frac,L_3a_frac,L_grav_frac,P_fund_days,pulsator,nu_max_uHz,delta_nu_uHz,\
         delta_nu_asym_uHz,delta_Pi1_s,screening_max,energy_residual,fuel_ratio,L_nu_frac,P_1O_days,P_2O_days\n",
    );
    for (i, t) in track.iter().enumerate() {
        let _ = writeln!(
            s,
            "{i},{:.6e},{:?},{:.8},{:.6e},{:.6e},{:.6e},{:.2},{:.4},{:.6e},{:.6e},{:.6},{:.6},{:.6},{:.6},{:.6},{},{:.5},{:.5},{:.5},{:.5},{},{},{:.4},{:.4},{:.4},{},{:.4},{},{},{:.5e},{},{}",
            t.age_yr,
            t.phase,
            t.mass,
            t.mdot,
            t.lum,
            t.radius,
            t.teff,
            t.log_g,
            t.tc,
            t.rhoc,
            t.x_c,
            t.y_c,
            t.he_core_q,
            t.conv_core_q,
            t.mixed_core_q,
            t.conv_env_base_r.map(|r| format!("{r:.5}")).unwrap_or_default(),
            t.l_pp,
            t.l_cno,
            t.l_3a,
            t.l_grav,
            t.period_days.map(|p| format!("{p:.6e}")).unwrap_or_default(),
            t.pulsator.map(|p| p.label()).unwrap_or(""),
            t.nu_max,
            t.delta_nu,
            t.delta_nu_asym,
            t.delta_pi1.map(|p| format!("{p:.2}")).unwrap_or_default(),
            t.screening,
            t.energy_residual.map(|r| format!("{r:.4e}")).unwrap_or_default(),
            t.fuel_ratio.map(|r| format!("{r:.6}")).unwrap_or_default(),
            t.l_nu,
            t.overtone_days[0].map(|p| format!("{p:.6e}")).unwrap_or_default(),
            t.overtone_days[1].map(|p| format!("{p:.6e}")).unwrap_or_default(),
        );
    }
    s
}

/// How plots, colour scales and the star's size respond as the shown model changes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ScaleMode {
    /// Ranges cover every model of the run: axes and colours stay still, the star is drawn to scale.
    FixedForRun,
    /// Each view fits the model on screen (best detail; axes move during playback).
    AdaptToModel,
}

/// A value range [lo, hi]; empty while lo > hi.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Range {
    pub lo: f64,
    pub hi: f64,
}

impl Range {
    pub const EMPTY: Range = Range { lo: f64::INFINITY, hi: f64::NEG_INFINITY };
    pub const UNIT: Range = Range { lo: 0.0, hi: 1.0 };

    pub fn include(&mut self, v: f64) {
        if v.is_finite() {
            self.lo = self.lo.min(v);
            self.hi = self.hi.max(v);
        }
    }

    pub fn is_valid(&self) -> bool {
        self.lo <= self.hi
    }
}

/// Ranges covering every model of a run, in plotted units (log₁₀ for
/// logarithmic quantities). Updated incrementally as models arrive.
#[derive(Clone, Copy, Debug)]
pub struct RunRanges {
    pub log_p: Range,
    pub log_t: Range,
    pub log_rho: Range,
    pub log_kappa: Range,
    pub log_eps: Range,
    pub log_nabla: Range,
    pub log_vconv: Range,
    pub eps_grav: Range,
    /// Luminosity L(r) [erg s⁻¹] (linear).
    pub lum: Range,
    pub log_teff: Range,
    pub log_lum_sun: Range,
    /// Photospheric radius [R☉].
    pub radius: Range,
    /// Largest hydrogen mass fraction.
    pub x_max: f64,
}

impl RunRanges {
    pub fn of(m: &StarModel) -> Self {
        let mut r = Self {
            log_p: Range::EMPTY,
            log_t: Range::EMPTY,
            log_rho: Range::EMPTY,
            log_kappa: Range::EMPTY,
            log_eps: Range::EMPTY,
            log_nabla: Range::EMPTY,
            log_vconv: Range::EMPTY,
            eps_grav: Range::EMPTY,
            lum: Range::EMPTY,
            log_teff: Range::EMPTY,
            log_lum_sun: Range::EMPTY,
            radius: Range::EMPTY,
            x_max: 0.0,
        };
        r.include(m);
        r
    }

    pub fn include(&mut self, m: &StarModel) {
        let p = &m.profile;
        // Same floor as the energy-generation plot: 8 dex below the peak.
        let eps_floor = p.eps.iter().cloned().fold(0.0, f64::max) * 1e-8;
        let lg = |v: f64| if v > 0.0 { v.log10() } else { f64::NAN };
        for k in 0..p.len() {
            self.log_p.include(lg(p.p[k]));
            self.log_t.include(lg(p.t[k]));
            self.log_rho.include(lg(p.rho[k]));
            self.log_kappa.include(lg(p.kappa[k]));
            for e in [p.eps_pp[k], p.eps_cno[k], p.eps_3a[k], p.eps[k]] {
                if e > eps_floor {
                    self.log_eps.include(e.log10());
                }
            }
            for n in [p.nabla_rad[k], p.nabla_ad[k], p.nabla[k]] {
                self.log_nabla.include(lg(n));
            }
            if p.convective[k] {
                self.log_vconv.include(lg(p.v_conv[k]));
            }
            self.eps_grav.include(p.eps_grav[k]);
            self.lum.include(p.l[k]);
            self.x_max = self.x_max.max(p.x[k]);
        }
        self.eps_grav.include(0.0);
        let g = &m.globals;
        self.log_teff.include(g.teff.log10());
        self.log_lum_sun.include(g.luminosity.log10());
        self.radius.include(g.radius);
    }
}

/// Is `b` different enough from `a` to keep both as timeline snapshots?
fn significant(a: &Globals, b: &Globals) -> bool {
    let dlog = |x: f64, y: f64| (x / y).log10().abs();
    dlog(a.teff, b.teff) > 0.006
        || dlog(a.luminosity, b.luminosity) > 0.015
        || dlog(a.radius, b.radius) > 0.015
        || (a.x_c - b.x_c).abs() > 0.02
        || a.phase != b.phase
        || pulsation::classify(a.teff, a.luminosity) != pulsation::classify(b.teff, b.luminosity)
}

pub struct EvolutionRun {
    /// Worker job id while running.
    pub job: Option<u64>,
    pub track: Vec<TrackPoint>,
    /// Thinned full models; the last element is always the latest model.
    pub snapshots: Vec<Arc<StarModel>>,
    pub selected: usize,
    pub follow: bool,
    pub playing: bool,
    /// Playback speed [snapshots per second].
    pub play_rate: f32,
    play_accum: f32,
    pub finished: Option<String>,
    /// (next Δt [yr], ZAMS radius [R☉]) to resume from the latest model.
    pub resume: Option<(f64, f64)>,
    /// Ranges over every model computed in this run.
    pub ranges: RunRanges,
}

impl EvolutionRun {
    pub fn new(zams: Arc<StarModel>) -> Self {
        Self {
            ranges: RunRanges::of(&zams),
            job: None,
            track: vec![TrackPoint::of(&zams)],
            snapshots: vec![zams],
            selected: 0,
            follow: true,
            playing: false,
            play_rate: 12.0,
            play_accum: 0.0,
            finished: None,
            resume: None,
        }
    }

    pub fn running(&self) -> bool {
        self.job.is_some()
    }

    pub fn latest(&self) -> &Arc<StarModel> {
        self.snapshots.last().expect("a run always has its ZAMS model")
    }

    pub fn selected_model(&self) -> &Arc<StarModel> {
        &self.snapshots[self.selected.min(self.snapshots.len() - 1)]
    }

    /// Replace the first model of a run that has no other model yet: the
    /// pre-main-sequence starting model (plan 9.4) computed by the worker.
    pub fn set_start(&mut self, model: StarModel) {
        if self.track.len() != 1 {
            return;
        }
        let model = Arc::new(model);
        self.ranges = RunRanges::of(&model);
        self.track = vec![TrackPoint::of(&model)];
        self.snapshots = vec![model];
        self.selected = 0;
    }

    /// Add a newly computed model.
    pub fn push(&mut self, model: StarModel) {
        self.track.push(TrackPoint::of(&model));
        self.ranges.include(&model);
        let n = self.snapshots.len();
        let model = Arc::new(model);
        // The current last element is a candidate: keep it only if it differs
        // enough from the one before it, otherwise the new model replaces it.
        if n >= 2 && !significant(&self.snapshots[n - 2].globals, &self.snapshots[n - 1].globals) {
            self.snapshots[n - 1] = model;
        } else {
            self.snapshots.push(model);
        }
        if self.follow {
            self.selected = self.snapshots.len() - 1;
        }
    }

    /// Advance playback by `dt` seconds of wall time.
    pub fn tick(&mut self, dt: f32) {
        if !self.playing {
            return;
        }
        self.play_accum += dt * self.play_rate;
        while self.play_accum >= 1.0 {
            self.play_accum -= 1.0;
            if self.selected + 1 < self.snapshots.len() {
                self.selected += 1;
            } else if !self.running() {
                self.playing = false;
                break;
            }
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StopChoice {
    /// Arrival on the ZAMS (runs started on the pre-main sequence).
    Zams,
    EndOfMainSequence,
    Age,
    AsFarAsPossible,
    /// End of core helium burning (plan P.8).
    EndOfCoreHelium,
    /// First thermal pulse on the AGB (plans P.8, P.16).
    FirstThermalPulse,
    /// Carbon ignition (plans P.8, P.12).
    CarbonIgnition,
}

pub struct EvolutionSettings {
    pub stop: StopChoice,
    pub target_age_gyr: f64,
    /// Mass loss by a stellar wind (off by default).
    pub wind: bool,
    /// Factor applied to the wind rates.
    pub wind_efficiency: f64,
    /// Reimers η (cool-star wind).
    pub reimers_eta: f64,
    /// Remeshing during evolution (plan 5.R; on by default).
    pub remesh: bool,
    /// Start new runs on the pre-main sequence (plan 9.4; off by default).
    pub pre_ms: bool,
    /// Radial overtones stored for every model (plan O.3; 0 by default).
    pub overtones: usize,
    /// Options for runs past the main sequence (plans P.3–P.5, P.10; off by default).
    pub post_ms: bool,
}

impl Default for EvolutionSettings {
    fn default() -> Self {
        Self {
            stop: StopChoice::EndOfMainSequence,
            target_age_gyr: 4.57,
            wind: false,
            wind_efficiency: 1.0,
            reimers_eta: REIMERS_ETA_DEFAULT,
            remesh: true,
            pre_ms: false,
            overtones: 0,
            post_ms: false,
        }
    }
}

impl EvolutionSettings {
    pub fn options(&self) -> EvolutionOptions {
        let stop = match self.stop {
            StopChoice::Zams => StopCondition::Zams,
            StopChoice::EndOfMainSequence => StopCondition::EndOfMainSequence,
            StopChoice::Age => StopCondition::Age(self.target_age_gyr * 1e9),
            StopChoice::AsFarAsPossible => StopCondition::AsFarAsPossible,
            StopChoice::EndOfCoreHelium => StopCondition::EndOfCoreHelium,
            StopChoice::FirstThermalPulse => StopCondition::FirstThermalPulse,
            StopChoice::CarbonIgnition => StopCondition::CarbonIgnition,
        };
        let wind = if self.wind {
            Wind::Standard { efficiency: self.wind_efficiency, reimers_eta: self.reimers_eta }
        } else {
            Wind::Off
        };
        let defaults =
            if self.post_ms { EvolutionOptions::post_main_sequence(stop) } else { EvolutionOptions::default() };
        let remesh = if self.remesh { defaults.remesh } else { None };
        EvolutionOptions { stop, wind, remesh, overtones: self.overtones, ..defaults }
    }
}

/// Requests from the evolution controls.
pub enum EvoAction {
    Start,
    Stop,
    Reset,
    SunAge,
}

/// Evolution section of the left panel.
/// Display options for evolution runs, editable before and during a run.
pub struct DisplayPrefs<'a> {
    pub scale: &'a mut ScaleMode,
    /// "True size" of the Cross-section and 3D views (kept per view; set together here).
    pub true_size_cross: &'a mut bool,
    pub true_size_3d: &'a mut bool,
}

/// The two scale options as selectable buttons (shared by the left panel and the timeline).
fn scale_buttons(ui: &mut egui::Ui, scale: &mut ScaleMode) {
    ui.selectable_value(scale, ScaleMode::FixedForRun, "fixed for run").on_hover_text(
        "axes and colour scales cover every model of the run, so they stay still while the star changes; \
         the HR diagram shows the whole diagram",
    );
    ui.selectable_value(scale, ScaleMode::AdaptToModel, "adapt to model").on_hover_text(
        "every view fits the model on screen: most detail, but axes and colours change during playback; \
         the HR diagram zooms in on the track",
    );
}

pub fn controls(
    ui: &mut egui::Ui,
    settings: &mut EvolutionSettings,
    run: Option<&EvolutionRun>,
    prefs: DisplayPrefs<'_>,
) -> Option<EvoAction> {
    let dark = ui.visuals().dark_mode;
    let mut action = None;
    ui_kit::card(ui, "Run", |ui| {
        ui.horizontal_wrapped(|ui| {
            let running = run.is_some_and(EvolutionRun::running);
            let can_continue = run.is_some_and(|r| r.resume.is_some() && !r.running());
            let label = if can_continue { "Continue" } else { "Evolve" };
            let primary =
                egui::Button::new(RichText::new(label).strong().color(egui::Color32::WHITE)).fill(theme::accent(dark));
            if ui
                .add_enabled(!running, primary)
                .on_hover_text("evolve the star in time from the ZAMS (or continue the current run)")
                .clicked()
            {
                action = Some(EvoAction::Start);
            }
            if ui.add_enabled(running, egui::Button::new("Stop")).clicked() {
                action = Some(EvoAction::Stop);
            }
            if ui.add_enabled(run.is_some() && !running, egui::Button::new("Reset to ZAMS")).clicked() {
                action = Some(EvoAction::Reset);
            }
            if ui.button("Sun's age").on_hover_text("evolve to 4.57 Gyr").clicked() {
                action = Some(EvoAction::SunAge);
            }
        });
        let text = match run {
            Some(run) if run.running() => {
                let latest = &run.latest().globals;
                format!(
                    "Running: {} steps, age {}, {}",
                    run.track.len() - 1,
                    fmt_age(latest.age_yr),
                    latest.phase.label()
                )
            }
            Some(run) => match &run.finished {
                Some(reason) => {
                    format!("{} steps to {}: {reason}", run.track.len() - 1, fmt_age(run.latest().globals.age_yr))
                }
                None => String::new(),
            },
            None => "No run yet: the views show the ZAMS model.".into(),
        };
        if !text.is_empty() {
            ui_kit::note(ui, text, theme::secondary(dark));
        }
    });
    ui.add_space(8.0);

    ui_kit::card(ui, "Start and stop", |ui| {
        ui.checkbox(&mut settings.pre_ms, "Start on the pre-main sequence").on_hover_text(
            "a new run starts from a large, fully convective star contracting homologously (an n = 1.5 \
             polytrope with T_c = 10⁶ K) instead of the ZAMS, and follows the gravitational contraction \
             down to the ZAMS (L_nuc/L ≥ 0.99). Deuterium burning is neglected; the track is qualitative \
             with the analytic physics. The age counts from the start of the contraction. Applies to the \
             next new run.",
        );
        if !settings.pre_ms && settings.stop == StopChoice::Zams {
            settings.stop = StopChoice::EndOfMainSequence;
        }
        ui.add_space(2.0);
        ui.label(RichText::new("Stop at").color(theme::secondary(dark)));
        if settings.pre_ms {
            ui.radio_value(&mut settings.stop, StopChoice::Zams, "ZAMS")
                .on_hover_text("stop on arrival at the zero-age main sequence (L_nuc/L ≥ 0.99)");
        }
        ui.radio_value(&mut settings.stop, StopChoice::EndOfMainSequence, "End of main sequence")
            .on_hover_text("stop when the central hydrogen is exhausted (X_c < 0.001)");
        ui.radio_value(&mut settings.stop, StopChoice::AsFarAsPossible, "As far as possible").on_hover_text(
            "continue after the main sequence until the analytic physics or the solver gives out. \
             With the analytic physics, results after the main sequence are qualitative only; for numbers use \
             Physics › Post-main sequence.",
        );
        ui.radio_value(&mut settings.stop, StopChoice::EndOfCoreHelium, "End of core helium burning").on_hover_text(
            "stop when the central helium is exhausted (Y_c < 0.001). Needs Physics › Post-main sequence, \
             which also switches on the evolution options that follow the helium flash of low-mass stars.",
        );
        if settings.post_ms {
            ui.radio_value(&mut settings.stop, StopChoice::FirstThermalPulse, "First thermal pulse").on_hover_text(
                "stop at the first helium-shell flash on the asymptotic giant branch (stars below about 8 M☉)",
            );
            ui.radio_value(&mut settings.stop, StopChoice::CarbonIgnition, "Carbon ignition").on_hover_text(
                "stop when the centre reaches 6 × 10⁸ K (stars above about 8 M☉); carbon burning is not modelled",
            );
        } else if matches!(settings.stop, StopChoice::FirstThermalPulse | StopChoice::CarbonIgnition) {
            settings.stop = StopChoice::EndOfCoreHelium;
        }
        ui.horizontal(|ui| {
            ui.radio_value(&mut settings.stop, StopChoice::Age, "Age");
            ui.add(
                egui::DragValue::new(&mut settings.target_age_gyr)
                    .range(0.001..=30.0)
                    .speed(0.01)
                    .max_decimals(3)
                    .suffix(" Gyr"),
            );
        });
        if settings.stop == StopChoice::AsFarAsPossible && !settings.post_ms {
            ui_kit::note(ui, "After the main sequence the results are qualitative only.", theme::warning(dark))
                .on_hover_text(crate::app::POST_MS_NOTE);
        }
    });
    ui.add_space(8.0);

    ui_kit::card(ui, "Physics of the run", |ui| {
        ui.checkbox(&mut settings.wind, "Mass loss (wind)").on_hover_text(
            "the star loses mass during evolution: de Jager et al. (1988) for T_eff ≥ 8000 K, times \
             (Z/0.019)^0.69 (Vink et al. 2001); Reimers (1975) below 8000 K. Matters above about 15 M☉ on the \
             main sequence. Off by default. Applies to the next run or Continue.",
        );
        if settings.wind {
            egui::Grid::new("wind").num_columns(2).spacing([10.0, 6.0]).show(ui, |ui| {
                ui.label("    Efficiency");
                ui.add(
                    egui::DragValue::new(&mut settings.wind_efficiency).range(0.0..=10.0).speed(0.01).max_decimals(2),
                )
                .on_hover_text("factor applied to both wind rates (1 = the published rates)");
                ui.end_row();
                ui.label("    Reimers η");
                ui.add(egui::DragValue::new(&mut settings.reimers_eta).range(0.0..=5.0).speed(0.005).max_decimals(3))
                    .on_hover_text(
                        "η of the cool-star (Reimers) wind, −Ṁ = 4×10⁻¹³ η L R / M (solar units). Default 0.477: \
                         McDonald & Zijlstra (2015), calibrated on low-mass red giants in globular clusters; for \
                         other stars it is an extrapolation.",
                    );
                ui.end_row();
            });
        }
        ui.checkbox(&mut settings.post_ms, "Post-main-sequence options").on_hover_text(
            "for runs past the main sequence: the full reaction network (³He, CNO out of equilibrium, ¹⁴N → ²²Ne), \
             remeshing also on Y, ln ρ and each burning shell, the energy form of ε_grav (includes the composition \
             term), time-step limits on L_He, the helium-core mass and η_c with the hydrogen shell burnt in its own \
             moving frame, predictive mixing of growing cores, luminosities at cell faces, and the helium flash \
             followed with small steps instead of stopping at helium ignition. Use with Physics › Post-main sequence, \
             which switches this on. Off by default. Applies to the next run or Continue.",
        );
        ui.checkbox(&mut settings.remesh, "Remesh during evolution").on_hover_text(
            "before every step, intervals of the base mesh are bisected where ln P, ln T, X or the nuclear \
             luminosity change too much across them, so that a burning shell or a composition step is resolved; \
             composition is remapped conserving every species. Off: the mesh stays fixed in mass fraction (as \
             before plan 5.R). On by default. Applies to the next run or Continue.",
        );
        ui.add_space(2.0);
        ui.label(RichText::new("Store overtone periods").color(theme::secondary(dark))).on_hover_text(
            "also solve for the first (and second) radial overtone of every model, for fitting overtone or \
             double-mode observations along the track and the Petersen diagram (Light curve tab). One more mode \
             solve per overtone and model. Applies to the next run or Continue.",
        );
        ui_kit::segmented(ui, &mut settings.overtones, &[(0, "None"), (1, "1st"), (2, "1st + 2nd")]);
    });
    ui.add_space(8.0);

    // Display options: can be set before a run starts and apply while it is shown.
    ui_kit::card(ui, "Display", |ui| {
        ui.label(RichText::new("Scale of the views").color(theme::secondary(dark)));
        ui.horizontal_wrapped(|ui| scale_buttons(ui, prefs.scale));
        let mixed = *prefs.true_size_cross != *prefs.true_size_3d;
        let mut both = *prefs.true_size_cross && *prefs.true_size_3d;
        let resp = ui.add(egui::Checkbox::new(&mut both, "True size").indeterminate(mixed)).on_hover_text(
            "Cross-section and 3D model: draw the star to scale relative to its largest radius in the run, \
             so you see it expand (each view also has its own checkbox)",
        );
        if resp.changed() {
            *prefs.true_size_cross = both;
            *prefs.true_size_3d = both;
        }
        if run.is_none() {
            ui_kit::note(ui, "Applies once a run exists.", theme::muted(dark));
        }
    });
    action
}

/// Timeline above the views: scrub, step, play through the computed ages, and
/// choose how the views scale.
pub fn timeline(ui: &mut egui::Ui, run: &mut EvolutionRun, scale: &mut ScaleMode) {
    let dark = ui.visuals().dark_mode;
    let n = run.snapshots.len();
    ui.horizontal(|ui| {
        ui.label(RichText::new("Age").strong());
        if ui.small_button("<").on_hover_text("previous model").clicked() && run.selected > 0 {
            run.selected -= 1;
            run.follow = false;
        }
        let play = if run.playing { "Pause" } else { "Play" };
        if ui.small_button(play).on_hover_text("play through the computed models").clicked() {
            if !run.playing && run.selected + 1 >= n {
                run.selected = 0;
            }
            run.playing = !run.playing;
            run.follow = false;
        }
        if ui.small_button(">").on_hover_text("next model").clicked() && run.selected + 1 < n {
            run.selected += 1;
        }
        let ages: Vec<f64> = run.snapshots.iter().map(|m| m.globals.age_yr).collect();
        let mut idx = run.selected.min(n - 1);
        let width = (ui.available_width() - 150.0).clamp(160.0, 1200.0);
        ui.spacing_mut().slider_width = width;
        let resp = ui.add(
            egui::Slider::new(&mut idx, 0..=n.saturating_sub(1))
                .show_value(false)
                .custom_formatter(move |v, _| fmt_age(ages[(v as usize).min(ages.len() - 1)])),
        );
        if resp.changed() {
            run.selected = idx;
            run.follow = idx + 1 == n;
            run.playing = false;
        }
        ui.checkbox(&mut run.follow, "follow latest");
        if run.follow {
            run.selected = n - 1;
        }
    });
    ui.horizontal(|ui| {
        ui.label("Scale:");
        scale_buttons(ui, scale);
    });
    ui.horizontal_wrapped(|ui| {
        let m = run.selected_model();
        let g = &m.globals;
        let mut text = format!("{} · {} · X_c = {:.3}", fmt_age(g.age_yr), g.phase.label(), g.x_c);
        if g.mdot_msun_yr < 0.0 || (g.mass - m.params.mass).abs() > 1e-9 * m.params.mass {
            text.push_str(&format!(" · M = {:.4} M☉, Ṁ = {:.2e} M☉/yr", g.mass, g.mdot_msun_yr));
        }
        if let Some(kind) = pulsation::classify(g.teff, g.luminosity) {
            let period =
                m.pulsation.as_ref().map(|p| format!(", P = {}", fmt_period(p.period_days()))).unwrap_or_default();
            text.push_str(&format!(" · {}{period}", kind.label()));
        }
        ui.label(RichText::new(text).color(theme::secondary(dark)));
    });
}

/// Period with a sensible unit.
pub fn fmt_period(days: f64) -> String {
    if days >= 1.0 {
        format!("{days:.2} d")
    } else if days * 24.0 >= 1.0 {
        format!("{:.2} h", days * 24.0)
    } else {
        format!("{:.1} min", days * 1440.0)
    }
}
