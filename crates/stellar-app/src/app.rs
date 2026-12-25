//! Application state, side panel (parameters + results), tabs and status bar.

use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::Duration;

use egui::{Color32, RichText};
use stellar_core::output::{profile_csv, summary_json};
use stellar_core::physics::opacity_table::TabulatedOpacity;
use stellar_core::physics::options::{AtmosphereChoice, EosChoice, OpacityChoice, PhysicsOptions};
use stellar_core::{NoControl, Physics, SolveError, SolveEvent, StarModel, StarParams, solve_model};

use crate::evolution::{EvoAction, EvolutionRun, EvolutionSettings, ScaleMode, StopChoice};
use crate::views::about::AboutState;
use crate::views::compare::{CompareAction, CompareState};
use crate::views::cross_section::CrossSectionState;
use crate::views::history::{HistoryAction, HistoryState};
use crate::views::hr::ZamsLine;
use crate::views::model3d::Model3dState;
use crate::views::{PinnedModel, ViewCtx, XAxis, model_label, swatch};
use crate::worker::{Msg, Worker, ZamsKey};
use crate::{theme, ui_kit};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Tab {
    Profiles,
    Extra,
    CrossSection,
    Model3d,
    Hr,
    History,
    Modes,
    LightCurve,
    Grid,
    Compare,
    About,
}

impl Tab {
    const ALL: [Tab; 11] = [
        Tab::Profiles,
        Tab::Extra,
        Tab::CrossSection,
        Tab::Model3d,
        Tab::Hr,
        Tab::History,
        Tab::Modes,
        Tab::LightCurve,
        Tab::Grid,
        Tab::Compare,
        Tab::About,
    ];

    fn title(self) -> &'static str {
        match self {
            Tab::Profiles => "Profiles",
            Tab::Extra => "More profiles",
            Tab::CrossSection => "Cross-section",
            Tab::Model3d => "3D model",
            Tab::Hr => "HR diagram",
            Tab::History => "Time evolution",
            Tab::Modes => "Oscillations",
            Tab::LightCurve => "Light curve",
            Tab::Grid => "Model grid",
            Tab::Compare => "Compare",
            Tab::About => "About",
        }
    }

    /// Tabs of the top bar, grouped by topic.
    const GROUPS: [&'static [Tab]; 5] = [
        &[Tab::Profiles, Tab::Extra, Tab::CrossSection, Tab::Model3d],
        &[Tab::Hr, Tab::History],
        &[Tab::Modes, Tab::LightCurve],
        &[Tab::Grid, Tab::Compare],
        &[Tab::About],
    ];

    fn hint(self) -> &'static str {
        match self {
            Tab::Profiles => "pressure, temperature and density through the star",
            Tab::Extra => "gradients, opacity, energy generation, composition and the propagation diagram",
            Tab::CrossSection => "a slice through the star, colored by a chosen quantity",
            Tab::Model3d => "an interactive 3D rendering of the star",
            Tab::Hr => "the model and its track in the Hertzsprung–Russell diagram",
            Tab::History => "global properties along an evolution run",
            Tab::Modes => "radial and non-radial oscillation modes",
            Tab::LightCurve => "synthetic light curves and fits to observations",
            Tab::Grid => "compute and browse grids of models",
            Tab::Compare => "pinned models side by side",
            Tab::About => "physics, equations, accuracy and limitations",
        }
    }

    fn slug(self) -> &'static str {
        match self {
            Tab::Profiles => "profiles",
            Tab::Extra => "extra",
            Tab::CrossSection => "cross_section",
            Tab::Model3d => "model3d",
            Tab::Hr => "hr",
            Tab::History => "history",
            Tab::Modes => "modes",
            Tab::LightCurve => "lightcurve",
            Tab::Grid => "grid",
            Tab::Compare => "compare",
            Tab::About => "about",
        }
    }
}

/// Sections of the left panel.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SideTab {
    Star,
    Physics,
    Evolution,
    Results,
}

impl SideTab {
    const ALL: [SideTab; 4] = [SideTab::Star, SideTab::Physics, SideTab::Evolution, SideTab::Results];

    fn title(self) -> &'static str {
        match self {
            SideTab::Star => "Star",
            SideTab::Physics => "Physics",
            SideTab::Evolution => "Evolution",
            SideTab::Results => "Results",
        }
    }
}

/// Groups of the results table.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ResultsTab {
    Overview,
    Interior,
    Seismology,
    Checks,
}

impl ResultsTab {
    const ALL: [ResultsTab; 4] =
        [ResultsTab::Overview, ResultsTab::Interior, ResultsTab::Seismology, ResultsTab::Checks];

    fn title(self) -> &'static str {
        match self {
            ResultsTab::Overview => "Overview",
            ResultsTab::Interior => "Interior",
            ResultsTab::Seismology => "Seismology",
            ResultsTab::Checks => "Checks",
        }
    }
}

/// Automated screenshot mode (STAR_MODELS_CAPTURE=<dir>): visits every tab,
/// saves a PNG of each, then quits. Used to check the rendering.
struct Capture {
    dir: PathBuf,
    tabs: Vec<Tab>,
    step: usize,
    frames: u32,
    requested: bool,
    saved: Arc<AtomicBool>,
    started: f64,
}

/// Present-day Sun, for orientation next to the model values.
struct SunToday;
impl SunToday {
    const R: f64 = 1.0;
    const L: f64 = 1.0;
    const TEFF: f64 = 5772.0;
    const TC: f64 = 1.57e7;
    const RHOC: f64 = 150.0;
    const ENV_BASE: f64 = 0.713;
}

/// Primordial helium Y_p and enrichment ΔY/ΔZ of the "helium follows
/// metallicity" mode (MIST, Choi et al. 2016, §3.1; docs/physics/10).
const Y_PRIMORDIAL: f64 = 0.249;
const DY_DZ: f64 = 1.5;

pub struct StarApp {
    params: StarParams,
    model: Option<Arc<StarModel>>,
    worker: Worker,
    auto_solve: bool,
    /// Input mode: Y = Y_p + (ΔY/ΔZ) Z, X = 1 − Y − Z (the X slider follows Z).
    helium_from_z: bool,
    changed_at: f64,
    pending: Option<(u64, StarParams)>,
    failed: Option<StarParams>,
    stage: String,
    iteration: Option<(usize, f64)>,
    last_error: Option<String>,
    last_elapsed: Option<Duration>,
    pinned: Vec<PinnedModel>,
    tab: Tab,
    /// Section shown in the left panel.
    side_tab: SideTab,
    /// Group of the results table.
    results_tab: ResultsTab,
    /// x axis of the P/T/ρ tab (radius or mass).
    profile_axis: XAxis,
    /// x axis of the detail and compare tabs (radius, mass or log P).
    detail_axis: XAxis,
    cross: CrossSectionState,
    model3d: Model3dState,
    about: AboutState,
    history: HistoryState,
    compare: CompareState,
    modes: crate::views::modes::ModesState,
    lightcurve: crate::views::lightcurve::LightCurveState,
    grid: crate::views::grid::GridState,
    /// A grid model being opened: (age to evolve to, overtones) once the ZAMS
    /// model of its parameters arrives (plan O.4).
    pending_open: Option<(f64, usize)>,
    zams: ZamsLine,
    notice: Option<String>,
    capture: Option<Capture>,
    /// Current evolution run (track and timeline), if any.
    evolution: Option<EvolutionRun>,
    evo_settings: EvolutionSettings,
    /// How views scale while an evolution run is shown.
    scale_mode: ScaleMode,
    /// Scale mode of the previous frame (a change resets manual plot zoom).
    last_scale_mode: ScaleMode,
    /// Capture mode: evolution to run before taking screenshots, and which model to show.
    capture_evolve: Option<(StopChoice, f64, String)>,
    capture_evolve_started: bool,
    /// Physics with the Fermi–Dirac EOS waiting for the user to confirm the
    /// compute-cost warning before it is applied.
    confirm_physics: Option<PhysicsOptions>,
}

impl StarApp {
    pub fn new(cc: &eframe::CreationContext<'_>) -> Self {
        // SVG loader for the typeset equations of the About page.
        egui_extras::install_image_loaders(&cc.egui_ctx);
        theme::apply_style(&cc.egui_ctx);
        let physics = Arc::new(Physics::analytic());
        let options = PhysicsOptions::default();
        let mut params = StarParams::sun();
        if let Some(m) = std::env::var("STAR_MODELS_MASS").ok().and_then(|s| s.parse().ok()) {
            params.mass = m;
        }
        match std::env::var("STAR_MODELS_THEME").as_deref() {
            Ok("light") => cc.egui_ctx.set_theme(egui::Theme::Light),
            Ok("dark") => cc.egui_ctx.set_theme(egui::Theme::Dark),
            _ => {}
        }

        // Optional pre-pinned models (used by the capture mode and for demos).
        let mut pinned = Vec::new();
        if let Ok(list) = std::env::var("STAR_MODELS_PIN") {
            let sun = solve_model(&StarParams::sun(), &physics, None, &mut NoControl).ok();
            for (i, m) in list.split(',').filter_map(|s| s.trim().parse::<f64>().ok()).enumerate() {
                let p = StarParams { mass: m, ..StarParams::sun() };
                if let Ok(model) = solve_model(&p, &physics, sun.as_ref(), &mut NoControl) {
                    pinned.push(PinnedModel {
                        label: model_label(&model),
                        model: Arc::new(model),
                        slot: i + 1,
                        visible: true,
                    });
                }
            }
        }

        let tabs: Vec<Tab> = match std::env::var("STAR_MODELS_TABS") {
            Ok(list) => Tab::ALL.into_iter().filter(|t| list.split(',').any(|s| s.trim() == t.slug())).collect(),
            Err(_) => Tab::ALL.to_vec(),
        };
        let capture = std::env::var("STAR_MODELS_CAPTURE").ok().map(|d| Capture {
            dir: PathBuf::from(d),
            tabs,
            step: 0,
            frames: 0,
            requested: false,
            saved: Arc::new(AtomicBool::new(false)),
            started: 0.0,
        });

        let detail_axis = match std::env::var("STAR_MODELS_AXIS").as_deref() {
            Ok("pressure") => XAxis::Pressure,
            Ok("mass") => XAxis::Mass,
            _ => XAxis::Radius,
        };

        let scale_mode = if std::env::var("STAR_MODELS_SCALE").as_deref() == Ok("adapt") {
            ScaleMode::AdaptToModel
        } else {
            ScaleMode::FixedForRun
        };

        let mut app = Self {
            params,
            model: None,
            worker: Worker::new(cc.egui_ctx.clone(), options),
            auto_solve: true,
            helium_from_z: false,
            changed_at: -1.0,
            pending: None,
            failed: None,
            stage: String::new(),
            iteration: None,
            last_error: None,
            last_elapsed: None,
            pinned,
            tab: Tab::Profiles,
            side_tab: match std::env::var("STAR_MODELS_SIDE_TAB").as_deref() {
                Ok("physics") => SideTab::Physics,
                Ok("evolution") => SideTab::Evolution,
                Ok("results") => SideTab::Results,
                _ => SideTab::Star,
            },
            results_tab: ResultsTab::Overview,
            profile_axis: XAxis::Radius,
            detail_axis,
            cross: CrossSectionState::default(),
            model3d: Model3dState::default(),
            history: HistoryState::default(),
            about: std::env::var("STAR_MODELS_ABOUT_SECTION")
                .ok()
                .and_then(|v| v.parse().ok())
                .map(AboutState::at_section)
                .unwrap_or_default(),
            compare: CompareState::default(),
            modes: Default::default(),
            lightcurve: Default::default(),
            grid: Default::default(),
            pending_open: None,
            zams: ZamsLine::default(),
            notice: None,
            capture,
            evolution: None,
            evo_settings: EvolutionSettings::default(),
            scale_mode,
            last_scale_mode: scale_mode,
            capture_evolve: std::env::var("STAR_MODELS_EVOLVE").ok().map(|v| {
                let select = std::env::var("STAR_MODELS_EVO_SELECT").unwrap_or_else(|_| "latest".into());
                match v.split_once(':') {
                    Some(("age", a)) => (StopChoice::Age, a.parse().unwrap_or(4.57), select),
                    _ if v == "max" => (StopChoice::AsFarAsPossible, 4.57, select),
                    _ => (StopChoice::EndOfMainSequence, 4.57, select),
                }
            }),
            capture_evolve_started: false,
            confirm_physics: None,
        };
        match std::env::var("STAR_MODELS_3D_FACES").as_deref() {
            Ok("hydrogen") => app.model3d.quantity = crate::views::model3d::FaceQuantity::Hydrogen,
            Ok("density") => app.model3d.quantity = crate::views::model3d::FaceQuantity::Density,
            _ => {}
        }
        if std::env::var("STAR_MODELS_HISTORY_FIT").is_ok() {
            app.history.fit_all = true;
        }
        if std::env::var("STAR_MODELS_HISTORY_AXIS").as_deref() == Ok("step") {
            app.history.axis = crate::views::history::HistoryAxis::Step;
        }
        if std::env::var("STAR_MODELS_TRUE_SIZE").is_ok() {
            app.cross.true_size = true;
            app.model3d.true_size = true;
        }
        if let Some(t) = std::env::var("STAR_MODELS_3D_TIME").ok().and_then(|v| v.parse().ok()) {
            app.model3d.freeze_at(t);
        }
        if std::env::var("STAR_MODELS_3D_STYLE").as_deref() == Ok("realistic") {
            app.model3d.style = crate::views::model3d::Style3d::Realistic;
        }
        if std::env::var("STAR_MODELS_3D_ZOOM").as_deref() == Ok("surface") {
            app.model3d.zoom_to_surface();
        }
        app.solve();
        app
    }

    fn solve(&mut self) {
        if let Err(e) = self.params.validate() {
            self.last_error = Some(e);
            return;
        }
        let job = self.worker.submit(self.params.clone(), self.model.clone());
        self.pending = Some((job, self.params.clone()));
        self.failed = None;
        self.stage = "starting".into();
        self.iteration = None;
    }

    fn handle_messages(&mut self) {
        for msg in self.worker.poll() {
            match msg {
                Msg::Progress { job, event } if self.worker.is_current(job) => match event {
                    SolveEvent::Stage(s) => {
                        self.stage = s;
                        self.iteration = None;
                    }
                    SolveEvent::Iteration { iter, max_correction, .. } => self.iteration = Some((iter, max_correction)),
                },
                Msg::Progress { .. } => {}
                Msg::Finished { job, result, elapsed } => {
                    if !self.worker.is_current(job) {
                        continue;
                    }
                    self.worker.finish(job);
                    let params = self.pending.take().map(|(_, p)| p);
                    match *result {
                        Ok(m) => {
                            if self.evolution.as_ref().is_some_and(|r| r.snapshots[0].params != m.params) {
                                self.evolution = None;
                            }
                            self.model = Some(Arc::new(m));
                            self.last_error = None;
                            self.last_elapsed = Some(elapsed);
                            self.ensure_zams();
                            if self.model.as_ref().is_some_and(|m| m.params == self.params)
                                && let Some((age, overtones)) = self.pending_open.take()
                            {
                                self.evolution = None;
                                self.evo_settings.stop = StopChoice::Age;
                                self.evo_settings.target_age_gyr = age / 1e9;
                                self.evo_settings.pre_ms = false;
                                self.evo_settings.overtones = overtones;
                                self.start_evolution();
                            }
                        }
                        Err(SolveError::Cancelled) => {}
                        Err(e) => {
                            self.last_error = Some(e.to_string());
                            self.failed = params;
                        }
                    }
                }
                Msg::Zams { key, point } => {
                    if self.zams.key == Some(key) {
                        self.zams.points.push(point);
                    }
                }
                Msg::ZamsDone { key } => {
                    if self.zams.key == Some(key) {
                        self.zams.done = true;
                    }
                }
                Msg::EvolutionStart { job, model } => {
                    if let Some(run) = &mut self.evolution
                        && run.job == Some(job)
                    {
                        run.set_start(*model);
                    }
                }
                Msg::Evolved { job, model } => {
                    if let Some(run) = &mut self.evolution
                        && run.job == Some(job)
                    {
                        run.push(*model);
                    }
                }
                Msg::EvolutionDone { job, reason, dt_yr, r_zams } => {
                    self.worker.finish(job);
                    if let Some(run) = &mut self.evolution
                        && run.job == Some(job)
                    {
                        run.job = None;
                        run.finished = Some(reason);
                        run.resume = (dt_yr > 0.0).then_some((dt_yr, r_zams));
                    }
                }
            }
        }
    }

    /// Start computing the ZAMS line if the composition changed.
    fn ensure_zams(&mut self) {
        let Some(model) = &self.model else { return };
        let key = ZamsKey::of(&model.params, self.worker.options());
        if self.zams.key != Some(key) {
            self.zams = ZamsLine { key: Some(key), points: Vec::new(), done: false };
            self.worker.submit_zams(model.params.clone(), model.clone());
        }
    }

    fn maybe_auto_solve(&mut self, now: f64) {
        if !self.auto_solve || self.params.validate().is_err() {
            return;
        }
        let solved = self.model.as_ref().map(|m| &m.params) == Some(&self.params);
        let in_flight = self.pending.as_ref().map(|(_, p)| p) == Some(&self.params);
        let failed = self.failed.as_ref() == Some(&self.params);
        if !solved && !in_flight && !failed && now - self.changed_at > 0.15 {
            self.solve();
        }
    }

    fn pin_current(&mut self) {
        let Some(model) = &self.shown_model() else { return };
        let used: Vec<usize> = self.pinned.iter().map(|p| p.slot).collect();
        let Some(slot) = (1..theme::MAX_SLOTS).find(|s| !used.contains(s)) else {
            self.notice = Some("At most 7 pinned models (one per palette color). Unpin one first.".into());
            return;
        };
        self.pinned.push(PinnedModel { model: model.clone(), slot, label: model_label(model), visible: true });
    }

    /// The model shown in the views: the selected age of an evolution run,
    /// otherwise the ZAMS model.
    fn shown_model(&self) -> Option<Arc<StarModel>> {
        self.evolution.as_ref().map(|r| r.selected_model().clone()).or_else(|| self.model.clone())
    }

    fn evo_action(&mut self, action: EvoAction) {
        match action {
            EvoAction::SunAge => {
                self.evo_settings.stop = StopChoice::Age;
                self.evo_settings.target_age_gyr = 4.57;
                self.start_evolution();
            }
            EvoAction::Start => self.start_evolution(),
            EvoAction::Stop => self.worker.cancel(),
            EvoAction::Reset => self.evolution = None,
        }
    }

    /// Show a model of a grid point (plan O.4): its parameters and physics,
    /// and for an evolved model a run to its age.
    fn grid_action(&mut self, action: crate::views::grid::GridAction) {
        use crate::views::grid::GridAction;
        match action {
            GridAction::SaveSpec(name, content) => self.notice = save_text(&name, "JSON", "json", &content),
            GridAction::Open { params, physics, age_yr, overtones } => {
                self.params = params;
                self.helium_from_z = false;
                self.evolution = None;
                self.pending_open = age_yr.filter(|a| *a > 0.0).map(|a| (a, overtones));
                self.tab = if self.pending_open.is_some() { Tab::History } else { Tab::Profiles };
                if physics != self.worker.options() {
                    if physics.is_expensive() {
                        self.confirm_physics = Some(physics);
                    } else {
                        self.apply_physics(physics);
                    }
                } else {
                    self.solve();
                }
            }
        }
    }

    fn history_action(&mut self, action: HistoryAction) {
        match action {
            HistoryAction::Evolve => self.start_evolution(),
            HistoryAction::SelectAge(age) => {
                if let Some(run) = &mut self.evolution {
                    let best = run
                        .snapshots
                        .iter()
                        .enumerate()
                        .min_by(|a, b| (a.1.globals.age_yr - age).abs().total_cmp(&(b.1.globals.age_yr - age).abs()))
                        .map(|(i, _)| i);
                    if let Some(i) = best {
                        run.selected = i;
                        run.follow = false;
                        run.playing = false;
                    }
                }
            }
            HistoryAction::Export => {
                if let Some(run) = &self.evolution {
                    let stem = format!("star_{:.2}Msun_history.csv", run.snapshots[0].params.mass);
                    self.notice = save_text(&stem, "CSV", "csv", &crate::evolution::history_csv(&run.track));
                }
            }
        }
    }

    /// Start a new run from the ZAMS model, or continue the current run from
    /// its latest model when possible.
    fn start_evolution(&mut self) {
        let Some(zams) = self.model.clone() else { return };
        if zams.params != self.params {
            self.notice = Some("Wait for the ZAMS model of the current parameters first.".into());
            return;
        }
        let opts = self.evo_settings.options();
        if let Some(run) = &mut self.evolution
            && !run.running()
            && let Some(resume) = run.resume
        {
            let latest_age = run.latest().globals.age_yr;
            let target_reached = matches!(opts.stop, stellar_core::StopCondition::Age(a) if a <= latest_age);
            if !target_reached {
                run.job = Some(self.worker.submit_evolution(run.latest().clone(), Some(resume), opts, false));
                run.finished = None;
                run.follow = true;
                return;
            }
        }
        let mut run = EvolutionRun::new(zams.clone());
        // The ZAMS point of the track shows the wind rate the run starts with.
        run.track[0].mdot = stellar_core::structure::evolve::wind_mdot(&opts.wind, &zams);
        run.job = Some(self.worker.submit_evolution(zams, None, opts, self.evo_settings.pre_ms));
        self.evolution = Some(run);
    }

    // ------------------------------------------------------------------ panels

    fn params_panel(&mut self, ui: &mut egui::Ui) {
        let dark = ui.visuals().dark_mode;
        ui.add_space(10.0);
        ui.label(RichText::new("Star Models").size(22.0).strong().color(theme::primary(dark)));
        ui.label(RichText::new("Stellar structure and evolution").color(theme::secondary(dark)));
        ui.add_space(4.0);
        self.physics_summary(ui);
        ui.add_space(8.0);
        self.model_bar(ui);
        ui.add_space(8.0);
        ui_kit::segmented(ui, &mut self.side_tab, &SideTab::ALL.map(|t| (t, t.title())));
        ui.add_space(6.0);

        let before = self.params.clone();
        egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
            match self.side_tab {
                SideTab::Star => self.star_tab(ui),
                SideTab::Physics => {
                    self.physics_panel(ui);
                    ui.add_space(8.0);
                    ui_kit::card(ui, "Mixing (evolution)", |ui| mixing_panel(ui, &mut self.params));
                }
                SideTab::Evolution => {
                    let prefs = crate::evolution::DisplayPrefs {
                        scale: &mut self.scale_mode,
                        true_size_cross: &mut self.cross.true_size,
                        true_size_3d: &mut self.model3d.true_size,
                    };
                    if let Some(action) =
                        crate::evolution::controls(ui, &mut self.evo_settings, self.evolution.as_ref(), prefs)
                    {
                        self.evo_action(action);
                    }
                }
                SideTab::Results => self.results(ui),
            }
            ui.add_space(8.0);
        });
        if self.helium_from_z {
            self.params.x = (1.0 - (Y_PRIMORDIAL + DY_DZ * self.params.z) - self.params.z).max(0.0);
        }
        // Keep X + Z ≤ 1 after Z changes.
        self.params.x = self.params.x.min(1.0 - self.params.z);
        if self.params != before {
            self.changed_at = ui.input(|i| i.time);
        }
    }

    /// One-line description of the active physics, with details on hover.
    fn physics_summary(&self, ui: &mut egui::Ui) {
        let dark = ui.visuals().dark_mode;
        let o = self.worker.options();
        ui.label(
            RichText::new(if o == PhysicsOptions::analytic() {
                format!(
                    "Physics: analytic Kramers + H⁻ opacity, fully ionized ideal gas + radiation, MLT (α = {:.2}), \
                     grey atmosphere. Qualitative, not quantitatively solar.",
                    self.params.alpha_mlt
                )
            } else {
                format!(
                    "Physics: EOS {}; opacity {}; atmosphere {}; MLT (α = {:.2}). Provisional: see About › Accuracy.",
                    o.eos.label(),
                    o.opacity.label(),
                    o.atmosphere.label(),
                    self.params.alpha_mlt
                )
            })
            .small()
            .color(theme::muted(dark)),
        )
        .on_hover_text(format!(
            "{}\n\nComposition: X, Y, Z with a fixed CNO fraction of Z. See About › Accuracy & limitations.",
            self.worker.physics().describe()
        ));
    }

    /// Current model, solve controls and parameter validation; always visible
    /// above the panel tabs.
    fn model_bar(&mut self, ui: &mut egui::Ui) {
        let dark = ui.visuals().dark_mode;
        let shown = self.shown_model();
        ui_kit::card(ui, "", |ui| {
            ui.horizontal(|ui| {
                swatch(ui, theme::series(0, dark));
                match &shown {
                    Some(m) => ui.label(RichText::new(model_label(m)).strong().color(theme::primary(dark))),
                    None => ui.label(RichText::new("No model yet").color(theme::secondary(dark))),
                };
            });
            if let Some(m) = &shown {
                let g = &m.globals;
                ui_kit::note(
                    ui,
                    format!(
                        "R {:.3} R☉  ·  L {} L☉  ·  T_eff {:.0} K  ·  {}",
                        g.radius,
                        crate::views::fmt_value(g.luminosity),
                        g.teff,
                        stellar_core::fmt_age(g.age_yr)
                    ),
                    theme::secondary(dark),
                );
                if m.params != self.params {
                    ui_kit::note(ui, "Parameters changed; showing the previous model.", theme::warning(dark));
                }
            }
            ui.add_space(2.0);
            ui.horizontal(|ui| {
                let solve =
                    egui::Button::new(RichText::new("Solve").strong().color(Color32::WHITE)).fill(theme::accent(dark));
                if ui.add(solve).on_hover_text("solve the ZAMS model of the current parameters").clicked() {
                    self.solve();
                }
                if self.worker.busy() && ui.button("Cancel").clicked() {
                    self.worker.cancel();
                    self.pending = None;
                }
                ui.checkbox(&mut self.auto_solve, "Auto-solve")
                    .on_hover_text("solve again shortly after every parameter change");
            });
            if let Some(w) = self.params.ideal_gas_warning() {
                ui_kit::note(ui, format!("Note: {w}"), theme::secondary(dark));
            }
            if let Err(e) = self.params.validate() {
                ui_kit::note(ui, format!("Invalid parameters: {e}"), theme::error(dark));
            }
        });
    }

    /// Stellar parameters: presets, mass and composition, convection and
    /// rotation, numerics.
    fn star_tab(&mut self, ui: &mut egui::Ui) {
        ui_kit::card(ui, "Preset", |ui| {
            ui.horizontal_wrapped(|ui| {
                if ui.button("Sun (X 0.70, Z 0.02)").clicked() {
                    self.params = StarParams { n_points: self.params.n_points, ..StarParams::sun() };
                }
                if ui
                    .button("Sun AGSS09")
                    .on_hover_text("protosolar X = 0.7154, Z = 0.0142 (Asplund et al. 2009)")
                    .clicked()
                {
                    self.params = StarParams { n_points: self.params.n_points, ..StarParams::sun_agss09() };
                }
            });
        });
        ui.add_space(8.0);
        ui_kit::card(ui, "Mass & composition", |ui| {
            egui::Grid::new("params").num_columns(2).spacing([10.0, 8.0]).show(ui, |ui| {
                ui.label("Mass").on_hover_text("total stellar mass");
                ui.add(
                    egui::Slider::new(&mut self.params.mass, 0.1..=100.0)
                        .logarithmic(true)
                        .suffix(" M☉")
                        .max_decimals(3),
                );
                ui.end_row();

                ui.label("X (hydrogen)");
                let x_max = 1.0 - self.params.z;
                ui.add_enabled(!self.helium_from_z, egui::Slider::new(&mut self.params.x, 0.0..=x_max).max_decimals(4));
                ui.end_row();

                ui.label("Z (metals)");
                ui.add(egui::Slider::new(&mut self.params.z, 1e-4..=0.1).logarithmic(true).max_decimals(5));
                ui.end_row();

                ui.label("Y (helium)");
                if self.helium_from_z {
                    ui.label(
                        RichText::new(format!("{:.4}  = {Y_PRIMORDIAL} + {DY_DZ} Z", self.params.y())).monospace(),
                    );
                } else {
                    ui.label(RichText::new(format!("{:.4}  = 1 − X − Z", self.params.y())).monospace());
                }
                ui.end_row();
            });
            ui.checkbox(&mut self.helium_from_z, "Helium follows metallicity").on_hover_text(format!(
                "Y = Y_p + (ΔY/ΔZ) Z with Y_p = {Y_PRIMORDIAL}, ΔY/ΔZ = {DY_DZ} (MIST models, Choi et al. 2016), \
                 X = 1 − Y − Z: the X slider follows Z. At Z = 0.0142 this gives the protosolar X = 0.7155. \
                 An input mode only; the physics is unchanged"
            ));
        });
        ui.add_space(8.0);
        ui_kit::card(ui, "Convection & rotation", |ui| {
            egui::Grid::new("params_conv").num_columns(2).spacing([10.0, 8.0]).show(ui, |ui| {
                ui.label("α_MLT").on_hover_text("mixing-length parameter: mixing length = α · pressure scale height");
                ui.add(egui::Slider::new(&mut self.params.alpha_mlt, 0.3..=3.0).max_decimals(2));
                ui.end_row();

                ui.label("Ω/Ω_crit").on_hover_text(
                    "rotation in the structure (plan 5.2): solid rotation on the ZAMS at Ω = ω Ω_crit, \
                     Ω_crit² = 8GM/(27R³). Spherical approximation: the centrifugal force is averaged over each \
                     shell, the layers stay spherical. During evolution radiative shells keep their angular \
                     momentum, mixed zones rotate as solid bodies, a wind carries its angular momentum away; \
                     no magnetic braking. Against the MIST rotating models: R right to 1%, L up to 2% too faint. \
                     0 = no rotation",
                );
                let (wlo, whi) = StarParams::OMEGA_RANGE;
                ui.add(egui::Slider::new(&mut self.params.omega, wlo..=whi).max_decimals(2));
                ui.end_row();
            });
        });
        ui.add_space(8.0);
        ui_kit::card(ui, "Advanced", |ui| {
            egui::Grid::new("adv").num_columns(2).spacing([10.0, 8.0]).show(ui, |ui| {
                ui.label("CNO fraction of Z")
                    .on_hover_text("mass fraction of metals in C, N and O (feeds the CNO cycle)");
                ui.add(egui::Slider::new(&mut self.params.f_cno, 0.0..=1.0).max_decimals(2));
                ui.end_row();
                ui.label("Core overshoot α_ov").on_hover_text(
                    "step overshoot of a convective core during evolution: the mixed region extends \
                     α_ov · min(H_P, r_cc) beyond the Schwarzschild boundary r_cc (mixing only; \
                     the temperature gradient there stays radiative). 0 = off",
                );
                let (olo, ohi) = StarParams::ALPHA_OV_RANGE;
                ui.add(egui::Slider::new(&mut self.params.alpha_ov, olo..=ohi).max_decimals(2));
                ui.end_row();
                ui.label("Mesh points");
                ui.add(egui::Slider::new(&mut self.params.n_points, 200..=3000).logarithmic(true));
                ui.end_row();
            });
        });
    }

    /// Selectors of the cool-star physics (plans 3.x, 6.x, 7.x). Changing them
    /// discards the current model and run and solves again.
    fn physics_panel(&mut self, ui: &mut egui::Ui) {
        let dark = ui.visuals().dark_mode;
        let mut o = self.worker.options();
        ui_kit::card(ui, "Microphysics", |ui| {
            egui::Grid::new("physics").num_columns(2).spacing([10.0, 8.0]).show(ui, |ui| {
                ui.label("Equation of state").on_hover_text(
                    "ideal: fully ionised ideal gas + radiation. Fermi–Dirac: degenerate electrons; with ionisation \
                     of H and He, the Pols et al. (1995) pressure-ionisation term and H₂ in the full version. \
                     Paczyński (1983) is for comparison only. The Fermi–Dirac EOSs need a lot of computing \
                     power (asks before switching on).",
                );
                let eos_label = |c: EosChoice| {
                    if c.is_fermi_dirac() { format!("{} — slow", c.label()) } else { c.label().to_owned() }
                };
                egui::ComboBox::from_id_salt("eos").selected_text(eos_label(o.eos)).show_ui(ui, |ui| {
                    for c in EosChoice::ALL {
                        ui.selectable_value(&mut o.eos, c, eos_label(c));
                    }
                });
                ui.end_row();
                ui.label("Opacity").on_hover_text(
                    "analytic formulas, or the OPAL (Iglesias & Rogers 1996) and Ferguson et al. (2005) tables \
                     for the Grevesse & Noels (1993) mixture, with Potekhin's electron conduction",
                );
                egui::ComboBox::from_id_salt("opacity").selected_text(o.opacity.label()).show_ui(ui, |ui| {
                    for c in OpacityChoice::ALL {
                        ui.selectable_value(&mut o.opacity, c, c.label());
                    }
                });
                ui.end_row();
                ui.label("Atmosphere").on_hover_text(
                    "grey Eddington photosphere with one κ; or an integrated atmosphere (grey or the solar \
                     Krishna Swamy 1966 T(τ)) with convection and the local opacity",
                );
                egui::ComboBox::from_id_salt("atmosphere").selected_text(o.atmosphere.label()).show_ui(ui, |ui| {
                    for c in AtmosphereChoice::ALL {
                        ui.selectable_value(&mut o.atmosphere, c, c.label());
                    }
                });
                ui.end_row();
                ui.label("Thermal neutrinos").on_hover_text(
                    "energy lost by pair, photo, plasma and bremsstrahlung neutrinos (Itoh et al. 1996): \
                     dL/dm = ε_nuc + ε_grav − ε_ν. Negligible on the main sequence; they cool degenerate \
                     helium cores and move the temperature maximum off-centre",
                );
                ui.checkbox(&mut o.neutrinos, "ε_ν (Itoh et al. 1996)");
                ui.end_row();
            });
            if o.is_expensive() {
                ui.add_space(4.0);
                ui_kit::note(
                    ui,
                    "Fermi–Dirac EOS on: needs a lot of computing power (tens of seconds for a new model, about a \
                     second per evolution step at 400 points). Choose \"Analytic (default)\" or the ideal gas to go back.",
                    theme::warning(dark),
                );
            }
            if o.opacity == OpacityChoice::Tables && o.eos == EosChoice::Ideal {
                ui_kit::note(
                    ui,
                    "Tables with the fully ionised ideal gas: no converged models below about 0.75 M☉ \
                     (cool molecular atmospheres need the full EOS).",
                    theme::secondary(dark),
                );
            }
            if o.opacity == OpacityChoice::Tables {
                ui_kit::note(
                    ui,
                    format!(
                        "Tables use the {} mixture (CNO fraction {:.3}); set the CNO fraction to match.",
                        stellar_core::mixture::GN93.name,
                        stellar_core::mixture::GN93.f_cno
                    ),
                    theme::secondary(dark),
                );
                if let Ok(c) = self.params.composition()
                    && let Some(note) = TabulatedOpacity::composition_note(&c)
                {
                    ui_kit::note(ui, format!("Note: {note}"), theme::secondary(dark));
                }
            }
        });
        ui.add_space(8.0);
        ui_kit::card(ui, "Physics presets", |ui| {
            ui.horizontal_wrapped(|ui| {
                if ui.button("Analytic (default)").on_hover_text("fast, qualitative physics").clicked() {
                    o = PhysicsOptions::analytic();
                }
                if ui
                    .button("All upgrades")
                    .on_hover_text(
                        "Full Fermi–Dirac EOS, opacity tables, Krishna Swamy atmosphere. Slow: needs a lot of \
                         computing power (asks before switching on)",
                    )
                    .clicked()
                {
                    o = PhysicsOptions::all_upgrades();
                }
                if ui
                    .button("Red giants")
                    .on_hover_text(
                        "All upgrades plus thermal neutrinos: the full red-giant core physics. \
                         \"As far as possible\" runs climb the red-giant branch and stop at helium \
                         ignition in the degenerate core (L_He ≥ 10 L☉). To follow the flash and later phases use \
                         Post-main sequence. Slow (Fermi–Dirac EOS): about a second per evolution step at 400 points \
                         (asks before switching on)",
                    )
                    .clicked()
                {
                    o = PhysicsOptions::red_giant();
                }
                if ui
                    .button("Post-main sequence")
                    .on_hover_text(
                        "The red-giant physics with the Coulomb corrections of the ions, and the evolution options for \
                         runs past the main sequence (Evolution › Post-main-sequence options: full reaction network, \
                         energy form of ε_grav, predictive mixing, finer mesh and time-step control, helium flash \
                         followed). Checked against published tracks (About › Accuracy & limitations). About a \
                         second per step at 400 points: from half an hour (5 M☉ to the end of core helium burning) \
                         to a few hours (1 M☉ through the helium flash; asks before switching on)",
                    )
                    .clicked()
                {
                    o = PhysicsOptions::post_main_sequence();
                    self.evo_settings.post_ms = true;
                }
                if ui
                    .button("Calibrated Sun")
                    .on_hover_text(
                        "All upgrades with the solar calibration (plan 8.6): Y₀ = 0.2929, Z₀ = 0.01967 \
                         ((Z/X)₀ = 0.0286), α_MLT = 2.225, gravitational settling on: L☉, R☉ and the surface \
                         Z/X = 0.0245 (Grevesse & Noels 1993) at 4.57 Gyr. Slow: uses the Fermi–Dirac EOS (asks \
                         before switching on)",
                    )
                    .clicked()
                {
                    o = PhysicsOptions::all_upgrades();
                    self.params = StarParams {
                        mass: self.params.mass,
                        n_points: self.params.n_points,
                        ..StarParams::sun_calibrated()
                    };
                }
            });
        });
        let current = self.worker.options();
        if o != current {
            if o.is_expensive() && !current.is_expensive() {
                // Fermi–Dirac only on demand: ask first (see `confirm_physics_dialog`).
                self.confirm_physics = Some(o);
            } else {
                self.apply_physics(o);
            }
        }
    }

    /// Asks before switching to the Fermi–Dirac EOS, which needs a lot of
    /// computing power.
    fn confirm_physics_dialog(&mut self, ctx: &egui::Context) {
        let Some(o) = self.confirm_physics else { return };
        let mut answer = None;
        let modal = egui::Modal::new(egui::Id::unique("confirm_fermi_dirac")).show(ctx, |ui| {
            ui.set_max_width(440.0);
            ui.heading("Switch on the Fermi–Dirac EOS?");
            ui.add_space(6.0);
            ui.label(stellar_core::physics::options::COMPUTE_WARNING);
            ui.add_space(4.0);
            ui.label(RichText::new(format!("Equation of state: {}", o.eos.label())).small());
            ui.add_space(8.0);
            ui.horizontal(|ui| {
                if ui.button("Use it (slow)").clicked() {
                    answer = Some(true);
                }
                if ui.button("Cancel").clicked() {
                    answer = Some(false);
                }
            });
        });
        if modal.should_close() && answer.is_none() {
            answer = Some(false);
        }
        match answer {
            Some(true) => {
                self.confirm_physics = None;
                self.apply_physics(o);
            }
            Some(false) => self.confirm_physics = None,
            None => {}
        }
    }

    /// Applies new physics options: discards the current model and run and solves again.
    fn apply_physics(&mut self, o: PhysicsOptions) {
        self.worker.cancel();
        self.worker.set_options(o);
        self.model = None;
        self.evolution = None;
        self.zams = ZamsLine::default();
        self.pending = None;
        self.failed = None;
        self.solve();
    }

    fn results(&mut self, ui: &mut egui::Ui) {
        let Some(model) = self.shown_model() else {
            ui.label("No model yet.");
            return;
        };
        ui_kit::segmented(ui, &mut self.results_tab, &ResultsTab::ALL.map(|t| (t, t.title())));
        ui.add_space(6.0);
        match self.results_tab {
            ResultsTab::Overview => results_overview(ui, &model),
            ResultsTab::Interior => results_interior(ui, &model),
            ResultsTab::Seismology => results_seismology(ui, &model),
            ResultsTab::Checks => results_checks(ui, &model),
        }
        ui.add_space(8.0);
        self.pin_export_card(ui, &model);
    }

    /// Pinning and file export of the shown model.
    fn pin_export_card(&mut self, ui: &mut egui::Ui, model: &Arc<StarModel>) {
        ui_kit::card(ui, "Keep & export", |ui| {
            if ui
                .button("Pin current model")
                .on_hover_text("keep this model for comparison (Compare tab, overlays, HR diagram)")
                .clicked()
            {
                self.pin_current();
            }
            ui.add_space(2.0);
            ui.horizontal_wrapped(|ui| {
                let stem = format!("star_{:.2}Msun", model.params.mass);
                if ui.button("Profile CSV").clicked() {
                    self.notice = save_text(&format!("{stem}.csv"), "CSV", "csv", &profile_csv(model));
                }
                if ui.button("Summary JSON").clicked() {
                    self.notice = save_text(&format!("{stem}.json"), "JSON", "json", &summary_json(model));
                }
                if let Some(run) = &self.evolution
                    && ui
                        .button("Track CSV")
                        .on_hover_text("global properties of every model on the timeline")
                        .clicked()
                {
                    let refs: Vec<&StarModel> = run.snapshots.iter().map(|m| m.as_ref()).collect();
                    self.notice =
                        save_text(&format!("{stem}_track.csv"), "CSV", "csv", &stellar_core::output::track_csv(&refs));
                }
                if ui.button("Screenshot PNG").clicked()
                    && let Some(path) = rfd::FileDialog::new()
                        .set_file_name(format!("{stem}_{}.png", self.tab.slug()))
                        .add_filter("PNG", &["png"])
                        .save_file()
                {
                    let saved = Arc::new(AtomicBool::new(false));
                    request_png(ui.ctx(), path.clone(), saved);
                    self.notice = Some(format!("Screenshot saved to {}", path.display()));
                }
            });
        });
    }

    fn status_bar(&mut self, ui: &mut egui::Ui) {
        let dark = ui.visuals().dark_mode;
        ui.horizontal(|ui| {
            if let Some(run) = self.evolution.as_ref().filter(|r| r.running()) {
                ui.spinner();
                let g = &run.latest().globals;
                ui.label(format!(
                    "Evolving: {} steps, age {}, {}, L = {} L☉, T_eff = {:.0} K",
                    run.track.len() - 1,
                    stellar_core::fmt_age(g.age_yr),
                    g.phase.label(),
                    crate::views::fmt_value(g.luminosity),
                    g.teff
                ));
            } else if self.worker.busy() {
                ui.spinner();
                let it = self
                    .iteration
                    .map(|(i, c)| format!("  · Newton iteration {i}, max|Δy| = {c:.2e}"))
                    .unwrap_or_default();
                ui.label(format!("Solving: {}{it}", self.stage));
            } else if let Some(e) = &self.last_error {
                ui.colored_label(theme::error(dark), "Error:");
                ui.label(e);
            } else if let (Some(m), Some(t)) = (&self.model, self.last_elapsed) {
                ui.label(format!(
                    "Converged: {} mesh points, {} Newton iterations in the last step, {:.0} ms",
                    m.profile.len(),
                    m.globals.newton_iterations,
                    t.as_secs_f64() * 1e3
                ));
            }
            if let Some(n) = self.notice.clone() {
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if ui.small_button("×").on_hover_text("dismiss").clicked() {
                        self.notice = None;
                    }
                    ui.label(RichText::new(n).color(theme::secondary(dark)));
                });
            }
        });
    }

    fn top_bar(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            ui.spacing_mut().item_spacing.x = 3.0;
            ui.spacing_mut().button_padding = egui::vec2(9.0, 5.0);
            for (i, group) in Tab::GROUPS.iter().enumerate() {
                if i > 0 {
                    ui.add_space(4.0);
                    ui.separator();
                    ui.add_space(4.0);
                }
                for &tab in group.iter() {
                    ui.selectable_value(&mut self.tab, tab, tab.title()).on_hover_text(tab.hint());
                }
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                egui::widgets::global_theme_preference_buttons(ui);
            });
        });
    }

    /// x-axis choice above the profile plots.
    fn axis_toolbar(&mut self, ui: &mut egui::Ui) {
        let dark = ui.visuals().dark_mode;
        ui.horizontal(|ui| {
            ui.label(RichText::new("x axis").color(theme::secondary(dark))).on_hover_text(
                "r/R and m/M: radius and mass coordinate. log P (detail tabs) spreads out the thin outer \
                 envelope, where opacity, gradients and convection change fastest",
            );
            if self.tab == Tab::Profiles {
                let options = [XAxis::Radius, XAxis::Mass].map(|a| (a, a.name()));
                ui_kit::segmented(ui, &mut self.profile_axis, &options);
            } else {
                let options = XAxis::ALL.map(|a| (a, a.name()));
                ui_kit::segmented(ui, &mut self.detail_axis, &options);
            }
        });
        ui.add_space(4.0);
    }

    fn central(&mut self, ui: &mut egui::Ui) {
        if self.tab == Tab::About {
            crate::views::about::show(ui, &mut self.about, &self.params, self.worker.physics());
            return;
        }
        if let Some(run) = &mut self.evolution {
            crate::evolution::timeline(ui, run, &mut self.scale_mode);
            ui.separator();
        }
        // The switch lives in the left panel and in the timeline; either may change it.
        let scale_changed = self.scale_mode != self.last_scale_mode;
        self.last_scale_mode = self.scale_mode;
        let Some(model) = self.shown_model() else {
            ui.centered_and_justified(|ui| {
                if let Some(e) = &self.last_error {
                    ui.label(format!("Could not compute a model: {e}"));
                } else {
                    ui.spinner();
                }
            });
            return;
        };
        if matches!(self.tab, Tab::Profiles | Tab::Extra | Tab::Compare) {
            self.axis_toolbar(ui);
        }
        let x_axis = if self.tab == Tab::Profiles { self.profile_axis } else { self.detail_axis };
        let track = self.evolution.as_ref().map(|r| r.track.as_slice()).unwrap_or(&[]);
        let fixed_mode = self.scale_mode == ScaleMode::FixedForRun;
        let fixed = self.evolution.as_ref().filter(|_| fixed_mode).map(|r| &r.ranges);
        let v = ViewCtx {
            model: &model,
            pinned: &self.pinned,
            x_axis,
            dark: ui.visuals().dark_mode,
            track,
            fixed,
            run: self.evolution.as_ref().map(|r| &r.ranges),
            zoom_track: self.evolution.is_some() && !fixed_mode,
            reset_plots: scale_changed,
        };
        match self.tab {
            Tab::Profiles => crate::views::profiles::show(ui, &v),
            Tab::Extra => crate::views::extra::show(ui, &v),
            Tab::CrossSection => crate::views::cross_section::show(ui, &v, &mut self.cross),
            Tab::Model3d => crate::views::model3d::show(ui, &v, &mut self.model3d),
            Tab::Hr => crate::views::hr::show(ui, &v, &self.zams),
            Tab::History => {
                if let Some(action) = crate::views::history::show(ui, &v, &mut self.history) {
                    self.history_action(action);
                }
            }
            Tab::Modes => match crate::views::modes::show(ui, &v, &mut self.modes) {
                Some(crate::views::modes::ModesAction::Export(name, content)) => {
                    if let Some(msg) = save_text(&name, "CSV", "csv", &content) {
                        self.notice = Some(msg);
                    }
                }
                Some(crate::views::modes::ModesAction::ShowIn3d(mode)) => {
                    self.model3d.surface_mode = Some(mode);
                    self.tab = Tab::Model3d;
                }
                None => {}
            },
            Tab::LightCurve => {
                let track = self.evolution.as_ref().map(|r| r.track.as_slice());
                match crate::views::lightcurve::show(ui, &v, &mut self.lightcurve, track) {
                    Some(crate::views::lightcurve::LightCurveAction::SelectAge(age)) => {
                        self.history_action(HistoryAction::SelectAge(age))
                    }
                    Some(crate::views::lightcurve::LightCurveAction::Export(name, content)) => {
                        self.notice = save_text(&name, "CSV", "csv", &content)
                    }
                    None => {}
                }
            }
            Tab::Grid => {
                let setup = self.lightcurve.setup();
                let version = self.lightcurve.setup_version();
                let options = self.worker.options();
                if let Some(a) =
                    crate::views::grid::show(ui, &mut self.grid, &self.params, &options, &setup, version, v.dark)
                {
                    self.grid_action(a);
                }
            }
            Tab::About => {} // handled above
            Tab::Compare => {
                if let Some(action) = crate::views::compare::show(ui, &v, &mut self.compare) {
                    match action {
                        CompareAction::ToggleVisible(i) => self.pinned[i].visible ^= true,
                        CompareAction::Unpin(i) => {
                            self.pinned.remove(i);
                        }
                        CompareAction::UnpinAll => self.pinned.clear(),
                    }
                }
            }
        }
    }

    fn drive_capture(&mut self, ctx: &egui::Context, now: f64) {
        let Some(cap) = &mut self.capture else { return };
        ctx.request_repaint();
        if cap.started == 0.0 {
            cap.started = now;
        }
        let mut ready = self.model.is_some() && (self.zams.done || now - cap.started > 20.0);
        if ready && let Some((stop, age, select)) = self.capture_evolve.clone() {
            if !self.capture_evolve_started {
                self.capture_evolve_started = true;
                self.evo_settings.stop = stop;
                self.evo_settings.target_age_gyr = age;
                self.start_evolution();
                return;
            }
            let finished = self.evolution.as_ref().is_some_and(|r| !r.running());
            ready = finished || now - cap.started > 180.0;
            if ready && let Some(run) = &mut self.evolution {
                run.follow = false;
                run.playing = false;
                let n = run.snapshots.len();
                run.selected = match select.split_once(':') {
                    Some(("frac", f)) => {
                        ((f.parse::<f64>().unwrap_or(1.0) * (n - 1) as f64).round() as usize).min(n - 1)
                    }
                    _ if select == "pulsating" => run
                        .snapshots
                        .iter()
                        .position(|m| {
                            stellar_core::pulsation::classify(m.globals.teff, m.globals.luminosity)
                                == Some(stellar_core::pulsation::PulsatorType::Cepheid)
                        })
                        .or_else(|| {
                            run.snapshots.iter().position(|m| {
                                stellar_core::pulsation::classify(m.globals.teff, m.globals.luminosity).is_some()
                            })
                        })
                        .unwrap_or(n - 1),
                    _ => n - 1,
                };
            }
        }
        if !ready {
            return;
        }
        if cap.step >= cap.tabs.len() {
            ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            return;
        }
        let tab = cap.tabs[cap.step];
        self.tab = tab;
        cap.frames += 1;
        if cap.frames == 6 && !cap.requested {
            cap.requested = true;
            let path = cap.dir.join(format!("{}.png", tab.slug()));
            request_png(ctx, path, cap.saved.clone());
        }
        if cap.saved.swap(false, Ordering::SeqCst) {
            cap.step += 1;
            cap.frames = 0;
            cap.requested = false;
        }
    }
}

fn save_text(name: &str, kind: &str, ext: &str, content: &str) -> Option<String> {
    let path = rfd::FileDialog::new().set_file_name(name).add_filter(kind, &[ext]).save_file()?;
    Some(match std::fs::write(&path, content) {
        Ok(()) => format!("Saved {}", path.display()),
        Err(e) => format!("Could not save {}: {e}", path.display()),
    })
}

/// Ask egui for a screenshot of the next frame and write it as PNG.
fn request_png(ctx: &egui::Context, path: PathBuf, saved: Arc<AtomicBool>) {
    let ctx2 = ctx.clone();
    ctx.request_screenshot(move |image| {
        if let Err(e) = write_png(&path, &image) {
            eprintln!("screenshot failed: {e}");
        }
        saved.store(true, Ordering::SeqCst);
        ctx2.request_repaint();
    });
}

fn write_png(path: &std::path::Path, image: &egui::ColorImage) -> Result<(), Box<dyn std::error::Error>> {
    let [w, h] = image.size;
    let file = std::io::BufWriter::new(std::fs::File::create(path)?);
    let mut enc = png::Encoder::new(file, w as u32, h as u32);
    enc.set_color(png::ColorType::Rgba);
    enc.set_depth(png::BitDepth::Eight);
    let mut writer = enc.write_header()?;
    let bytes: Vec<u8> = image.pixels.iter().flat_map(|c| c.to_srgba_unmultiplied()).collect();
    writer.write_image_data(&bytes)?;
    Ok(())
}

impl eframe::App for StarApp {
    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        let now = ui.input(|i| i.time);
        self.handle_messages();
        self.maybe_auto_solve(now);
        let ctx = ui.ctx().clone();
        self.drive_capture(&ctx, now);
        if self.worker.busy() || (self.auto_solve && self.changed_at >= 0.0 && now - self.changed_at < 0.3) {
            ctx.request_repaint_after(Duration::from_millis(50));
        }
        if let Some(run) = &mut self.evolution {
            run.tick(ui.input(|i| i.stable_dt).min(0.1));
            if run.playing {
                ctx.request_repaint();
            }
        }

        egui::Panel::top("top").show(ui, |ui| {
            ui.add_space(6.0);
            self.top_bar(ui);
            ui.add_space(6.0);
        });
        egui::Panel::bottom("status").show(ui, |ui| {
            ui.add_space(2.0);
            self.status_bar(ui);
            ui.add_space(2.0);
        });
        egui::Panel::left("params").resizable(true).default_size(390.0).min_size(320.0).show(ui, |ui| {
            self.params_panel(ui);
        });
        self.confirm_physics_dialog(&ctx);
        egui::CentralPanel::default().show(ui, |ui| self.central(ui));
    }
}

/// Why post-main-sequence models are only qualitative without the physics for them.
pub const POST_MS_NOTE: &str = "With the default (analytic) physics, not modelled: electron degeneracy, H/He ionization, \
     conductive opacity, molecular opacities and thermal neutrinos. Physics › Post-main sequence has all of them; its \
     runs are checked against published tracks.";

/// Whether a model comes from a run with the physics and the options for the
/// phases after the main sequence (plan P.18).
fn has_post_ms_physics(m: &StarModel) -> bool {
    m.physics.contains("Fermi–Dirac")
        && m.physics.contains("conduction")
        && m.physics.contains("thermal neutrinos")
        && m.profile.net_at(0).iter().any(|v| *v > 0.0)
}

/// Compact phase name for the results table.
fn short_phase(p: stellar_core::Phase) -> &'static str {
    use stellar_core::Phase::*;
    match p {
        PreMainSequence => "pre-MS",
        Zams => "ZAMS",
        MainSequence => "main seq.",
        ShellHydrogen => "H shell",
        RedGiant => "red giant",
        CoreHelium => "core He",
        HeliumFlash => "He flash",
        EarlyAgb => "early AGB",
        ThermallyPulsingAgb => "TP-AGB",
    }
}

/// Mixing options of evolution runs (plans 8.1–8.5). Each option implies the
/// diffusion step; all are off by default.
fn mixing_panel(ui: &mut egui::Ui, params: &mut StarParams) {
    use stellar_core::structure::model::MixingParams;
    let m = &mut params.mixing;
    egui::Grid::new("mixing").num_columns(2).spacing([10.0, 8.0]).show(ui, |ui| {
        ui.label("Diffusion").on_hover_text(
            "mix the composition by diffusion with D = ⅓ v_conv ℓ (plan 8.1) instead of mixing every \
                 convective zone instantly. Any option below also switches this on",
        );
        ui.checkbox(&mut m.diffusion, "mix by diffusion");
        ui.end_row();
        ui.label("Exponential overshoot f").on_hover_text(
            "D_ov = D₀ exp(−2|r − r₀|/(f H_P,0)) beyond every convective boundary (Herwig 2000), \
                 r₀ = f₀ H_P inside the zone. Typical f ≈ 0.016 for intermediate-mass stars. 0 = off",
        );
        let (lo, hi) = MixingParams::F_OV_RANGE;
        ui.add(egui::Slider::new(&mut m.f_ov, lo..=hi).max_decimals(3));
        ui.end_row();
        ui.label("Overshoot below the envelope f").on_hover_text(
            "exponential overshoot at the base of the convective envelope only (at least f). The third dredge-up of \
                 thermally pulsing AGB stars depends on it: a choice (Herwig 2000: 0.016). 0 = as f",
        );
        let (lo, hi) = MixingParams::F_OV_ENV_RANGE;
        ui.add(egui::Slider::new(&mut m.f_ov_env, lo..=hi).max_decimals(3));
        ui.end_row();
        ui.label("Overshoot at pulses f").on_hover_text(
            "exponential overshoot at the base of the convective zone of a thermal pulse only (0: as above). \
                 Makes the pulses stronger and the third dredge-up deeper; NuGrid models use 0.008",
        );
        ui.add(egui::Slider::new(&mut m.f_ov_pulse, lo..=hi).max_decimals(3));
        ui.end_row();
        ui.label("Overshoot f₀").on_hover_text(
            "distance of the reference point r₀ inside the convective zone, in H_P. No source fixes it; \
                 keep it small compared with f",
        );
        let (lo, hi) = MixingParams::F0_OV_RANGE;
        ui.add_enabled(
            m.f_ov.max(m.f_ov_env).max(m.f_ov_pulse) > 0.0,
            egui::Slider::new(&mut m.f0_ov, lo..=hi).max_decimals(4),
        );
        ui.end_row();
        ui.label("Ledoux criterion").on_hover_text(
            "convective only where ∇_rad > ∇_L = ∇_ad + B/δ; layers with ∇_ad < ∇_rad ≤ ∇_L are \
                 semiconvective and mixed slowly, D_sc = α_sc K/(6c_Pρ)(∇_rad − ∇_ad)/(∇_L − ∇_rad) \
                 (Langer et al. 1983). Mixing only: the temperature gradient is unchanged",
        );
        ui.checkbox(&mut m.ledoux, "Ledoux + semiconvection");
        ui.end_row();
        ui.label("Semiconvection α_sc");
        let (lo, hi) = MixingParams::ALPHA_SC_RANGE;
        ui.add_enabled(m.ledoux, egui::Slider::new(&mut m.alpha_sc, lo..=hi).logarithmic(true).max_decimals(3));
        ui.end_row();
        ui.label("Rotational mixing").on_hover_text(
            "Eddington–Sweet circulation, secular and dynamical shear as diffusion (Heger, Langer & \
                 Woosley 2000), D = f_c Σ D_i for the composition, ν = Σ D_i for the angular momentum; \
                 μ-gradients weighted by f_μ. Needs Ω/Ω_crit > 0",
        );
        ui.checkbox(&mut m.rotational, "circulation + shear");
        ui.end_row();
        ui.label("f_c, f_μ");
        ui.horizontal(|ui| {
            let (lo, hi) = MixingParams::F_C_RANGE;
            ui.add_enabled(m.rotational, egui::DragValue::new(&mut m.f_c).range(lo..=hi).speed(0.001));
            let (lo, hi) = MixingParams::F_MU_RANGE;
            ui.add_enabled(m.rotational, egui::DragValue::new(&mut m.f_mu).range(lo..=hi).speed(0.001));
        });
        ui.end_row();
        ui.label("Gravitational settling").on_hover_text(
            "helium and metals sink relative to hydrogen, with the diffusion velocities of Burgers' \
                 equations as solved by Thoul, Bahcall & Loeb (1994). For stars with convective envelopes; \
                 without radiative levitation it empties the surface of a radiative envelope",
        );
        ui.checkbox(&mut m.settling, "settling of He and metals");
        ui.end_row();
    });
}

// ---------------------------------------------------------------------------
// Results tables

/// One line of a results table: name (with an optional explanation on hover),
/// model value and the present-day Sun for orientation.
struct Row {
    name: &'static str,
    tip: &'static str,
    val: String,
    sun: String,
}

fn row(name: &'static str, tip: &'static str, val: String, sun: impl Into<String>) -> Row {
    Row { name, tip, val, sun: sun.into() }
}

/// A striped two- or three-column table (the third column is the Sun today).
fn results_table(ui: &mut egui::Ui, id: &str, rows: &[Row], with_sun: bool) {
    let dark = ui.visuals().dark_mode;
    egui::Grid::new(id).num_columns(if with_sun { 3 } else { 2 }).striped(true).spacing([14.0, 5.0]).show(ui, |ui| {
        if with_sun {
            ui.label("");
            ui.label(RichText::new("Model").small().strong().color(theme::secondary(dark)));
            ui.label(RichText::new("Sun today").small().color(theme::muted(dark)))
                .on_hover_text("present-day Sun (4.6 Gyr old) for orientation; a ZAMS model is the young star");
            ui.end_row();
        }
        for r in rows {
            let label = ui.label(RichText::new(r.name).color(theme::secondary(dark)));
            if !r.tip.is_empty() {
                label.on_hover_text(r.tip);
            }
            ui.label(RichText::new(&r.val).monospace().color(theme::primary(dark)));
            if with_sun {
                ui.label(RichText::new(&r.sun).monospace().color(theme::muted(dark)));
            }
            ui.end_row();
        }
    });
}

fn none_or(v: f64) -> String {
    if v > 0.0 { format!("{v:.4}") } else { "none".into() }
}

/// Key figures, surface properties and the evolutionary state.
fn results_overview(ui: &mut egui::Ui, model: &StarModel) {
    let dark = ui.visuals().dark_mode;
    let g = &model.globals;
    ui_kit::card(ui, "Key figures", |ui| {
        ui.columns(2, |c| {
            ui_kit::stat_tile(
                &mut c[0],
                "Radius",
                &format!("{:.4} R☉", g.radius),
                &format!("Sun today {:.3}", SunToday::R),
            );
            ui_kit::stat_tile(
                &mut c[1],
                "Luminosity",
                &format!("{} L☉", crate::views::fmt_value(g.luminosity)),
                &format!("Sun today {:.3}", SunToday::L),
            );
            ui_kit::stat_tile(
                &mut c[0],
                "Effective temperature",
                &format!("{:.0} K", g.teff),
                &format!("Sun today {:.0} K", SunToday::TEFF),
            );
            ui_kit::stat_tile(&mut c[1], "Age", &stellar_core::fmt_age(g.age_yr), "Sun today 4.57 Gyr");
        });
    });
    ui.add_space(8.0);
    ui_kit::card(ui, "Surface & state", |ui| {
        let mut rows = vec![
            row("log g", "surface gravity, g in cm s⁻²", format!("{:.3}", g.log_g), "4.438"),
            row("Phase", "", short_phase(g.phase).into(), "main seq."),
            row(
                "X_c / He core [m/M]",
                "central hydrogen mass fraction / mass coordinate of the helium core",
                format!("{:.4} / {:.3}", g.x_c, g.he_core_q),
                "0.34 / 0",
            ),
            row(
                "Grav. redshift [m/s]",
                "v_z = G M / (R c): the gravitational redshift of light from the surface, as a velocity. \
                 An output only; general relativity is not modelled in the structure (corrections 10⁻⁶ – 10⁻⁵)",
                format!("{:.0}", g.grav_redshift_m_s),
                "636",
            ),
        ];
        if (g.mass - model.params.mass).abs() > 1e-9 * model.params.mass {
            rows.insert(0, row("M [M☉]", "current mass after wind losses", format!("{:.4}", g.mass), "1.000"));
        }
        results_table(ui, "results_overview", &rows, true);
        if let Some(kind) = stellar_core::pulsation::classify(g.teff, g.luminosity) {
            ui.add_space(4.0);
            ui_kit::note(
                ui,
                format!("In the empirical instability strip: {} (by HR position)", kind.label()),
                theme::secondary(dark),
            )
            .on_hover_text(INSTABILITY_NOTE);
        }
        if matches!(
            g.phase,
            stellar_core::Phase::ShellHydrogen
                | stellar_core::Phase::RedGiant
                | stellar_core::Phase::CoreHelium
                | stellar_core::Phase::HeliumFlash
                | stellar_core::Phase::EarlyAgb
                | stellar_core::Phase::ThermallyPulsingAgb
        ) {
            ui.add_space(4.0);
            if has_post_ms_physics(model) {
                ui_kit::note(
                    ui,
                    "After the main sequence: accuracy by phase in About › Accuracy & limitations",
                    theme::secondary(dark),
                );
            } else {
                ui_kit::note(
                    ui,
                    "After the main sequence: qualitative only (see About › Accuracy & limitations)",
                    theme::warning(dark),
                )
                .on_hover_text(POST_MS_NOTE);
            }
        }
    });
}

/// Central conditions, zones, burning and rotation.
fn results_interior(ui: &mut egui::Ui, model: &StarModel) {
    let dark = ui.visuals().dark_mode;
    let g = &model.globals;
    ui_kit::card(ui, "Centre", |ui| {
        let rows = [
            row("T_c [K]", "central temperature", format!("{:.3e}", g.tc), format!("{:.3e}", SunToday::TC)),
            row("ρ_c [g cm⁻³]", "central density", crate::views::fmt_value(g.rhoc), format!("{:.0}", SunToday::RHOC)),
            row("P_c [dyn cm⁻²]", "central pressure", format!("{:.3e}", g.pc), "2.4e17"),
        ];
        results_table(ui, "results_centre", &rows, true);
    });
    ui.add_space(8.0);
    ui_kit::card(ui, "Zones & burning", |ui| {
        let mut rows = vec![row(
            "Conv. core [m/M]",
            "mass coordinate of the convective core boundary",
            none_or(g.conv_core_q),
            "none",
        )];
        if model.params.alpha_ov > 0.0 {
            rows.push(row(
                "Mixed core [m/M]",
                "convective core plus step overshoot (α_ov): the region mixed in the next evolution step",
                none_or(g.mixed_core_q),
                "none",
            ));
        }
        rows.push(row(
            "Conv. env. base [r/R]",
            "radius of the base of the convective envelope",
            g.conv_env_base_r.map(|r| format!("{r:.4}")).unwrap_or_else(|| "none".into()),
            format!("{:.3}", SunToday::ENV_BASE),
        ));
        rows.push(row(
            "pp / CNO [%]",
            "share of the hydrogen-burning luminosity from the pp chains and the CNO cycle",
            format!("{:.1} / {:.1}", 100.0 * g.frac_pp, 100.0 * g.frac_cno),
            "99 / 1",
        ));
        let s = &g.screening;
        rows.push(row(
            "Screening exponent",
            "largest screening exponent (all regimes, Chugunov & DeWitt), over the reactions that supply at \
             least 1% of the nuclear energy. Above 0.3 screening is not weak; helium ignition is not validated",
            if s.reaction.is_empty() { "–".into() } else { format!("{:.3}", s.max_exponent) },
            "–",
        ));
        results_table(ui, "results_zones", &rows, true);
        if let Some(w) = g.screening.warning() {
            ui.add_space(4.0);
            ui_kit::note(ui, format!("Warning: {w} ({})", g.screening.reaction), theme::warning(dark));
        }
    });
    if g.j_total > 0.0 {
        ui.add_space(8.0);
        ui_kit::card(ui, "Rotation", |ui| {
            let rows = [
                row(
                    "Ω/Ω_crit",
                    "surface Ω over Ω_crit = √(8GM/27R³) (spherical approximation)",
                    format!("{:.3}", g.omega_frac),
                    "1.3e-4",
                ),
                row("v_eq [km/s]", "equatorial velocity Ω R", format!("{:.1}", g.v_eq_km_s), "2.0"),
            ];
            results_table(ui, "results_rotation", &rows, true);
        });
    }
}

/// Radial pulsation and asteroseismic estimates.
fn results_seismology(ui: &mut egui::Ui, model: &StarModel) {
    let dark = ui.visuals().dark_mode;
    let g = &model.globals;
    ui_kit::card(ui, "Radial pulsation", |ui| {
        let p = model.pulsation.as_ref();
        let rows = [
            row(
                "Fund. radial mode",
                "calculated: period of the linear adiabatic fundamental radial mode (no driving or damping)",
                p.map(|p| crate::evolution::fmt_period(p.period_days())).unwrap_or_else(|| "–".into()),
                "≈ 1.1 h",
            ),
            row(
                "ω/ω_ac (fund. mode)",
                "mode frequency over the acoustic cut-off c_s/(2H_P) at the photosphere. The reflecting surface \
                 condition of the pulsation solver needs it to be small; flagged above 0.5",
                p.map(|p| format!("{:.3}", p.omega_over_ac)).unwrap_or_else(|| "–".into()),
                "–",
            ),
        ];
        results_table(ui, "results_pulsation", &rows, true);
        if let Some(w) = p.and_then(|p| p.cutoff_warning()) {
            ui.add_space(4.0);
            ui_kit::note(ui, format!("Warning: {w}"), theme::warning(dark));
        }
        if let Some(kind) = stellar_core::pulsation::classify(g.teff, g.luminosity) {
            ui.add_space(4.0);
            ui_kit::note(
                ui,
                format!("In the empirical instability strip: {} (by HR position)", kind.label()),
                theme::secondary(dark),
            )
            .on_hover_text(INSTABILITY_NOTE);
        }
    });
    ui.add_space(8.0);
    ui_kit::card(ui, "Asteroseismology", |ui| {
        let cavity = stellar_core::seismic::main_cavity(&g.g_cavities);
        let rows = [
            row(
                "ν_max / Δν [μHz]",
                "scaling relations from g, T_eff and mean density: estimates, not a computed oscillation spectrum",
                format!("{:.0} / {:.1}", g.nu_max_uhz, g.delta_nu_uhz),
                "3090 / 135",
            ),
            row(
                "Δν asymptotic [μHz]",
                "calculated from the interior: Δν = [2 ∫ dr / c_s]⁻¹ (asymptotic, high radial order; \
                 dominated by the outer layers)",
                format!("{:.1}", g.delta_nu_asym_uhz),
                "135",
            ),
            row(
                "ΔΠ₁ [s]",
                "asymptotic dipole g-mode period spacing of the largest candidate cavity (connected N² > 0 \
                 region; low-frequency estimate). Every cavity is listed in Profiles › More profiles › \
                 Propagation diagram and in the summary JSON",
                cavity.map(|c| format!("{:.0}", c.delta_pi1_s)).unwrap_or_else(|| "–".into()),
                "–",
            ),
        ];
        results_table(ui, "results_seismic", &rows, true);
        if let Some(c) = cavity {
            ui.add_space(4.0);
            ui_kit::note(
                ui,
                format!("g-mode cavity: {} {:.2}–{:.2} R", c.label(), c.r_inner, c.r_outer),
                theme::secondary(dark),
            );
        }
    });
}

/// Numerical consistency of the model and of the run.
fn results_checks(ui: &mut egui::Ui, model: &StarModel) {
    let dark = ui.visuals().dark_mode;
    let g = &model.globals;
    ui_kit::note(ui, "Numerical consistency of the solution, not agreement with real stars.", theme::secondary(dark));
    ui.add_space(4.0);
    ui_kit::card(ui, "Solution", |ui| {
        let rows = [
            row("Virial ratio", "global hydrostatic consistency (≈ 1)", format!("{:.5}", g.virial_ratio), ""),
            row(
                "Energy ratio",
                "discretisation check; holds by construction for a converged model",
                format!("{:.5}", g.energy_ratio),
                "",
            ),
            row("Newton iterations", "", format!("{}", g.newton_iterations), ""),
            row(
                "Max residual",
                "largest residual of the discretised equations (dimensionless)",
                format!("{:.0e}", g.residuals.max()),
                "",
            ),
        ];
        results_table(ui, "results_solution", &rows, false);
    });
    ui.add_space(8.0);
    ui_kit::card(ui, "Residual by equation", |ui| {
        let r = &g.residuals;
        let rows = [
            row("Continuity", "", format!("{:.1e}", r.continuity), ""),
            row("Hydrostatic", "", format!("{:.1e}", r.hydrostatic), ""),
            row("Energy", "", format!("{:.1e}", r.energy), ""),
            row("Transport", "", format!("{:.1e}", r.transport), ""),
            row("Boundary", "", format!("{:.1e}", r.boundary), ""),
        ];
        results_table(ui, "results_residuals", &rows, false);
    });
    if let Some(c) = g.energy_check() {
        ui.add_space(8.0);
        ui_kit::card(ui, "Evolution run", |ui| {
            let mut rows = vec![
                row(
                    "Total-energy residual",
                    "(∫L dt − ∫∫ε_nuc dm dt + Δ(E_int + E_grav) + E_wind) / ∫L dt for the run up to this model",
                    format!("{:.2e}", c.residual),
                    "",
                ),
                row(
                    "  composition term",
                    "part of the residual from the composition term omitted from ε_grav (does not shrink with \
                     the time step)",
                    format!("{:.2e}", c.composition),
                    "",
                ),
                row(
                    "  numerical remainder",
                    "part of the residual that shrinks with the time step",
                    format!("{:.2e}", c.numerical),
                    "",
                ),
                row(
                    "E_wind / ∫L dt",
                    "thermal plus gravitational energy of the gas removed by the wind (0 without a wind)",
                    format!("{:.2e}", c.wind),
                    "",
                ),
                row(
                    "Fuel accounting",
                    "hydrogen burnt × Q_H / ∫L dt, the hydrogen carried off by the wind excluded. Close to 1 only \
                     while hydrogen burning supplies the luminosity (main sequence)",
                    format!("{:.5}", c.fuel_ratio),
                    "",
                ),
                row(
                    "Max screening exponent",
                    "largest screening exponent met during the run",
                    format!("{:.3}", g.run.map(|r| r.max_screening).unwrap_or(0.0)),
                    "",
                ),
            ];
            if let Some(run) = g.run.filter(|r| r.wind_mass > 0.0) {
                rows.push(row("Mass now [M☉]", "", format!("{:.4}", g.mass), ""));
                rows.push(row("Initial mass [M☉]", "", format!("{:.4}", model.params.mass), ""));
                rows.push(row(
                    "Mass lost [M☉]",
                    "",
                    format!("{:.3e}", run.wind_mass / stellar_core::constants::M_SUN),
                    "",
                ));
                rows.push(row("Ṁ [M☉/yr]", "current wind mass-loss rate", format!("{:.2e}", g.mdot_msun_yr), ""));
            }
            results_table(ui, "results_run", &rows, false);
        });
    }
}

/// What the instability-strip note does and does not claim.
const INSTABILITY_NOTE: &str = "Calculated: the fundamental adiabatic radial period.\n\
     Empirical inference: membership of the observed instability strip, from T_eff and L only.\n\
     Not modelled: driving and damping (growth rates), the excitation mechanism, amplitudes, \
     overtones and non-radial modes.";
