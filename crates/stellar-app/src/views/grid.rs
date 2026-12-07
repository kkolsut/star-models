//! Model grids (plans O.4, O.5): a grid of the current model's parameters with
//! some of them varied, run on background threads; or a grid directory
//! computed by the CLI (`--grid spec.json --out dir`). The observations and
//! constraints of the Light curve tab are fitted across every model of the
//! grid: best models, an HR diagram coloured by χ², and how degenerate the fit is.

use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::mpsc::{Receiver, TryRecvError, channel};
use std::time::Instant;

use egui::RichText;
use egui_plot::{Legend, MarkerShape, Plot, PlotPoint, PlotPoints, Points};
use serde_json::Value;
use stellar_core::fitting::{
    FitSetup, ModelChi2, ModelPoint, TrackModel, chi2_all, degeneracy, delta_chi2_1sigma, rank,
};
use stellar_core::grid::{
    GRID_PARAMS, GridPoint, GridSpec, LoadedGrid, ParamKind, PointStatus, RunMode, RunSpec, Scale, Status, VariedParam,
    fixed_values, run_point,
};
use stellar_core::physics::options::PhysicsOptions;
use stellar_core::{Physics, SolveControl, SolveError, StarParams, fmt_age};

use super::{log_spacer, log_tick};
use crate::theme;

/// One varied parameter in the editor.
#[derive(Clone)]
struct Row {
    param: usize,
    list: bool,
    min: f64,
    max: f64,
    step: f64,
    log: bool,
    values: String,
}

impl Row {
    fn new(param: usize) -> Self {
        Self { param, list: false, min: 1.6, max: 2.4, step: 0.2, log: false, values: String::new() }
    }

    fn varied(&self) -> Result<VariedParam, String> {
        let p = &GRID_PARAMS[self.param];
        if self.list || !matches!(p.kind, ParamKind::Number | ParamKind::Integer) {
            let values = self
                .values
                .split([',', ' ', ';'])
                .filter(|s| !s.trim().is_empty())
                .map(|s| {
                    let s = s.trim();
                    serde_json::from_str::<Value>(s).unwrap_or_else(|_| Value::from(s))
                })
                .collect();
            Ok(VariedParam::list(p.name, values))
        } else {
            let scale = if self.log { Scale::Log } else { Scale::Linear };
            Ok(VariedParam::range(p.name, self.min, self.max, self.step, scale))
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Until {
    Tams,
    Age,
    Max,
}

/// A grid in memory: computed here (possibly still running) or loaded.
struct Grid {
    source: String,
    spec: GridSpec,
    points: Vec<GridPoint>,
    status: Vec<PointStatus>,
    tracks: Vec<Vec<ModelPoint>>,
    cancel: Option<Arc<AtomicBool>>,
    rx: Option<Receiver<(usize, PointStatus, Vec<ModelPoint>)>>,
    started: Instant,
    /// Bumped when a point arrives.
    version: u64,
}

impl Grid {
    fn running(&self) -> bool {
        self.rx.is_some()
    }

    fn count(&self, s: Status) -> usize {
        self.status.iter().filter(|x| x.status == s).count()
    }

    fn models(&self) -> Vec<TrackModel> {
        LoadedGrid {
            spec: self.spec.clone(),
            points: self.points.clone(),
            status: self.status.clone(),
            tracks: self.tracks.clone(),
        }
        .models()
    }
}

pub struct GridState {
    rows: Vec<Row>,
    mode: RunMode,
    until: Until,
    age_gyr: f64,
    overtones: usize,
    jobs: usize,
    grid: Option<Grid>,
    error: Option<String>,
    fit: Option<FitCache>,
}

/// χ² of every grid model, keyed by (grid version, fit setup version).
type FitCache = ((u64, u64), Vec<TrackModel>, Vec<Option<ModelChi2>>);

impl Default for GridState {
    fn default() -> Self {
        let cpus = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1);
        Self {
            rows: vec![Row::new(0)],
            mode: RunMode::Evolve,
            until: Until::Tams,
            age_gyr: 1.0,
            overtones: 1,
            jobs: cpus.clamp(1, 4),
            grid: None,
            error: None,
            fit: None,
        }
    }
}

pub enum GridAction {
    /// Show a model of a grid point: set the parameters and physics and, for
    /// an evolved model, evolve to its age.
    Open { params: StarParams, physics: PhysicsOptions, age_yr: Option<f64>, overtones: usize },
    /// Save the spec as JSON for the CLI (file name, content).
    SaveSpec(String, String),
}

struct CancelCtl(Arc<AtomicBool>);

impl SolveControl for CancelCtl {
    fn cancelled(&self) -> bool {
        self.0.load(Ordering::Relaxed)
    }
}

impl GridState {
    fn spec(&self, params: &StarParams, physics: &PhysicsOptions) -> Result<GridSpec, String> {
        let vary: Vec<VariedParam> = self.rows.iter().map(Row::varied).collect::<Result<_, _>>()?;
        let mut fixed = fixed_values(params, physics);
        for v in &vary {
            fixed.remove(&v.param);
        }
        if vary.iter().any(|v| v.param == "helium_from_z") {
            fixed.remove("x");
        }
        let run = RunSpec {
            mode: self.mode,
            until: match self.until {
                Until::Tams => "tams",
                Until::Age => "age",
                Until::Max => "max",
            }
            .into(),
            max_age_gyr: (self.until == Until::Age).then_some(self.age_gyr),
            overtones: self.overtones,
            ..Default::default()
        };
        let spec = GridSpec { fixed, vary, run };
        spec.validate()?;
        Ok(spec)
    }

    fn start(&mut self, spec: GridSpec, ctx: &egui::Context) {
        let points = match spec.expand() {
            Ok(p) => p,
            Err(e) => {
                self.error = Some(e);
                return;
            }
        };
        // One physics instance per set of options, shared by the workers.
        let mut physics: Vec<(PhysicsOptions, Arc<Physics>)> = Vec::new();
        for p in &points {
            if !physics.iter().any(|(o, _)| *o == p.physics) {
                physics.push((p.physics, Arc::new(Physics::from_options(&p.physics))));
            }
        }
        let physics = Arc::new(physics);
        let cancel = Arc::new(AtomicBool::new(false));
        let next = Arc::new(AtomicUsize::new(0));
        let (tx, rx) = channel();
        let jobs = self.jobs.max(1).min(points.len());
        let pts = Arc::new(points.clone());
        for _ in 0..jobs {
            let (tx, cancel, next, physics, pts, run, ctx) =
                (tx.clone(), cancel.clone(), next.clone(), physics.clone(), pts.clone(), spec.run.clone(), ctx.clone());
            std::thread::spawn(move || {
                loop {
                    if cancel.load(Ordering::Relaxed) {
                        break;
                    }
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    let Some(point) = pts.get(i) else { break };
                    let ph =
                        physics.iter().find(|(o, _)| *o == point.physics).map(|(_, p)| p.clone()).expect("physics");
                    let t0 = Instant::now();
                    let mut models = Vec::new();
                    let mut ctl = CancelCtl(cancel.clone());
                    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                        run_point(point, &run, &ph, &mut ctl, &mut |m| models.push(ModelPoint::of(m)))
                    }));
                    let elapsed_s = t0.elapsed().as_secs_f64();
                    let st = match result {
                        Ok(Ok(o)) => {
                            PointStatus { status: Status::Done, models: o.models, elapsed_s, message: o.reason }
                        }
                        Ok(Err(e)) if e == SolveError::Cancelled.to_string() => {
                            PointStatus { message: "cancelled".into(), ..Default::default() }
                        }
                        Ok(Err(e)) => PointStatus { status: Status::Failed, models: 0, elapsed_s, message: e },
                        Err(_) => PointStatus { status: Status::Failed, models: 0, elapsed_s, message: "panic".into() },
                    };
                    if st.status != Status::Done {
                        models.clear();
                    }
                    if tx.send((i, st, models)).is_err() {
                        break;
                    }
                    ctx.request_repaint();
                }
            });
        }
        let n = points.len();
        self.grid = Some(Grid {
            source: "computed in the app".into(),
            spec,
            status: vec![PointStatus::default(); n],
            tracks: vec![Vec::new(); n],
            points,
            cancel: Some(cancel),
            rx: Some(rx),
            started: Instant::now(),
            version: 0,
        });
        self.error = None;
    }

    fn poll(&mut self) {
        let Some(g) = &mut self.grid else { return };
        let Some(rx) = &g.rx else { return };
        loop {
            match rx.try_recv() {
                Ok((i, st, models)) => {
                    g.status[i] = st;
                    g.tracks[i] = models;
                    g.version += 1;
                }
                Err(TryRecvError::Empty) => break,
                Err(TryRecvError::Disconnected) => {
                    g.rx = None;
                    g.cancel = None;
                    break;
                }
            }
        }
    }

    fn load_dir(&mut self) {
        let Some(dir) = rfd::FileDialog::new().pick_folder() else { return };
        let read = |name: &str| std::fs::read_to_string(dir.join(name)).ok();
        let Some(spec) = read(stellar_core::grid::SPEC_FILE) else {
            self.error = Some(format!("{} has no {}", dir.display(), stellar_core::grid::SPEC_FILE));
            return;
        };
        let index = read(stellar_core::grid::INDEX_FILE);
        match LoadedGrid::from_texts(&spec, index.as_deref(), &mut |n| read(n)) {
            Ok(l) => {
                self.grid = Some(Grid {
                    source: dir.display().to_string(),
                    spec: l.spec,
                    points: l.points,
                    status: l.status,
                    tracks: l.tracks,
                    cancel: None,
                    rx: None,
                    started: Instant::now(),
                    version: 0,
                });
                self.fit = None;
                self.error = None;
            }
            Err(e) => self.error = Some(e),
        }
    }
}

fn editor(ui: &mut egui::Ui, state: &mut GridState) {
    let mut remove = None;
    egui::Grid::new("grid_rows").num_columns(4).striped(true).show(ui, |ui| {
        for (i, row) in state.rows.iter_mut().enumerate() {
            egui::ComboBox::from_id_salt(("grid_param", i)).selected_text(GRID_PARAMS[row.param].name).show_ui(
                ui,
                |ui| {
                    for (k, p) in GRID_PARAMS.iter().enumerate() {
                        ui.selectable_value(&mut row.param, k, format!("{} — {}", p.name, p.description));
                    }
                },
            );
            let p = &GRID_PARAMS[row.param];
            let numeric = matches!(p.kind, ParamKind::Number | ParamKind::Integer);
            ui.horizontal(|ui| {
                if numeric {
                    ui.radio_value(&mut row.list, false, "range");
                }
                ui.radio_value(&mut row.list, true, "list");
            });
            if !numeric {
                row.list = true;
            }
            ui.horizontal(|ui| {
                if row.list {
                    let hint = match p.kind {
                        ParamKind::Bool => "false, true".to_string(),
                        ParamKind::Choice(keys) => keys.join(", "),
                        _ => "1.5, 2, 2.5".to_string(),
                    };
                    ui.add(egui::TextEdit::singleline(&mut row.values).hint_text(hint).desired_width(220.0));
                } else {
                    ui.label("min");
                    ui.add(egui::DragValue::new(&mut row.min).speed(0.01).max_decimals(5));
                    ui.label("max");
                    ui.add(egui::DragValue::new(&mut row.max).speed(0.01).max_decimals(5));
                    ui.label(if row.log { "step [dex]" } else { "step" });
                    ui.add(egui::DragValue::new(&mut row.step).speed(0.005).range(1e-9..=1e9).max_decimals(5));
                    ui.checkbox(&mut row.log, "log");
                }
            });
            if ui.small_button("✕").on_hover_text("remove").clicked() {
                remove = Some(i);
            }
            ui.end_row();
        }
    });
    if let Some(i) = remove {
        state.rows.remove(i);
    }
    if ui.button("+ vary another parameter").clicked() {
        let used: Vec<usize> = state.rows.iter().map(|r| r.param).collect();
        let next = (0..GRID_PARAMS.len()).find(|k| !used.contains(k)).unwrap_or(0);
        let mut row = Row::new(next);
        row.list = true;
        state.rows.push(row);
    }
}

pub fn show(
    ui: &mut egui::Ui,
    state: &mut GridState,
    params: &StarParams,
    physics: &PhysicsOptions,
    setup: &FitSetup,
    setup_version: u64,
    dark: bool,
) -> Option<GridAction> {
    state.poll();
    let mut action = None;
    egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
        ui.add(
            egui::Label::new(
                RichText::new(
                    "A grid of models: every parameter as in the left panel, except the varied ones below. Ranges \
                     include both ends; the points are all combinations. Large grids are better run with the CLI \
                     (Save spec, then stellar-cli --grid spec.json --out dir), which writes a track file per point, \
                     resumes interrupted runs, and can be loaded here.",
                )
                .color(theme::secondary(dark)),
            )
            .wrap(),
        );
        let running = state.grid.as_ref().is_some_and(Grid::running);
        ui.add_enabled_ui(!running, |ui| {
            editor(ui, state);
            ui.horizontal_wrapped(|ui| {
                ui.label("compute:");
                ui.radio_value(&mut state.mode, RunMode::Zams, "ZAMS only");
                ui.radio_value(&mut state.mode, RunMode::Evolve, "evolution to");
                if state.mode == RunMode::Evolve {
                    ui.radio_value(&mut state.until, Until::Tams, "end of main sequence");
                    ui.radio_value(&mut state.until, Until::Max, "as far as possible");
                    ui.radio_value(&mut state.until, Until::Age, "age");
                    ui.add_enabled(
                        state.until == Until::Age,
                        egui::DragValue::new(&mut state.age_gyr).range(0.001..=30.0).speed(0.01).suffix(" Gyr"),
                    );
                }
                ui.separator();
                ui.label("overtones");
                ui.add(egui::DragValue::new(&mut state.overtones).range(0..=2))
                    .on_hover_text("radial overtones stored per model (for overtone and double-mode fits)");
                ui.label("workers");
                ui.add(egui::DragValue::new(&mut state.jobs).range(1..=64));
            });
        });
        let spec = state.spec(params, physics);
        ui.horizontal_wrapped(|ui| {
            match &spec {
                Ok(s) => {
                    let n = s.count().unwrap_or(0);
                    let invalid = s.expand().map(|p| p.iter().filter(|p| p.invalid.is_some()).count()).unwrap_or(0);
                    ui.label(RichText::new(format!("{n} points")).strong());
                    if invalid > 0 {
                        ui.label(format!("({invalid} with invalid parameters will fail)"));
                    }
                    if physics.is_expensive() {
                        ui.label(RichText::new("Fermi–Dirac EOS: very slow").color(theme::secondary(dark)));
                    }
                    if ui.add_enabled(!running && n > 0, egui::Button::new("Start grid")).clicked() {
                        state.start(s.clone(), ui.ctx());
                        state.fit = None;
                    }
                    if ui.button("Save spec…").on_hover_text("the grid spec as JSON, for stellar-cli --grid").clicked() {
                        action = Some(GridAction::SaveSpec("grid.json".into(), s.to_json()));
                    }
                }
                Err(e) => {
                    ui.label(RichText::new(e).color(theme::series(2, dark)));
                }
            }
            if running
                && ui.button("Cancel").clicked()
                && let Some(c) = state.grid.as_ref().and_then(|g| g.cancel.as_ref())
            {
                c.store(true, Ordering::Relaxed);
            }
            if ui.add_enabled(!running, egui::Button::new("Load grid directory…")).clicked() {
                state.load_dir();
            }
        });
        if let Some(e) = &state.error {
            ui.label(RichText::new(e).color(theme::series(2, dark)));
        }
        let Some(g) = &state.grid else { return };
        ui.separator();
        let (done, failed, pending) = (g.count(Status::Done), g.count(Status::Failed), g.count(Status::Pending));
        ui.horizontal(|ui| {
            ui.label(format!(
                "grid ({}): {done} done, {failed} failed, {pending} pending of {}",
                g.source,
                g.points.len()
            ));
            if g.running() {
                ui.spinner();
                ui.label(format!("{:.0} s", g.started.elapsed().as_secs_f64()));
            }
        });
        ui.add(egui::ProgressBar::new((done + failed) as f32 / g.points.len().max(1) as f32).desired_width(400.0));
        egui::CollapsingHeader::new(format!("Points ({})", g.points.len())).default_open(g.points.len() <= 12).show(
            ui,
            |ui| {
                egui::ScrollArea::vertical().max_height(220.0).id_salt("grid_points").show(ui, |ui| {
                    egui::Grid::new("grid_point_table").striped(true).num_columns(6).show(ui, |ui| {
                        for h in ["point", "parameters", "status", "models", "end", ""] {
                            ui.label(RichText::new(h).strong());
                        }
                        ui.end_row();
                        for (i, p) in g.points.iter().enumerate() {
                            let st = &g.status[i];
                            ui.label(p.name());
                            ui.label(p.label());
                            ui.label(st.status.key());
                            ui.label(st.models.to_string());
                            ui.label(st.message.chars().take(70).collect::<String>());
                            if ui
                                .add_enabled(p.invalid.is_none(), egui::Button::new("Open").small())
                                .on_hover_text("set these parameters and physics in the left panel (and evolve, for an evolution grid)")
                                .clicked()
                            {
                                let age = (g.spec.run.mode == RunMode::Evolve)
                                    .then(|| g.tracks[i].last().map(|m| m.age_yr))
                                    .flatten();
                                action = Some(GridAction::Open {
                                    params: p.params.clone(),
                                    physics: p.physics,
                                    age_yr: age,
                                    overtones: g.spec.run.overtones,
                                });
                            }
                            ui.end_row();
                        }
                    });
                });
            },
        );
        if let Some(a) = fit_section(ui, state, setup, setup_version, dark) {
            action = Some(a);
        }
    });
    action
}

/// χ² across the grid (plan O.5).
fn fit_section(
    ui: &mut egui::Ui,
    state: &mut GridState,
    setup: &FitSetup,
    setup_version: u64,
    dark: bool,
) -> Option<GridAction> {
    let g = state.grid.as_ref()?;
    ui.separator();
    ui.label(RichText::new("Fit across the grid").strong());
    if setup.is_empty() {
        ui.label(
            RichText::new("Import observations or switch on constraints in the Light curve tab to fit the grid.")
                .color(theme::muted(dark)),
        );
        return None;
    }
    let key = (g.version, setup_version);
    if state.fit.as_ref().is_none_or(|(k, _, _)| *k != key) {
        let models = g.models();
        let pts: Vec<ModelPoint> = models.iter().map(|m| m.point).collect();
        let chi2 = chi2_all(setup, &pts);
        state.fit = Some((key, models, chi2));
    }
    let (_, models, chi2) = state.fit.as_ref()?;
    let order = rank(chi2);
    let Some(&best) = order.first() else {
        ui.label(RichText::new("No model of the grid has the periods this fit needs.").color(theme::muted(dark)));
        return None;
    };
    let mut action = None;
    let c_best = chi2[best].unwrap();
    let nu = c_best.n_data.saturating_sub(1 + 2 * setup.harmonics * setup.modes.len()).max(1) as f64;
    let k = g.spec.vary.len() + 1;
    let delta = delta_chi2_1sigma(k) * (c_best.total / nu).max(1.0);
    if let Some(d) = degeneracy(models, chi2, delta) {
        ui.label(format!(
            "{} of {} models have a χ²; {} models on {} grid point(s) within Δχ² = {:.2} of the best \
             (1σ for {k} parameters, scaled by χ²_ν = {:.2} when > 1): mass {:.4}–{:.4} M☉, age {} – {}, Z {}–{}",
            order.len(),
            models.len(),
            d.count,
            d.tracks,
            delta,
            c_best.total / nu,
            d.mass.min,
            d.mass.max,
            fmt_age(d.age_yr.min),
            fmt_age(d.age_yr.max),
            d.z.min,
            d.z.max
        ));
    }
    let open = |i: usize| {
        let m = &models[i];
        let p = &g.points[m.track];
        GridAction::Open {
            params: p.params.clone(),
            physics: p.physics,
            age_yr: (g.spec.run.mode == RunMode::Evolve).then_some(m.point.age_yr),
            overtones: g.spec.run.overtones,
        }
    };
    let w = (ui.available_width() - 20.0) / 2.0;
    ui.horizontal_top(|ui| {
        ui.vertical(|ui| {
            ui.set_width(w);
            egui::Grid::new("grid_best").striped(true).num_columns(8).show(ui, |ui| {
                for h in ["rank", "point", "age", "M/M☉", "T_eff", "L/L☉", "P₀ [d]", "χ²", ""] {
                    ui.label(RichText::new(h).strong());
                }
                ui.end_row();
                for (r, &i) in order.iter().take(15).enumerate() {
                    let (m, c) = (&models[i], chi2[i].unwrap());
                    ui.label((r + 1).to_string());
                    ui.label(g.points[m.track].name()).on_hover_text(g.points[m.track].label());
                    ui.label(fmt_age(m.point.age_yr));
                    ui.label(format!("{:.4}", m.point.mass));
                    ui.label(format!("{:.0}", m.point.teff));
                    ui.label(format!("{:.3}", m.point.lum));
                    ui.label(m.point.periods_days[0].map(|p| format!("{p:.6}")).unwrap_or("–".into()));
                    ui.label(format!("{:.2}", c.total));
                    if ui.small_button("Open").clicked() {
                        action = Some(open(i));
                    }
                    ui.end_row();
                }
            });
        });
        ui.vertical(|ui| {
            ui.label("HR diagram of the grid, coloured by χ² (click a model to open it)");
            if let Some(i) = hr_chi2(ui, models, chi2, best, w, dark) {
                action = Some(open(i));
            }
        });
    });
    action
}

/// HR diagram of every model, coloured by log(χ² − χ²_min + 1); returns the
/// model clicked.
fn hr_chi2(
    ui: &mut egui::Ui,
    models: &[TrackModel],
    chi2: &[Option<ModelChi2>],
    best: usize,
    w: f32,
    dark: bool,
) -> Option<usize> {
    let ramp = theme::Ramp::blue(dark);
    let c_min = chi2[best].unwrap().total;
    let score = |c: &ModelChi2| (c.total - c_min + 1.0).log10();
    let s_max = chi2.iter().flatten().map(score).fold(0.0, f64::max).max(1e-9);
    const BINS: usize = 8;
    let mut bins: Vec<Vec<[f64; 2]>> = vec![Vec::new(); BINS];
    let mut none = Vec::new();
    for (m, c) in models.iter().zip(chi2) {
        let p = [m.point.teff.log10(), m.point.lum.log10()];
        match c {
            Some(c) => bins[((score(c) / s_max * (BINS - 1) as f64).round() as usize).min(BINS - 1)].push(p),
            None => none.push(p),
        }
    }
    let resp = Plot::new("grid_hr")
        .height(320.0)
        .width(w)
        .invert_x(true)
        .legend(Legend::default())
        .x_axis_label("log₁₀ T_eff [K]")
        .y_axis_label("L [L☉]")
        .y_grid_spacer(log_spacer)
        .y_axis_formatter(log_tick)
        .show(ui, |pu| {
            if !none.is_empty() {
                pu.points(Points::new("no χ²", PlotPoints::from(none)).radius(1.0).color(theme::muted(dark)));
            }
            // Worst first, so the best models are drawn on top.
            for (b, pts) in bins.into_iter().enumerate().rev() {
                let name = if b == 0 {
                    "lowest χ²"
                } else if b == BINS - 1 {
                    "highest χ²"
                } else {
                    ""
                };
                pu.points(
                    Points::new(name, PlotPoints::from(pts))
                        .radius(2.0)
                        .color(ramp.sample(1.0 - b as f64 / (BINS - 1) as f64)),
                );
            }
            let m = &models[best].point;
            pu.points(
                Points::new("best", PlotPoints::from(vec![[m.teff.log10(), m.lum.log10()]]))
                    .shape(MarkerShape::Diamond)
                    .radius(7.0)
                    .color(theme::series(2, dark)),
            );
            let pointer = pu.pointer_coordinate();
            pointer.map(|p| (p, pu.screen_from_plot(p)))
        });
    if !resp.response.clicked() {
        return None;
    }
    let (_, screen) = resp.inner?;
    let t = resp.transform;
    models
        .iter()
        .enumerate()
        .filter(|(i, _)| chi2[*i].is_some())
        .map(|(i, m)| {
            (i, t.position_from_point(&PlotPoint::new(m.point.teff.log10(), m.point.lum.log10())).distance(screen))
        })
        .filter(|(_, d)| *d < 12.0)
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .map(|(i, _)| i)
}
