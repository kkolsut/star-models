//! Oscillation modes of the shown model (plans 9.1–9.3, 9.8): échelle diagram,
//! table of modes with their rotational splitting, CSV export, and the choice of
//! a mode for the 3D view.
//!
//! The modes are computed on a background thread whenever the model or the
//! settings change; the previous result stays on screen meanwhile.

use std::sync::Arc;
use std::sync::mpsc::{Receiver, TryRecvError, channel};
use std::time::{Duration, Instant};

use egui::{Color32, RichText};
use egui_plot::{HoverPosition, Legend, MarkerShape, Plot, PlotPoints, Points};
use stellar_core::StarModel;
use stellar_core::nonradial::{Approximation, ModeSpectrum, NonRadialMode, ScanOptions, scan_modes};

use super::ViewCtx;
use crate::theme;

/// Highest degree offered.
pub const L_MAX: u32 = 3;

/// A mode chosen for the 3D view.
#[derive(Clone, Debug, PartialEq)]
pub struct SurfaceMode {
    pub l: u32,
    pub m: i32,
    pub label: String,
    pub freq_uhz: f64,
}

pub enum ModesAction {
    /// Save the modes as CSV (file name, content).
    Export(String, String),
    /// Show a mode's surface pattern in the 3D view.
    ShowIn3d(SurfaceMode),
}

#[derive(Clone, Copy, PartialEq)]
struct Key {
    model: usize,
    age: u64,
    degrees: [bool; (L_MAX + 1) as usize],
    approximation: Approximation,
}

struct Computed {
    key: Key,
    spectra: Vec<Result<ModeSpectrum, String>>,
    elapsed: Duration,
}

pub struct ModesState {
    /// Degrees to compute (l = 0 is solved with the full equations).
    pub degrees: [bool; (L_MAX + 1) as usize],
    pub approximation: Approximation,
    /// Folding frequency of the échelle diagram, relative to the asymptotic Δν.
    pub fold_factor: f64,
    /// Azimuthal order for the 3D view.
    pub m: i32,
    /// Display rotation Ω/Ω_crit for the splitting of a model without rotation
    /// in the structure (plan 5.1 display value).
    pub display_omega: f64,
    computed: Option<Computed>,
    pending: Option<(Key, Receiver<Computed>)>,
}

impl Default for ModesState {
    fn default() -> Self {
        Self {
            degrees: [true, true, true, false],
            approximation: Approximation::Cowling,
            fold_factor: 1.0,
            m: 0,
            display_omega: 0.0,
            computed: None,
            pending: None,
        }
    }
}

fn degree_color(l: u32, dark: bool) -> Color32 {
    theme::series(l as usize, dark)
}

fn warning(dark: bool) -> Color32 {
    if dark { Color32::from_rgb(240, 170, 70) } else { Color32::from_rgb(170, 90, 0) }
}

fn compute(model: Arc<StarModel>, key: Key) -> Computed {
    let start = Instant::now();
    let spectra = (0..=L_MAX)
        .filter(|&l| key.degrees[l as usize])
        .map(|l| {
            // Radial modes need the full equations (the Cowling centre condition divides by l).
            let approx = if l == 0 { Approximation::Full } else { key.approximation };
            scan_modes(&model, &ScanOptions::default_for(&model, l, approx))
        })
        .collect();
    Computed { key, spectra, elapsed: start.elapsed() }
}

/// Rotation rate used for the splitting: Ω(r) of the structure when the model
/// rotates (plan 5.2), else the display value Ω/Ω_crit (plan 5.1), labelled.
fn rotation_profile(model: &StarModel, display_omega: f64) -> Option<(Vec<f64>, String)> {
    let pr = &model.profile;
    if pr.rotating() && pr.omega.len() == pr.len() {
        return Some((pr.omega.clone(), "Ω(r) of the structure (5.2)".into()));
    }
    (display_omega > 0.0).then(|| {
        let n = pr.len();
        let om = display_omega * stellar_core::rotation::critical_omega(pr.m[n - 1], pr.r[n - 1]);
        (vec![om; n], format!("display value Ω = {display_omega:.2} Ω_crit, solid (illustrative)"))
    })
}

pub fn show(ui: &mut egui::Ui, v: &ViewCtx<'_>, state: &mut ModesState) -> Option<ModesAction> {
    let dark = v.dark;
    let model = v.model;
    let key = Key {
        model: Arc::as_ptr(model) as usize,
        age: model.globals.age_yr.to_bits(),
        degrees: state.degrees,
        approximation: state.approximation,
    };
    // Collect a finished computation; start a new one when the key changed.
    if let Some((_, rx)) = &state.pending {
        match rx.try_recv() {
            Ok(done) => {
                state.computed = Some(done);
                state.pending = None;
            }
            Err(TryRecvError::Disconnected) => state.pending = None,
            Err(TryRecvError::Empty) => {}
        }
    }
    let up_to_date = state.computed.as_ref().is_some_and(|c| c.key == key);
    // One computation at a time: during playback the newest model is taken up when the running one ends.
    if !up_to_date && state.pending.is_none() {
        let (tx, rx) = channel();
        let m = model.clone();
        let ctx = ui.ctx().clone();
        std::thread::spawn(move || {
            let _ = tx.send(compute(m, key));
            ctx.request_repaint();
        });
        state.pending = Some((key, rx));
    }

    let mut action = None;
    ui.horizontal_wrapped(|ui| {
        ui.label("Degrees:");
        for l in 0..=L_MAX {
            ui.checkbox(&mut state.degrees[l as usize], format!("l = {l}"));
        }
        ui.separator();
        ui.label("Equations:");
        ui.radio_value(&mut state.approximation, Approximation::Cowling, "Cowling")
            .on_hover_text("Φ′ neglected (plan 9.1): fast; poor for low-order, low-l modes (the l = 1 f mode)");
        ui.radio_value(&mut state.approximation, Approximation::Full, "full")
            .on_hover_text("with the perturbed gravitational potential (plan 9.2); l = 0 always uses these");
        ui.separator();
        ui.add(egui::Slider::new(&mut state.fold_factor, 0.9..=1.1).text("fold Δν × ").max_decimals(3))
            .on_hover_text("échelle folding frequency relative to the asymptotic Δν: adjust to straighten the ridges");
        if state.pending.is_some() {
            ui.spinner();
            ui.label("computing…");
        }
    });

    let Some(done) = &state.computed else {
        ui.centered_and_justified(|ui| ui.spinner());
        return None;
    };
    let spectra: Vec<&ModeSpectrum> = done.spectra.iter().filter_map(|r| r.as_ref().ok()).collect();
    let errors: Vec<&String> = done.spectra.iter().filter_map(|r| r.as_ref().err()).collect();
    let rot = rotation_profile(model, state.display_omega);

    ui.horizontal_wrapped(|ui| {
        let total: usize = spectra.iter().map(|s| s.modes.len()).sum();
        ui.label(format!("{total} modes in {:.2} s", done.elapsed.as_secs_f64()));
        if !up_to_date {
            ui.label(RichText::new("(previous model; updating)").color(theme::muted(dark)));
        }
        for s in &spectra {
            if !s.missing.is_empty() {
                ui.label(RichText::new(format!("l = {}: orders not found: {:?}", s.l, s.missing)).color(warning(dark)));
            }
        }
        for e in &errors {
            ui.label(RichText::new(e.as_str()).color(warning(dark)));
        }
        ui.separator();
        if !model.profile.rotating() {
            ui.add(
                egui::Slider::new(&mut state.display_omega, 0.0..=0.3).text("Ω/Ω_crit for splitting").max_decimals(2),
            )
            .on_hover_text(
                "the model has no rotation in the structure: a solid rotation rate for the splitting only \
                     (illustrative; first order in Ω)",
            );
        }
        if ui.button("Export modes CSV").clicked() {
            let owned: Vec<ModeSpectrum> = spectra.iter().map(|s| (*s).clone()).collect();
            let csv =
                stellar_core::nonradial::modes_csv(&owned, &model.profile.q, rot.as_ref().map(|r| r.0.as_slice()));
            action = Some(ModesAction::Export("modes.csv".into(), csv));
        }
    });

    let delta_nu = model.globals.delta_nu_asym_uhz * state.fold_factor;
    let avail = ui.available_size();
    let plot_w = (avail.x * 0.55).max(300.0);
    ui.horizontal_top(|ui| {
        ui.vertical(|ui| {
            ui.set_width(plot_w);
            ui.label(RichText::new(format!("Échelle diagram, folded with Δν = {delta_nu:.2} μHz")).strong());
            Plot::new("echelle")
                .legend(Legend::default())
                .x_axis_label("ν mod Δν [μHz]")
                .y_axis_label("ν [μHz]")
                .include_x(0.0)
                .include_x(delta_nu)
                .height(avail.y - 30.0)
                .width(plot_w)
                .label_formatter(|pos: &HoverPosition<'_>| {
                    let p = match pos {
                        HoverPosition::NearDataPoint { plot_name, index, position } => {
                            let mode = spectra
                                .iter()
                                .find(|s| *plot_name == format!("l = {}", s.l))
                                .and_then(|s| s.modes.get(*index));
                            if let Some(m) = mode {
                                return Some(format!(
                                    "l = {} {}\nν = {:.3} μHz\nν mod Δν = {:.2} μHz",
                                    m.l,
                                    m.label(),
                                    m.freq_uhz,
                                    position.x
                                ));
                            }
                            *position
                        }
                        HoverPosition::Elsewhere { position } => *position,
                    };
                    Some(format!("ν mod Δν = {:.2}\nν = {:.2} μHz", p.x, p.y))
                })
                .show(ui, |plot_ui| {
                    for s in &spectra {
                        let pts: Vec<[f64; 2]> =
                            s.modes.iter().map(|m| [m.freq_uhz.rem_euclid(delta_nu), m.freq_uhz]).collect();
                        let shape = if s.l == 0 { MarkerShape::Circle } else { MarkerShape::Diamond };
                        plot_ui.points(
                            Points::new(format!("l = {}", s.l), PlotPoints::from(pts))
                                .shape(shape)
                                .radius(3.5)
                                .color(degree_color(s.l, dark)),
                        );
                    }
                });
        });
        ui.vertical(|ui| {
            ui.horizontal(|ui| {
                ui.label("m for 3D:");
                let lmax = spectra.iter().map(|s| s.l as i32).max().unwrap_or(0);
                ui.add(egui::DragValue::new(&mut state.m).range(-lmax..=lmax));
                if let Some((_, label)) = &rot {
                    ui.label(RichText::new(format!("splitting: {label}")).color(theme::muted(dark)));
                }
            });
            egui::ScrollArea::vertical().show(ui, |ui| {
                egui::Grid::new("modes_table").striped(true).num_columns(8).show(ui, |ui| {
                    for h in ["l", "mode", "ν [μHz]", "period", "C_nl", "E", "δν(m=1) [μHz]", ""] {
                        ui.label(RichText::new(h).strong());
                    }
                    ui.end_row();
                    for s in &spectra {
                        for m in &s.modes {
                            mode_row(ui, model, m, rot.as_ref(), state.m, &mut action);
                        }
                    }
                });
            });
        });
    });
    action
}

fn fmt_period(s: f64) -> String {
    if s < 3600.0 { format!("{:.1} min", s / 60.0) } else { format!("{:.2} h", s / 3600.0) }
}

fn mode_row(
    ui: &mut egui::Ui,
    model: &StarModel,
    m: &NonRadialMode,
    rot: Option<&(Vec<f64>, String)>,
    az: i32,
    action: &mut Option<ModesAction>,
) {
    ui.label(m.l.to_string());
    ui.label(m.label());
    ui.label(format!("{:.3}", m.freq_uhz));
    ui.label(fmt_period(m.period_s));
    ui.label(if m.l == 0 { "–".into() } else { format!("{:.4}", m.ledoux_c) });
    ui.label(format!("{:.2e}", m.inertia));
    let split = rot.filter(|_| m.l > 0).and_then(|(om, _)| m.splitting_profile_uhz(1, &model.profile.q, om));
    ui.label(split.map(|v| format!("{v:.4}")).unwrap_or_else(|| "–".into()));
    if ui.small_button("3D").on_hover_text("show the surface pattern Y_l^m of this mode in the 3D view").clicked() {
        let mm = az.clamp(-(m.l as i32), m.l as i32);
        *action = Some(ModesAction::ShowIn3d(SurfaceMode { l: m.l, m: mm, label: m.label(), freq_uhz: m.freq_uhz }));
    }
    ui.end_row();
}
