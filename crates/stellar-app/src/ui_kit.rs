//! Small layout helpers shared by the panels: cards, segmented tab bars,
//! stat tiles and colored notes.

use egui::{Color32, RichText};

use crate::theme;

/// A rounded, bordered group with an optional title.
pub fn card<R>(ui: &mut egui::Ui, title: &str, add: impl FnOnce(&mut egui::Ui) -> R) -> R {
    let dark = ui.visuals().dark_mode;
    egui::Frame::new()
        .fill(theme::card_fill(dark))
        .stroke(egui::Stroke::new(1.0, theme::card_stroke(dark)))
        .corner_radius(egui::CornerRadius::same(8))
        .inner_margin(egui::Margin::same(10))
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            if !title.is_empty() {
                section_title(ui, title);
                ui.add_space(2.0);
            }
            add(ui)
        })
        .inner
}

/// Small upper-case caption heading a group of controls.
pub fn section_title(ui: &mut egui::Ui, title: &str) {
    let dark = ui.visuals().dark_mode;
    ui.label(RichText::new(title.to_uppercase()).small().strong().color(theme::secondary(dark)));
}

/// A row of mutually exclusive choices drawn as a segmented control.
/// Returns true when the value changed.
pub fn segmented<T: PartialEq + Copy>(ui: &mut egui::Ui, value: &mut T, options: &[(T, &str)]) -> bool {
    let dark = ui.visuals().dark_mode;
    let before = *value;
    egui::Frame::new()
        .fill(ui.visuals().widgets.inactive.weak_bg_fill.gamma_multiply(0.6))
        .stroke(egui::Stroke::new(1.0, theme::card_stroke(dark)))
        .corner_radius(egui::CornerRadius::same(8))
        .inner_margin(egui::Margin::same(3))
        .show(ui, |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.spacing_mut().item_spacing.x = 2.0;
                for &(v, label) in options {
                    ui.selectable_value(value, v, label);
                }
            });
        });
    *value != before
}

/// A compact figure: caption above, value below in a larger type.
pub fn stat_tile(ui: &mut egui::Ui, caption: &str, value: &str, reference: &str) {
    let dark = ui.visuals().dark_mode;
    egui::Frame::new()
        .fill(ui.visuals().faint_bg_color)
        .corner_radius(egui::CornerRadius::same(6))
        .inner_margin(egui::Margin::symmetric(8, 6))
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            ui.label(RichText::new(caption).small().color(theme::secondary(dark)));
            ui.label(RichText::new(value).size(17.0).strong().color(theme::primary(dark)));
            if !reference.is_empty() {
                ui.label(RichText::new(reference).small().color(theme::muted(dark)));
            }
        });
}

/// A small note in the given color.
pub fn note(ui: &mut egui::Ui, text: impl Into<String>, color: Color32) -> egui::Response {
    ui.label(RichText::new(text.into()).small().color(color))
}
