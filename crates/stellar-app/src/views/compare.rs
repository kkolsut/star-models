//! Compare the current model with pinned models: a table of global properties
//! (the exact-value view) and an overlay plot of any profile quantity.

use egui::RichText;
use stellar_core::Globals;

use super::{COMPARABLE, ViewCtx, fmt_value, quantity_plot, swatch};
use crate::theme;

#[derive(Default)]
pub struct CompareState {
    pub quantity: usize,
}

pub enum CompareAction {
    ToggleVisible(usize),
    Unpin(usize),
    UnpinAll,
}

type Row = (&'static str, fn(&Globals, &stellar_core::StarParams) -> String);

const ROWS: &[Row] = &[
    ("Mass [M☉]", |g, p| {
        if (g.mass - p.mass).abs() > 1e-9 * p.mass {
            format!("{:.3} (initial {:.3})", g.mass, p.mass)
        } else {
            format!("{:.3}", g.mass)
        }
    }),
    ("Mass-loss rate Ṁ [M☉/yr]", |g, _| {
        if g.mdot_msun_yr < 0.0 { format!("{:.2e}", g.mdot_msun_yr) } else { "–".into() }
    }),
    ("X / Y / Z", |_, p| format!("{:.3} / {:.3} / {:.4}", p.x, p.y(), p.z)),
    ("α_MLT", |_, p| format!("{:.2}", p.alpha_mlt)),
    ("α_ov (core overshoot)", |_, p| format!("{:.2}", p.alpha_ov)),
    ("Rotation Ω/Ω_crit (initial / now)", |g, p| {
        if p.omega > 0.0 { format!("{:.2} / {:.3}", p.omega, g.omega_frac) } else { "–".into() }
    }),
    ("v_eq [km/s]", |g, _| if g.v_eq_km_s > 0.0 { format!("{:.1}", g.v_eq_km_s) } else { "–".into() }),
    ("Mixing", |_, p| {
        let m = &p.mixing;
        if !m.diffusive() {
            return "instant".into();
        }
        let mut parts = vec!["diffusion".to_string()];
        if m.f_ov > 0.0 {
            parts.push(format!("f_ov {:.3}", m.f_ov));
        }
        if m.ledoux {
            parts.push(format!("Ledoux α_sc {:.3}", m.alpha_sc));
        }
        if m.rotational {
            parts.push(format!("rotation f_c {:.3} f_μ {:.2}", m.f_c, m.f_mu));
        }
        if m.settling {
            parts.push("settling".into());
        }
        parts.join(", ")
    }),
    ("Radius [R☉]", |g, _| format!("{:.4}", g.radius)),
    ("Luminosity [L☉]", |g, _| fmt_value(g.luminosity)),
    ("T_eff [K]", |g, _| format!("{:.0}", g.teff)),
    ("log g [cgs]", |g, _| format!("{:.3}", g.log_g)),
    ("T_c [K]", |g, _| format!("{:.4e}", g.tc)),
    ("ρ_c [g cm⁻³]", |g, _| fmt_value(g.rhoc)),
    ("P_c [dyn cm⁻²]", |g, _| format!("{:.4e}", g.pc)),
    ("Convective core [m/M]", |g, _| if g.conv_core_q > 0.0 { format!("{:.4}", g.conv_core_q) } else { "none".into() }),
    ("Mixed core [m/M]", |g, _| if g.mixed_core_q > 0.0 { format!("{:.4}", g.mixed_core_q) } else { "none".into() }),
    ("Δν asymptotic / scaling [μHz]", |g, _| format!("{:.1} / {:.1}", g.delta_nu_asym_uhz, g.delta_nu_uhz)),
    ("ΔΠ₁ largest cavity [s]", |g, _| {
        stellar_core::seismic::main_cavity(&g.g_cavities)
            .map(|c| format!("{:.0}", c.delta_pi1_s))
            .unwrap_or_else(|| "–".into())
    }),
    ("Conv. envelope base [r/R]", |g, _| g.conv_env_base_r.map(|r| format!("{r:.4}")).unwrap_or_else(|| "none".into())),
    ("pp / CNO / 3α [%]", |g, _| {
        format!("{:.1} / {:.1} / {:.2}", 100.0 * g.frac_pp, 100.0 * g.frac_cno, 100.0 * g.frac_3a)
    }),
    ("Central degeneracy η_c", |g, _| format!("{:.2}", g.eta_c)),
    ("Photosphere: τ_fit / Δr [R]", |g, _| {
        if g.surface.integrated {
            format!("{:.2} / {:.1e}", g.surface.tau_fit, g.surface.dr / (g.radius * stellar_core::constants::R_SUN))
        } else {
            "grey, τ = 2/3".into()
        }
    }),
    ("Grav. redshift [m/s]", |g, _| format!("{:.0}", g.grav_redshift_m_s)),
    ("Screening exponent (max)", |g, _| format!("{:.3}", g.screening.max_exponent)),
    ("Virial check", |g, _| format!("{:.5}", g.virial_ratio)),
    ("Total-energy residual (run)", |g, _| {
        g.energy_check().map(|c| format!("{:.1e}", c.residual)).unwrap_or_else(|| "–".into())
    }),
];

pub fn show(ui: &mut egui::Ui, v: &ViewCtx<'_>, state: &mut CompareState) -> Option<CompareAction> {
    let mut action = None;
    let dark = v.dark;

    if v.pinned.is_empty() {
        ui.label(
            RichText::new(
                "No pinned models yet. Use \"Pin current model\" in the left panel to keep a model for comparison.",
            )
            .color(theme::secondary(dark)),
        );
    }

    egui::ScrollArea::horizontal().id_salt("compare_table").show(ui, |ui| {
        egui::Grid::new("compare_grid").striped(true).spacing([18.0, 4.0]).show(ui, |ui| {
            ui.label(RichText::new("Quantity").strong());
            ui.horizontal(|ui| {
                swatch(ui, theme::series(0, dark));
                ui.label(RichText::new("current").strong());
            });
            for (i, pin) in v.pinned.iter().enumerate() {
                ui.horizontal(|ui| {
                    swatch(ui, theme::series(pin.slot, dark));
                    let mut vis = pin.visible;
                    if ui
                        .checkbox(&mut vis, RichText::new(&pin.label).strong())
                        .on_hover_text("show in plots")
                        .changed()
                    {
                        action = Some(CompareAction::ToggleVisible(i));
                    }
                    if ui.small_button("×").on_hover_text("unpin").clicked() {
                        action = Some(CompareAction::Unpin(i));
                    }
                });
            }
            ui.end_row();
            for (name, f) in ROWS {
                ui.label(*name);
                ui.monospace(f(&v.model.globals, &v.model.params));
                for pin in v.pinned {
                    ui.monospace(f(&pin.model.globals, &pin.model.params));
                }
                ui.end_row();
            }
        });
    });

    ui.add_space(6.0);
    ui.horizontal(|ui| {
        ui.label("Overlay quantity:");
        egui::ComboBox::from_id_salt("compare_q").selected_text(COMPARABLE[state.quantity].title).show_ui(ui, |ui| {
            for (i, q) in COMPARABLE.iter().enumerate() {
                ui.selectable_value(&mut state.quantity, i, q.title);
            }
        });
        if !v.pinned.is_empty() && ui.button("Unpin all").clicked() {
            action = Some(CompareAction::UnpinAll);
        }
    });
    let h = ui.available_height().max(200.0);
    quantity_plot(ui, v, COMPARABLE[state.quantity], h, None, "compare", true);
    action
}
