//! "About" tab: how the models are computed, what every parameter and output
//! means, how to use each view, limitations and references.
//!
//! Numbers quoted here come from the code (stellar-core). Where a value is
//! available at run time (current parameters, physics in use, ZAMS masses,
//! CSV columns, version) it is read live, so the text cannot drift from the
//! implementation.
//!
//! The same text is in `docs/about/` as Markdown, for reading on GitHub. Keep
//! both in sync; a test checks that every equation appears there.

use egui::{Align, RichText, Ui};
use stellar_core::output::CSV_COLUMNS;
use stellar_core::{Physics, StarParams};

use crate::theme;
use crate::worker::ZAMS_MASSES;

#[derive(Default)]
pub struct AboutState {
    scroll_to: Option<usize>,
    /// Frames left to keep re-issuing the scroll request: the content height
    /// is only known after the first layout pass.
    scroll_frames: u8,
    current: usize,
}

impl AboutState {
    /// Open the page scrolled to section `i` (used by the capture mode).
    pub fn at_section(i: usize) -> Self {
        Self { scroll_to: Some(i.min(SECTIONS.len() - 1)), scroll_frames: 4, current: 0 }
    }
}

const SECTIONS: &[&str] = &[
    "Overview",
    "Quick start & usage",
    "Input parameters",
    "Results: global quantities",
    "Profile quantities & export",
    "Structure equations",
    "Microphysics",
    "Energy transport & convection",
    "Boundary conditions",
    "Numerical method",
    "Initial model & continuation",
    "Evolution in time",
    "Pulsations & oscillations",
    "How the views are made",
    "Accuracy & limitations",
    "Constants & units",
    "Command-line tool",
    "References & software",
];

// ---------------------------------------------------------------------------
// Small typographic helpers

fn heading(ui: &mut Ui, text: &str) -> egui::Response {
    ui.add_space(18.0);
    let r = ui.label(RichText::new(text).size(22.0).strong());
    ui.separator();
    r
}

fn sub(ui: &mut Ui, text: &str) {
    ui.add_space(8.0);
    ui.label(RichText::new(text).size(15.5).strong());
}

fn p(ui: &mut Ui, text: &str) {
    ui.add(egui::Label::new(text).wrap());
}

fn muted(ui: &mut Ui, dark: bool, text: &str) {
    ui.add(egui::Label::new(RichText::new(text).color(theme::secondary(dark))).wrap());
}

/// An equation (or code line), indented and in monospace. A trailing
/// annotation, separated by three or more spaces and containing no '=', is
/// shown in secondary text after it. Both wrap, so a line never widens the page.
fn eq(ui: &mut Ui, text: &str) {
    let (formula, note) = match text.rfind("   ") {
        Some(i) if !text[i..].contains('=') => (text[..i].trim_end(), text[i..].trim()),
        _ => (text, ""),
    };
    let dark = ui.visuals().dark_mode;
    ui.horizontal_wrapped(|ui| {
        ui.add_space(22.0);
        ui.add(egui::Label::new(RichText::new(formula).monospace()).wrap());
        if !note.is_empty() {
            ui.add_space(12.0);
            ui.add(egui::Label::new(RichText::new(note).color(theme::secondary(dark))).wrap());
        }
    });
}

/// Display size of the typeset equations relative to their natural size.
const MATH_SCALE: f32 = 0.92;

/// A typeset equation (pre-rendered from LaTeX, see `equations/equations.json`),
/// tinted with the text colour, with an optional annotation after it.
/// Right-click offers "Copy LaTeX".
fn math(ui: &mut Ui, id: &str, note: &str) {
    let Some(e) = crate::equations::get(id) else {
        eq(ui, &format!("[missing equation {id}]"));
        return;
    };
    let dark = ui.visuals().dark_mode;
    ui.add_space(3.0);
    ui.horizontal_wrapped(|ui| {
        ui.add_space(22.0);
        let max_w = (ui.available_width() - 8.0).max(60.0);
        let scale = MATH_SCALE.min(max_w / e.width);
        let image = egui::Image::from_bytes(format!("bytes://equations/{}.svg", e.id), e.svg)
            .tint(theme::primary(dark))
            .fit_to_exact_size(egui::vec2(e.width, e.height) * scale)
            .sense(egui::Sense::click());
        let response = ui.add(image);
        response.context_menu(|ui| {
            if ui.button("Copy LaTeX").clicked() {
                ui.ctx().copy_text(e.tex.to_string());
                ui.close();
            }
        });
        if !note.is_empty() {
            ui.add_space(14.0);
            ui.label(RichText::new(note).color(theme::secondary(dark)));
        }
    });
    ui.add_space(3.0);
}

fn bullet(ui: &mut Ui, text: &str) {
    ui.horizontal_top(|ui| {
        ui.add_space(8.0);
        ui.label("•");
        ui.add(egui::Label::new(text).wrap());
    });
}

/// A bullet whose first part is emphasised ("term — explanation").
fn term(ui: &mut Ui, name: &str, text: &str) {
    ui.horizontal_top(|ui| {
        ui.add_space(8.0);
        ui.label("•");
        ui.add(egui::Label::new(RichText::new(name).strong()));
        ui.add(egui::Label::new(text).wrap());
    });
}

/// A parameter block: name, metadata line, description.
fn param(ui: &mut Ui, dark: bool, name: &str, meta: &str, text: &str) {
    ui.add_space(6.0);
    ui.label(RichText::new(name).strong().size(14.5));
    ui.label(RichText::new(meta).monospace().color(theme::secondary(dark)));
    p(ui, text);
}

// ---------------------------------------------------------------------------

pub fn show(ui: &mut Ui, state: &mut AboutState, params: &StarParams, physics: &Physics) {
    let dark = ui.visuals().dark_mode;

    egui::Panel::left("about_toc").resizable(false).exact_size(230.0).show(ui, |ui| {
        ui.add_space(6.0);
        ui.label(RichText::new("Contents").strong());
        ui.add_space(4.0);
        for (i, name) in SECTIONS.iter().enumerate() {
            if ui.selectable_label(state.current == i, *name).clicked() {
                state.scroll_to = Some(i);
                state.scroll_frames = 3;
            }
        }
        ui.add_space(12.0);
        ui.label(
            RichText::new(format!("Star Models v{}", env!("CARGO_PKG_VERSION"))).small().color(theme::muted(dark)),
        );
    });

    // Top of the visible scroll viewport, in screen coordinates.
    let viewport_top = ui.cursor().top();
    egui::ScrollArea::vertical().auto_shrink(false).id_salt("about_scroll").show(ui, |ui| {
        // Comfortable line length on wide windows, full width on narrow ones.
        ui.set_max_width(ui.available_width().min(980.0));
        let mut current = 0;
        let mut section = |ui: &mut Ui, i: usize, body: &mut dyn FnMut(&mut Ui)| {
            let r = heading(ui, SECTIONS[i]);
            if state.scroll_to == Some(i) {
                // Jump straight there: long animated scrolls feel sluggish in a long document.
                r.scroll_to_me_animation(Some(Align::TOP), egui::style::ScrollAnimation::none());
                state.scroll_frames = state.scroll_frames.saturating_sub(1);
                if state.scroll_frames == 0 {
                    state.scroll_to = None;
                }
                ui.ctx().request_repaint();
            }
            if r.rect.top() <= viewport_top + 60.0 {
                current = i;
            }
            body(ui);
        };

        section(ui, 0, &mut |ui| overview(ui, dark, physics));
        section(ui, 1, &mut |ui| usage(ui, dark));
        section(ui, 2, &mut |ui| parameters(ui, dark, params));
        section(ui, 3, &mut |ui| results(ui, dark));
        section(ui, 4, &mut |ui| profiles(ui, dark));
        section(ui, 5, &mut |ui| equations(ui));
        section(ui, 6, &mut |ui| microphysics(ui, dark));
        section(ui, 7, &mut |ui| transport(ui, dark));
        section(ui, 8, &mut |ui| boundaries(ui, dark));
        section(ui, 9, &mut |ui| numerics(ui, dark));
        section(ui, 10, &mut |ui| initial(ui, dark));
        section(ui, 11, &mut |ui| evolution(ui, dark));
        section(ui, 12, &mut |ui| pulsation(ui, dark));
        section(ui, 13, &mut |ui| views(ui, dark));
        section(ui, 14, &mut |ui| limitations(ui, dark));
        section(ui, 15, &mut |ui| constants(ui, dark));
        section(ui, 16, &mut |ui| cli(ui, dark));
        section(ui, 17, &mut |ui| references(ui, dark));
        ui.add_space(40.0);
        state.current = current;
    });
}

// ---------------------------------------------------------------------------
// Sections

fn overview(ui: &mut Ui, dark: bool, physics: &Physics) {
    p(
        ui,
        "Star Models computes the internal structure of a star on the zero-age main sequence (ZAMS). \
         Such a star is chemically homogeneous, has just started burning hydrogen in its core, and is in \
         hydrostatic and thermal equilibrium. You choose the mass and the composition. The app then solves \
         the four differential equations of stellar structure from the centre to the photosphere, with \
         energy carried outward by radiation or by convection. It shows how pressure, temperature, density \
         and many other quantities vary through the star.",
    );
    p(
        ui,
        "Models are spherically symmetric, non-rotating and non-magnetic. Evolution runs can include mass loss by a \
         stellar wind (off by default), and the 3D view can show the shape of a rotating star (display only). The \
         defaults are those \
         of the Sun (1 M☉, X = 0.70, Z = 0.02, α_MLT = 1.8). The default model is therefore the young Sun as it was \
         about 4.6 billion years ago. Press Evolve to follow the star in time: hydrogen burns to helium, the core \
         contracts, the envelope expands, and the star moves along an evolutionary track in the HR diagram. Stars \
         that cross the instability strip pulsate.",
    );
    muted(
        ui,
        dark,
        "What \"ZAMS\" means here: an idealised ZAMS, chemically homogeneous and static (ε_grav = 0), so nuclear burning \
         alone supplies the luminosity. Detailed evolution codes usually reach the ZAMS along a pre-main-sequence track and \
         define it by a criterion such as L_nuc/L ≈ 0.99. The two agree closely, but compare models at matched \
         evolutionary stages: a ZAMS model is not the present-day Sun.",
    );
    sub(ui, "Physics in use");
    p(ui, &physics.describe());
    sub(ui, "What happens when you change a parameter");
    bullet(ui, "The parameters are checked: X + Z ≤ 1, and every value must be within its range.");
    bullet(
        ui,
        "A background thread solves the structure equations with a Newton–Raphson relaxation method (Henyey method). \
         It starts from the model currently on screen and moves step by step to the new parameters.",
    );
    bullet(
        ui,
        "The converged solution is evaluated at every mesh point to give the profiles. Convective zones are located, \
         and global quantities and consistency checks are computed.",
    );
    bullet(
        ui,
        "Every view is redrawn from that model; the ZAMS line in the HR diagram is recomputed if the composition changed.",
    );
    bullet(
        ui,
        "With Evolve, a background thread advances the star in time step by step (see \"Evolution in time\"), and \
         computes the fundamental radial pulsation mode of every model (see \"Pulsations & oscillations\").",
    );
    muted(
        ui,
        dark,
        "The sections below describe each of these steps in detail, with all formulas and numerical settings. \
         Right-click any equation to copy its LaTeX source.",
    );
}

fn usage(ui: &mut Ui, dark: bool) {
    sub(ui, "Computing a model");
    bullet(
        ui,
        "The left panel has four tabs: Star (preset, mass, composition, convection, rotation, numerics), Physics \
         (equation of state, opacity, atmosphere, neutrinos, mixing), Evolution (run controls and display) and \
         Results (the computed properties, grouped into Overview, Interior, Seismology and Checks, with pinning and \
         export). The current model, Solve and Auto-solve stay visible above the tabs.",
    );
    bullet(
        ui,
        "Pick a preset or move the sliders in the Star tab of the left panel. With Auto-solve on, a new model is computed 0.15 s \
         after you stop editing; otherwise press Solve. Cancel stops a running solve.",
    );
    bullet(
        ui,
        "The status bar at the bottom shows progress (the stage, the Newton iteration and the size of its \
         correction). When the solve is done, it shows the number of mesh points, the iterations and the time taken.",
    );
    bullet(
        ui,
        "If the left panel says \"Parameters changed; showing the previous model\", the views do not yet show the \
         current slider values: a solve is pending or failed. Errors are shown in red in the status bar.",
    );
    bullet(ui, "A note appears below 0.4 M☉, where the ideal-gas equation of state is no longer adequate.");

    sub(ui, "Evolving a star");
    bullet(
        ui,
        "In the Evolution tab of the left panel, choose where to stop (end of main sequence, an age, or as far as possible) and press Evolve.",
    );
    bullet(
        ui,
        "The run is computed in the background. The HR track grows and the views follow the latest model (\"follow latest\").",
    );
    bullet(
        ui,
        "Use the timeline above the views to pick any computed age, step with < and >, or Play through the run.",
    );
    bullet(
        ui,
        "Stop interrupts a run, Continue resumes it, Reset to ZAMS discards it. \"Sun's age\" evolves to 4.57 Gyr.",
    );
    bullet(
        ui,
        "Scale (Evolution tab of the left panel, also in the timeline; can be set before a run starts): \
         \"fixed for run\" (default) keeps every axis and colour scale constant over the whole run, \
         so only the star changes while you scrub or play. \"adapt to model\" fits each view to the model on screen \
         for the most detail, and zooms the HR diagram in on the track.",
    );
    bullet(
        ui,
        "True size (Evolution tab of the left panel for both views, or each view's own checkbox): draws the star to scale relative to its \
         largest radius in the run, with a \
         faint outline of that size, so you see it expand. After a giant phase the early star is small; zoom in on the 3D view.",
    );
    bullet(
        ui,
        "For a pulsating star, evolve 1.5–2 M☉ (δ Scuti on the main sequence) or 5 M☉ \"as far as possible\" (Cepheid crossing), then select a model inside the shaded instability strip and open the 3D model.",
    );

    sub(ui, "Comparing and exporting");
    bullet(
        ui,
        "Pin current model (Results tab of the left panel) keeps a copy for comparison. You can pin up to 7 models, and each keeps its colour. \
         Pinned models are overlaid in Profiles and Compare and plotted in the HR diagram. In Compare, untick a \
         model to hide it or press × to unpin it.",
    );
    bullet(
        ui,
        "Export: Profile CSV (one row per mesh point, see \"Profile quantities & export\"), Summary JSON (parameters, \
         global results, convective zones) and Screenshot PNG (the whole window as currently shown).",
    );
    bullet(ui, "The buttons in the top-right corner switch between light, dark and system theme.");

    sub(ui, "Tabs");
    term(
        ui,
        "Profiles:",
        "pressure, temperature and density against radius r/R or mass m/M. The three plots share the x axis and the hover cursor.",
    );
    term(
        ui,
        "More profiles:",
        "luminosity and enclosed mass, opacity, nuclear energy generation by process, temperature gradients, \
         chemical composition, gravitational energy release, convective velocity, convective flux fraction, \
         gas-pressure fraction, the propagation diagram (N, S₁, S₂) with the asymptotic spacings, and the sound speed. \
         The x axis can also be log P, which spreads out the thin outer envelope.",
    );
    term(
        ui,
        "Cross-section:",
        "a slice through the star, with temperature on the left half and density on the right. Convective zones carry animated cells.",
    );
    term(
        ui,
        "3D model:",
        "a cut-away sphere with animated radiative and convective energy transport. It can be coloured by hydrogen \
         content to show the helium core, and pulsates when the star is in the instability strip. The Style switch \
         chooses Schematic (this colour-coded view) or Realistic (a ray-traced picture, below).",
    );
    term(
        ui,
        "HR diagram:",
        "the model on a computed ZAMS line, with the evolutionary track of the current run, the instability strip, \
         the present-day Sun and the pinned models.",
    );
    term(
        ui,
        "Time evolution:",
        "after an evolution run, linked plots of how the global parameters change with age (or model number): L, R, \
         T_eff, log g, central temperature and density, central composition, core masses, energy sources, pulsation \
         period and solar-like oscillation frequencies. Click a plot to show that age everywhere.",
    );
    term(
        ui,
        "Compare:",
        "a table of global properties for the current and pinned models, plus an overlay plot of any profile quantity.",
    );

    sub(ui, "Plot controls (all 2D plots)");
    bullet(
        ui,
        "Drag to pan. ⌘ + scroll (Ctrl + scroll on Linux/Windows) or pinch to zoom. Right-drag to zoom into a box. Double-click to reset.",
    );
    bullet(
        ui,
        "Hover for values: the tooltip names the model, gives the x coordinate and the de-logged y value with units.",
    );
    bullet(ui, "Gray bands mark the convective zones of the current model.");

    sub(ui, "3D model controls");
    bullet(
        ui,
        "Drag to rotate. Scroll or pinch to zoom towards the cursor (0.3× to 400×). Right-drag or shift-drag to pan. Double-click to reset.",
    );
    bullet(
        ui,
        "\"Zoom to surface layers\" magnifies the outer envelope at the cut, where thin convection zones are otherwise too small to see.",
    );
    bullet(
        ui,
        "\"Cut faces\" chooses temperature or density colouring. \"Core as sphere\" shows the core as a ball (as in many textbook \
         illustrations) or cuts it like the rest of the star. \"Animate\", \"speed\" and \"auto-rotate\" control the motion.",
    );
    bullet(ui, "Hover over the cut faces, the core ball or the surface to read the local state.");
    muted(ui, dark, "Display settings (axes, colouring, zoom, animation) never change the model itself.");
}

fn parameters(ui: &mut Ui, dark: bool, pr: &StarParams) {
    p(ui, "These parameters define a model. The current value is shown live; ranges are those of the sliders.");
    param(
        ui,
        dark,
        "Mass  M  [M☉]",
        &format!("default 1.0 · range 0.1 – 100 (logarithmic) · current {:.3}", pr.mass),
        "Total mass of the star; it determines almost everything else.\n\
         • Low-mass stars are cool, dim and small, with deep convective envelopes, and are fully convective \
         at the lowest masses.\n\
         • Above about 1.2 M☉ a convective core appears and the CNO cycle takes over from the pp chain.\n\
         • Massive stars are hot and luminous, and partly supported by radiation pressure (β < 1).\n\
         Below about 0.4 M☉ electron degeneracy and non-ideal gas effects matter; they are not modelled, \
         so results there are qualitative only.",
    );
    param(
        ui,
        dark,
        "Hydrogen mass fraction  X",
        &format!("default 0.70 · range 0 – (1 − Z) · current {:.4}", pr.x),
        "Fraction of the mass in hydrogen. More hydrogen lowers the mean molecular weight μ, which makes the \
         star dimmer and cooler at a given mass. X also enters the pp-chain rate (∝ X²), the CNO rate (∝ X) \
         and the electron-scattering opacity 0.2 (1 + X).",
    );
    param(
        ui,
        dark,
        "Metallicity  Z",
        &format!("default 0.02 · range 0.0001 – 0.1 (logarithmic) · current {:.5}", pr.z),
        "Fraction of the mass in all elements heavier than helium. Z controls the bound–free and H⁻ opacities. \
         A higher Z makes the star more opaque: dimmer, cooler, larger, with a deeper convective envelope. \
         Z also sets the abundance of the CNO catalysts.",
    );
    param(
        ui,
        dark,
        "Helium mass fraction  Y",
        &format!("derived: Y = 1 − X − Z · current {:.4}", pr.y()),
        "Not set directly; it is whatever mass is left after hydrogen and metals.\n\
         Helium follows metallicity (checkbox under the sliders; CLI --helium-from-z): galaxies enrich helium together \
         with metals. With the box ticked, Y follows Z as in the MIST models (Choi et al. 2016) and the X slider \
         follows Z (Y_p is the primordial helium abundance):",
    );
    math(ui, "par_helium", "");
    p(
        ui,
        "At Z = 0.0142 this gives the protosolar X = 0.7155 (the AGSS09 preset has 0.7154). It is an input mode only; \
         the physics does not change. Measurements of Y_p are now about 0.004 lower (0.245); with the same protosolar \
         anchor the slope would be 1.76.",
    );
    param(
        ui,
        dark,
        "Mixing-length parameter  α_MLT",
        &format!("default 1.8 · range 0.3 – 3.0 · current {:.2}", pr.alpha_mlt),
        "In mixing-length theory a convective blob travels a distance l = α_MLT · H_P (H_P is the pressure scale height, \
         bounded near the centre) before it dissolves into its surroundings. α_MLT only matters where convection is inefficient: in the \
         superadiabatic layers just below the photosphere of stars with convective envelopes. There, a larger α_MLT \
         means more efficient convection, a smaller radius and a higher T_eff. Deep convection is almost exactly \
         adiabatic whatever α_MLT is. Real solar models calibrate α_MLT ≈ 1.7–2.2 to match the Sun.",
    );
    param(
        ui,
        dark,
        "Rotation  Ω/Ω_crit",
        &format!("default 0 (no rotation) · range 0 – 0.8 · current {:.2}", pr.omega),
        "Solid rotation of the ZAMS model at Ω = ω Ω_crit, Ω_crit² = 8GM/(27R³), in the spherical approximation of \
         \"Structure equations\". Rotation supports part of the weight: the star is slightly larger and fainter. \
         During evolution radiative shells keep their angular momentum, mixed zones rotate as solid bodies, a wind \
         removes the angular momentum of the lost layers; no magnetic braking. Checked against the MIST rotating models: R \
         right to 1%, L up to 2% too faint. CLI --omega.",
    );
    param(
        ui,
        dark,
        "CNO fraction of Z  f_CNO  (Advanced)",
        &format!("default 0.7 · range 0 – 1 · current {:.2}", pr.f_cno),
        "Fraction of the metals that is carbon, nitrogen and oxygen. The CNO-cycle rate uses X_CNO = f_CNO · Z. \
         It only matters for stars hot enough to burn hydrogen via the CNO cycle.",
    );
    param(
        ui,
        dark,
        "Core overshoot  α_ov  (Advanced)",
        &format!("default 0 (off) · range 0 – 0.5 · current {:.2}", pr.alpha_ov),
        "Step overshoot of a convective core, used by evolution runs only. Before each mixing step the convective \
         core is extended from its Schwarzschild boundary r_cc to r_ov = r_cc + α_ov · min(H_P(r_cc), r_cc), and the \
         whole region is mixed. Mixing only: the temperature gradient in the extension stays radiative, so a ZAMS \
         model does not change. A larger α_ov feeds more hydrogen into the core and lengthens the main sequence of \
         stars with convective cores; it has no effect on stars without one. Calibrations for intermediate-mass \
         stars give α_ov ≈ 0.2, with a dependence on mass; the value is not universal.",
    );
    let mx = &pr.mixing;
    param(
        ui,
        dark,
        "Mixing (evolution)",
        &format!(
            "all off by default · current: diffusion {}, f_ov {:.3} (below the envelope {:.3}, below pulses {:.3}), f₀ {:.4}, Ledoux {}, α_sc {:.3}, rotational {}, \
             f_c {:.3}, f_μ {:.2}, settling {}",
            mx.diffusion,
            mx.f_ov,
            mx.f_ov.max(mx.f_ov_env),
            mx.f_ov.max(mx.f_ov_pulse),
            mx.f0_ov,
            mx.ledoux,
            mx.alpha_sc,
            mx.rotational,
            mx.f_c,
            mx.f_mu,
            mx.settling
        ),
        "Options of evolution runs; any of them replaces instant mixing by the diffusion step of \"Evolution in \
         time\" (no effect on a ZAMS model). Diffusion (--diffusion): D_conv = ⅓ v_conv ℓ. Exponential overshoot f \
         (--f-ov, 0–0.1, typical 0.016) at every convective boundary, reference point f₀ H_P inside the zone \
         (--f0-ov, default 0.005, no sourced value), cut-off 10⁻² cm² s⁻¹ (--d-ov-min). Ledoux criterion (--ledoux) \
         with semiconvection of efficiency α_sc (--alpha-sc, default 0.04). Rotational mixing (--rotational-mixing; \
         needs Ω/Ω_crit > 0): Eddington–Sweet circulation and shear with f_c = 0.01 (--f-c) and f_μ = 0 (--f-mu). \
         Gravitational settling (--settling) of helium and metals, for stars with convective envelopes.",
    );
    param(
        ui,
        dark,
        "Mesh points  N  (Advanced)",
        &format!("default 800 · range 200 – 3000 (logarithmic) · current {}", pr.n_points),
        "Number of points of the mass grid (see \"Numerical method\"). More points give a more accurate but slower \
         solution. Doubling from 800 to 1600 changes L and R of the Sun by 4 × 10⁻⁵ and its central values by \
         5 × 10⁻⁵ (second-order convergence, measured in track V.2; see \"Numerical method\").",
    );
    param(
        ui,
        dark,
        "Equation of state  (Physics)",
        "default ideal · ideal / degenerate / ionisation / full / full + Coulomb / Paczyński",
        "ideal: fully ionised ideal gas + radiation. degenerate: Fermi–Dirac electrons, fully ionised. ionisation: + H and He ionisation equilibrium (no pressure ionisation: comparison only). full: + pressure ionisation (Pols et al. 1995) and H₂, the version for cool and low-mass stars. full + Coulomb: + the Coulomb free energy of the ions (Potekhin & Chabrier 2000; plan P.2). Paczyński: interpolation formula, comparison only. The Fermi–Dirac EOSs are much slower (see Microphysics). CLI --eos.",
    );
    param(
        ui,
        dark,
        "Opacity  (Physics)",
        "default analytic · analytic / tables",
        "analytic: Kramers + H⁻ + electron scattering. tables: OPAL and Ferguson et al. (2005) tables for the Grevesse & Noels (1993) mixture, with electron conduction. With the tables set the CNO fraction of Z to 0.709 (the mixture's). CLI --opacity.",
    );
    param(
        ui,
        dark,
        "Atmosphere  (Physics)",
        "default grey · grey / integrated / Krishna Swamy",
        "grey: Eddington photosphere with one κ (τ = 2/3). integrated: grey T(τ), integrated with the local κ and convection. Krishna Swamy: the solar T(τ) relation, fit at τ = 3.1 (blends into grey above about 8000 K). CLI --atmosphere.",
    );
    p(
        ui,
        "Physics presets: \"Analytic (default)\", \"All upgrades\" (full EOS, tables, Krishna Swamy atmosphere) and \
         \"Calibrated Sun\" (all upgrades with X = 0.6994, Z = 0.01714, α_MLT = 2.020, CNO fraction 0.709: L☉ and R☉ \
         at 4.57 Gyr). Changing the physics discards the current model and evolution run.",
    );
    sub(ui, "Presets");
    term(ui, "Sun (X 0.70, Z 0.02):", "1 M☉, the classic textbook solar composition, α_MLT = 1.8, f_CNO = 0.7.");
    term(
        ui,
        "Sun AGSS09:",
        "the same, with the protosolar composition of Asplund et al. (2009): X = 0.7154, Z = 0.0142.",
    );
    sub(ui, "Evolution settings");
    term(
        ui,
        "Start on the pre-main sequence:",
        "off by default. A new run starts from a large, fully convective star contracting homologously (an n = 1.5 \
         polytrope with T_c = 10⁶ K) instead of the ZAMS, and follows the contraction down to the ZAMS; the age counts \
         from the start of the contraction (see \"Evolution in time\").",
    );
    term(
        ui,
        "Stop at:",
        "end of main sequence (X_c < 10⁻³, default), a given age in Gyr (default 4.57), or as far as possible; with a \
         pre-main-sequence start also the ZAMS (L_nuc/L ≥ 0.99).",
    );
    term(
        ui,
        "Mass loss (wind):",
        "off by default. When on, the star loses mass at the de Jager et al. (1988) rate times (Z/0.019)^0.69 for \
         T_eff ≥ 8000 K and the Reimers (1975) rate below (see \"Evolution in time\"). efficiency (default 1, range \
         0–10) multiplies both rates; Reimers η (default 0.477, range 0–5) is the McDonald & Zijlstra (2015) \
         calibration on low-mass red giants, an extrapolation for other stars. Applies to the next Evolve or Continue.",
    );
    p(
        ui,
        "The time-step controls are fixed (see \"Evolution in time\"). The mesh-points setting also applies to evolution: more points resolve the thin hydrogen-burning shell after the main sequence better.",
    );
    sub(ui, "Display settings (do not change the model)");
    term(
        ui,
        "x axis:",
        "r/R (fractional radius), m/M (fractional mass, the solver's own coordinate) or log P (pressure, centre on the left).",
    );
    term(ui, "Overlay quantity (Compare):", "which profile is overlaid for all models.");
    term(ui, "3D: cut faces, core as sphere, animate, speed, auto-rotate, zoom:", "see \"How the views are made\".");
    term(
        ui,
        "3D: rotation ω = Ω/Ω_crit (0–0.95, default 0) and β (auto, 0.25, 0.08):",
        "Roche shape and gravity darkening of the surface, display only: the interior is not recomputed.",
    );
    term(ui, "Cross-section: animate convection cells:", "turns the cell animation on or off.");
}

fn results(ui: &mut Ui, dark: bool) {
    p(ui, "Shown in the left panel, the Compare table and the JSON export.");
    term(ui, "R [R☉]:", "radius of the photosphere (optical depth τ = ⅔), i.e. r at the outermost mesh point.");
    term(ui, "L [L☉]:", "luminosity emerging at the surface.");
    term(ui, "T_eff [K] and log g [cgs]:", "effective temperature and surface gravity:");
    math(ui, "res_teff", "");
    term(
        ui,
        "T_c, ρ_c, P_c:",
        "temperature, density and pressure at the innermost mesh point (m = 10⁻⁶ M), which are effectively the central values.",
    );
    term(
        ui,
        "Convective core [m/M]:",
        "mass fraction of the convective region around the centre, or \"none\" if the centre is radiative. Its radius is shown in the views.",
    );
    term(
        ui,
        "Mixed core [m/M]:",
        "shown when α_ov > 0: the convective core extended by step overshoot, i.e. the region mixed in the next \
         evolution step (see \"Evolution in time\").",
    );
    term(
        ui,
        "Conv. envelope base [r/R]:",
        "inner edge of the outer convection zone, or \"none\" if the envelope is radiative. It is the zone that reaches \
         within 10⁻⁶ of the total mass from the surface.",
    );
    term(
        ui,
        "pp / CNO / 3α [%]:",
        "share of the total nuclear energy production from the pp chain, the CNO cycle and helium burning.",
    );
    term(
        ui,
        "Virial check:",
        "for any star in hydrostatic equilibrium the virial theorem makes this ratio 1, up to the surface pressure \
         term 4πR³P_ph and the central cut at m₀ (both far below 10⁻⁵), so any deviation measures the \
         discretisation error (typically 10⁻⁵ to 10⁻⁴):",
    );
    math(ui, "res_virial", "");
    term(
        ui,
        "Energy check:",
        "the energy generated inside (nuclear plus gravitational) must equal the energy leaving the surface. L₀ is the \
         luminosity of the innermost point. The integral uses the solver's own midpoint rule, so it integrates the same \
         difference equation the solver satisfies and holds by construction for a converged model: it is a \
         discretisation consistency check, not an independent test of energy conservation (the independent \
         total-energy check of an evolution run is described in \"Evolution in time\"):",
    );
    math(ui, "res_energy", "");
    term(ui, "Newton iterations:", "iterations in the last solver step (a continuation may take several steps).");
    term(
        ui,
        "Max residual:",
        "largest residual of the discretised equations (continuity, hydrostatic, energy, transport, boundary \
         conditions) of the converged model. They are dimensionless and typically about 10⁻¹⁴; hover over the checks \
         line to see each one.",
    );
    muted(
        ui,
        dark,
        "The virial, energy and residual checks measure numerical consistency. They say nothing about how close the \
         model is to a real star (see \"Accuracy & limitations\").",
    );
    term(ui, "Age:", "time since the ZAMS (0 unless the star has been evolved).");
    term(ui, "Phase:", "evolutionary phase, see \"Evolution in time\".");
    term(
        ui,
        "X_c / He core [m/M]:",
        "central hydrogen mass fraction, and the mass fraction of the hydrogen-exhausted core (X < 10⁻³).",
    );
    term(
        ui,
        "Fund. radial mode:",
        "period of the fundamental radial pulsation mode, see \"Pulsations & oscillations\".",
    );
    term(
        ui,
        "ω/ω_ac (fund. mode):",
        "frequency of that mode over the acoustic cut-off at the photosphere. The pulsation solver's surface condition \
         needs it to be small; a warning appears above 0.5 (see \"Pulsations & oscillations\").",
    );
    term(
        ui,
        "ν_max / Δν [μHz]:",
        "solar-like oscillation frequencies from the asteroseismic scaling relations (meaningful for stars with convective envelopes).",
    );
    term(
        ui,
        "Δν asymptotic [μHz]:",
        "large frequency separation from the interior, [2 ∫ dr / c_s]⁻¹ (see \"Pulsations & oscillations\").",
    );
    term(
        ui,
        "ΔΠ₁ [s]:",
        "asymptotic dipole g-mode period spacing of the largest candidate cavity. Every cavity is listed in More \
         profiles and in the JSON (g_cavities).",
    );
    term(
        ui,
        "Grav. redshift [m/s]:",
        "light leaving the surface loses energy climbing out of the star's gravity. Expressed as the Doppler velocity \
         that would give the same shift:",
    );
    math(ui, "res_redshift", "");
    p(
        ui,
        "It is an output only: general relativity is not modelled in the structure (see \"Accuracy & limitations\").",
    );
    term(
        ui,
        "Screening exponent:",
        "free electrons partly shield the charges of reacting nuclei, which speeds the reactions up by a factor \
         f = exp(…) (see \"Microphysics\"). The value shown is the largest exponent over the reactions that supply \
         at least 1% of the nuclear energy, where they burn. Above 0.3 screening is no longer weak and a warning says \
         so: the rates still follow the all-regime prescription, but helium ignition is not validated. The ZAMS Sun \
         has 0.18. Evolution runs also report the largest value of the run.",
    );
    term(
        ui,
        "Run: total-energy residual, fuel accounting:",
        "evolved models only: the energy checks of the run up to this model, see \"Evolution in time\".",
    );
    sub(ui, "\"Sun today\" reference column");
    p(
        ui,
        "Present-day solar values, for orientation:\n\
         • IAU 2015 nominal values: R = 1 R☉, L = 1 L☉, T_eff = 5772 K, log g = 4.438.\n\
         • Standard solar model centre: T_c ≈ 1.57 × 10⁷ K, ρ_c ≈ 150 g cm⁻³, P_c ≈ 2.4 × 10¹⁷ dyn cm⁻².\n\
         • Base of the convective envelope from helioseismology: 0.713 R.\n\
         • Energy split: about 99% pp, 1% CNO.\n\
         The present Sun has burnt about half of its central hydrogen, so it is brighter, larger and more centrally \
         condensed than a ZAMS model of the same mass.",
    );
    muted(ui, dark, "In the CLI the same quantities are printed by stellar-cli and written by --json.");
}

fn profiles(ui: &mut Ui, dark: bool) {
    p(
        ui,
        "Every model provides these quantities at every mesh point, from the centre to the photosphere. \
         The Profile CSV export writes one column per quantity, in this order:",
    );
    let desc: &[(&str, &str)] = &[
        ("q", "mass fraction m/M"),
        ("m_msun", "enclosed mass m [M☉]"),
        ("r_rsun", "radius r [R☉]"),
        ("r_cm", "radius r [cm]"),
        ("P_dyn_cm2", "total pressure P = P_gas + P_rad [dyn cm⁻²]"),
        ("T_K", "temperature T [K]"),
        ("rho_g_cm3", "density ρ [g cm⁻³]"),
        ("L_lsun", "luminosity L(r) flowing through the sphere of radius r [L☉]"),
        ("kappa_cm2_g", "Rosseland mean opacity κ [cm² g⁻¹]"),
        ("eps_pp", "energy generation by the pp chain [erg g⁻¹ s⁻¹]"),
        ("eps_cno", "energy generation by the CNO cycle [erg g⁻¹ s⁻¹]"),
        ("eps_3a", "energy generation by triple-α helium burning [erg g⁻¹ s⁻¹]"),
        ("eps_total", "total nuclear energy generation ε [erg g⁻¹ s⁻¹]"),
        ("eps_grav", "gravitational energy release ε_grav = −T ds/dt [erg g⁻¹ s⁻¹] (0 on the ZAMS)"),
        ("nabla_rad", "radiative gradient ∇_rad: the d ln T / d ln P needed to carry L by radiation alone"),
        ("nabla_ad", "adiabatic gradient ∇_ad = (∂ ln T / ∂ ln P) at constant entropy"),
        ("nabla", "actual gradient ∇ = d ln T / d ln P used in the model"),
        ("convective", "1 if convective by the Schwarzschild criterion (∇_rad > ∇_ad), else 0"),
        ("v_conv_cm_s", "convective velocity from mixing-length theory [cm s⁻¹] (0 in radiative layers)"),
        ("F_conv_frac", "fraction of the energy flux carried by convection"),
        ("H_P_cm", "pressure scale height H_P = P / (ρ g) [cm]"),
        ("mu", "mean molecular weight μ"),
        ("beta", "gas-pressure fraction β = P_gas / P"),
        ("Gamma1", "first adiabatic exponent Γ₁ (used for pulsations)"),
        ("X", "hydrogen mass fraction (uniform in ZAMS models, depleted by burning during evolution)"),
        ("Y", "helium mass fraction"),
        ("Z", "metal mass fraction"),
        ("c_s_cm_s", "adiabatic sound speed c_s = √(Γ₁ P / ρ) [cm s⁻¹]"),
        ("N2_s-2", "buoyancy frequency squared N² = (g²ρ/P)[δ(∇_ad − ∇) + ∇_μ] [s⁻²]; < 0 where Ledoux-unstable"),
        ("eps_nu", "thermal-neutrino loss ε_ν [erg g⁻¹ s⁻¹] (0 when neutrinos are off)"),
        ("B_comp", "composition term B of N² and of the Ledoux gradient (= ∇_μ for the ideal EOS)"),
        ("eta_degeneracy", "electron degeneracy parameter η"),
        ("Gamma_C", "Coulomb coupling Γ_C of the ions"),
        ("x_H", "ionisation fraction H⁺/H"),
        ("x_He1", "ionisation fraction He⁺/He"),
        ("x_He2", "ionisation fraction He²⁺/He"),
        ("x_H2", "fraction of hydrogen in H₂"),
        ("nabla_L", "Ledoux gradient ∇_L = ∇_ad + B/δ"),
        ("omega_rad_s", "angular velocity Ω = 3j/(2r²) [rad s⁻¹] (0 without rotation)"),
        ("j_cm2_s", "specific angular momentum j [cm² s⁻¹] (0 without rotation)"),
        (
            "D_mix_cm2_s",
            "diffusion coefficient of the composition D of the next mixing step [cm² s⁻¹] (empty with instant mixing)",
        ),
        ("nu_mix_cm2_s", "turbulent viscosity ν for the angular momentum [cm² s⁻¹] (empty with instant mixing)"),
    ];
    egui::Grid::new("csv_cols").num_columns(2).striped(true).spacing([16.0, 3.0]).show(ui, |ui| {
        for name in CSV_COLUMNS {
            let d = desc.iter().find(|(n, _)| n == name).map(|(_, d)| *d).unwrap_or("");
            ui.label(RichText::new(*name).monospace());
            ui.label(d);
            ui.end_row();
        }
    });
    sub(ui, "Summary JSON");
    p(
        ui,
        "params: the input parameters (mass, x, z, alpha_mlt, f_cno, n_points, alpha_ov, omega, mixing).\n\
         physics: the description of the physics used.\n\
         globals: every quantity of \"Results: global quantities\", plus newton_iterations, max_correction and residuals.\n\
         convective_zones: one entry per zone, with q_inner, q_outer, r_inner and r_outer (r in units of R).",
    );
    muted(
        ui,
        dark,
        "All values are in CGS units unless the column name says otherwise. Numbers are written with 10 significant digits.",
    );
}

fn equations(ui: &mut Ui) {
    p(
        ui,
        "The model solves the classical equations of stellar structure for a spherical star in hydrostatic and thermal \
         equilibrium. The independent variable is the mass m enclosed within radius r (the Lagrangian form), running \
         from the centre (m = 0) to the surface (m = M):",
    );
    math(ui, "struct_dr", "mass conservation");
    math(ui, "struct_dp", "hydrostatic equilibrium");
    math(ui, "struct_dl", "energy conservation");
    math(ui, "struct_dt", "energy transport");
    p(
        ui,
        "The temperature gradient ∇ comes from radiative diffusion or from convection (next sections). The solver works \
         with ln r, ln P, ln T and L, which keeps quantities spanning many orders of magnitude well conditioned. ρ, κ, ε \
         and ∇ are functions of (P, T, composition) given by the microphysics.",
    );
    sub(ui, "Rotation (option)");
    p(
        ui,
        "With Rotation Ω/Ω_crit above 0 (CLI --omega) the structure is rotating, in a spherical approximation: the \
         centrifugal force is averaged over each spherical shell, and every shell keeps a specific angular momentum j. \
         Hydrostatic equilibrium gains a factor f_P:",
    );
    math(ui, "struct_rot", "");
    p(
        ui,
        "Radiative diffusion on spherical shells is unchanged by rotation, so the radiative gradient carries the inverse \
         factor, and convection sees the reduced gravity:",
    );
    math(ui, "struct_rot_nabla", "");
    p(
        ui,
        "The input is the rotation on the ZAMS, solid, as a fraction of the critical rate of a Roche model with polar radius R:",
    );
    math(ui, "struct_rot_crit", "");
    p(
        ui,
        "Since j depends on the radii, the ZAMS model is solved a few times, until R changes by less than 10⁻⁶. A 5 M☉ \
         star at ω = 0.6 (v_eq = 202 km/s) is 2.5% fainter and 2.6% larger than without rotation. The shape is not \
         computed (the layers stay spherical); the 3D view draws the Roche surface for the model's surface Ω/Ω_crit. \
         Measured against the MIST rotating models (MESA, Choi et al. 2016) for 1.5–20 M☉ at ω = 0.40–0.78: \
         same signs and trends; the radius shift is within 0.9 percentage points of MIST's, the drop in L is 1.2–1.9 \
         times theirs (at most 1.6 points too large, the cost of the spherical approximation) and T_c agrees to 0.1 \
         points. The approximation is not measured beyond ω = 0.8 and fails well before break-up.",
    );
    sub(ui, "Assumptions");
    bullet(
        ui,
        "ZAMS models are static: the gravitational energy term ε_grav = −T ds/dt is zero. During evolution ε_grav is \
         added to ε (see \"Evolution in time\").",
    );
    bullet(
        ui,
        "ZAMS models are chemically homogeneous: X, Y, Z are the same everywhere. Evolved models store a composition \
         per mesh point, set by burning and convective mixing (see \"Evolution in time\").",
    );
    bullet(
        ui,
        "Thermal-neutrino losses ε_ν are off unless switched on (Physics › Thermal neutrinos); reaction neutrinos are \
         always removed in the Q values. Rotation only in the spherical approximation above (off by default); no \
         magnetic fields. Settling and slow mixing are options of evolution runs (see \"Evolution in time\"). Mass \
         loss acts only in evolution runs with the wind on.",
    );
}

fn microphysics(ui: &mut Ui, dark: bool) {
    sub(ui, "Equation of state: fully ionised ideal gas plus radiation");
    math(ui, "eos_p", "");
    math(ui, "eos_mu", "mean molecular weight (full ionisation)");
    math(ui, "eos_beta", "");
    math(ui, "eos_cp", "");
    math(ui, "eos_nabla_ad", "0.4 for pure gas, 0.25 for pure radiation");
    p(
        ui,
        "Given P and T, the density follows directly from the first equation. During Newton iterations β is limited to \
         at least 10⁻³, which keeps unphysical trial states finite; converged models are rejected if they reach this floor.",
    );

    sub(ui, "Equation of state, optional: Fermi–Dirac electrons with ionisation (plans 6.1–6.5)");
    p(
        ui,
        "Physics › Equation of state offers, besides the ideal gas: Fermi–Dirac electrons with ideal ions and radiation (\"degenerate\": partial degeneracy and relativity, full ionisation); the same with the ionisation equilibrium of H and He (\"ionisation\", ground-state weights, NIST ionisation energies 13.598, 24.587 and 54.418 eV); and the full version, which adds the pressure-ionisation free-energy term of Pols et al. (1995) and molecular hydrogen (rigid rotor and harmonic oscillator, D₀ = 4.478 eV). Paczyński's (1983) interpolation is offered for comparison only.",
    );
    p(
        ui,
        "Every quantity is computed at given degeneracy parameter η and T: the generalised Fermi–Dirac integrals (segmented Gauss quadrature, relative accuracy 10⁻¹² against high-precision values) give the electron density, pressure and energy; the equilibrium conditions give the ionisation fractions at that η; charge neutrality gives ρ. For given P and T the EOS solves for η, and c_P, ∇_ad, Γ₁ follow from differences at fixed composition. The metals (Grevesse & Noels 1993 mixture, ⟨A⟩ = 17.0) keep their electrons in one pool that ionises like hydrogen; there are no metal ionisation stages. Every EOS passes a thermodynamic-consistency scan (ρ(∂h/∂P)_T = 1 − δ, c_V > 0).",
    );
    p(
        ui,
        "Not included: electron–positron pairs, excited atomic states; Coulomb corrections only in \"full + Coulomb\" (liquid one-component plasma of Potekhin & Chabrier 2000, switched on above log T = 5.5–6.5). The Fermi–Dirac integrals come from a table (plan 6.6); the Fermi–Dirac EOSs are still several hundred times slower than the ideal gas: a model takes seconds to tens of seconds instead of a fraction of a second. Without pressure ionisation, ideal ionisation equilibrium recombines hydrogen in dense interiors (a quarter of it at the centre of the Sun), so \"ionisation\" is for comparison; \"full\" is the version for models. With a Fermi–Dirac EOS, \"as far as possible\" runs stop once the core becomes degenerate (η_c > 1).",
    );

    sub(ui, "Opacity: analytic Rosseland mean (CGS)");
    math(ui, "kap_es", "electron scattering");
    math(ui, "kap_ff", "Kramers free–free");
    math(ui, "kap_bf", "Kramers bound–free, t = guillotine factor");
    math(ui, "kap_hm", "H⁻ ion (cool envelopes)");
    math(ui, "kap_mol", "molecular floor");
    math(ui, "kap_total", "combined opacity");
    p(
        ui,
        "The harmonic combination makes H⁻ dominate only in cool layers. Without it the steep T⁹ term would run away at \
         high temperature. For Z = 0, H⁻ uses Z = 10⁻⁴. These coefficients follow Carroll & Ostlie (2017), converted to CGS.",
    );
    p(
        ui,
        "Across regimes (plot in docs/about/07-microphysics.md):\n\
         • The H⁻/Kramers blend is smooth: where the two are equal (log T ≈ 4.18 at log R = −1.5) it gives half of each, \
         a dip of at most a factor of 2 with no discontinuity.\n\
         • Too high in the core: κ ≈ 2.7 at the centre of the 1 M☉ ZAMS model, against roughly 1.2–1.5 in standard solar \
         models with OPAL/OP opacities. Since L ∝ 1/κ in a radiative core (a homology argument), this is the leading \
         suspect for the underluminous analytic Sun; its share has not been isolated.\n\
         • Too low below the convection zone: about 9 at the present Sun's convection-zone base (2.2 × 10⁶ K, \
         0.19 g cm⁻³) against roughly 20, so the convective envelope ends too shallow.\n\
         • No line opacity or ionisation bumps (such as the Z bump near log T ≈ 5.3): Kramers laws are smooth power laws.",
    );

    sub(ui, "Opacity, optional: OPAL and Ferguson tables with electron conduction (plans 7.1–7.5)");
    p(
        ui,
        "Physics › Opacity offers tabulated Rosseland means: OPAL (Iglesias & Rogers 1996; 3.75 ≤ log T ≤ 8.70) for the interior and Ferguson et al. (2005; 2.70 ≤ log T ≤ 4.50, with molecules and grains) for cool layers, both for the Grevesse & Noels (1993) heavy-element mixture (CNO fraction of Z 0.709). log κ is interpolated in log T and log R = log ρ − 3 log T₆ with continuous first derivatives (bicubic Hermite), and between the (X, Z) compositions in X and ln Z. The two sets are blended over 3.75 ≤ log T ≤ 4.0; outside the tables (including the missing high-density corner of OPAL) they are blended over 0.5 dex into the analytic formulas above.",
    );
    p(
        ui,
        "Electron conduction adds as a conductance, 1/κ = 1/κ_rad + 1/κ_cond, with κ_cond = 16σT³/(3ρK) and the thermal conductivity K from the table of A. Y. Potekhin (Cassisi et al. 2007, updated 2021) for an effective ion charge ⟨Z²⟩^½. At the centre of the ZAMS Sun the tables give κ = 1.56, 0.57 of the analytic value at the same state; between 0.55 and 0.96 R they give 2–3 times more.",
    );
    p(
        ui,
        "Compositions outside the tables are clamped to the nearest one. Where helium burning has made carbon and oxygen and no hydrogen is left (X < 0.01), the OPAL type 2 tables (C/O-enhanced, X = 0, eight Z) are used with the produced carbon and oxygen as the extra C and O: linear between the tabulated C/O compositions, smooth in Z, and continuous with the scaled-solar tables when no C/O has been made. With hydrogen present, produced C/O count as metals of the scaled-solar tables (Z at most 0.1).",
    );
    muted(
        ui,
        dark,
        "The tables are embedded unchanged with attribution (see References); they are not covered by the code's licence.",
    );

    sub(ui, "Thermal-neutrino losses, optional (plan 9.6)");
    p(
        ui,
        "Physics › Thermal neutrinos (off by default; on in the Red giants preset; CLI --neutrinos) removes the energy carried off by neutrinos made in the plasma itself, dL/dm = ε_nuc + ε_grav − ε_ν. ε_ν is the sum of four processes from the fits of Itoh et al. (1996): pair annihilation e⁺e⁻ → νν̄, photoneutrinos γe → eνν̄, plasmon decay and bremsstrahlung on nuclei (weakly degenerate gas and liquid-metal fits, blended between 0.05 and 0.3 of the Fermi temperature). Recombination neutrinos are left out. The coefficients follow F. X. Timmes' implementation of the paper as distributed in MESA, against which the code is tested process by process. The rates are zero below 10⁷ K and switched on smoothly up to 10^7.5 K; the photo fit's coefficient sets, which do not join at 10⁸ and 10⁹ K, are blended over ±0.05 dex.",
    );
    p(
        ui,
        "On the main sequence ε_ν is negligible (below 10⁻⁸ of ε_nuc at the solar centre). In the degenerate helium core of a red giant plasma neutrinos carry off 1–10 erg g⁻¹ s⁻¹: they cool the densest, central part, so the temperature maximum moves off-centre and helium ignites in a shell. The reaction neutrinos of the pp chain and CNO cycle are separate; they are removed in the Q values and not counted again. L_ν = ∫ε_ν dm enters the energy check of evolution runs, ε_ν is a profile column (eps_nu) and L_ν/L is plotted with the energy sources.",
    );

    sub(ui, "Nuclear energy generation [erg g⁻¹ s⁻¹]");
    p(
        ui,
        "The pp and CNO rates are built from the reaction rates of Solar Fusion III (Acharya et al. 2025). The rate of \
         each reaction is the thermal average of its cross section, written with the astrophysical factor S(E) and the \
         values S(0), S′(0), S″(0) recommended in their Table I (μ is the reduced mass, b sets the Coulomb barrier):",
    );
    math(ui, "nuc_sigmav", "thermal reaction rate");
    p(
        ui,
        "S(0) in MeV b: p + p 4.09 × 10⁻²⁵, ³He + ³He 5.21, ³He + ⁴He 5.61 × 10⁻⁴, p + ¹⁴N 1.68 × 10⁻³ (for the last \
         only S(0) is recommended). The integrals are computed once, tabulated against temperature and interpolated \
         smoothly. Compared with the formulas of Kippenhahn & Weigert (1990) used before, the p + p rate is 5–7% higher \
         and the p + ¹⁴N rate about half.",
    );
    math(ui, "nuc_t6", "");
    math(ui, "nuc_pp", "pp chain");
    p(
        ui,
        "ε_pp,I counts the pp I chain only: two p + p reactions per helium nucleus, 26.20 MeV deposited. Once helium is \
         abundant, ³He also burns with ⁴He (the pp II chain), which makes more helium per p + p reaction; ψ accounts for \
         it (pp III is neglected):",
    );
    math(ui, "nuc_branch", "pp II branching");
    p(
        ui,
        "• φ (1 to 2) is the number of helium nuclei made per pp I chain, F_II the share made through pp II, which \
         deposits 2.1% less energy per helium nucleus.\n\
         • α uses the same Solar Fusion III rates, with the screening factors.\n\
         • ψ is near 1 on the ZAMS and grows as helium builds up: φ = 1.02 at the ZAMS Sun's centre, 1.10 at 4.57 Gyr, where 17% of the helium is made through pp II.\n\
         • The hydrogen consumed per unit energy changes with it; see \"Evolution in time\".",
    );
    math(ui, "nuc_cno", "CNO cycle: the slowest step, p + ¹⁴N, sets the rate");
    math(ui, "nuc_c", "");
    math(ui, "nuc_3a", "triple-α (Kippenhahn & Weigert 1990)");
    math(ui, "nuc_ca", "¹²C(α,γ)¹⁶O on the carbon made by helium burning (Caughlan & Fowler 1988)");
    p(
        ui,
        "The rate multiplier f_Cα is 1 (CF88); MESA uses 1.7 with the same fit, which shows the present uncertainty. \
         Carbon and oxygen made by helium burning are tracked separately from the initial metals Z; carbon mixed into \
         hydrogen joins the CNO catalysts.",
    );
    p(
        ui,
        "Electron screening for all regimes (Chugunov & DeWitt 2009, with the electron factor of Potekhin & Chabrier \
         2012; triple-α in two static stages):",
    );
    math(ui, "nuc_screen_cd", "");
    p(
        ui,
        "f₀ is the free energy of a one-component plasma, t_ij a quantum correction, and the square root the \
         screening by electrons, whose degeneracy comes from the EOS (classical with the ideal EOS). In the weak limit \
         this is the Salpeter formula:",
    );
    math(ui, "nuc_screen", "weak limit");
    p(
        ui,
        "The charge products are Z₁Z₂ = 1 (p + p), 7 (p + ¹⁴N, the slowest CNO step), 4 and 8 (α + α, α + ⁸Be) and \
         12 (¹²C + α). The exponent is not capped. At weak coupling the Debye–Hückel exponent with electrons \
         (the weak limit above) is used: below Γ_ij = 0.3, with Γ_ij = 2Z_iZ_j e²/[(Z_i^⅓ + Z_j^⅓) a_e kT], the \
         weak exponent; above 0.8 the all-regime formula; a smooth (C¹) blend between, with the limits of the \
         weak-to-strong switch of Timmes' screen5 (MESA). At intermediate coupling the free-energy fit of a trace \
         nucleus such as ¹⁴N is well below its Debye–Hückel form, and applied there it put the solar CNO rate 12% \
         below Salpeter's, which is accurate to about 1% in the Sun (Gruzinov & Bahcall 1998). At the centre of the \
         Sun the rates are now within 0.2% of the weak formula. Every model reports its largest exponent, with a \
         warning above 0.3 (see \"Results\").",
    );
    muted(
        ui,
        dark,
        "EOS, opacity and nuclear rates sit behind interfaces (Eos, Opacity, Nuclear), so tabulated physics can replace them without touching the solver.",
    );
}

fn transport(ui: &mut Ui, dark: bool) {
    sub(ui, "Radiative transport");
    p(ui, "If all the energy is carried by photon diffusion, the temperature gradient must be");
    math(ui, "tr_nabla_rad", "radiative gradient");
    sub(ui, "Convective instability: Schwarzschild criterion");
    math(ui, "tr_schwarzschild", "");
    p(
        ui,
        "In a convective layer a rising blob that expands adiabatically stays hotter, and so lighter, than its surroundings, \
         and keeps rising. The Schwarzschild criterion is used throughout, also in evolved models that have composition \
         gradients: their stabilising effect (Ledoux criterion, semiconvection) is neglected.",
    );
    sub(ui, "Convective transport: mixing-length theory (MLT)");
    p(ui, "Following Böhm-Vitense (1958) in the formulation of Kippenhahn, Weigert & Weiss (2012, §7):");
    math(ui, "mlt_defs", "gravity, pressure scale height, mixing length");
    p(
        ui,
        "H_P grows without bound towards the centre, where g → 0. The mixing length therefore uses the smaller of H_P \
         and √(P/Gρ²), which stays finite (Paxton et al. 2011). This changes only the convective velocity near the \
         centre; the gradient there is adiabatic either way, and no global result moves.",
    );
    math(ui, "mlt_u", "");
    math(ui, "mlt_cubic", "the MLT cubic");
    p(
        ui,
        "The cubic has exactly one root with ξ ≥ U. It is solved for η = ξ − U by Newton's method from the upper bound \
         √(U² + W) − U, which converges monotonically to machine precision. Then:",
    );
    math(ui, "mlt_nabla", "actual gradient");
    math(ui, "mlt_v", "convective velocity");
    math(ui, "mlt_fconv", "convective flux fraction");
    bullet(ui, "Deep interior: convection is efficient (U ≪ 1) and ∇ ≈ ∇_ad. The layer is almost exactly adiabatic.");
    bullet(
        ui,
        "Just below the photosphere: convection is inefficient (U ≫ 1) and ∇ rises towards ∇_rad. This superadiabatic layer \
         is the only place where α_MLT matters.",
    );
    p(
        ui,
        "Overshoot: with α_ov > 0 a convective core is extended for the composition mixing only (see \"Evolution in \
         time\"); the temperature gradient in the extension stays radiative, so the structure equations are unchanged.",
    );
    muted(ui, dark, "Not included: overshoot of envelopes, semiconvection, turbulent pressure.");
}

fn boundaries(ui: &mut Ui, dark: bool) {
    sub(ui, "Centre");
    p(
        ui,
        "The equations are singular at m = 0, so the first mesh point sits at m₀ = 10⁻⁶ M and uses the leading terms of \
         the series expansion about the centre:",
    );
    math(ui, "bc_centre", "");
    sub(ui, "Surface: grey Eddington atmosphere");
    math(ui, "bc_eddington", "");
    p(
        ui,
        "The outermost mesh point is the photosphere, at optical depth τ = ⅔, where T = T_eff. Two conditions hold there:",
    );
    math(ui, "bc_lum", "");
    math(ui, "bc_pressure", "");
    p(
        ui,
        "The pressure condition comes from integrating hydrostatic equilibrium in optical depth, dP/dτ = g/κ, from τ = 0, \
         where only the radiation pressure a T_eff⁴ / 6 remains. Here κ is evaluated self-consistently at the photospheric \
         (P, T).",
    );
    sub(ui, "Surface, optional: integrated atmosphere");
    p(
        ui,
        "Physics › Atmosphere offers an integrated atmosphere instead (plans 3.1–3.3). Hydrostatic equilibrium \
         dP/dτ = g/κ is integrated with the local opacity κ(ρ(P, T), T) from τ₀ = 10⁻⁶ to a fitting point τ_fit by \
         100 fixed RK4 steps in ln τ, with T⁴ = ¾ T_eff⁴ [τ + q(τ)]. The start is P(τ₀) = a T⁴(0)/3 + g τ₀/κ₀ (grey, \
         LTE radiation pressure: adequate for cool stars). With convection, P and T are integrated together and \
         ∇ comes from the mixing-length cubic with the Hopf factor A = 1 + q′(τ) and radiative losses of optically \
         thin elements (Henyey, Vardya & Bodenheimer 1965).",
    );
    bullet(ui, "grey: q = 2/3, fit at τ = 2/3 (the photosphere).");
    bullet(
        ui,
        "Krishna Swamy (1966): q = 1.39 − 0.815 e^(−2.54τ) − 0.025 e^(−30τ) on the Rosseland depth, a fit to the observed \
         Sun; fit at τ = 3.1 where |q′| < 10⁻³ (the interior keeps the uncorrected gradient: approximate). Above \
         T_eff ≈ 8000 K it blends into the grey relation.",
    );
    p(
        ui,
        "The last mesh point is then the fitting point, a height Δr = ∫ dτ/(κρ) below the photosphere; the model radius \
         is R = r_N + Δr and T_eff follows from L = 4πR²σT_eff⁴. The atmosphere is plane parallel (g = GM/R²; its mass \
         is neglected).",
    );
    muted(
        ui,
        dark,
        "2 central + 2 surface conditions + 4(N − 1) difference equations = 4N equations for the 4N unknowns.",
    );
}

fn numerics(ui: &mut Ui, dark: bool) {
    sub(ui, "Mesh");
    p(
        ui,
        "N points in q = m/M, from 10⁻⁶ to 1, uniformly spaced in the stretched coordinate below. Its three terms place \
         about 15% / 45% / 40% of the points in the centre / interior / envelope:",
    );
    math(ui, "num_mesh", "");
    p(
        ui,
        "This gives logarithmic spacing in q near the centre, uniform spacing through the interior, and logarithmic \
         spacing in 1 − q towards the surface, down to about 10⁻¹³. The outer layers contain very little mass, but the \
         pressure there falls by many orders of magnitude, so they need many points.",
    );
    sub(ui, "Unknowns and discretisation");
    p(
        ui,
        "Each mesh point carries four unknowns. L_scale is the expected luminosity, which keeps all unknowns of order 1:",
    );
    math(ui, "num_unknowns", "");
    p(
        ui,
        "Between neighbouring points, the change of each unknown equals Δm times its derivative f (the right-hand sides of \
         the structure equations) at the midpoint state. This scheme is second-order accurate:",
    );
    math(ui, "num_difference", "");
    sub(ui, "Henyey relaxation (Newton–Raphson on the whole star)");
    p(
        ui,
        "All 4N residuals F(y) (difference equations plus boundary conditions) are driven to zero together by Newton's \
         method (Henyey, Forbes & Gould 1964). This is the standard method of stellar evolution codes, and it also allows \
         time evolution to be added later. Each iteration solves a linear system and applies a damped correction:",
    );
    math(ui, "num_newton", "");
    bullet(
        ui,
        "The damping limits in λ (one per unknown) are 0.2 for ln r, 0.5 for ln P, 0.2 for ln T and 0.5 for L/L_scale.",
    );
    bullet(
        ui,
        "Jacobian: built by central finite differences, one mesh point at a time. Each equation involves only \
         neighbouring points, so no analytic derivatives of the physics are needed:",
    );
    math(ui, "num_jacobian", "for ln r, ln P, ln T; relative step for L");
    bullet(
        ui,
        "Linear solve: J is banded (5 sub- and 5 super-diagonals). It is solved by Gaussian elimination with partial \
         pivoting in banded storage, so the cost grows linearly with N.",
    );
    bullet(
        ui,
        "Convergence: the largest correction is below 10⁻⁸ with an undamped step (λ = 1). This typically takes 10–30 \
         iterations, with quadratic convergence at the end. The limit is 250 iterations from a cold start, 60 from a \
         warm start and 40 for each evolution step. A small correction alone does not prove the equations are satisfied, so the residuals of the \
         converged solution are also evaluated; converged models reach about 10⁻¹⁴.",
    );
    bullet(
        ui,
        "Every converged model is checked: all values finite, r increasing outward, P decreasing outward, L > 0, and β \
         above the floor, and every residual below 10⁻⁶. A model failing any check is rejected.",
    );
    sub(ui, "Post-processing");
    bullet(ui, "Profiles: the full local physics (EOS, κ, ε, MLT) is evaluated at every mesh point.");
    bullet(
        ui,
        "Zone boundaries: located where ∇_rad − ∇_ad changes sign, by linear interpolation between mesh points.",
    );
    bullet(ui, "Integrals (energy split, virial and energy checks) use the trapezoidal rule in m.");
    sub(ui, "Validation");
    p(
        ui,
        "The same generic solver reproduces the Lane–Emden polytrope zeros ξ₁ = π (n = 1) and 6.89685 (n = 3). \
         Automated tests also cover:\n\
         • EOS limits, MLT limits, and positivity of opacity and rates;\n\
         • the banded solver against a dense solver;\n\
         • mesh refinement, and warm start against cold start;\n\
         • qualitative trends along the ZAMS (convective cores, CNO dominance, monotonic L(M)).",
    );
    muted(
        ui,
        dark,
        "A solar model takes about 13 iterations and 40–60 ms from a cold start; after a slider change the warm start typically takes 20–100 ms.",
    );
}

fn initial(ui: &mut Ui, dark: bool) {
    sub(ui, "Cold start: an n = 3 polytrope");
    p(
        ui,
        "The Lane–Emden equation for n = 3 (the Eddington standard model) is integrated with 4th-order Runge–Kutta, step 10⁻³:",
    );
    math(ui, "init_lane_emden", "");
    p(ui, "It is scaled to homology estimates of the ZAMS radius and luminosity (M in solar masses):");
    math(ui, "init_homology", "");
    p(ui, "Central values and the polytropic structure; T comes from inverting the EOS at each point:");
    math(ui, "init_central", "");
    p(
        ui,
        "The outer layers are patched with a plane-parallel hydrostatic envelope (the larger of the two pressures is used):",
    );
    math(ui, "init_envelope", "");
    bullet(ui, "L(m): ε is integrated over the guessed structure and rescaled to the estimated luminosity.");
    sub(ui, "Warm start and continuation");
    p(
        ui,
        "When parameters change, the solver starts from the model already on screen, scaled by homology. It is \
         interpolated onto the new mesh if N changed:",
    );
    math(ui, "init_scaling", "");
    bullet(
        ui,
        "It first tries to reach the new parameters in a single step. If Newton fails, it halves the step along the path \
         (geometric in M, linear in X, Z, α_MLT, f_CNO), down to 1/1024 of the path. It doubles the step again after each success.",
    );
    bullet(
        ui,
        "Fallbacks: a cold start from the polytrope; then a 1 M☉ reference model (same composition, then the solar \
         composition), followed by continuation to the target.",
    );
    sub(ui, "Background solving");
    p(
        ui,
        "Solves run in a background thread, so the interface stays responsive. A new request cancels the one in progress, \
         and the results of superseded requests are discarded. Edits are debounced by 0.15 s. The HR-diagram ZAMS line is \
         computed in its own thread.",
    );
    muted(
        ui,
        dark,
        "The solver exposes single Newton steps (HenyeyNewton::step), so a future web build can iterate a few steps per frame.",
    );
}

fn evolution(ui: &mut Ui, dark: bool) {
    p(
        ui,
        "Starting from the ZAMS model, Evolve follows the star in time on the same mass mesh (the total mass is \
         constant unless the wind is switched on; see \"Mass loss\" below). Each time step has two parts. First the composition changes by nuclear burning \
         and convective mixing. Then the structure is solved again, including the energy released or absorbed as \
         layers contract or expand.",
    );
    sub(ui, "Composition");
    math(ui, "evo_burn_h", "hydrogen burning (pp chain and CNO cycle)");
    p(
        ui,
        "Each channel uses its own energy per gram of hydrogen burnt: 26.20 MeV per helium nucleus for the pp I chain \
         and 25.03 MeV for the CNO cycle, after neutrino losses. The pp II branch deposits 2.1% less than pp I, so \
         Q_pp^eff falls with the pp II share F_II (see \"Microphysics\").",
    );
    math(
        ui,
        "evo_burn_he",
        "helium burning: triple-α makes carbon, ¹²C(α,γ) turns it into oxygen; both are tracked apart from the \
         initial metals Z",
    );
    math(ui, "evo_mix", "instant mixing");
    p(
        ui,
        "Step overshoot (input α_ov, default 0 = off): before mixing, a convective core that starts at the centre is \
         extended from its Schwarzschild boundary r_cc to",
    );
    math(ui, "evo_overshoot", "every mesh point with r ≤ r_ov is mixed with the core");
    p(
        ui,
        "H_P(r_cc) is interpolated between the mesh points around the boundary; min(H_P, r_cc) keeps the extension finite \
         for small cores. The overshoot is applied to the mixing only: the temperature gradient in the extension stays \
         radiative. The mixed core feeds more hydrogen into the burning region. With α_ov = 0.2 the main sequence of \
         3 M☉ lasts 338 Myr instead of 269 Myr (+26%), and of 5 M☉ 88.6 Myr instead of 72.0 Myr (+23%). A 1.1 M☉ star, \
         which has no convective core, is unaffected. α_ov ≈ 0.2 is a typical calibration for intermediate-mass stars; \
         it depends on mass and is not universal.",
    );
    p(ui, "After mixing, every mixed zone burns as one unit, at its mass-averaged rate:");
    math(ui, "evo_zone_burn", "the same for helium");
    p(
        ui,
        "Burning uses the energy-generation rates of the previous model (an explicit step, kept small by the time-step \
         limits below), and no zone burns more than it contains. The CNO catalyst abundance X_CNO = f_CNO · Z keeps its \
         initial value. Mixing uses the Schwarzschild convective zones of the previous model, so a convective core \
         that shrinks during the main sequence leaves a hydrogen gradient behind.",
    );
    sub(ui, "Mixing by diffusion (options)");
    p(
        ui,
        "Instant mixing is the default. Any of the options in Mixing (evolution) (CLI --diffusion, --f-ov, --ledoux, \
         --rotational-mixing, --settling) replaces it by an implicit diffusion step for every species, with zero flux \
         at the centre and the surface:",
    );
    math(ui, "evo_diffusion", "");
    p(
        ui,
        "The step conserves the mass of every species to rounding. A convective zone still burns as one unit after the \
         step. The coefficients come from the previous model. Convection and exponential overshoot (Langer et al. \
         1985; Herwig 2000, with the reference point of MESA):",
    );
    math(ui, "evo_dconv", "");
    p(
        ui,
        "D_conv ~ 10¹⁴ cm² s⁻¹ mixes a convective core in days, so the plain diffusion step gives the same main sequence \
         as instant mixing (3 M☉: 268.8 Myr both). The exponential overshoot acts at every convective boundary; \
         f = 0.01, 0.02 lengthens the 3 M☉ main sequence to 308 and 349 Myr (+15%, +30%), with a smooth edge of the \
         mixed region instead of the step's sharp one. f₀ (default 0.005) has no sourced value; keep it small \
         compared with f.",
    );
    p(ui, "Ledoux criterion and semiconvection (Langer et al. 1983):");
    math(ui, "evo_dsc", "");
    p(
        ui,
        "With the Ledoux option only layers with ∇_rad > ∇_L are mixed as convective; layers that are unstable by \
         Schwarzschild but stabilised by the composition gradient are semiconvective and mixed slowly. Mixing only: \
         the temperature gradient of the structure is unchanged.",
    );
    p(
        ui,
        "Rotational mixing (Heger, Langer & Woosley 2000; needs Rotation Ω/Ω_crit > 0): Eddington–Sweet circulation, \
         secular and dynamical shear as diffusion. The composition gets the fraction f_c (default 0.01) of their \
         coefficients, the angular momentum all of it; composition gradients count with the weight f_μ (default 0):",
    );
    math(ui, "evo_drot", "");
    math(ui, "evo_ves", "Eddington–Sweet circulation velocity, reduced by the μ-current v_μ");
    p(
        ui,
        "Main-sequence lifetime of 5 M☉ at ω = 0.5 (72.0 Myr without rotation): 72.9 Myr (+1.3%) with f_c = 1/30, f_μ = 0.05, which shuts the mixing off at the composition gradient left above the core, and 91.2 Myr (+27%) with the default f_c = 0.01, f_μ = 0 (the published range for fast rotators is 20–30%). Both sets are calibrations of Heger et al. (2000), not predictions.",
    );
    p(
        ui,
        "Angular momentum: radiative shells keep their j; with instant mixing every mixed zone is made to rotate as a \
         solid body, with the diffusion step Ω diffuses with the viscosity ν (which makes convective zones solid); a \
         wind carries off the j of the removed layers; no magnetic braking. The total angular momentum is conserved \
         to 10⁻¹⁴ without a wind.",
    );
    math(ui, "evo_rot_j", "");
    p(
        ui,
        "Gravitational settling (Thoul, Bahcall & Loeb 1994): the velocities w_i of helium and the metals relative to \
         hydrogen come from Burgers' equations for electrons, H, He and O, solved at every mesh face (they reproduce \
         the published solar fits to 1–6%). Helium and metals sink; hydrogen rises. The option is meant for stars \
         with convective envelopes: without radiative levitation it empties the surface of a radiative envelope. \
         With the full stage-4 physics the Sun's surface helium falls by 0.032 and its surface metals \
         by 10% in 4.57 Gyr, as in standard solar models (about 0.03 and 10%).",
    );
    sub(ui, "Structure with gravitational energy");
    p(ui, "The energy equation gains the gravitational term:");
    math(ui, "evo_dl", "");
    math(ui, "evo_egrav", "");
    p(
        ui,
        "ε_grav is evaluated implicitly, against the previous model at the same mass. The Henyey solver therefore \
         handles contraction (ε_grav > 0: the layer heats up and releases gravitational energy) and expansion \
         (ε_grav < 0), which happen on the thermal timescale after the main sequence. The previous model is the \
         starting guess for Newton, and the luminosity unknown is re-scaled to the current luminosity every step.",
    );
    sub(ui, "Time steps");
    math(ui, "evo_dt", "");
    bullet(
        ui,
        "Burning limit: no shell may lose more than 0.01 of X, or more than 30% of its hydrogen, in one step; the \
         same holds for helium wherever triple-α burns. A mixed zone counts as a single shell. The 30% rule has a \
         floor of 10⁻⁵, and shells with X (or Y) ≤ 10⁻⁸ are skipped, so the step does not shrink without bound as \
         the fuel runs out.",
    );
    bullet(
        ui,
        "Structural limit: the step grows or shrinks so that ln r, ln P, ln T and ln L change by about 0.02 per step. \
         A step that changes them by more than 0.08 is rejected and repeated with half the time step.",
    );
    bullet(
        ui,
        "If Newton does not converge within 40 iterations, the step is divided by 3 and retried, up to 12 times; the \
         smallest step is 1 year.",
    );
    bullet(ui, "First step: 10% of the burning limit, at most 10⁶ years.");
    bullet(ui, "Wind limit (with mass loss): |ΔM|/M ≤ 10⁻³ per step.");
    sub(ui, "Mass loss");
    p(
        ui,
        "Off by default (mass loss (wind) in the Evolution section, --wind in the CLI). When on, the star loses mass \
         at the rate",
    );
    math(ui, "evo_wind_hot", "");
    math(ui, "evo_wind_cool", "");
    bullet(
        ui,
        "Hot stars: the linear form of the de Jager, Nieuwenhuijzen & van der Hucht (1988) fit (§4, remark 3), times \
         the metallicity factor of Vink, de Koter & Lamers (2001, eqs. 21–22). Multiplying the two is a choice made \
         here, not a prescription of either paper. Z is the surface value.",
    );
    bullet(
        ui,
        "Cool stars: Reimers (1975), with η = 0.477 by default (McDonald & Zijlstra 2015, calibrated on low-mass red \
         giants in globular clusters; for other stars an extrapolation).",
    );
    bullet(ui, "The two meet as a step at 8000 K. efficiency (default 1) multiplies both rates.");
    p(
        ui,
        "Each step the mass changes explicitly, with the rate of the previous model. The mesh stays fixed in q = m/M, \
         so a mesh point no longer follows the same gas: before the structure is solved, the composition and the \
         previous model's ln P, ln T are interpolated to the new mesh at fixed mass m. ε_grav then compares the same \
         gas. (Comparing at fixed q would miss a term proportional to Ṁ that does not shrink with the time step.)",
    );
    math(ui, "evo_wind_mesh", "");
    p(
        ui,
        "Measured with the default composition (Z = 0.02) and 800 points, to the end of the main sequence: 5 M☉ loses 0.10% (Ṁ = 3.9 × 10⁻¹¹ \
         M☉/yr on the ZAMS), 20 M☉ 2.4% (2.8 × 10⁻⁸ M☉/yr) and 60 M☉ 14.3% (1.3 × 10⁻⁶ M☉/yr; it ends at 51.39 M☉). \
         The 60 M☉ main sequence ends at almost the same age (3.54 against 3.52 Myr) but at 16% lower luminosity. \
         Below about 15 M☉ the wind is negligible on the main sequence. The gas uncovered by the wind decompresses; in \
         the 60 M☉ run this absorbs about 10⁻⁴ of the luminosity in the outer 1% of the mass. Halving every step limit \
         changes the final 60 M☉ mass by 5 × 10⁻⁵ of itself.",
    );
    sub(ui, "Pre-main-sequence contraction");
    p(
        ui,
        "Optional (CLI --pre-ms, checkbox \"start on the pre-main sequence\"). The run starts from a large, fully \
         convective star instead of the ZAMS: an n = 1.5 polytrope (ρ_c = 5.991 ρ̄, P_c = 0.770 GM²/R⁴) with the radius \
         at which its central temperature is 10⁶ K, solved as a converged structure model whose only energy source is \
         homologous contraction at a rate 1/τ, ε_grav = c_P T (4∇_ad − 1)/τ (τ is adjusted until the radius is right). \
         From there the run is an ordinary run with ε_grav against the previous model; the first time step is 10⁻³ of \
         the Kelvin–Helmholtz time t_KH = GM²/(RL). Nuclear burning is computed all along and takes over as T_c rises; \
         the model where it first supplies 99% of the luminosity is labelled ZAMS, and the age counts from the start \
         of the contraction. Deuterium burning and the approach of ³He and ¹²C to equilibrium are not modelled. With \
         the analytic opacity the Hayashi track is far too cool; the track is qualitative.",
    );
    p(
        ui,
        "Measured for 1 M☉ (default composition, analytic physics, 800 points): the starting model has R = 7.5 R☉ \
         and L = 0.56 L☉; the star descends the Hayashi line at about 1850 K (far too cool: the analytic opacity) and \
         reaches the ZAMS after 569 steps at 86 Myr, with L 1.0%, R 0.09% and T_eff 0.2% above the static ZAMS model of \
         the same mass. While contraction is the only source the total-energy residual is 2.3 × 10⁻³ and halves with the \
         time step; the virial ratio stays within 10⁻⁵ of 1.",
    );
    sub(ui, "After the main sequence");
    p(
        ui,
        "Two switches prepare a run for the later phases: Physics › Post-main sequence (Fermi–Dirac equation of state \
         with ionisation and Coulomb corrections, opacity tables with conduction, Krishna Swamy atmosphere, thermal \
         neutrinos; CLI --post-ms-physics) and Evolution › Post-main-sequence options (CLI --post-ms), which the \
         physics preset also switches on. The options change how a run is computed:",
    );
    bullet(
        ui,
        "Reaction network: ³He, ¹²C, ¹⁴N, ¹⁶O, ²⁰Ne and ²²Ne are followed one by one, with the pp chain and the CNO cycle \
         out of equilibrium, ¹⁴N → ²²Ne and ¹⁶O(α,γ)²⁰Ne. The surface C/N ratio then falls at the first dredge-up. \
         Without the network all C, N and O count as ¹⁴N.",
    );
    bullet(
        ui,
        "Moving shell: the burning of the hydrogen shell is computed in the frame of the shell, which moves outward \
         through the mass of the star, so that a step can be longer than the time it needs to cross its own thickness.",
    );
    bullet(
        ui,
        "Growing cores: a helium-burning core takes in the layer above it if that layer would be convective once mixed \
         (predictive mixing, Paxton et al. 2018), but never more helium than it burns. This choice excludes core \
         breathing pulses.",
    );
    bullet(
        ui,
        "Energy: ε_grav = −du/dt − P d(1/ρ)/dt, which includes the change of composition, and luminosities defined at \
         the faces of the mass cells, which short steps need.",
    );
    bullet(
        ui,
        "Mesh and steps: up to 3000 points, with both burning shells resolved separately; steps limited by the change \
         of L_He, of the core mass and of the central degeneracy, down to 10⁻⁶ yr.",
    );
    bullet(
        ui,
        "Helium flash: followed through its peak (L_He of 2–3 × 10⁹ L☉ for 1–2 M☉) and the sub-flashes. The star stays \
         in hydrostatic equilibrium: the neglected acceleration is below 10⁻⁶ of gravity.",
    );
    p(ui, "How well the results agree with published tracks is listed in \"Accuracy & limitations\".");
    sub(ui, "Evolutionary phases");
    term(ui, "Pre-main sequence:", "a run started on the pre-main sequence, until (L_nuc − L_ν)/L first reaches 0.99.");
    term(
        ui,
        "Zero-age main sequence:",
        "age 0, homogeneous composition; or the first model with (L_nuc − L_ν)/L ≥ 0.99 of a pre-main-sequence run.",
    );
    term(ui, "Main sequence:", "core hydrogen burning, central X ≥ 10⁻³.");
    term(
        ui,
        "H-shell burning (subgiant / Hertzsprung gap):",
        "central hydrogen exhausted (X_c < 10⁻³); hydrogen burns in a shell around the helium core.",
    );
    term(ui, "Red giant:", "shell burning, radius above 5 × the ZAMS radius and T_eff below 5000 K.");
    term(ui, "Core helium burning:", "helium burning supplies more than 10% of the nuclear energy.");
    term(
        ui,
        "Helium flash:",
        "helium ignited in a degenerate core, η_c > 3 and L_He ≥ 10 L☉ (followed only with the post-main-sequence \
         options).",
    );
    term(
        ui,
        "Early AGB:",
        "central hydrogen and helium exhausted (X_c, Y_c < 10⁻³), a carbon–oxygen core, helium burning in a shell.",
    );
    term(
        ui,
        "Thermally pulsing AGB:",
        "from the first helium-shell flash on the early AGB, once less than 10% of the helium core lies between the two \
         shells (L_He above 10× its minimum since then and above the hydrogen-burning luminosity).",
    );
    sub(ui, "Stop conditions");
    term(ui, "ZAMS:", "(pre-main-sequence runs) the model is labelled zero-age main sequence.");
    term(ui, "End of main sequence:", "central hydrogen below 10⁻³.");
    term(ui, "Age:", "the chosen age; the last step is shortened to land on it.");
    term(
        ui,
        "As far as possible:",
        "until the solver cannot continue even with tiny steps; with the analytic physics also when T_eff drops below \
         2600 K (outside the range of the analytic opacities) or T_c exceeds 3 × 10⁸ K; with the red-giant physics at \
         helium ignition in a degenerate core (unless the post-main-sequence options follow the flash) or at carbon \
         ignition (T_c ≥ 6 × 10⁸ K). Results after the main sequence are qualitative with the analytic physics (see \
         \"Accuracy & limitations\").",
    );
    term(ui, "End of core helium burning:", "central helium below 10⁻³ with a carbon–oxygen core.");
    term(
        ui,
        "First thermal pulse, Carbon ignition:",
        "(with the post-main-sequence options) the first helium-shell flash on the AGB; T_c ≥ 6 × 10⁸ K.",
    );
    term(ui, "Safety limits (always):", "3000 steps (20000 with the post-main-sequence options) and an age of 30 Gyr.");
    sub(ui, "Checks");
    p(
        ui,
        "Total-energy check. Over a run, the energy radiated must equal the nuclear energy released minus the change of \
         the star's thermal and gravitational energy (u is the thermal energy per gram; rest mass and nuclear binding \
         energy enter only through ε_nuc):",
    );
    math(ui, "evo_energy", "");
    p(
        ui,
        "The residual has two parts, reported separately. The ε_grav of the solver leaves out the heat from the change of \
         composition at fixed P and T; the run adds that term up (the change of the enthalpy u + P/ρ), and it does not \
         shrink with the time step. The rest is numerical and shrinks with the time step. For the Sun evolved to \
         4.57 Gyr the residual is −4.5 × 10⁻⁴, of which −4.45 × 10⁻⁴ is the composition term and −9 × 10⁻⁷ numerical \
         (halved by halving the time steps); for 5 M☉ to the end of the main sequence −1.09 × 10⁻³ and 2 × 10⁻⁶. \
         Automated tests require below 1% and check both parts on halving the steps.",
    );
    p(
        ui,
        "With a wind, the gas removed carries off its thermal and gravitational energy, E_wind (negative: the star \
         loses bound gas). It is reported as a third part:",
    );
    math(ui, "evo_energy_wind", "");
    p(
        ui,
        "For 60 M☉ to the end of the main sequence E_wind / ∫L dt = −5.0 × 10⁻⁴, and the residual is −3.16 × 10⁻³, \
         nearly all of it the composition term, as without a wind (−3.24 × 10⁻³); the numerical part is −2.3 × 10⁻⁵.",
    );
    p(
        ui,
        "Fuel accounting. The hydrogen burnt, each step with the effective energy per gram of the model it burnt in, \
         against the energy radiated:",
    );
    math(ui, "evo_budget", "");
    p(
        ui,
        "With a wind, the hydrogen carried off, X_s |ΔM| with the surface value X_s, is not counted as burnt \
         (60 M☉ with a wind: 1.0012; 1.0003 without):",
    );
    math(ui, "evo_budget_wind", "");
    p(
        ui,
        "It is close to 1 only on the main sequence, where hydrogen burning supplies nearly all the luminosity. For the \
         Sun evolved to 4.57 Gyr it is 0.990 (0.995 with halved time steps: the difference is the first-order error of \
         the explicit burning step); for 3 M☉ to the end of the main sequence 0.996. Along every run the virial check \
         stays at 1 to about 10⁻⁴, and the energy check, which includes ε_grav, at 1. The app shows the total-energy \
         residual and the fuel accounting under the checks of an evolved model; the CLI prints them.",
    );
    sub(ui, "Time-step convergence");
    p(
        ui,
        "The same tracks were run with the step targets halved repeatedly (structural change 2%, 1%, 0.5%, 0.25%, with \
         the hydrogen limit ΔX halved alongside). The results converge at first order, as expected from burning \
         explicitly with the previous model's rates: each halving roughly halves the difference. At the default \
         settings the errors are small compared with the physics uncertainties:\n\
         • 1 M☉ at 4.57 Gyr: L, R and T_c within about 0.1%.\n\
         • 3 M☉: main-sequence lifetime within about 0.6% (268.6 Myr against about 266.9 Myr extrapolated); \
         convective-core mass at X_c = 0.3 within 0.1%.\n\
         • Values exactly at the end of the main sequence scatter by up to about 1%, because the last step lands \
         anywhere below X_c = 10⁻³.\n\
         A step is rejected when it changes the structure by more than 4 × the target; in these runs the step-size \
         control keeps every step well below that, so a stricter rejection threshold (1.5 ×) changes nothing. \
         Run the study with: cargo run --release -p stellar-core --example timestep_study",
    );
    sub(ui, "In the app");
    bullet(
        ui,
        "Evolution section (left panel): choose the stop condition and press Evolve; tick mass loss (wind) for a run \
         with a wind, with its efficiency and Reimers η. Stop interrupts a run; Continue \
         resumes it from its latest model, for example with a later stop condition. Reset to ZAMS discards the run. \
         Sun's age evolves to 4.57 Gyr.",
    );
    bullet(
        ui,
        "Timeline (above the views): drag to choose an age, step with < and >, Play through the run, or tick \"follow \
         latest\" to watch it as it is computed. Every tab shows the selected model.",
    );
    bullet(
        ui,
        "Every step is added to the HR track. Full models are kept for the timeline when T_eff changes by more than \
         0.006 dex, L or R by more than 0.015 dex, X_c by more than 0.02, or when the phase or pulsation state changes. \
         This keeps memory bounded on runs of thousands of steps.",
    );
    bullet(
        ui,
        "Pin current model pins the selected age. Track CSV exports the global properties of every timeline model; \
         the Time evolution tab exports every step (history CSV). Both have the current mass and Ṁ as columns \
         (M_msun, Mdot_msun_yr).",
    );
    bullet(
        ui,
        "Time evolution tab: twelve linked time-series panels covering the whole run (fourteen with a wind: mass and \
         mass-loss rate; the timeline then shows M and Ṁ). The x axis is age, or model number, \
         which spreads out the fast phases after the main sequence. Vertical lines mark phase changes, a vertical \
         marker shows the selected age, shaded intervals in the period panel mark the instability strip, and a click \
         on any panel selects that age. \"fit all on screen\" shrinks the panels to show all of them at once.",
    );
    bullet(ui, "Changing any input parameter discards the run, because the ZAMS star itself changes.");
    bullet(
        ui,
        "Scale: with \"fixed for run\" the y axes, the log P axis and the colour scales span every model computed in the \
         run (updated as models arrive). Fractions use 0–1. The energy-generation range starts 8 dex below each model's \
         peak, and the HR diagram shows the whole diagram. With \"adapt to model\" each view fits the model on screen, and \
         the HR diagram is zoomed on the track. Switching the mode resets any manual zoom.",
    );
    muted(
        ui,
        dark,
        "Typical runs: the Sun to 4.57 Gyr in 27 steps (0.3 s). A 5 M☉ star from the ZAMS across the Hertzsprung gap \
         to 2600 K takes about 1650 steps (15 s), computed in the background while the timeline fills.",
    );
}

fn pulsation(ui: &mut Ui, dark: bool) {
    sub(ui, "Radial pulsation modes");
    p(
        ui,
        "For every model (the ZAMS model and every model of an evolution run), the fundamental radial mode is computed \
         from the linear adiabatic wave equation (ξ: relative radial displacement, p: relative pressure perturbation):",
    );
    math(ui, "puls_lawe", "");
    math(ui, "puls_bc", "");
    math(ui, "puls_gamma1", "ideal gas + radiation");
    p(
        ui,
        "The dimensionless eigenvalue Ω² is an extra unknown of the boundary-value problem. It is solved with the same \
         Henyey method as the structure, with three unknowns per mesh point (ξ, p, Ω²). The fundamental mode is the \
         solution without nodes in ξ. During evolution the previous model's mode is the starting guess, which keeps \
         the solver on the fundamental branch. At the midpoints between mesh points r, P and ρ are geometric means, \
         as in the structure solver. The surface condition treats the photosphere as a perfect reflector. That holds \
         when the mode frequency is well below the acoustic cut-off of the atmosphere; the ratio is reported with \
         every mode, and a warning appears above 0.5:",
    );
    math(ui, "puls_cutoff", "");
    p(ui, "For the ZAMS Sun ω/ω_ac = 0.095. Period and pulsation constant:");
    math(ui, "puls_period", "");
    p(ui, "Validation: for a uniform-density sphere the solver reproduces the exact result");
    math(ui, "puls_homogeneous", "");
    p(ui, "and its overtones (Pekeris 1938), which the library computes with a given number of nodes:");
    math(ui, "puls_overtones", "");
    p(
        ui,
        "to 10⁻³ for k = 0–3. Polytropes of index 1.5 and 3 give fundamental Ω² = 2.706 and 9.254, in agreement \
         to 10⁻⁴ with an independent calculation (the same equation solved by shooting in Lane–Emden variables). \
         Doubling the mesh from 800 to 1600 points changes the solar period by 4 × 10⁻⁵. The ZAMS Sun's fundamental \
         radial mode comes out at 1.00 hours. This mode is not observed in the Sun; the standard solar model Model S \
         gives 64.6 minutes (258 μHz). The agreement is partly a coincidence, since the model Sun has R = 1.12 R☉.",
    );
    sub(ui, "Non-radial modes");
    p(
        ui,
        "The Oscillations tab computes the adiabatic modes of degree l = 0–3 of the shown model (plans 9.1, 9.2). \
         The equations are written in the dimensionless variables of Dziembowski (1971), set up from \
         Christensen-Dalsgaard (2014, eqs. 4.61–4.68):",
    );
    math(ui, "nr_vars", "");
    math(ui, "nr_coeffs", "");
    math(ui, "nr_equations", "");
    math(ui, "nr_bc", "l ≥ 1");
    p(
        ui,
        "The Cowling approximation (default, fast) drops Φ′ and keeps y₁, y₂; the full problem keeps all four. Radial \
         modes (l = 0) always use the full equations with the radial central condition (3ξ + δP/(Γ₁P) = 0, y₄ = 0) and \
         agree with the radial solver to 10⁻⁶. On the model mesh the solution is carried across each interval by the \
         matrix exponential of the mean coefficient matrix (second-order Magnus scheme):",
    );
    math(ui, "nr_magnus", "");
    p(
        ui,
        "Modes are found as the zeros of a matching determinant at r ≈ R/2 between the solutions regular at the centre \
         and at the surface. The starting vectors are continuous in ω and are only rescaled by positive factors, so the \
         determinant has no poles and every sign change is a mode. The frequency scan steps by a quarter of the local \
         asymptotic spacing (Δν for p modes, ΔΠ_l for g modes); roots are refined by Brent's method, and the \
         eigenfunction is the null vector of the banded system of the same difference equations (inverse iteration).",
    );
    math(ui, "nr_discriminant", "");
    p(
        ui,
        "Each mode is labelled by its radial order n = n_p − n_g from the zeros of ξ_r (Eckart–Scuflaire–Osaki): \
         p modes n > 0, the f mode n = 0, g modes n < 0; radial modes are numbered from 1. A jump in n between \
         neighbouring modes triggers a finer scan; orders still missing are listed in the tab. In the full problem the \
         scheme can mislabel low-order dipole modes.",
    );
    p(
        ui,
        "Checks: the n = 2 polytrope (Cowling, l = 2) reproduces Robe's (1968) frequencies g₆ … p₆ to 5 × 10⁻⁴; the \
         n = 3 polytrope (full) agrees with published values to 8 × 10⁻⁵. In the ZAMS Sun high-order p modes are spaced \
         by 1.5% less than the asymptotic Δν, and high-order dipole g modes by 4% less than ΔΠ₁, as expected at \
         order 15–25. The Cowling approximation is several percent off for low-order modes (14% in ω² for p₁ of the \
         n = 3 polytrope, l = 2) and approaches the full result slowly with order.",
    );
    sub(ui, "Rotational splitting");
    p(
        ui,
        "Rotation splits a mode into 2l + 1 components (m = −l … l, m > 0 prograde). To first order in Ω the Ledoux \
         constant C_nl, computed from the eigenfunctions, sets the splitting (plan 9.8). For a model with rotation in \
         the structure the kernel integral over Ω(r) is used; otherwise a solid rotation rate entered in the tab (the \
         display value Ω/Ω_crit) gives an illustrative splitting.",
    );
    math(ui, "nr_ledoux", "");
    math(ui, "nr_splitting", "");
    p(
        ui,
        "C_nl → 0 for high-order p modes and → 1/[l(l+1)] for high-order g modes (0.006 and 0.494 for l = 1 at order \
         24 and 20 in the ZAMS Sun). Second-order effects (centrifugal distortion) and the Coriolis coupling of \
         modes are not included.",
    );
    sub(ui, "Light curves and observations");
    p(
        ui,
        "The Light curve tab turns the radial modes of the shown model into a light curve, compares it with observed \
         photometry and finds the model of an evolution run or a grid that fits best (plans O.1–O.3, O.5). A radial \
         mode with surface displacement ξ_s = δR/R changes the surface temperature adiabatically and the luminosity \
         through L = 4πR²σT_eff⁴; with the surface condition δP/P = −(4 + Ω²)ξ_s:",
    );
    math(ui, "lc_surface", "");
    p(
        ui,
        "The fundamental, an overtone or the sum of two modes are shown over phase 0–2 of the first mode's period, as \
         the bolometric magnitude and the radial velocity (p is the projection factor, 1.36 by default, Nardetto et al. \
         2004). Linear theory fixes neither the amplitude a nor the zero phase φ₀: both are inputs, the amplitude as \
         the bolometric semi-amplitude in magnitudes. With an ideal-gas surface (∇_ad = 0.4) the star is brightest \
         when it is smallest.",
    );
    math(ui, "lc_curve", "");
    p(
        ui,
        "Observed photometry (time in HJD or BJD, magnitude or flux, optional error) is folded at the model period and \
         fitted by weighted linear least squares with a harmonic series; amplitudes and phases get errors from the \
         covariance matrix. The generalised Lomb–Scargle periodogram (Zechmeister & Kürster 2009) gives P_obs, refined \
         by minimising χ²(P) with σ_P from Δχ² = 1; the strongest period left after subtracting it is reported for \
         double-mode stars. Without an error column every error is set to the rms residual at P_obs.",
    );
    math(ui, "lc_fit", "");
    p(
        ui,
        "Along a track or across a grid, every model is scored by χ² of the data fitted at its period(s) (free mean, \
         amplitude and phase), plus optional constraints on T_eff, log L and log g. The observed signal can be the \
         fundamental, an overtone or both (double-mode); overtone periods are stored per model only when asked for \
         (Evolution › store overtone periods; CLI --overtones).",
    );
    math(ui, "lc_chi2", "");
    term(
        ui,
        "Limits:",
        "adiabatic, linear modes: a sinusoid per mode, and no phase lag between light and radius (the outer layers of \
         real pulsators are strongly non-adiabatic). A fit constrains mainly the period(s); T_eff, L or log g are \
         needed to pin the model. Bolometric magnitudes only (no bolometric corrections for bands yet). Excitation is \
         not predicted. χ² of a long time series changes on the scale P²/T_span in period, so the minimum along a \
         track is only as sharp as the spacing of its models (no interpolation).",
    );
    sub(ui, "What is calculated and what is not");
    term(
        ui,
        "Calculated:",
        "the fundamental adiabatic radial mode: period, Ω², Q and the mode shape ξ(r); in the Oscillations tab, the \
         adiabatic radial and non-radial modes (l ≤ 3) with their order, inertia, Ledoux constant and splitting; in \
         the Light curve tab, linear bolometric light and radial-velocity curves of the radial modes and fits to \
         observed photometry.",
    );
    term(
        ui,
        "Empirical inference:",
        "membership of the instability strip, from the model's position in the HR diagram.",
    );
    term(ui, "Scaling relations:", "ν_max and Δν, estimated from g, T_eff and the mean density.");
    term(
        ui,
        "Not modelled:",
        "driving and damping (growth rates), the excitation mechanism and amplitudes: which of the computed modes a \
         star shows is not predicted. Composition steps left by instant mixing trap g modes more strongly than a \
         smooth profile would, and high-order g modes need more mesh points in the core.",
    );
    sub(ui, "Which stars pulsate: the instability strip");
    p(
        ui,
        "Whether a mode is actually driven (by the κ mechanism in the He II ionisation zone) needs a non-adiabatic \
         analysis, which is not done here. Instead, an approximate classical instability strip in the HR diagram decides \
         it. These are linear fits to the observed strip, from δ Scuti stars (6300–8700 K at log L ≈ 0.5) to classical \
         Cepheids (about 5400–6800 K at log L ≈ 3.5):",
    );
    math(ui, "puls_strip", "");
    term(
        ui,
        "δ Scuti-type:",
        "inside the strip with log L < 1.7, on or near the main sequence (periods of about 0.02–0.3 d).",
    );
    term(
        ui,
        "Cepheid-type:",
        "inside the strip with log L ≥ 1.7, for example while a 4–10 M☉ star crosses the Hertzsprung gap (periods of days).",
    );
    p(
        ui,
        "Inside the strip the 3D model pulsates with the computed fundamental mode. Each layer is displaced by ξ(r), \
         largest at the surface and small in the core. One cycle is shown per 1.6 s, the amplitude is exaggerated (6% \
         of the radius), and the surface is brightest near maximum compression. The HR diagram shows the strip as a \
         shaded band, and the timeline names the pulsator type and period.",
    );
    sub(ui, "Solar-like oscillations");
    p(
        ui,
        "Stars with convective envelopes, like the Sun, oscillate in many p modes excited by turbulent convection. \
         Their frequency of maximum power and their large frequency separation follow the asteroseismic scaling \
         relations, shown in the results panel:",
    );
    math(ui, "seis_scaling", "");
    sub(ui, "Characteristic frequencies and asymptotic spacings");
    p(ui, "Every model also carries the sound speed, the Lamb frequency and the buoyancy (Brunt–Väisälä) frequency N:");
    math(ui, "seis_cs_lamb", "sound speed and Lamb frequency");
    math(ui, "seis_n2", "buoyancy frequency; φ = 1 for the ideal-gas EOS");
    p(
        ui,
        "∇_μ is taken from the profile by differences. N² < 0 marks Ledoux instability. In a homogeneous model it \
         coincides with the convective (Schwarzschild) flag; with a composition gradient a Schwarzschild-unstable layer \
         can have N² > 0. The definition N² = g(Γ₁⁻¹ d ln P/dr − d ln ρ/dr) agrees with this formula to a median of \
         2 × 10⁻⁵ in an evolved 3 M☉ model; it serves as a test only, because it differences nearly equal numbers. \
         p modes propagate where the frequency is above both N and S_l, g modes where it is below both (the propagation \
         diagram in More profiles).",
    );
    math(ui, "seis_asymptotic", "asymptotic large separation and dipole period spacing");
    p(
        ui,
        "Δν from the interior replaces the scaling relation by a value that depends on the structure; for the ZAMS Sun \
         the two agree to 1% (114.8 against 113.7 μHz). ΔΠ₁ is computed separately for every connected N² > 0 region \
         (a candidate g-mode cavity: a radiative core, the radiative zone between a convective core and envelope, a \
         radiative envelope); regions are never summed. The value over the whole region is the low-frequency limit. \
         Both are asymptotic estimates (high radial order), not computed spectra, and Δν carries the model's surface \
         errors.",
    );
    muted(
        ui,
        dark,
        "Real Cepheids change their radius by a few percent and δ Scuti stars by much less; periods range from about \
         half an hour to weeks. The animation is not to scale in time or amplitude.",
    );
}

fn views(ui: &mut Ui, dark: bool) {
    sub(ui, "Colour");
    bullet(
        ui,
        "Lines and points use a colourblind-safe categorical palette, validated for colour-vision deficiencies. The current \
         model is always slot 1 (blue). Each pinned model keeps the slot it received when pinned, so colours never move \
         between models. A legend is always shown; the Compare table lists exact values.",
    );
    bullet(ui, "Gray bands: convective zones of the current model (a neutral colour, never a series colour).");
    bullet(
        ui,
        "During an evolution run, the timeline's Scale switch sets whether axes and colour scales stay fixed for the whole \
         run (default) or adapt to the shown model; see \"Evolution in time\".",
    );
    bullet(
        ui,
        "Continuous fields use single-hue, logarithmic colour scales: orange for temperature, blue for density. In 2D views \
         the low end fades towards the background. In 3D, hotter or denser is always brighter.",
    );
    sub(ui, "Profiles and More profiles");
    bullet(
        ui,
        "Logarithmic quantities are plotted as log₁₀, with ticks labelled 10ⁿ (plus 2·10ⁿ and 5·10ⁿ when the range is narrow).",
    );
    bullet(
        ui,
        "Energy generation is hidden where it falls below 10⁻⁸ of its peak. Convective velocity is drawn only in convective layers.",
    );
    bullet(
        ui,
        "log P axis: centre on the left. It is useful because the outer 10% of the radius spans almost half of the pressure range (46% for the Sun), and the outer 1% still spans about a fifth.",
    );
    bullet(
        ui,
        "Propagation diagram: N/2π where N² > 0, and the Lamb frequencies S₁/2π and S₂/2π, in μHz. Below the plots, \
         the asymptotic Δν and every candidate g-mode cavity with its ΔΠ₁.",
    );
    sub(ui, "Cross-section");
    p(
        ui,
        "A disc split in two halves, coloured by log T (left) and log ρ (right), between the surface and central values. \
         Convective zones are outlined and carry animated rolls whose direction alternates, as in real convection cells. \
         The hover read-out is interpolated from the profile.",
    );
    sub(ui, "3D model");
    bullet(
        ui,
        "Two styles. Schematic: colour-coded cut faces with animated photons and convection cells (below). \
         Realistic: every pixel is ray-traced on the CPU against the same cut-away geometry (Roche shape when \
         rotating, pulsation included).",
    );
    bullet(
        ui,
        "Realistic surface: Planck spectra integrated with the CIE 1931 colour-matching functions and converted to \
         sRGB, exposed automatically on the disc centre and tone mapped like a photograph. Limb darkening and limb \
         reddening follow from the grey atmosphere, T⁴(τ) = ¾ T_eff⁴ (τ + ⅔), seen down to τ ≈ μ (Eddington–Barbier), \
         per colour channel. Rotating stars show gravity darkening; a chosen non-radial mode shows as a temperature pattern.",
    );
    bullet(
        ui,
        "Realistic granulation (convective envelopes): cells of 8 pressure scale heights at the photosphere, lanes a \
         few percent cooler. Its scale follows the model (about 1000 km for the Sun, so it is resolved only when zoomed \
         in; a red giant shows a few giant cells); the pattern itself is illustrative.",
    );
    bullet(
        ui,
        "Realistic cut faces: the gas glows on an incandescence scale of ln T, from a dim orange at the photosphere \
         to white at the centre (hotter = brighter and bluer, not the true brightness, which would be blinding). \
         Convective zones carry a turbulent pattern with cells about one mixing length α H_P across; radiative zones \
         are smooth.",
    );
    bullet(
        ui,
        "The sphere has the octant x, y, z > 0 removed. The three exposed quarter-discs are coloured by T or ρ from the radial profile.",
    );
    bullet(
        ui,
        "The surface shows the approximate colour of a black body at T_eff. It is mottled by an animated granulation pattern when the envelope is convective.",
    );
    bullet(
        ui,
        "Core ball: the convective core, if the star has one that is smaller than the whole star; otherwise the sphere \
         that produces 90% of the luminosity. It \"boils\" when convective.",
    );
    bullet(
        ui,
        "Radiative zones: 180 photon sparks (number per zone ∝ its face area) random-walk outward, with short trails \
         showing the zig-zag path of radiative diffusion.",
    );
    bullet(
        ui,
        "Convective zones: rows of circulating cells about 0.16 R deep, at most 40 per row and face. Parcels rising \
         (moving outward) are amber; sinking parcels are blue.",
    );
    bullet(ui, "White arcs: boundaries between radiative and convective zones.");
    bullet(
        ui,
        "Cut-face colouring by hydrogen X (linear scale): hydrogen-rich gas dark, hydrogen-poor gas light. During \
         evolution the burnt core shows up as a light region (or a light core ball).",
    );
    bullet(
        ui,
        "Pulsation (models in the instability strip): every layer is drawn at r · (1 + A ξ(r) sin φ), with the computed \
         fundamental-mode shape ξ(r) (1 at the surface), A = 6% and one cycle per 1.6 s. The surface brightens near \
         maximum compression. The legend gives the real period.",
    );
    bullet(
        ui,
        "Rotation, display only (slider ω = Ω/Ω_crit, 0–0.95, default 0): the star is drawn with the Roche shape of \
         a uniformly rotating star about the vertical (y) axis, and the surface is coloured by the gravity-darkened \
         local T_eff. θ is measured from the rotation axis:",
    );
    math(ui, "rot_roche", "");
    math(ui, "rot_gd", "");
    bullet(
        ui,
        "The polar radius is the model's radius, and M and L are the model's; the whole mass acts as a point mass \
         (Roche model). β = 0.25 for a radiative envelope (von Zeipel 1924) and 0.08 for a convective one (Lucy 1967); \
         auto uses 0.08 when the model has a convective envelope reaching below 0.99 R. At ω = 1 the equatorial radius \
         would be 1.5 times the polar radius. Shading uses the surface normal along −g_eff. Hover the surface for the \
         local latitude, radius, T_eff and g_eff; the legend gives v_eq and the polar and equatorial T_eff.",
    );
    bullet(
        ui,
        "Shape only, interior not recomputed: the structure stays non-rotating, and interior points are stretched \
         with the surface for the picture.",
    );
    bullet(
        ui,
        "Rendering: orthographic projection on the CPU. About 40,000 shaded triangles are depth-sorted every frame \
         (painter's algorithm, about 2 ms) and drawn as one mesh with 4× multisampling. Overlays use an exact ray test \
         against the cut-away geometry, so they are hidden correctly behind the sphere and the core.",
    );
    muted(
        ui,
        dark,
        "The cross-section and the 3D view are visualisations of a 1D model. Photon paths, convection cells, granulation \
         and boiling are illustrative: their size, shape and speed are not computed, and this is not a 3D \
         radiation-hydrodynamics simulation. Animation speeds are illustrative, not to scale. In the Sun a photon needs of order 10⁴–10⁵ years to diffuse out \
         of the radiative zone, while convective turnover takes from minutes (granules) to about a month (base of the envelope).",
    );
    sub(ui, "HR diagram");
    p(
        ui,
        &format!(
            "The ZAMS line connects models at {} M☉. They are computed in the background with the current X, Z, α_MLT \
             and f_CNO, 400 mesh points each, by continuation from the current model. T_eff increases to the left, as is \
             conventional. The ☉ symbol marks the present-day Sun (5772 K, 1 L☉). The evolutionary track joins every \
             step of the current run; labels mark the ZAMS, the end of the main sequence and the latest age, and \
             hovering over the track shows age, phase, X_c, radius and pulsation. The shaded band is the approximate \
             classical instability strip (see \"Pulsations & oscillations\").",
            {
                let mut ms = ZAMS_MASSES.to_vec();
                ms.sort_by(f64::total_cmp);
                ms.iter().map(|m| format!("{m}")).collect::<Vec<_>>().join(", ")
            }
        ),
    );
    sub(ui, "Time evolution");
    p(
        ui,
        "One point per computed step (not only the timeline models). The energy-source panel shows shares of the surface \
         luminosity: the nuclear shares are the pp/CNO/3α fractions times (1 − L_grav/L), and the gravitational share is \
         ∫ε_grav dm / L, so the four add up to 1. It can be negative while the star expands. Legends are drawn next to \
         each panel title. Logarithmic axes label round values when the range is less than a decade.",
    );
    sub(ui, "Oscillations");
    p(
        ui,
        "The modes of the shown model, recomputed on a background thread whenever the model or the settings change \
         (Cowling: a fraction of a second; full equations: several seconds). Left: the échelle diagram, frequency \
         against frequency modulo Δν (the asymptotic Δν, adjustable by ±10% to straighten the ridges), one colour per \
         degree; p modes of each degree form near-vertical ridges. Right: the table of modes (order, frequency, period, \
         Ledoux constant C_nl, normalised inertia E, splitting of the m = 1 component) and the CSV export. The \
         default range runs from the g mode of order about 20 to the acoustic cut-off. \"3D\" shows the mode's \
         surface pattern Re[Y_l^m(θ, φ) e^(−iωt)] in the 3D model, about the vertical (rotation) axis, with the \
         azimuthal order m chosen in the tab: outward displacement red, inward blue, exaggerated, one cycle per 1.6 s.",
    );
    sub(ui, "Light curve");
    bullet(
        ui,
        "Synthetic curve of the shown model: a radial mode (fundamental, first or second overtone) and an optional \
         second mode, recomputed on a background thread when the model changes; amplitude (bolometric, in magnitudes) \
         and phase of maximum radius are inputs. Left: Δm against phase 0–2 (brighter up); right: radial velocity \
         (receding positive) and δR/R.",
    );
    bullet(
        ui,
        "Observations: Import time series… reads text or CSV (time, magnitude or flux, optional error; band label). \
         The data are folded at the model period and overlaid with the harmonic fit; amplitude and phase with errors, \
         χ²_ν, P_obs/P_model and the strongest period after prewhitening are reported. Match amplitude and phase sets \
         the model curve to the fit; Export folded CSV writes the folded data. Below: the Lomb–Scargle periodogram \
         with the model frequencies. Observations stay loaded while models and runs change.",
    );
    bullet(
        ui,
        "Fit along the evolution track (with a run): optional constraints on T_eff, log L, log g; χ² against age with \
         the best model; Show best model moves the timeline there (nearest stored model). Petersen diagram (P₁/P₀ \
         against log P₀) for runs with stored overtone periods.",
    );
    sub(ui, "Model grid");
    p(
        ui,
        "A grid of models with the parameters and physics of the left panel except the varied ones, each a range \
         (min, max, step; linear or log; both ends included) or a list. The point count is shown before the start; \
         points run on worker threads with progress and Cancel; failed points are listed with the reason. Open sets a \
         point's parameters and physics (and evolves to the model's age). Save spec… writes the JSON for stellar-cli \
         --grid; Load grid directory… reads a grid the CLI computed. Fit across the grid uses the observations and \
         constraints of the Light curve tab: the best models, an HR diagram coloured by χ² (click to open a model), \
         and the spread of mass, age and Z among the models within Δχ² of the best.",
    );
    sub(ui, "Compare");
    p(
        ui,
        "A table of global properties for the current and pinned models, plus an overlay of one chosen profile quantity on the selected x axis.",
    );
}

fn limitations(ui: &mut Ui, dark: bool) {
    p(
        ui,
        "The analytic microphysics gets the structure qualitatively right:\n\
         • a radiative core and convective envelope in Sun-like stars;\n\
         • convective cores above about 1.2 M☉, with CNO dominance above about 1.5 M☉;\n\
         • deep convective envelopes in low-mass stars;\n\
         • massive stars close to detailed models, because their opacity is mostly electron scattering.",
    );
    p(
        ui,
        "It is not quantitatively solar. With X = 0.70 and Z = 0.02 the 1 M☉ model has L ≈ 0.42 L☉, R ≈ 1.12 R☉, \
         T_eff ≈ 4380 K and a thin convective envelope (base at 0.97 R). A detailed ZAMS Sun has L ≈ 0.7 L☉, \
         R ≈ 0.89 R☉ and its envelope base near 0.73 R.",
    );
    p(
        ui,
        "The causes were measured by swapping one ingredient at a time (plan 7.7): the opacity tables alone raise L to 0.68 L☉ (the analytic central κ is 1.8 times the OPAL value), the EOS with ionisation alone moves the envelope base to 0.76 R, and the integrated atmosphere changes R by at most 1%. Only all of them together come close: with Physics › All upgrades the same 1 M☉ model has L = 0.648 L☉, R = 0.905 R☉, T_eff = 5444 K and its envelope base at 0.727 R, uncalibrated. That set is about 130 times slower and is not the default (see docs/physics/11). Solar calibration (Physics › Calibrated Sun, plan 8.6): with all upgrades and gravitational settling, Y₀ = 0.2929, Z₀ = 0.01967 and α_MLT = 2.225 give L☉, R☉ and the surface Z/X = 0.0245 (Grevesse & Noels 1993) at 4.57 Gyr, T_eff = 5772 K and the envelope base at 0.717 R (helioseismic 0.713 R). Settling lowers the surface helium by 0.032 and the metals by 10%, as in standard solar models; Y₀ is 0.02 above theirs (cause not isolated). Against the published Eggleton-code grid (Tout et al. 1996, Hurley et al. 2000; plan 7.9) the full set gives ZAMS luminosities within 7% and radii within 4% for 0.5–20 M☉, and main-sequence lifetimes 8–19% shorter (that grid includes core overshoot, which is off here by default).",
    );
    p(
        ui,
        "With Z = 0.008 the same physics reproduces the classic StatStar Sun of Carroll & Ostlie (L ≈ 0.83 L☉, \
         T_eff ≈ 5500 K), which shows that the implementation is consistent with the textbook formulas. This is a check \
         of the code (verification), not a validation against the real Sun.",
    );
    p(
        ui,
        "The numerical checks (virial, energy, residuals, mesh refinement, time-step convergence) show that the \
         equations are solved accurately. They say nothing about how realistic the physics is.",
    );
    sub(ui, "Evolution");
    bullet(
        ui,
        "Main-sequence lifetimes follow the model luminosities. The analytic Sun is underluminous (0.42 L☉ at the ZAMS), \
         so it burns slowly and leaves the main sequence after about 15.1 Gyr instead of about 10 Gyr. Intermediate-mass \
         and massive stars come out within about 25% of detailed models (for example 1.32 Gyr for 1.8 M☉ and 72 Myr \
         for 5 M☉, against roughly 1.2–1.5 Gyr and 90–100 Myr).",
    );
    bullet(
        ui,
        "After the main sequence the results depend on the physics chosen. With the analytic physics they are \
         qualitative: low-mass stars do not climb the red giant branch, they cool towards 2600 K at roughly constant \
         luminosity, and runs stop there. With Physics › Post-main sequence stars are followed through the helium flash \
         to the first thermal pulses, or to carbon ignition at 15 M☉. Against MIST at Z = 0.02: core mass at the tip of \
         the giant branch to 0.003 M☉ and log L to 0.03 (1–1.5 M☉); T_eff of the giant branch 50–200 K hotter; core \
         helium burning 8–11% shorter and 5–18% brighter (1–8 M☉ except near 2 M☉); blue loops of 5–8 M☉ to 0.02 in \
         log T_eff, at Z = 0.008 only with overshoot below the envelope (--f-ov-env 0.0174) and 0.05–0.12 too cool; helium core 0.003 to 0.024 M☉ off at the first \
         thermal pulse (2, 3 and 5 M☉) and 0.12 M☉ larger at carbon ignition (15 M☉). Near 2 M☉ the overshoot decides \
         whether helium ignites in a flash, and lifetimes differ by a factor of 3. A low-mass star takes about an hour and a half. Details: \
         docs/measurements/post-ms-validation.md.",
    );
    bullet(
        ui,
        "The hydrogen-burning shell after the main sequence is thin in mass. Global results are converged at 800 points \
         (5 M☉ crossing: L within 0.2% of 3000 points), but more mesh points resolve the shell's profile better.",
    );
    bullet(
        ui,
        "Core overshoot (step α_ov or exponential f) acts on the mixing only and is off by default; its value is a \
         calibration, not a prediction. Semiconvection, rotational mixing and settling are options of the diffusion \
         step (off by default): their coefficients are order-of-magnitude prescriptions with calibrated efficiency \
         factors. Rotation in the structure is a spherical approximation: against the MIST rotating models (ω = 0.4–0.8) \
         it gets ΔR right to 0.9 percentage points but overestimates the drop in L by up to 1.6 points. Settling has no \
         radiative levitation.",
    );
    bullet(
        ui,
        "Mass loss (off by default) uses two fitted rates: de Jager et al. (1988) in its linear form, times a \
         metallicity factor taken from Vink et al. (2001), above 8000 K, and Reimers below. The combination, the step \
         at 8000 K and the efficiency factor are choices, not predictions; real hot-star winds depend on more than L, \
         T_eff and Z. Reimers' η is calibrated on low-mass red giants. The evolved-star wind (an option) adds \
         Vink, Nugis & Lamers (Wolf–Rayet) and the AGB winds of Blöcker or Vassiliadis & Wood. No luminous-blue-variable \
         winds.",
    );
    bullet(
        ui,
        "Pulsation: the period is computed, but driving is not. The instability strip is an empirical band, so stars \
         are flagged by position, not by a stability analysis.",
    );
    sub(ui, "Not modelled");
    p(
        ui,
        "The first three points hold for the analytic physics only; Physics › All upgrades and Post-main sequence include \
         them (detailed model atmospheres excepted).",
    );
    bullet(ui, "Partial ionisation of H and He (Saha equation): this affects the convective envelopes of cool stars.");
    bullet(ui, "Electron degeneracy and Coulomb interactions: these matter below about 0.4 M☉.");
    bullet(
        ui,
        "Tabulated opacities (OPAL/OP, low-temperature molecular tables) and detailed model atmospheres (a grey Eddington atmosphere is used).",
    );
    bullet(
        ui,
        "Rotation beyond the spherical approximation (distorted shells, f_T, magnetic braking, rotationally \
         enhanced winds); magnetic fields; radiative levitation; non-adiabatic oscillations (mode driving and damping).",
    );
    bullet(
        ui,
        "Very massive stars (above about 50 M☉) approach the Eddington limit, where this simple treatment becomes crude.",
    );
    bullet(
        ui,
        "General relativity. The structure equations are Newtonian; the relativistic corrections are \
         GM/(Rc²) ≈ 2 × 10⁻⁶ for the Sun and 1.2 × 10⁻⁵ for 60 M☉, below the discretisation error. The gravitational \
         redshift of the surface light is reported as an output (636 m/s for 1 M☉ at 1 R☉).",
    );
    bullet(
        ui,
        "Hydrodynamics. The helium flash is followed in hydrostatic equilibrium; the neglected acceleration stays below \
         2 × 10⁻⁶ of gravity.",
    );
    bullet(ui, "Carbon burning and everything after it: runs stop at carbon ignition (T_c = 6 × 10⁸ K).");
    bullet(
        ui,
        "Carbon stars. The opacity tables have scaled-solar metals, so results are not valid once the surface C/O \
         approaches 1. The third dredge-up, which makes them, depends on the overshoot chosen: none \
         without it at 3 M☉, from the sixth pulse with f = 0.016 below the envelope and 0.008 below the pulse.",
    );
    sub(ui, "Planned");
    p(ui, "• A web version.");
    muted(
        ui,
        dark,
        "Use the app to understand how stars are built and how their structure depends on mass and composition, not for precision work.",
    );
}

fn constants(ui: &mut Ui, dark: bool) {
    p(ui, "All calculations use CGS units internally. Solar units are used for display.");
    use stellar_core::constants as k;
    let rows: &[(&str, String)] = &[
        ("Gravitational constant G", format!("{:.5e} cm³ g⁻¹ s⁻²", k::G)),
        ("Speed of light c", format!("{:.8e} cm s⁻¹", k::C)),
        ("Stefan–Boltzmann σ", format!("{:.6e} erg cm⁻² s⁻¹ K⁻⁴", k::SIGMA_SB)),
        ("Radiation constant a = 4σ/c", format!("{:.5e} erg cm⁻³ K⁻⁴", k::A_RAD)),
        ("Boltzmann k", format!("{:.6e} erg K⁻¹", k::K_B)),
        ("Atomic mass unit m_u", format!("{:.6e} g", k::M_U)),
        ("Solar mass M☉", format!("{:.5e} g", k::M_SUN)),
        ("Solar radius R☉ (IAU 2015)", format!("{:.4e} cm", k::R_SUN)),
        ("Solar luminosity L☉ (IAU 2015)", format!("{:.4e} erg s⁻¹", k::L_SUN)),
        ("Solar T_eff (IAU 2015)", format!("{} K", k::TEFF_SUN)),
    ];
    egui::Grid::new("constants").num_columns(2).striped(true).spacing([20.0, 3.0]).show(ui, |ui| {
        for (name, value) in rows {
            ui.label(*name);
            ui.label(RichText::new(value).monospace());
            ui.end_row();
        }
    });
    muted(
        ui,
        dark,
        "Pressure in dyn cm⁻² (1 dyn cm⁻² = 0.1 Pa), density in g cm⁻³, energy generation in erg g⁻¹ s⁻¹ (1 erg g⁻¹ s⁻¹ = 10⁻⁴ W kg⁻¹).",
    );
}

fn cli(ui: &mut Ui, dark: bool) {
    p(ui, "The same solver is available headless, for scripting and batch runs:");
    eq(ui, "cargo run --release -p stellar-cli -- [options]");
    let opts: &[(&str, &str)] = &[
        ("--mass <M>", "stellar mass in M☉ (default 1)"),
        ("--x <X>", "hydrogen mass fraction (default 0.70)"),
        ("--z <Z>", "metallicity (default 0.02)"),
        ("--alpha <α>", "mixing-length parameter (default 1.8)"),
        ("--f-cno <f>", "CNO fraction of Z (default 0.7)"),
        ("--points <N>", "mesh points (default 800)"),
        ("--alpha-ov <α>", "step overshoot of a convective core, 0–0.5 (default 0; mixing only, used by --evolve)"),
        (
            "--omega <ω>",
            "rotation: initial Ω/Ω_crit on the ZAMS, 0–0.8 (default 0; spherical approximation, checked against MIST to ≲2% in L, 1% in R)",
        ),
        ("--diffusion", "mix the composition by diffusion instead of instantly (used by --evolve)"),
        ("--f-ov <f>", "exponential overshoot at every convective boundary, 0–0.1 (default 0; implies --diffusion)"),
        ("--f0-ov <f₀>", "reference point of the exponential overshoot, f₀ H_P inside the zone (default 0.005)"),
        ("--d-ov-min <D>", "cut-off of the overshoot diffusion coefficient [cm² s⁻¹] (default 0.01)"),
        ("--ledoux", "Ledoux criterion with semiconvective mixing (implies --diffusion)"),
        ("--alpha-sc <α>", "semiconvection efficiency (default 0.04)"),
        (
            "--rotational-mixing",
            "Eddington–Sweet circulation and shear (Heger et al. 2000); needs --omega; implies --diffusion",
        ),
        (
            "--f-c <f>, --f-mu <f>",
            "rotational mixing: share given to the composition (default 0.01), weight of μ-gradients (default 0)",
        ),
        ("--settling", "gravitational settling of helium and metals (Thoul et al. 1994; implies --diffusion)"),
        ("-o, --output <file>", "write the profile CSV"),
        ("--json <file>", "write the summary JSON"),
        ("--modes <l1,l2,…>", "print the oscillation modes of these degrees (Cowling; l = 0 with the full equations)"),
        ("--full-modes", "solve the modes of --modes with the full equations (perturbed potential)"),
        ("--modes-csv <file>", "write the modes of --modes as CSV"),
        ("--sweep <M1,M2,…>", "solve a ZAMS sequence by continuation and print a table"),
        ("--evolve", "evolve the star from the ZAMS and print the track"),
        (
            "--pre-ms",
            "start --evolve on the pre-main sequence: a contracting n = 1.5 polytrope with T_c = 10⁶ K; the age \
             counts from there (deuterium burning neglected)",
        ),
        (
            "--until <tams|age|max|zams>",
            "stop condition: end of main sequence (default), age, as far as possible, or arrival on the ZAMS (with \
             --pre-ms)",
        ),
        ("--max-age <Gyr>", "target age with --until age; otherwise a safety limit"),
        (
            "--wind",
            "mass loss during --evolve: de Jager et al. (1988) for T_eff ≥ 8000 K, Reimers below (off by default)",
        ),
        ("--wind-efficiency <f>", "factor applied to both wind rates (default 1)"),
        ("--reimers-eta <η>", "Reimers η (default 0.477, McDonald & Zijlstra 2015)"),
        ("--track <file>", "write the evolutionary track (one row per model) as CSV"),
        ("--eos <ideal|degenerate|ionisation|full|paczynski>", "equation of state (default ideal)"),
        ("--opacity <analytic|tables>", "opacity (default analytic)"),
        ("--atmosphere <grey|integrated|krishna-swamy>", "outer boundary condition (default grey)"),
        (
            "--overtones <n>",
            "radial overtones besides the fundamental (0–2): printed for a static model, stored per model with --evolve",
        ),
        ("--light-curve <file>", "write the bolometric light and radial-velocity curve of the model over phase 0–2"),
        (
            "--lc-modes, --lc-amp, --lc-phase",
            "modes of the curve (0 = fundamental), bolometric semi-amplitudes [mag], phases of maximum radius",
        ),
        ("--p-factor <p>", "projection factor of the radial velocity (default 1.36)"),
        (
            "--obs <file>",
            "observed photometry: periodogram and fit at the model period(s); with --evolve the best models of the track",
        ),
        ("--obs-flux, --band <name>", "the file holds fluxes; band label"),
        ("--obs-modes <n,…>", "model modes of the observed signal(s): 0, 1, 2, or 0,1 for double-mode data"),
        ("--harmonics <H>", "harmonics per period in the fit (default 1)"),
        ("--fold-csv <file>", "folded observations with fit and residuals"),
        ("--fit-teff, --fit-logl, --fit-logg <v:σ>", "constraints added to χ² of a fit along a track or a grid"),
        ("--fit-top <n>, --fit-csv <file>", "best models printed (default 10); all models with χ² as CSV"),
        ("--grid <spec.json> --out <dir>", "run a batch grid of models; an existing directory is resumed"),
        ("--jobs <n>", "worker threads of --grid (default: processors, limited by memory)"),
        ("--max-points <n>, --retry-failed", "compute at most n grid points now; recompute failed points"),
        ("--fit-grid <dir>", "fit --obs and the --fit-* constraints across every model of a computed grid"),
        ("-v, --verbose", "print every Newton iteration (every model with --evolve)"),
        ("-h, --help / -V, --version", "print help / version"),
    ];
    egui::Grid::new("cli_opts").num_columns(2).striped(true).spacing([20.0, 3.0]).show(ui, |ui| {
        for (o, d) in opts {
            ui.label(RichText::new(*o).monospace());
            ui.label(*d);
            ui.end_row();
        }
    });
    sub(ui, "Examples");
    eq(ui, "stellar-cli --mass 1 -o sun.csv --json sun.json");
    eq(ui, "stellar-cli --sweep 0.5,1,2,5,10,20");
    eq(ui, "stellar-cli --mass 1 --points 1600 --modes 0,1,2 --modes-csv modes.csv");
    eq(ui, "stellar-cli --mass 3 --z 0.008 -v");
    eq(ui, "stellar-cli --mass 1 --evolve --until age --max-age 4.57");
    eq(ui, "stellar-cli --mass 5 --evolve --until max --track track.csv -o final_profile.csv");
    eq(ui, "stellar-cli --mass 1 --evolve --pre-ms --until zams --track pre_ms.csv");
    eq(ui, "stellar-cli --mass 60 --evolve --wind --track m60.csv");
    eq(ui, "stellar-cli --mass 1 --eos full --opacity tables --atmosphere krishna-swamy --f-cno 0.709");
    eq(ui, "stellar-cli --mass 1.8 --overtones 1 --light-curve lc.csv --lc-modes 0,1 --lc-amp 0.2,0.1");
    eq(ui, "stellar-cli --mass 1.8 --evolve --overtones 1 --obs star.txt --obs-modes 0,1 --fit-teff 7200:150");
    eq(ui, "stellar-cli --grid spec.json --out grid/");
    eq(ui, "stellar-cli --fit-grid grid/ --obs star.txt --fit-teff 7200:150 --fit-csv fit.csv");
    p(
        ui,
        "A grid spec is JSON: {\"fixed\": {\"z\": 0.014}, \"vary\": [{\"param\": \"mass\", \"min\": 1.6, \"max\": 2.4, \
         \"step\": 0.1}, {\"param\": \"alpha_ov\", \"values\": [0, 0.2]}], \"run\": {\"mode\": \"evolve\", \"until\": \
         \"tams\", \"overtones\": 1}}. Ranges include both ends (\"scale\": \"log\" takes the step in dex). The output \
         directory holds grid.json, index.csv (parameters and status of every point) and a track CSV per finished \
         point; running the command again resumes, failed points are recorded and skipped. Every point is computed \
         from a cold start, exactly as a single run (bit for bit).",
    );
    muted(
        ui,
        dark,
        "Both the CLI and the app use the stellar-core library, so identical parameters give the same model, to within the solver \
         tolerance. The app warm-starts from the previous model; the CLI starts cold unless --sweep is used.",
    );
}

fn references(ui: &mut Ui, dark: bool) {
    sub(ui, "Physics and methods");
    term(
        ui,
        "Kippenhahn, Weigert & Weiss (2012),",
        "Stellar Structure and Evolution, 2nd ed., Springer: the structure equations, mixing-length formulation, Henyey method and polytropes.",
    );
    term(
        ui,
        "Kippenhahn & Weigert (1990),",
        "Stellar Structure and Evolution, 1st ed., Springer: the triple-α rate formula (and the pp and CNO formulas \
         used before the Solar Fusion III rates).",
    );
    term(
        ui,
        "Carroll & Ostlie (2017),",
        "An Introduction to Modern Astrophysics, 2nd ed., Cambridge University Press: the analytic opacity formulas and the StatStar model.",
    );
    term(ui, "Hansen, Kawaler & Trimble (2004),", "Stellar Interiors, 2nd ed., Springer.");
    term(ui, "Henyey, Forbes & Gould (1964),", "ApJ 139, 306: the relaxation method for stellar structure.");
    term(ui, "Böhm-Vitense (1958),", "Zeitschrift für Astrophysik 46, 108: mixing-length theory.");
    term(
        ui,
        "Clayton (1968),",
        "Principles of Stellar Evolution and Nucleosynthesis, McGraw-Hill: thermonuclear rates and weak screening.",
    );
    term(
        ui,
        "Gruzinov & Bahcall (1998),",
        "ApJ 504, 996: weak (Salpeter) screening is accurate to about 1% in the Sun; the reason the weak exponent \
         is used below Γ_ij = 0.3.",
    );
    term(
        ui,
        "Chugunov & DeWitt (2009),",
        "Phys. Rev. C 80, 014611, and Potekhin & Chabrier (2012), A&A 538, A115: electron screening in all \
         regimes, for ionic mixtures and with electron polarisation.",
    );
    term(ui, "Caughlan & Fowler (1988),", "At. Data Nucl. Data Tables 40, 283: the ¹²C(α,γ)¹⁶O rate.");
    term(ui, "Asplund, Grevesse, Sauval & Scott (2009),", "ARA&A 47, 481: the AGSS09 solar composition preset.");
    term(
        ui,
        "de Jager, Nieuwenhuijzen & van der Hucht (1988),",
        "A&AS 72, 259: the hot-star mass-loss rate (linear form, §4 remark 3).",
    );
    term(
        ui,
        "Vink, de Koter & Lamers (2001),",
        "A&A 369, 574: the metallicity factor (Z/0.019)^0.69 of the hot-star wind.",
    );
    term(
        ui,
        "Reimers (1975), Reimers (1977), McDonald & Zijlstra (2015),",
        "Mém. Soc. R. Sci. Liège, 6e sér., 8, 369; A&A 61, 217; MNRAS 448, 502: the cool-star mass-loss rate and its \
         default η = 0.477.",
    );
    term(
        ui,
        "von Zeipel (1924), Lucy (1967),",
        "MNRAS 84, 665; Z. Astrophys. 65, 89: gravity darkening of a rotating star (display only).",
    );
    term(
        ui,
        "Acharya et al. (2025),",
        "Rev. Mod. Phys. 97, 035002 (\"Solar Fusion III\"): the astrophysical factors S(0), S′(0), S″(0) behind the \
         pp and CNO rates and the pp II branching factor ψ.",
    );
    term(
        ui,
        "Paxton et al. (2011),",
        "ApJS 192, 3 (MESA), §5.1: the bounded pressure scale height in the mixing length.",
    );
    term(
        ui,
        "Choi et al. (2016),",
        "ApJ 823, 102 (MIST), §3.1: Y_p and ΔY/ΔZ of the \"helium follows metallicity\" mode; its rotating tracks (v/v_crit = 0.4, MESA) are the reference for the structural effect of rotation (plan 5.2).",
    );
    term(ui, "IAU 2015 Resolution B3:", "nominal solar radius, luminosity and effective temperature.");
    term(
        ui,
        "Cox (1980),",
        "Theory of Stellar Pulsation, Princeton University Press: the linear adiabatic wave equation and its boundary conditions.",
    );
    term(
        ui,
        "Pekeris (1938),",
        "ApJ 88, 189: the radial modes of the uniform-density sphere, used to test the pulsation solver.",
    );
    term(
        ui,
        "Unno, Osaki, Ando, Saio & Shibahashi (1989),",
        "Nonradial Oscillations of Stars, 2nd ed., University of Tokyo Press.",
    );
    term(
        ui,
        "Brown, Gilliland, Noyes & Ramsey (1991),",
        "ApJ 368, 599, and Kjeldsen & Bedding (1995), A&A 293, 87: the ν_max and Δν scaling relations.",
    );
    sub(ui, "Cool-star physics: data and methods (optional physics)");
    term(
        ui,
        "Iglesias & Rogers (1996),",
        "ApJ 464, 943: the OPAL opacity tables (file GN93hz and the type 2 files Gz*.x00, embedded unchanged).",
    );
    term(
        ui,
        "Itoh, Hayashi, Nishikawa & Kohyama (1996),",
        "ApJS 102, 411: fits of the thermal-neutrino losses (pair, photo, plasma, bremsstrahlung), with the plasma \
         fit of Haft, Raffelt & Weiss (1994), ApJ 425, 222. Coefficients as in F. X. Timmes' implementation \
         distributed with MESA (Paxton et al. 2011, ApJS 192, 3; module neu).",
    );
    term(
        ui,
        "Ferguson, Alexander, Allard, Barman, Bodnarik, Hauschildt, Heffner-Wong & Tamanai (2005),",
        "ApJ 623, 585: the low-temperature opacity tables with molecules and grains (set f05.g93, embedded unchanged).",
    );
    term(
        ui,
        "Grevesse & Noels (1993),",
        "in Origin and Evolution of the Elements, eds. Prantzos, Vangioni-Flam & Cassé, Cambridge University Press, p. 15: the heavy-element mixture of both opacity tables.",
    );
    term(
        ui,
        "Potekhin, Pons & Page (2015),",
        "Space Sci. Rev. 191, 239; Cassisi, Potekhin, Pietrinferni, Catelan & Salaris (2007), ApJ 661, 1094; Cassisi, Potekhin, Salaris & Pietrinferni (2021), A&A 654, A149: the electron thermal conductivity table of A. Y. Potekhin (condtab21wd.dat, Ioffe Institute, embedded unchanged).",
    );
    term(ui, "Krishna Swamy (1966),", "ApJ 145, 174: the solar T(τ) relation (eq. 33).");
    term(ui, "Henyey, Vardya & Bodenheimer (1965),", "ApJ 142, 841: convection with optically thin elements.");
    term(
        ui,
        "Trampedach, Stein, Christensen-Dalsgaard, Nordlund & Asplund (2014),",
        "MNRAS 442, 805: the Hopf-corrected radiative gradient in the atmosphere and the range of the Krishna Swamy relation.",
    );
    term(
        ui,
        "Pols, Tout, Eggleton & Han (1995),",
        "MNRAS 274, 964: ionisation and the pressure-ionisation free-energy term.",
    );
    term(ui, "Kovetz, Yaron & Prialnik (2009),", "MNRAS 395, 1857: a reproduction of the pressure-ionisation term.");
    term(
        ui,
        "Paczyński (1983),",
        "ApJ 267, 315: the interpolation formula for the degenerate electron pressure (comparison EOS).",
    );
    term(ui, "Timmes & Arnett (1999),", "ApJS 125, 277: the Fermi–Dirac electron gas of stellar EOSs.");
    term(
        ui,
        "Kramida, Ralchenko, Reader & NIST ASD Team,",
        "NIST Atomic Spectra Database: ionisation energies of H and He (retrieved 2026-11-11).",
    );
    term(
        ui,
        "Huber & Herzberg (1979),",
        "Molecular Spectra and Molecular Structure IV: Constants of Diatomic Molecules, Van Nostrand Reinhold: the H₂ constants.",
    );
    term(ui, "Golub & Welsch (1969),", "Math. Comp. 23, 221: Gauss quadrature nodes and weights.");
    term(
        ui,
        "Vinyoles, Serenelli, Villante, Basu, Bergström, Gonzalez-Garcia, Maltoni, Peña-Garay & Song (2017),",
        "ApJ 835, 202: the B16 standard solar models, used for comparison with the solar calibration.",
    );
    term(
        ui,
        "Heger, Langer & Woosley (2000),",
        "ApJ 528, 368: rotational mixing (Eddington–Sweet circulation, shear instabilities), angular-momentum transport, f_c and f_μ; the semiconvection coefficient of Langer et al. (1983) in their eq. 15.",
    );
    term(ui, "Langer, Sugimoto & Fricke (1983),", "A&A 126, 207: semiconvective diffusion.");
    term(ui, "Langer, El Eid & Fricke (1985),", "A&A 145, 179: composition mixing as diffusion, D_conv = v_conv ℓ/3.");
    term(ui, "Herwig (2000),", "A&A 360, 952: exponential diffusive overshoot.");
    term(
        ui,
        "Thoul, Bahcall & Loeb (1994),",
        "ApJ 421, 828: Burgers' equations for element diffusion (gravitational settling); Coulomb logarithm of Iben & MacDonald (1985).",
    );
    term(
        ui,
        "Georgy, Ekström, Granada et al. (2013),",
        "A&A 553, A24: Geneva models of rotating B stars, main-sequence lifetimes against Ω/Ω_crit (comparison for rotational mixing).",
    );
    term(
        ui,
        "Tout, Pols, Eggleton & Han (1996),",
        "MNRAS 281, 257: ZAMS luminosity and radius fits of the Eggleton-code models, used for validation (plan 7.9).",
    );
    term(
        ui,
        "Hurley, Pols & Tout (2000),",
        "MNRAS 315, 543: main-sequence lifetime fits of the same models (coefficients as in the SSE/BSE source distributed with COSMIC).",
    );
    sub(ui, "Software");
    term(
        ui,
        "Rust:",
        "programming language; the physics and solver are written from scratch in the stellar-core crate.",
    );
    term(
        ui,
        "egui / eframe 0.37 and egui_plot 0.38:",
        "user interface, plots and window (native on Linux, macOS and Windows).",
    );
    term(
        ui,
        "rfd:",
        "native file dialogs. png: screenshot encoding. serde / serde_json: JSON export. clap: CLI arguments.",
    );
    ui.add_space(6.0);
    ui.horizontal(|ui| {
        ui.hyperlink_to("Rust", "https://www.rust-lang.org");
        ui.label("·");
        ui.hyperlink_to("egui", "https://github.com/emilk/egui");
        ui.label("·");
        ui.hyperlink_to("egui_plot", "https://github.com/emilk/egui_plot");
    });
    muted(
        ui,
        dark,
        "Black-body surface colours in the 3D view come from an approximate temperature-to-sRGB table (illustrative only).",
    );
}

#[cfg(test)]
mod tests {
    #[test]
    fn every_referenced_equation_exists() {
        let src = include_str!("about.rs");
        let mut count = 0;
        for part in src.split("math(ui, \"").skip(1) {
            let id = part.split('"').next().unwrap();
            if id.is_empty() || id.contains(' ') {
                continue;
            }
            assert!(crate::equations::get(id).is_some(), "equation `{id}` missing: run tools/equations");
            count += 1;
        }
        assert!(count >= 40, "expected the About page to reference the equations, found {count}");
    }

    /// docs/about/ holds this page as Markdown for GitHub; every equation must
    /// appear there verbatim as a ```math block, so the two cannot drift apart.
    #[test]
    fn markdown_docs_contain_every_equation() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../docs/about");
        let mut docs = String::new();
        for entry in std::fs::read_dir(&dir).expect("docs/about exists") {
            let path = entry.unwrap().path();
            if path.extension().is_some_and(|e| e == "md") {
                // Windows checkouts may convert to CRLF; compare line endings-agnostically.
                docs += &std::fs::read_to_string(&path).unwrap().replace("\r\n", "\n");
            }
        }
        for e in crate::equations::EQUATIONS {
            let block = format!("```math\n{}\n```", e.tex);
            assert!(
                docs.contains(&block),
                "equation `{}` is missing from docs/about (or differs from equations.json)",
                e.id
            );
        }
    }

    #[test]
    fn equation_svgs_are_self_contained() {
        for e in crate::equations::EQUATIONS {
            let svg = std::str::from_utf8(e.svg).unwrap();
            assert!(svg.starts_with("<svg"), "{}", e.id);
            assert!(!svg.contains("currentColor"), "{} must use white glyphs for tinting", e.id);
            assert!(!svg.contains("merror"), "{} contains a TeX error", e.id);
            assert!(e.width > 0.0 && e.height > 0.0);
        }
    }
}
