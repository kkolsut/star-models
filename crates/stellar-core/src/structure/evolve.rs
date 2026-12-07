//! Stellar evolution: a sequence of structure models in time.
//!
//! Each time step Δt:
//! 1. Composition: each convective zone is mixed instantly to its
//!    mass-averaged composition (a convective core is first extended by step
//!    overshoot, r_ov = r_cc + α_ov min(H_P(r_cc), r_cc); mixing only, the
//!    temperature gradient there stays radiative). Then hydrogen burns to
//!    helium, X ← X − (ε_pp/Q_pp^eff + ε_CNO/Q_CNO) Δt, helium to carbon,
//!    ΔX_C = ε_3α Δt / Q_He, and carbon to oxygen by ¹²C(α,γ)¹⁶O,
//!    ΔX_O = (4/3) ε_Cα Δt / Q_Cα with X_C and Y losing ε_Cα Δt/Q_Cα and
//!    a third of that (plan 9.5; Z₀ is not changed by burning). A mixed zone
//!    burns as one unit at its mass-averaged rate, limited to what it contains.
//!    The CNO catalysts are f_CNO Z₀ + X_C.
//! 2. Structure: the four structure equations are solved for the new
//!    composition, with the gravitational energy term
//!    ε_grav = −c_P T (Δ ln T − ∇_ad Δ ln P) / Δt evaluated implicitly
//!    against the previous model on the same mass mesh (Henyey method,
//!    warm-started from the previous model).
//! 3. Time-step control: Δt is limited by the hydrogen, helium and carbon
//!    consumption (ΔX, ΔY, ΔX_C ≤ dx_max per shell, and ≤ 30% of the local
//!    value), by the mass
//!    lost to a wind (|ΔM|/M ≤ `dm_max`) and by the structural change per step
//!    (target `dlog_target` in ln r, ln P, ln T and ln L). A rejected or failed
//!    step is retried with a smaller Δt.
//!
//! With a wind ([`Wind`], off by default) the mass changes explicitly,
//! M ← M + Ṁ Δt with Ṁ of the previous model. The mesh stays fixed in q = m/M,
//! so a mesh point no longer follows the same gas: after the composition step,
//! the composition and the previous model's ln P, ln T are interpolated to the
//! new m_k = q_k M at fixed m ([`remap_fixed_mass`]), so that ε_grav compares
//! the same gas.
//!
//! Before each step the mesh is refined where the previous model does not
//! resolve ln P, ln T, X or the nuclear luminosity ([`super::remesh`], plan 5.R;
//! on by default, [`EvolutionOptions::remesh`]). The burnt composition is
//! remapped conservatively to the new points, the previous ln P, ln T are
//! interpolated to them at fixed m.
//!
//! Along the run the totals of the total-energy check are accumulated
//! ([`RunTotals`]): ∫L dt, ∫∫ε_nuc dm dt, the composition term omitted from
//! ε_grav and the energy of the gas removed by the wind; with
//! Δ(E_int + E_grav) they close to the discretisation error.

use super::equations::{I_L, I_LNP, I_LNR, I_LNT, NVAR, PrevStep};
use super::mesh::{make_mesh, outer_integral, remap, remap_fixed_mass};
use super::model::{ConvectiveZone, Phase, Profile, RunTotals, StarModel, StarParams};
use super::remesh::{RemeshOptions, refine_mesh, remap_composition, remap_conservative};
use super::solve::{SolveControl, SolveError, solve_structure_rotating};
use crate::composition::Composition;
use crate::constants::{G, L_SUN, YEAR};
use crate::physics::Physics;
use crate::physics::mass_loss::Wind;
pub use crate::physics::nuclear::{Q_C_ALPHA, Q_CNO, Q_HE, Q_PP_I, q_pp_eff};
use crate::pulsation;
use crate::solver::NewtonOptions;

/// When an evolution run should stop.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum StopCondition {
    /// Stop when the central hydrogen is exhausted (X_c < 10⁻³).
    EndOfMainSequence,
    /// Stop at the given age [yr].
    Age(f64),
    /// Stop on arrival at the ZAMS ([`ZAMS_NUCLEAR_FRACTION`]); for a run
    /// started on the pre-main sequence (plan 9.4). A run started on the ZAMS
    /// stops at once.
    Zams,
    /// Continue until the solver can no longer follow the star, or a safety limit is reached.
    AsFarAsPossible,
}

#[derive(Clone, Copy, Debug)]
pub struct EvolutionOptions {
    pub stop: StopCondition,
    /// Largest change of the hydrogen mass fraction in any shell per step.
    pub dx_max: f64,
    /// Target largest change of ln r, ln P, ln T and ln L per step.
    pub dlog_target: f64,
    /// A step whose largest change exceeds `reject_factor × dlog_target` is
    /// rejected and retried with half the time step.
    pub reject_factor: f64,
    /// Safety limits.
    pub max_steps: usize,
    pub max_age_yr: f64,
    /// Compute the fundamental radial pulsation mode of every model.
    pub pulsation: bool,
    /// Also compute and store this many radial overtones of every model
    /// (plan O.3; 0 = none, the default). Each costs one more mode solve per
    /// model. Needs `pulsation`.
    pub overtones: usize,
    /// Mass loss (off by default).
    pub wind: Wind,
    /// Largest relative mass change |ΔM|/M per step with a wind.
    pub dm_max: f64,
    /// Remeshing before every step (plan 5.R); `None` keeps the base mesh.
    pub remesh: Option<RemeshOptions>,
}

impl Default for EvolutionOptions {
    fn default() -> Self {
        Self {
            stop: StopCondition::EndOfMainSequence,
            dx_max: 0.01,
            dlog_target: 0.02,
            reject_factor: 4.0,
            max_steps: 3000,
            max_age_yr: 3.0e10,
            pulsation: true,
            overtones: 0,
            wind: Wind::Off,
            dm_max: 1e-3,
            remesh: Some(RemeshOptions::default()),
        }
    }
}

/// Result of one call to [`Evolution::step`].
#[derive(Clone, Debug, PartialEq)]
pub enum EvolutionStep {
    /// A new model was computed (see [`Evolution::model`]).
    Advanced { dt_yr: f64, attempts: usize },
    /// The run is over, with the reason.
    Finished(String),
}

/// Central hydrogen fraction below which hydrogen counts as exhausted.
pub const X_EXHAUSTED: f64 = 1e-3;
/// Central degeneracy parameter above which the core counts as degenerate.
/// "As far as possible" runs with a Fermi–Dirac EOS but without the full
/// red-giant core physics ([`Physics::red_giant_core`]) stop there.
pub const DEGENERATE_CORE_ETA: f64 = 1.0;
/// Helium-burning luminosity [L☉] that marks helium ignition in a degenerate
/// core (η_c > [`DEGENERATE_CORE_ETA`]), where runs with the red-giant core
/// physics stop: the helium flash itself is not modelled. 10 L☉ is the MESA
/// `power_he_burn_upper_limit` of the `1M_pre_ms_to_wd` test case, used to
/// define the tip of the red-giant branch (e.g. Arancibia-Rojas et al. 2024,
/// MNRAS 527, 11184). L_He runs away from there to ~10⁹ L☉ in a few 10⁴ yr, so
/// the core mass hardly depends on the threshold.
pub const HELIUM_IGNITION_LSUN: f64 = 10.0;
/// Nuclear fraction of the luminosity, L_nuc/L, at which a pre-main-sequence
/// run (plan 9.4) arrives on the ZAMS: the model is labelled [`Phase::Zams`]
/// and from there the run is an ordinary main-sequence run. Gravitational
/// contraction then supplies 1% of L; L_nuc/L approaches 1 only asymptotically.
pub const ZAMS_NUCLEAR_FRACTION: f64 = 0.99;
/// First time step of a pre-main-sequence run as a fraction of the
/// Kelvin–Helmholtz time t_KH = G M²/(R L) of the starting model.
pub const PRE_MS_FIRST_STEP: f64 = 1e-3;
/// Smallest time step tried before giving up [yr].
const MIN_DT_YR: f64 = 1.0;

/// Mass-loss rate Ṁ ≤ 0 [M☉ yr⁻¹] of `wind` for a model (surface Z for the
/// metallicity factor).
pub fn wind_mdot(wind: &Wind, model: &StarModel) -> f64 {
    let g = &model.globals;
    let z = model.profile.z.last().copied().unwrap_or(model.params.z);
    wind.mdot(g.luminosity, g.radius, g.mass, g.teff, z)
}

/// Largest time step [yr] keeping |ΔM|/M ≤ `dm_max` at the rate `mdot` [M☉ yr⁻¹].
fn wind_limit_yr(mass_msun: f64, mdot: f64, dm_max: f64) -> f64 {
    if mdot < 0.0 { dm_max * mass_msun / -mdot } else { f64::INFINITY }
}

pub struct Evolution {
    /// Latest converged model.
    pub model: StarModel,
    /// Time step to try next [yr].
    pub dt_yr: f64,
    pub steps: usize,
    pub opts: EvolutionOptions,
    r_zams: f64,
    /// Still on the pre-main sequence (plan 9.4).
    pre_ms: bool,
    finished: Option<String>,
}

impl Evolution {
    /// Start evolving from a converged ZAMS model.
    pub fn new(mut zams: StarModel, opts: EvolutionOptions) -> Self {
        zams.globals.age_yr = 0.0;
        zams.globals.phase = Phase::Zams;
        let r_zams = zams.globals.radius;
        zams.globals.run = Some(RunTotals::start(&zams.globals));
        zams.globals.mdot_msun_yr = wind_mdot(&opts.wind, &zams);
        start_modes(&mut zams, &opts);
        let dt = (0.1 * burn_limit_s(&zams, opts.dx_max) / YEAR).clamp(MIN_DT_YR, 1e6);
        Self { model: zams, dt_yr: dt, steps: 0, opts, r_zams, pre_ms: false, finished: None }
    }

    /// Start evolving from a pre-main-sequence model (plan 9.4; see
    /// [`crate::structure::solve::solve_pre_main_sequence`]). The first time
    /// step is [`PRE_MS_FIRST_STEP`] × t_KH, t_KH = G M²/(R L). Age 0 is the
    /// start of the contraction. The ZAMS radius of the run (for the red-giant
    /// label) is that of the first model with L_nuc/L ≥ [`ZAMS_NUCLEAR_FRACTION`].
    pub fn pre_main_sequence(mut start: StarModel, opts: EvolutionOptions) -> Self {
        start.globals.age_yr = 0.0;
        start.globals.phase = Phase::PreMainSequence;
        start.globals.run = Some(RunTotals::start(&start.globals));
        start.globals.mdot_msun_yr = wind_mdot(&opts.wind, &start);
        start_modes(&mut start, &opts);
        let dt = (PRE_MS_FIRST_STEP * kelvin_helmholtz_yr(&start)).max(MIN_DT_YR);
        let r = start.globals.radius;
        Self { model: start, dt_yr: dt, steps: 0, opts, r_zams: r, pre_ms: true, finished: None }
    }

    /// Whether the run is still on the pre-main sequence.
    pub fn on_pre_main_sequence(&self) -> bool {
        self.pre_ms
    }

    /// Continue an earlier run from its latest model.
    pub fn resume(mut model: StarModel, dt_yr: f64, r_zams: f64, opts: EvolutionOptions) -> Self {
        if model.globals.run.is_none() {
            model.globals.run = Some(RunTotals::start(&model.globals));
        }
        model.globals.mdot_msun_yr = wind_mdot(&opts.wind, &model);
        let pre_ms = model.globals.phase == Phase::PreMainSequence;
        Self { model, dt_yr: dt_yr.max(MIN_DT_YR), steps: 0, opts, r_zams, pre_ms, finished: None }
    }

    pub fn r_zams(&self) -> f64 {
        self.r_zams
    }

    fn stop_reason(&self) -> Option<String> {
        let g = &self.model.globals;
        if self.steps >= self.opts.max_steps {
            return Some(format!("reached the limit of {} steps", self.opts.max_steps));
        }
        if g.age_yr >= self.opts.max_age_yr * (1.0 - 1e-9) {
            return Some(format!("reached the age limit of {:.1} Gyr", self.opts.max_age_yr / 1e9));
        }
        let m_min = StarParams::MASS_RANGE.0;
        if g.mass < m_min * (1.0 + 1e-9) && g.mdot_msun_yr < 0.0 {
            return Some(format!("the wind reduced the mass to {m_min} M☉, the lower limit of the model"));
        }
        match self.opts.stop {
            StopCondition::EndOfMainSequence if g.x_c < X_EXHAUSTED => {
                Some("central hydrogen exhausted: end of the main sequence".into())
            }
            StopCondition::Zams if !self.pre_ms => Some("arrived on the zero-age main sequence".into()),
            StopCondition::Age(a) if g.age_yr >= a * (1.0 - 1e-9) => {
                Some(format!("reached the target age of {}", fmt_age(a)))
            }
            StopCondition::AsFarAsPossible if g.teff < 2600.0 => {
                Some("T_eff dropped below 2600 K, outside the range of the analytic opacities".into())
            }
            StopCondition::AsFarAsPossible if g.tc > 3e8 => Some("central temperature above 3 × 10⁸ K".into()),
            _ => None,
        }
    }

    /// Stop of "as far as possible" runs in a degenerate core (η_c > 1). With
    /// the red-giant core physics of stage 5 (Fermi–Dirac EOS, conduction,
    /// neutrinos, all-regime screening; [`Physics::red_giant_core`]) the run
    /// goes on up the red-giant branch and stops at helium ignition,
    /// L_He ≥ [`HELIUM_IGNITION_LSUN`]. With any piece missing it stops as soon
    /// as the core is degenerate.
    fn degenerate_core_stop(&self, physics: &Physics) -> Option<String> {
        let g = &self.model.globals;
        if self.opts.stop != StopCondition::AsFarAsPossible
            || !physics.eos.degenerate_electrons()
            || !(g.eta_c > DEGENERATE_CORE_ETA)
        {
            return None;
        }
        if !physics.red_giant_core() {
            return Some(format!(
                "the core became degenerate (η_c = {:.1} > {DEGENERATE_CORE_ETA}): red-giant core physics (conduction, \
                 thermal neutrinos) is not all switched on",
                g.eta_c
            ));
        }
        let l_he = helium_luminosity_lsun(&self.model);
        (l_he >= HELIUM_IGNITION_LSUN).then(|| {
            format!(
                "helium ignited in the degenerate core (L_He = {l_he:.0} L☉, η_c = {:.1}, M_He-core = {:.3} M☉): \
                 the helium flash is not modelled",
                g.eta_c,
                g.he_core_q * g.mass
            )
        })
    }

    /// Advance by one time step (with retries at smaller Δt if needed).
    pub fn step(&mut self, physics: &Physics, ctl: &mut dyn SolveControl) -> Result<EvolutionStep, SolveError> {
        if let Some(r) = &self.finished {
            return Ok(EvolutionStep::Finished(r.clone()));
        }
        if let Some(r) = self.stop_reason() {
            self.finished = Some(r.clone());
            return Ok(EvolutionStep::Finished(r));
        }
        if let Some(r) = self.degenerate_core_stop(physics) {
            self.finished = Some(r.clone());
            return Ok(EvolutionStep::Finished(r));
        }
        let old = &self.model;
        let age = old.globals.age_yr;
        let mass_old = old.globals.mass;
        let mdot = wind_mdot(&self.opts.wind, old);
        let mut dt = self
            .dt_yr
            .min(burn_limit_s(old, self.opts.dx_max) / YEAR)
            .min(wind_limit_yr(mass_old, mdot, self.opts.dm_max))
            .max(MIN_DT_YR);
        let target_age = match self.opts.stop {
            StopCondition::Age(a) => a.min(self.opts.max_age_yr),
            _ => self.opts.max_age_yr,
        };
        dt = dt.min(target_age - age).max(1e-6);

        // Re-normalise the luminosity unknown to the current luminosity.
        let l_scale = old.globals.luminosity * L_SUN;
        let mut y0 = old.solution.clone();
        for k in 0..old.profile.len() {
            y0[k * NVAR + I_L] *= old.l_scale / l_scale;
        }
        let ln_p: Vec<f64> = (0..old.profile.len()).map(|k| old.solution[k * NVAR + I_LNP]).collect();
        let ln_t: Vec<f64> = (0..old.profile.len()).map(|k| old.solution[k * NVAR + I_LNT]).collect();
        // The mesh of this step (the old one without remeshing).
        let q_old = &old.profile.q;
        let q_new = match &self.opts.remesh {
            Some(o) => refine_mesh(old, &make_mesh(old.params.n_points), o),
            None => q_old.clone(),
        };
        let remeshed = q_new != *q_old;
        // The old solution on the new mesh: the starting guess, and the
        // reference of the structural change per step.
        let (y_old, y0) = if remeshed {
            (remap(q_old, &old.solution, NVAR, &q_new), remap(q_old, &y0, NVAR, &q_new))
        } else {
            (old.solution.clone(), y0)
        };

        let mut attempts = 0;
        loop {
            attempts += 1;
            // The wind: explicit, with the rate of the previous model; never
            // below the lower mass limit of the model.
            let mass_new = (mass_old + mdot * dt).max(StarParams::MASS_RANGE.0.min(mass_old));
            let comps_burnt = advance_composition(old, dt * YEAR);
            let mut j = advance_rotation(old, dt * YEAR);
            let (mut comps, mut prev) = if mass_new != mass_old {
                if !j.is_empty() {
                    j = remap_fixed_mass(q_old, &j, 1, mass_old, mass_new);
                }
                at_fixed_mass(q_old, &comps_burnt, &ln_p, &ln_t, mass_old, mass_new, dt * YEAR, old.params.f_cno)
            } else {
                (comps_burnt.clone(), PrevStep { ln_p: ln_p.clone(), ln_t: ln_t.clone(), dt: dt * YEAR })
            };
            if remeshed {
                let m_old: Vec<f64> = q_old.iter().map(|q| q * mass_new).collect();
                let m_new: Vec<f64> = q_new.iter().map(|q| q * mass_new).collect();
                comps = remap_composition(&m_old, &comps, &m_new, old.params.f_cno);
                if !j.is_empty() {
                    j = remap_conservative(&m_old, &j, &m_new);
                }
                let pt: Vec<f64> = prev.ln_p.iter().zip(&prev.ln_t).flat_map(|(p, t)| [*p, *t]).collect();
                let pt = remap(q_old, &pt, 2, &q_new);
                prev.ln_p = pt.iter().step_by(2).copied().collect();
                prev.ln_t = pt.iter().skip(1).step_by(2).copied().collect();
            }
            let opts = NewtonOptions { max_iter: 40, tol: 1e-8 };
            match solve_structure_rotating(
                &old.params,
                mass_new,
                physics,
                &q_new,
                comps,
                Some(prev),
                j,
                y0.clone(),
                l_scale,
                opts,
                ctl,
            ) {
                Ok(mut m) => {
                    let change = max_change(&y_old, old.globals.luminosity, &m);
                    if change > self.opts.reject_factor * self.opts.dlog_target && dt > MIN_DT_YR && attempts < 12 {
                        dt *= 0.5;
                        continue;
                    }
                    m.globals.age_yr = age + dt;
                    m.globals.phase = if self.pre_ms {
                        if nuclear_fraction(&m) >= ZAMS_NUCLEAR_FRACTION {
                            self.pre_ms = false;
                            self.r_zams = m.globals.radius;
                            Phase::Zams
                        } else {
                            Phase::PreMainSequence
                        }
                    } else {
                        classify(&m, self.r_zams)
                    };
                    m.globals.run = Some(accumulate_run(old, &m, &comps_burnt, physics, dt * YEAR));
                    m.globals.mdot_msun_yr = wind_mdot(&self.opts.wind, &m);
                    if self.opts.pulsation {
                        m.pulsation = pulsation::fundamental_mode(&m, old.pulsation.as_ref()).ok();
                        m.overtones = overtone_modes(&m, self.opts.overtones, &old.overtones);
                    }
                    let grow = (self.opts.dlog_target / change.max(1e-9)).clamp(0.5, 2.0);
                    self.dt_yr = dt * grow;
                    self.steps += 1;
                    self.model = m;
                    return Ok(EvolutionStep::Advanced { dt_yr: dt, attempts });
                }
                Err(SolveError::Cancelled) => return Err(SolveError::Cancelled),
                Err(e) => {
                    dt /= 3.0;
                    if dt < MIN_DT_YR || attempts >= 12 {
                        let reason = format!("the solver could not continue ({e})");
                        self.finished = Some(reason.clone());
                        return Ok(EvolutionStep::Finished(reason));
                    }
                }
            }
        }
    }
}

/// Composition (after the composition step, on the old star's mesh) and the
/// previous model's ln P, ln T, interpolated to the points m_k = q_k M_new of
/// a star whose mass changed from `mass_old` to `mass_new`, at fixed m.
#[allow(clippy::too_many_arguments)]
fn at_fixed_mass(
    q: &[f64],
    comps: &[Composition],
    ln_p: &[f64],
    ln_t: &[f64],
    mass_old: f64,
    mass_new: f64,
    dt_s: f64,
    f_cno: f64,
) -> (Vec<Composition>, PrevStep) {
    let v: Vec<f64> = comps.iter().flat_map(|c| [c.x, c.y, c.z, c.x_c, c.x_o]).collect();
    let v = remap_fixed_mass(q, &v, 5, mass_old, mass_new);
    let comps = v.chunks(5).map(|c| normalised(c[0], c[1], c[2], c[3], c[4], f_cno)).collect();
    let pt: Vec<f64> = ln_p.iter().zip(ln_t).flat_map(|(p, t)| [*p, *t]).collect();
    let pt = remap_fixed_mass(q, &pt, 2, mass_old, mass_new);
    let prev = PrevStep {
        ln_p: pt.iter().step_by(2).copied().collect(),
        ln_t: pt.iter().skip(1).step_by(2).copied().collect(),
        dt: dt_s,
    };
    (comps, prev)
}

/// The fundamental mode and the first `overtones` overtones of the first
/// model of a run, where not already computed.
fn start_modes(model: &mut StarModel, opts: &EvolutionOptions) {
    if !opts.pulsation {
        return;
    }
    if model.pulsation.is_none() {
        model.pulsation = pulsation::fundamental_mode(model, None).ok();
    }
    if model.overtones.len() < opts.overtones {
        model.overtones = overtone_modes(model, opts.overtones, &[]);
    }
}

/// Overtones 1..=`count` of a model, each warm-started from the same overtone
/// of the previous model when the mesh is the same (`None` where not found).
pub fn overtone_modes(
    model: &StarModel,
    count: usize,
    previous: &[Option<pulsation::RadialMode>],
) -> Vec<Option<pulsation::RadialMode>> {
    (1..=count).map(|n| pulsation::radial_mode(model, n, previous.get(n - 1).and_then(Option::as_ref)).ok()).collect()
}

/// Kelvin–Helmholtz time t_KH = G M²/(R L) of a model [yr].
pub fn kelvin_helmholtz_yr(model: &StarModel) -> f64 {
    let g = &model.globals;
    let (m, r) = (g.mass * crate::constants::M_SUN, g.radius * crate::constants::R_SUN);
    G * m * m / (r * g.luminosity * L_SUN) / YEAR
}

/// Nuclear fraction of the luminosity, (L_nuc − L_ν)/L.
pub fn nuclear_fraction(model: &StarModel) -> f64 {
    let g = &model.globals;
    (g.e_nuc - g.e_nu) / (g.luminosity * L_SUN)
}

/// Helium-burning luminosity (triple-α + ¹²C(α,γ)) of a model [L☉].
pub fn helium_luminosity_lsun(model: &StarModel) -> f64 {
    let g = &model.globals;
    g.e_nuc * (g.frac_3a + g.frac_ca) / L_SUN
}

/// Human-readable age.
pub fn fmt_age(yr: f64) -> String {
    if yr >= 1e9 {
        format!("{:.3} Gyr", yr / 1e9)
    } else if yr >= 1e6 {
        format!("{:.2} Myr", yr / 1e6)
    } else if yr >= 1e3 {
        format!("{:.1} kyr", yr / 1e3)
    } else {
        format!("{yr:.0} yr")
    }
}

/// Mass associated with each mesh point (half of each neighbouring interval).
pub(crate) fn point_masses(m: &[f64]) -> Vec<f64> {
    let n = m.len();
    (0..n)
        .map(|k| {
            let lo = if k == 0 { 0.0 } else { 0.5 * (m[k] + m[k - 1]) };
            let hi = if k + 1 == n { m[k] } else { 0.5 * (m[k] + m[k + 1]) };
            (hi - lo).max(0.0)
        })
        .collect()
}

/// Consumption rates per point [s⁻¹].
#[derive(Clone, Debug, Default)]
pub struct BurningRates {
    /// Hydrogen, ε_pp/Q_pp^eff + ε_CNO/Q_CNO.
    pub h: Vec<f64>,
    /// Helium by the triple-α reaction, ε_3α/Q_He (= carbon production).
    pub he: Vec<f64>,
    /// Carbon by ¹²C(α,γ)¹⁶O, ε_Cα/Q_Cα.
    pub c: Vec<f64>,
}

/// Consumption rates per point, each averaged over every mixed zone, which
/// burns as one unit.
pub fn burning_rates(model: &StarModel) -> BurningRates {
    let p = &model.profile;
    let n = p.len();
    let mut r = BurningRates {
        h: (0..n).map(|k| p.eps_pp[k] / q_pp_eff(p.phi_at(k)) + p.eps_cno[k] / Q_CNO).collect(),
        he: p.eps_3a.iter().map(|e| e / Q_HE).collect(),
        c: (0..n).map(|k| p.eps_ca_at(k) / Q_C_ALPHA).collect(),
    };
    let dm = point_masses(&p.m);
    for (a, b) in mixed_runs(model) {
        let mass: f64 = dm[a..=b].iter().sum::<f64>().max(f64::MIN_POSITIVE);
        for rate in [&mut r.h, &mut r.he, &mut r.c] {
            let avg = (a..=b).map(|k| rate[k] * dm[k]).sum::<f64>() / mass;
            rate[a..=b].iter_mut().for_each(|v| *v = avg);
        }
    }
    r
}

/// Largest change of a mass fraction allowed in one step: min(dx_max, max(0.3 v, 10⁻⁵)).
fn fraction_limit(v: f64, dx_max: f64) -> f64 {
    dx_max.min((0.3 * v).max(1e-5))
}

/// Largest time step [s] keeping the hydrogen, helium and carbon consumption
/// per shell within limits.
fn burn_limit_s(model: &StarModel, dx_max: f64) -> f64 {
    let r = burning_rates(model);
    let p = &model.profile;
    let x_c: Vec<f64> = (0..p.len()).map(|k| p.c_o_at(k).0).collect();
    let limit = |rates: &[f64], v: &[f64]| {
        rates
            .iter()
            .zip(v)
            .filter(|(rate, v)| **rate > 0.0 && **v > 1e-8)
            .map(|(rate, v)| fraction_limit(*v, dx_max) / rate)
            .fold(f64::INFINITY, f64::min)
    };
    limit(&r.h, &p.x).min(limit(&r.he, &p.y)).min(limit(&r.c, &x_c))
}

/// ∫X_C dm and ∫X_O dm of the produced carbon and oxygen [g].
pub fn carbon_oxygen_mass(model: &StarModel) -> [f64; 2] {
    let p = &model.profile;
    let dm = point_masses(&p.m);
    (0..p.len()).fold([0.0, 0.0], |acc, k| {
        let (c, o) = p.c_o_at(k);
        [acc[0] + dm[k] * c, acc[1] + dm[k] * o]
    })
}

/// ∫X dm with the point masses of the composition step [g].
pub fn hydrogen_mass(model: &StarModel) -> f64 {
    let p = &model.profile;
    point_masses(&p.m).iter().zip(&p.x).map(|(dm, x)| dm * x).sum()
}

/// Effective energy per gram of hydrogen burnt in a model [erg g⁻¹]: the
/// hydrogen-burning power over the hydrogen consumption rate.
pub fn q_h_eff(model: &StarModel) -> f64 {
    let p = &model.profile;
    let dm = point_masses(&p.m);
    let h = burning_rates(model).h;
    let power: f64 = (0..p.len()).map(|k| dm[k] * (p.eps_pp[k] + p.eps_cno[k])).sum();
    let rate: f64 = (0..p.len()).map(|k| dm[k] * h[k]).sum();
    if rate > 0.0 { power / rate } else { Q_PP_I }
}

/// Totals of the run after the step from `old` to `new` (time step `dt_s`,
/// composition `comps` after the composition step, on the old model's mesh).
fn accumulate_run(old: &StarModel, new: &StarModel, comps: &[Composition], physics: &Physics, dt_s: f64) -> RunTotals {
    let mut run = old.globals.run.unwrap_or_else(|| RunTotals::start(&old.globals));
    run.l_dt += new.globals.luminosity * L_SUN * dt_s;
    run.nuc_dt += new.globals.e_nuc * dt_s;
    run.nu_dt += new.globals.e_nu * dt_s;
    // Mass removed by the wind: the old layers between M_new and M_old.
    let lost = (old.mass_g() - new.mass_g()).max(0.0);
    let p = &old.profile;
    let n = p.len();
    let mut wind_hydrogen = 0.0;
    if lost > 0.0 {
        let x_s = p.x[n - 1];
        wind_hydrogen = x_s * lost;
        let e: Vec<f64> = (0..n)
            .map(|k| {
                let c = p.composition_at(k, old.params.f_cno);
                // Rotational kinetic energy ½ jΩ of the shell (plan 5.2).
                let e_rot = 0.5 * p.j_at(k) * p.omega.get(k).copied().unwrap_or(0.0);
                physics.eos.eval(p.p[k], p.t[k], &c).u - G * p.m[k] / p.r[k] + e_rot
            })
            .collect();
        run.wind_mass += lost;
        run.wind_hydrogen += wind_hydrogen;
        run.wind_energy += outer_integral(&p.m, &e, new.mass_g());
    }
    // Hydrogen burnt: the loss of ∫X dm less what the wind carried off.
    run.fuel += (hydrogen_mass(old) - hydrogen_mass(new) - wind_hydrogen) * q_h_eff(old);
    // Helium burning, per channel (plan 9.5): oxygen made is (4/3) × carbon
    // burnt by ¹²C(α,γ); carbon made by triple-α is the gain of ∫X_C dm plus
    // the carbon turned into oxygen. The wind carries the surface values.
    let (c_s, o_s) = p.c_o_at(n - 1);
    let [c_old, o_old] = carbon_oxygen_mass(old);
    let [c_new, o_new] = carbon_oxygen_mass(new);
    let oxygen_made = o_new - o_old + o_s * lost;
    let carbon_made = c_new - c_old + c_s * lost + 0.75 * oxygen_made;
    run.fuel_3a += carbon_made * Q_HE;
    run.fuel_ca += 0.75 * oxygen_made * Q_C_ALPHA;
    let g = &new.globals;
    run.nuc_dt_h += g.e_nuc * (g.frac_pp + g.frac_cno) * dt_s;
    // The helium channels integrate the rates the composition step used (those
    // of the previous model): ε_Cα grows with X_C by up to 10% per step, and
    // the rates of the new model would leave a lag of several per cent.
    let g_old = &old.globals;
    run.nuc_dt_3a += g_old.e_nuc * g_old.frac_3a * dt_s;
    run.nuc_dt_ca += g_old.e_nuc * g_old.frac_ca * dt_s;
    // Composition term of ε_grav, −(∂h/∂X_i)_{P,T} dX_i/dt, evaluated at the
    // previous (P, T): Σ Δm [h(P, T, X_new) − h(P, T, X_old)], h = u + P/ρ.
    let dm = point_masses(&p.m);
    let h = |k: usize, c: &Composition| {
        let s = physics.eos.eval(p.p[k], p.t[k], c);
        s.u + p.p[k] / s.rho
    };
    run.comp_term += (0..p.len())
        .map(|k| {
            let c_old = p.composition_at(k, old.params.f_cno);
            dm[k] * (h(k, &comps[k]) - h(k, &c_old))
        })
        .sum::<f64>();
    run.max_screening = run.max_screening.max(new.globals.screening.max_exponent);
    run
}

/// Index ranges [a, b] of consecutive convective points.
fn convective_runs(conv: &[bool]) -> Vec<(usize, usize)> {
    let mut runs = Vec::new();
    let mut start = None;
    for (k, &c) in conv.iter().enumerate() {
        match (c, start) {
            (true, None) => start = Some(k),
            (false, Some(a)) => {
                runs.push((a, k - 1));
                start = None;
            }
            _ => {}
        }
    }
    if let Some(a) = start {
        runs.push((a, conv.len() - 1));
    }
    runs
}

/// Extent of the step-overshoot region above a convective core.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CoreOvershoot {
    /// Schwarzschild boundary of the core [cm].
    pub r_cc: f64,
    /// Outer edge of the mixed region, r_cc + α_ov min(H_P(r_cc), r_cc) [cm].
    pub r_ov: f64,
    /// m/M at `r_ov` (linear interpolation in r).
    pub q_ov: f64,
    /// Last mesh point with r ≤ r_ov: the mixed run is 0..=k_ov.
    pub k_ov: usize,
}

/// Step overshoot of a convective core that starts at the centre, for
/// α_ov > 0. `None` without a convective core or with α_ov = 0.
///
/// H_P(r_cc) is interpolated linearly in r between the two mesh points around
/// the boundary; min(H_P, r_cc) keeps the extension finite for small cores.
pub fn core_overshoot(p: &Profile, zones: &[ConvectiveZone], alpha_ov: f64) -> Option<CoreOvershoot> {
    if !(alpha_ov > 0.0) || p.is_empty() || !p.convective[0] {
        return None;
    }
    let n = p.len();
    let radius = p.r[n - 1];
    let core = zones.first().filter(|z| z.q_inner <= p.q[0])?;
    let r_cc = core.r_outer * radius;
    let at = |v: &[f64], r: f64| -> f64 {
        let i = p.r.partition_point(|&x| x < r).clamp(1, n - 1);
        let w = ((r - p.r[i - 1]) / (p.r[i] - p.r[i - 1])).clamp(0.0, 1.0);
        v[i - 1] + w * (v[i] - v[i - 1])
    };
    let hp = at(&p.hp, r_cc);
    let r_ov = (r_cc + alpha_ov * hp.min(r_cc)).min(radius);
    let last_conv = p.convective.iter().take_while(|&&c| c).count() - 1;
    let k_ov = p.r.partition_point(|&r| r <= r_ov).saturating_sub(1).max(last_conv);
    Some(CoreOvershoot { r_cc, r_ov, q_ov: at(&p.q, r_ov), k_ov })
}

/// Index ranges [a, b] mixed as one unit: the convective runs, with a
/// convective core extended by step overshoot (runs it reaches are merged).
pub(crate) fn mixed_runs(model: &StarModel) -> Vec<(usize, usize)> {
    let p = &model.profile;
    let mut runs = convective_runs(&super::mixing::mixing_flags(p, &model.params));
    if let Some(ov) = core_overshoot(p, &model.zones, model.params.alpha_ov)
        && runs.first().is_some_and(|r| r.0 == 0)
    {
        let mut b = runs[0].1.max(ov.k_ov);
        let mut i = 1;
        while i < runs.len() && runs[i].0 <= b + 1 {
            b = b.max(runs[i].1);
            i += 1;
        }
        runs.splice(0..i, [(0, b)]);
    }
    runs
}

/// Mix, then burn for Δt [s]. Mixing is instant (every mixed zone, a
/// convective core including its overshoot region, takes its mass average) or,
/// if any option of [`super::model::MixingParams`] is on, the diffusion step of
/// [`super::mixing`]. A mixed zone burns as one unit at its mass-averaged rate,
/// and no point burns more than it contains.
pub fn advance_composition(model: &StarModel, dt_s: f64) -> Vec<Composition> {
    if model.params.mixing.diffusive() {
        let c = super::mixing::coefficients(&model.profile, &model.zones, &model.params);
        let mixed = super::mixing::diffuse(&model.profile, &model.params, &c.d, dt_s);
        burn(model, mixed, dt_s)
    } else {
        burn(model, instant_mixing(model), dt_s)
    }
}

/// Every mixed zone of `model` mixed to its mass average (no burning).
pub fn instant_mixing(model: &StarModel) -> Vec<Composition> {
    let p = &model.profile;
    let n = p.len();
    let (mut x, mut y, mut z) = (p.x.clone(), p.y.clone(), p.z.clone());
    let (mut xc, mut xo): (Vec<f64>, Vec<f64>) = (0..n).map(|k| p.c_o_at(k)).unzip();
    let dm = point_masses(&p.m);
    for (a, b) in mixed_runs(model) {
        let mass: f64 = dm[a..=b].iter().sum::<f64>().max(f64::MIN_POSITIVE);
        for v in [&mut x, &mut y, &mut z, &mut xc, &mut xo] {
            let avg = (a..=b).map(|k| v[k] * dm[k]).sum::<f64>() / mass;
            v[a..=b].iter_mut().for_each(|e| *e = avg);
        }
    }
    let f_cno = model.params.f_cno;
    (0..n).map(|k| normalised(x[k], y[k], z[k], xc[k], xo[k], f_cno)).collect()
}

/// Specific angular momentum after the mixing step of Δt [s] (plan 5.2):
/// solid rotation of every mixed zone with instant mixing, diffusion of Ω with
/// the viscosity ν otherwise. Empty for a non-rotating model.
pub fn advance_rotation(model: &StarModel, dt_s: f64) -> Vec<f64> {
    let p = &model.profile;
    if !p.rotating() {
        return Vec::new();
    }
    if model.params.mixing.diffusive() {
        let c = super::mixing::coefficients(p, &model.zones, &model.params);
        super::mixing::transport_j(p, &c.nu, dt_s)
    } else {
        super::mixing::solid_runs(p, &mixed_runs(model))
    }
}

/// Burn the mixed composition `mixed` of `model` for Δt [s].
fn burn(model: &StarModel, mixed: Vec<Composition>, dt_s: f64) -> Vec<Composition> {
    let n = mixed.len();
    let mut x: Vec<f64> = mixed.iter().map(|c| c.x).collect();
    let mut y: Vec<f64> = mixed.iter().map(|c| c.y).collect();
    let z: Vec<f64> = mixed.iter().map(|c| c.z).collect();
    let mut xc: Vec<f64> = mixed.iter().map(|c| c.x_c).collect();
    let mut xo: Vec<f64> = mixed.iter().map(|c| c.x_o).collect();
    let r = burning_rates(model);
    for k in 0..n {
        let burnt_h = (r.h[k] * dt_s).min(x[k]).max(0.0);
        x[k] -= burnt_h;
        y[k] += burnt_h;
        let burnt_he = (r.he[k] * dt_s).min(y[k]).max(0.0);
        y[k] -= burnt_he;
        xc[k] += burnt_he;
        // ¹²C + α → ¹⁶O: a gram of carbon takes ⅓ g of helium.
        let burnt_c = (r.c[k] * dt_s).min(xc[k]).min(3.0 * y[k]).max(0.0);
        xc[k] -= burnt_c;
        y[k] -= burnt_c / 3.0;
        xo[k] += 4.0 / 3.0 * burnt_c;
    }
    let f_cno = model.params.f_cno;
    (0..n).map(|k| normalised(x[k], y[k], z[k], xc[k], xo[k], f_cno)).collect()
}

/// Composition from (possibly slightly unnormalised) mass fractions, scaled
/// to sum to 1, with the CNO catalysts f_CNO Z₀ + X_C.
pub(crate) fn normalised(x: f64, y: f64, z: f64, x_c: f64, x_o: f64, f_cno: f64) -> Composition {
    let v = [x, y, z, x_c, x_o].map(|v| v.max(0.0));
    let s: f64 = v.iter().sum();
    let [x, y, z, x_c, x_o] = v.map(|v| v / s);
    Composition { x, y, z, x_cno: Composition::cno_catalysts(f_cno, z, x_c), x_c, x_o }
}

/// Largest change of ln r, ln P, ln T over the star, and of ln L at the
/// surface, from the old solution `y_old` (on the new model's mesh) and
/// luminosity `l_old` to the new model `b`.
fn max_change(y_old: &[f64], l_old: f64, b: &StarModel) -> f64 {
    let mut d: f64 = 0.0;
    for k in 0..b.profile.len() {
        for j in [I_LNR, I_LNP, I_LNT] {
            d = d.max((b.solution[k * NVAR + j] - y_old[k * NVAR + j]).abs());
        }
    }
    d.max((b.globals.luminosity / l_old).ln().abs())
}

/// Evolutionary phase from the model's state.
pub fn classify(m: &StarModel, r_zams: f64) -> Phase {
    let g = &m.globals;
    if g.frac_3a > 0.1 {
        Phase::CoreHelium
    } else if g.x_c >= X_EXHAUSTED {
        if g.age_yr > 0.0 { Phase::MainSequence } else { Phase::Zams }
    } else if g.radius > 5.0 * r_zams && g.teff < 5000.0 {
        Phase::RedGiant
    } else {
        Phase::ShellHydrogen
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{NoControl, StarParams, solve_model};

    fn sun() -> StarModel {
        solve_model(&StarParams { n_points: 300, ..StarParams::sun() }, &Physics::analytic(), None, &mut NoControl)
            .unwrap()
    }

    /// Plan 1.2: wherever ε_3α > 0 the helium consumption limits the step.
    #[test]
    fn helium_burning_gets_a_finite_limit() {
        let mut m = sun();
        let n = m.profile.len();
        m.profile.eps_pp = vec![0.0; n];
        m.profile.eps_cno = vec![0.0; n];
        m.profile.eps_3a = vec![0.0; n];
        assert_eq!(burn_limit_s(&m, 0.01), f64::INFINITY);
        m.profile.eps_3a[0] = 1e3;
        let limit = burn_limit_s(&m, 0.01);
        assert!(limit.is_finite() && limit > 0.0);
        // ΔY = min(0.01, 0.3 Y) at the rate ε_3α / Q_He.
        let expected = 0.01 / (1e3 / Q_HE);
        assert!((limit / expected - 1.0).abs() < 1e-12, "{limit} vs {expected}");
    }

    /// Plan 1.1: a mixed zone burns at its averaged rate and stays uniform; the
    /// hydrogen removed equals the averaged rate times Δt.
    #[test]
    fn mixed_zone_burns_as_one_unit() {
        let p = StarParams { mass: 3.0, n_points: 300, ..StarParams::sun() };
        let m = solve_model(&p, &Physics::analytic(), None, &mut NoControl).unwrap();
        let runs = mixed_runs(&m);
        let (a, b) = runs[0];
        assert_eq!(a, 0);
        let h = burning_rates(&m).h;
        let dt = 0.5 * m.profile.x[0] / h[0];
        let comps = advance_composition(&m, dt);
        for k in a..=b {
            assert!((comps[k].x - comps[0].x).abs() < 1e-15);
        }
        assert!((comps[0].x - (m.profile.x[0] - h[0] * dt)).abs() < 1e-12);
        // A step that would burn more than the zone holds empties it, uniformly.
        let comps = advance_composition(&m, 3.0 * dt);
        assert!((a..=b).all(|k| comps[k].x == 0.0));
    }
}
