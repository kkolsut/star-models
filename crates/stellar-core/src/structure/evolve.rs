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
use crate::composition::{Composition, N_VALUES};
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
    /// Stop when core helium burning is over (Y_c < 10⁻³ after helium
    /// burning in the core; plan P.8).
    EndOfCoreHelium,
    /// Stop at the first thermal pulse on the AGB (plan P.8).
    FirstThermalPulse,
    /// Stop at carbon ignition, T_c ≥ [`CARBON_IGNITION_TC`] (plan P.8).
    CarbonIgnition,
}

/// What a run does at helium ignition in a degenerate core (plan P.10).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum FlashTreatment {
    /// Stop there (stage 5; the default).
    #[default]
    Stop,
    /// Follow the flash hydrostatically with small time steps (plan P.10).
    Follow,
}

/// Central temperature taken as carbon ignition [K] (plan P.8; no carbon
/// burning is modelled, so the run stops there).
pub const CARBON_IGNITION_TC: f64 = 6e8;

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
    /// Energy form of ε_grav, −du/dt − P d(1/ρ)/dt, which includes the
    /// composition term (plan P.5, D17); false: the c_P form −T ds/dt at fixed
    /// composition (the default).
    pub eps_grav_energy: bool,
    /// Time-step limits after the main sequence (plan P.4); ∞ = off (the
    /// default). Largest |Δ ln L_He| per step (where L_He > 10⁻³ L).
    pub dlog_lhe: f64,
    /// Largest change of the helium-core mass per step [M☉].
    pub dm_core_max: f64,
    /// Largest change of the central degeneracy parameter η_c per step.
    pub deta_max: f64,
    /// Smallest time step before the run gives up [yr] (1 yr by default;
    /// flashes need seconds to hours).
    pub min_dt_yr: f64,
    /// Helium ignition in a degenerate core: stop or follow (plan P.10).
    pub helium_flash: FlashTreatment,
    /// Predictive mixing at the edge of a convective core (plan P.9): the
    /// core is extended while the next point would be convective after being
    /// mixed into it; with the diffusion step the extension gets the mean D of
    /// the core. Off by default.
    pub predictive_mixing: bool,
    /// MLT++ (plan P.17): reduce the superadiabatic excess in
    /// radiation-dominated envelopes near the Eddington limit. Off by default
    /// (also in the post-main-sequence options).
    pub mlt_plus_plus: bool,
    /// pp chain with ³He out of equilibrium (plan P.6): the run starts with
    /// X(³He) = [`HE3_INITIAL`] wherever there is hydrogen. Off by default.
    pub he3_network: bool,
    /// The full reaction network (plan P.6, [`crate::physics::network`]): ³He,
    /// the CNO cycle out of equilibrium, ¹⁴N → ²²Ne and ¹⁶O(α,γ)²⁰Ne. Implies
    /// `he3_network`. The run starts with the C, N, O of Z₀ burnt to CN
    /// equilibrium where that takes less than the Kelvin–Helmholtz time
    /// ([`start_network`]). Off by default.
    pub full_network: bool,
    /// Largest consumption of X or Y per step (at the starting rate) in a
    /// burning shell, where the centre is already free of that fuel (plan P.4).
    /// Cells that hold less than this do not limit the step: the network burns
    /// them implicitly. The hydrogen shell is burnt in the frame of the moving
    /// shell, so 0.5 is accurate: L at a given age within 0.04% of steps six
    /// times shorter (1 M☉, L = 135 L☉). `None` (the
    /// default): `dx_max` and 30% of the local value everywhere, which on the
    /// red-giant branch ties the step to the traces of hydrogen at the inner
    /// edge of the shell. Needs `full_network`.
    pub dx_shell_max: Option<f64>,
    /// `dlog_target` once the centre has run out of hydrogen (plan P.4). A thin
    /// shell sweeps outward through the mesh, so ln P and ln T at the points it
    /// passes change by much more than the star does. `None`: `dlog_target`.
    pub dlog_target_post_ms: Option<f64>,
    /// Staggered form of the energy equation (luminosity at cell faces; module
    /// docs of [`super::equations`]), without which a helium flash cannot be
    /// followed (plan P.10). Off by default.
    pub staggered: bool,
}

/// Initial ³He mass fraction of network runs (plan P.6): protosolar ³He plus
/// the deuterium burnt to ³He before the ZAMS, about 3.4×10⁻⁵ + 4.2×10⁻⁵
/// (³He/⁴He ≈ 1.66×10⁻⁴ and D/H ≈ 2×10⁻⁵ by number, quoted from memory
/// **[check source]**). The core reaches its equilibrium value within a few
/// Myr whatever the start.
pub const HE3_INITIAL: f64 = 7.6e-5;

/// Set the initial metals of a run with the full network (plan P.6) on a
/// model that does not carry them yet.
///
/// Unburnt gas has the GN93 shares of C, N, O (scaled to f_CNO Z₀) and Ne. On
/// its way to the ZAMS a star burns ¹²C to ¹⁴N where that is fast; a ZAMS model
/// started with unburnt ¹²C in its centre would release this energy in the
/// first steps. So each point with hydrogen (each convective zone as a unit)
/// converts ¹²C into ¹⁴N, nucleus by nucleus, by the factor
/// exp(−t_KH/τ(¹²C)); the hydrogen this takes (up to 6×10⁻⁴ in X) is
/// neglected. A model past the main sequence (X = 0 somewhere) gets the CN
/// (O unchanged) of its helium layers as ¹⁴N; carbon and oxygen made by helium
/// burning are added.
pub fn start_network(model: &mut StarModel, physics: &Physics) {
    use crate::physics::network;
    let p = &model.profile;
    if p.net.iter().any(|v| v.iter().any(|x| *x > 0.0)) {
        return;
    }
    let n = p.len();
    let f_cno = model.params.f_cno;
    let t_kh = kelvin_helmholtz_yr(model) * YEAR;
    let start: Vec<[f64; 5]> = (0..n).map(|k| network::initial_metals(p.z[k], f_cno)).collect();
    // ¹²C destruction rate per ¹²C nucleus [s⁻¹].
    let mut rate: Vec<f64> = (0..n)
        .map(|k| {
            let c = Composition { net: start[k], ..p.composition_at(k, f_cno) };
            let l = physics.nuclear.network_coefficients(p.rho[k], p.t[k], screening_eta(model, physics, k), &c);
            l.map_or(0.0, |l| l[3] * p.x[k] * 12.0 * crate::constants::M_U)
        })
        .collect();
    let dm = point_masses(&p.m);
    for (a, b) in mixed_runs(model) {
        let mass: f64 = dm[a..=b].iter().sum::<f64>().max(f64::MIN_POSITIVE);
        let avg = (a..=b).map(|k| rate[k] * dm[k]).sum::<f64>() / mass;
        rate[a..=b].iter_mut().for_each(|v| *v = avg);
    }
    let net = (0..n)
        .map(|k| {
            let mut m = start[k];
            let left = if p.x[k] > 0.0 { (-rate[k] * t_kh).exp() } else { 0.0 };
            let burnt = m[0] * (1.0 - left);
            m[0] -= burnt;
            m[1] += burnt * 14.003_074 / 12.0;
            let (c, o) = p.c_o_at(k);
            m[0] += c;
            m[2] += o;
            m
        })
        .collect();
    model.profile.net = net;
}

/// Set the initial ³He of a network run on a model's profile.
fn start_he3(model: &mut StarModel, on: bool) {
    if !on || model.profile.x_he3.iter().any(|v| *v > 0.0) {
        return;
    }
    let p = &mut model.profile;
    p.x_he3 = (0..p.len()).map(|k| if p.x[k] > 0.0 { HE3_INITIAL.min(p.y[k]) } else { 0.0 }).collect();
}

impl EvolutionOptions {
    /// Options for runs past the main sequence (plans P.3, P.4, P.5, P.10):
    /// remeshing for evolved stars, the energy form of ε_grav, the
    /// time-step limits on L_He (0.1 in ln), the helium-core mass
    /// (10⁻³ M☉) and η_c (0.5), steps down to 10⁻⁶ yr, predictive mixing at
    /// the edge of convective cores (plan P.9), and the helium flash followed
    /// instead of stopping there.
    pub fn post_main_sequence(stop: StopCondition) -> Self {
        Self {
            stop,
            remesh: Some(RemeshOptions::evolved()),
            eps_grav_energy: true,
            dlog_lhe: 0.1,
            dm_core_max: 1e-3,
            deta_max: 0.5,
            min_dt_yr: 1e-6,
            helium_flash: FlashTreatment::Follow,
            predictive_mixing: true,
            he3_network: true,
            full_network: true,
            dx_shell_max: Some(0.5),
            dlog_target_post_ms: Some(0.04),
            staggered: true,
            max_steps: 20000,
            ..Self::default()
        }
    }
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
            eps_grav_energy: false,
            dlog_lhe: f64::INFINITY,
            dm_core_max: f64::INFINITY,
            deta_max: f64::INFINITY,
            min_dt_yr: MIN_DT_YR,
            helium_flash: FlashTreatment::Stop,
            predictive_mixing: false,
            mlt_plus_plus: false,
            he3_network: false,
            full_network: false,
            dx_shell_max: None,
            dlog_target_post_ms: None,
            staggered: false,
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
/// Central degeneracy parameter above which helium burning counts as a flash
/// ([`Phase::HeliumFlash`]). Ignition at η_c between 1 and 3 is quiet: a 3 M☉
/// star ignites at η_c ≈ 1.7 without L_He ever exceeding L, a core built up on
/// the red-giant branch of a 1–2 M☉ star at η_c ≳ 10 (measured, plan P.10).
pub const HELIUM_FLASH_ETA: f64 = 3.0;
/// Largest mass of the helium layer above the C/O core, as a fraction of the
/// helium core, for which a helium-shell flash counts as a thermal pulse.
pub const THIN_INTERSHELL: f64 = 0.1;
/// Factor on [`EvolutionOptions::dlog_target_post_ms`] during a helium flash.
pub const FLASH_DLOG_FACTOR: f64 = 3.0;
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
    let p = &model.profile;
    let z = p.z.last().copied().unwrap_or(model.params.z);
    let state = crate::physics::mass_loss::WindState {
        l_lsun: g.luminosity,
        r_rsun: g.radius,
        m_msun: g.mass,
        teff: g.teff,
        z,
        x_surf: p.x.last().copied().unwrap_or(model.params.x),
        y_surf: p.y.last().copied().unwrap_or(1.0 - model.params.x - z),
        agb: g.x_c < X_EXHAUSTED && g.y_c < X_EXHAUSTED,
    };
    wind.mdot_state(&state)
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
    /// Smallest L_He [L☉] since the start of the early AGB, for the
    /// detection of the first thermal pulse (plan P.8).
    agb_lhe_min: f64,
    /// A thermal pulse has occurred.
    pulsing: bool,
    /// The last [`DRIFT_MODELS`] models before the current one, oldest first.
    before: std::collections::VecDeque<Before>,
    /// Why the last failed attempt of the latest step failed (`None`: every
    /// attempt converged), for diagnosis.
    pub last_failure: Option<String>,
    /// Derivatives of the atmosphere, reused from step to step (plan P.1).
    atm_slopes: super::equations::SharedSlopes,
    /// Remeshing hit its limit on the number of points in some step of the
    /// run (plan P.3): burning shells or steps were not resolved as asked.
    pub mesh_capped: bool,
}

/// What is kept of the models before the current one: for the acceleration
/// check (plan P.10) and the drift of ρ and T (plan P.6).
struct Before {
    m: Vec<f64>,
    r: Vec<f64>,
    rho: Vec<f64>,
    t: Vec<f64>,
    age_yr: f64,
}

/// Number of steps over which the drift of ρ and T is measured. Measured over
/// one step it is unstable: T rises too much in one step and falls in the next,
/// ³He follows, and since the extrapolated amount does not shrink with Δt the
/// time-step control cannot damp it (1 M☉ on the main sequence at 4 × 10⁶
/// instead of 10⁸ yr per step).
const DRIFT_MODELS: usize = 5;
/// The drift is used only if it was measured over at least this many times the
/// step it is extrapolated to.
const DRIFT_BASELINE: f64 = 2.0;
/// Largest |Δ ln ρ| and |Δ ln T| by which the burning step extrapolates the state
/// of a point to the end of the step.
const MAX_DRIFT: f64 = 0.1;

/// d ln ρ/dt and d ln T/dt at fixed mass between two models of a run [s⁻¹].
fn drift(before: &Before, now: &StarModel, step_yr: f64) -> Option<Vec<[f64; 2]>> {
    let p = &now.profile;
    let dt = (now.globals.age_yr - before.age_yr) * YEAR;
    if !(dt > 0.0 && dt >= DRIFT_BASELINE * step_yr * YEAR) {
        return None;
    }
    let n = before.m.len();
    Some(
        (0..p.len())
            .map(|k| {
                let i = before.m.partition_point(|&v| v < p.m[k]).clamp(1, n - 1);
                let w = ((p.m[k] - before.m[i - 1]) / (before.m[i] - before.m[i - 1])).clamp(0.0, 1.0);
                let at = |v: &[f64]| v[i - 1].ln() + w * (v[i].ln() - v[i - 1].ln());
                [(p.rho[k].ln() - at(&before.rho)) / dt, (p.t[k].ln() - at(&before.t)) / dt]
            })
            .collect(),
    )
}

impl Evolution {
    /// Start evolving from a converged ZAMS model.
    pub fn new(mut zams: StarModel, opts: EvolutionOptions) -> Self {
        zams.globals.age_yr = 0.0;
        zams.globals.phase = Phase::Zams;
        start_he3(&mut zams, opts.he3_network || opts.full_network);
        let r_zams = zams.globals.radius;
        zams.globals.run = Some(RunTotals::start(&zams.globals));
        zams.globals.mdot_msun_yr = wind_mdot(&opts.wind, &zams);
        start_modes(&mut zams, &opts);
        let dt = (0.1 * burn_limit_s(&zams, opts.dx_max, None) / YEAR).clamp(MIN_DT_YR, 1e6);
        Self {
            model: zams,
            dt_yr: dt,
            steps: 0,
            opts,
            r_zams,
            pre_ms: false,
            finished: None,
            agb_lhe_min: f64::INFINITY,
            pulsing: false,
            before: std::collections::VecDeque::new(),
            last_failure: None,
            atm_slopes: Default::default(),
            mesh_capped: false,
        }
    }

    /// Start evolving from a pre-main-sequence model (plan 9.4; see
    /// [`crate::structure::solve::solve_pre_main_sequence`]). The first time
    /// step is [`PRE_MS_FIRST_STEP`] × t_KH, t_KH = G M²/(R L). Age 0 is the
    /// start of the contraction. The ZAMS radius of the run (for the red-giant
    /// label) is that of the first model with L_nuc/L ≥ [`ZAMS_NUCLEAR_FRACTION`].
    pub fn pre_main_sequence(mut start: StarModel, opts: EvolutionOptions) -> Self {
        start.globals.age_yr = 0.0;
        start.globals.phase = Phase::PreMainSequence;
        start_he3(&mut start, opts.he3_network || opts.full_network);
        start.globals.run = Some(RunTotals::start(&start.globals));
        start.globals.mdot_msun_yr = wind_mdot(&opts.wind, &start);
        start_modes(&mut start, &opts);
        let dt = (PRE_MS_FIRST_STEP * kelvin_helmholtz_yr(&start)).max(MIN_DT_YR);
        let r = start.globals.radius;
        Self {
            model: start,
            dt_yr: dt,
            steps: 0,
            opts,
            r_zams: r,
            pre_ms: true,
            finished: None,
            agb_lhe_min: f64::INFINITY,
            pulsing: false,
            before: std::collections::VecDeque::new(),
            last_failure: None,
            atm_slopes: Default::default(),
            mesh_capped: false,
        }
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
        start_he3(&mut model, opts.he3_network || opts.full_network);
        model.globals.mdot_msun_yr = wind_mdot(&opts.wind, &model);
        let pre_ms = model.globals.phase == Phase::PreMainSequence;
        let pulsing = model.globals.phase == Phase::ThermallyPulsingAgb;
        Self {
            dt_yr: dt_yr.max(opts.min_dt_yr),
            model,
            steps: 0,
            opts,
            r_zams,
            pre_ms,
            finished: None,
            agb_lhe_min: f64::INFINITY,
            pulsing,
            before: std::collections::VecDeque::new(),
            last_failure: None,
            atm_slopes: Default::default(),
            mesh_capped: false,
        }
    }

    pub fn r_zams(&self) -> f64 {
        self.r_zams
    }

    fn stop_reason(&self, physics: &Physics) -> Option<String> {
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
        // Runs whose stop lies past the main sequence get the safety stops.
        let open_ended = matches!(
            self.opts.stop,
            StopCondition::AsFarAsPossible
                | StopCondition::EndOfCoreHelium
                | StopCondition::FirstThermalPulse
                | StopCondition::CarbonIgnition
        );
        match self.opts.stop {
            StopCondition::EndOfMainSequence if g.x_c < X_EXHAUSTED => {
                Some("central hydrogen exhausted: end of the main sequence".into())
            }
            StopCondition::Zams if !self.pre_ms => Some("arrived on the zero-age main sequence".into()),
            StopCondition::Age(a) if g.age_yr >= a * (1.0 - 1e-9) => {
                Some(format!("reached the target age of {}", fmt_age(a)))
            }
            StopCondition::EndOfCoreHelium if g.y_c < X_EXHAUSTED && g.x_c < X_EXHAUSTED && g.co_core_q > 0.0 => {
                Some("central helium exhausted: end of core helium burning".into())
            }
            StopCondition::FirstThermalPulse if self.pulsing => Some("first thermal pulse on the AGB".into()),
            _ if g.tc >= CARBON_IGNITION_TC
                && matches!(self.opts.stop, StopCondition::CarbonIgnition | StopCondition::AsFarAsPossible)
                && physics.red_giant_core() =>
            {
                Some(format!(
                    "carbon ignition (T_c = {:.2e} K ≥ {CARBON_IGNITION_TC:.0e} K): carbon burning is not modelled",
                    g.tc
                ))
            }
            // Safety stops of the analytic physics (plan P.8: the full set has
            // tables down to 500 K and reaches carbon ignition instead).
            _ if open_ended && !physics.red_giant_core() && g.teff < 2600.0 => {
                Some("T_eff dropped below 2600 K, outside the range of the analytic opacities".into())
            }
            _ if open_ended && !physics.red_giant_core() && g.tc > 3e8 => {
                Some("central temperature above 3 × 10⁸ K".into())
            }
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
        let open_ended = matches!(
            self.opts.stop,
            StopCondition::AsFarAsPossible
                | StopCondition::EndOfCoreHelium
                | StopCondition::FirstThermalPulse
                | StopCondition::CarbonIgnition
        );
        if !open_ended || !physics.eos.degenerate_electrons() || !(g.eta_c > DEGENERATE_CORE_ETA) {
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
        if self.opts.helium_flash == FlashTreatment::Follow {
            return None;
        }
        (l_he >= HELIUM_IGNITION_LSUN).then(|| {
            format!(
                "helium ignited in the degenerate core (L_He = {l_he:.0} L☉, η_c = {:.1}, M_He-core = {:.3} M☉): \
                 the helium flash is not modelled",
                g.eta_c,
                g.he_core_q * g.mass
            )
        })
    }

    /// The phase after the first-thermal-pulse detection (plan P.8): on the
    /// early AGB the smallest L_He is tracked; a helium-shell flash, L_He above
    /// 10× that minimum and above the hydrogen-burning luminosity, marks the
    /// first thermal pulse, and every later model is on the thermally pulsing
    /// AGB. Both count only while the helium layer between the two shells is
    /// thin ([`THIN_INTERSHELL`]): the ignition of the helium shell at the end of
    /// core helium burning also raises L_He tenfold, but the layer is then
    /// still most of the core (found in the 3 M☉ run).
    fn thermal_pulse_check(lhe_min: &mut f64, pulsing: &mut bool, phase: Phase, m: &StarModel) -> Phase {
        if *pulsing {
            return Phase::ThermallyPulsingAgb;
        }
        if phase != Phase::EarlyAgb {
            return phase;
        }
        let g = &m.globals;
        if g.he_core_q - g.co_core_q > THIN_INTERSHELL * g.he_core_q {
            *lhe_min = f64::INFINITY;
            return phase;
        }
        *lhe_min = lhe_min.min(g.l_he_lsun);
        if g.l_he_lsun > 10.0 * *lhe_min && g.l_he_lsun > g.l_h_lsun {
            *pulsing = true;
            Phase::ThermallyPulsingAgb
        } else {
            phase
        }
    }

    /// Advance by one time step (with retries at smaller Δt if needed).
    pub fn step(&mut self, physics: &Physics, ctl: &mut dyn SolveControl) -> Result<EvolutionStep, SolveError> {
        if let Some(r) = &self.finished {
            return Ok(EvolutionStep::Finished(r.clone()));
        }
        if let Some(r) = self.stop_reason(physics) {
            self.finished = Some(r.clone());
            return Ok(EvolutionStep::Finished(r));
        }
        if let Some(r) = self.degenerate_core_stop(physics) {
            self.finished = Some(r.clone());
            return Ok(EvolutionStep::Finished(r));
        }
        if self.opts.full_network {
            // Here and not in the constructors, which have no physics.
            start_network(&mut self.model, physics);
        }
        self.model.mix_core_end = None;
        self.model.partial_core = None;
        let old = &self.model;
        let age = old.globals.age_yr;
        let mass_old = old.globals.mass;
        let mdot = wind_mdot(&self.opts.wind, old);
        let mut dt = self
            .dt_yr
            .min(burn_limit_s(old, self.opts.dx_max, self.opts.dx_shell_max.filter(|_| self.opts.full_network)) / YEAR)
            .min(wind_limit_yr(mass_old, mdot, self.opts.dm_max))
            .max(self.opts.min_dt_yr);
        let target_age = match self.opts.stop {
            StopCondition::Age(a) => a.min(self.opts.max_age_yr),
            _ => self.opts.max_age_yr,
        };
        dt = dt.min(target_age - age).max(1e-6);
        // Slow, steady burning in the core only: elsewhere the change of the last
        // steps says little about the next.
        self.model.drift = match (self.before.front(), self.model.globals.phase) {
            (Some(b), Phase::MainSequence | Phase::CoreHelium) if self.opts.full_network => drift(b, &self.model, dt),
            _ => None,
        };
        let old = &self.model;

        // Re-normalise the luminosity unknown to the current luminosity.
        // In a helium flash L(m) in the core reaches 10⁵ times the surface value;
        // the geometric mean of the two keeps both ends of the convergence test
        // meaningful (post-main-sequence options only).
        let l_surface = old.globals.luminosity * L_SUN;
        let l_peak = old.profile.l.iter().fold(l_surface, |a, l| a.max(l.abs()));
        let l_scale = if self.opts.dlog_target_post_ms.is_some() { (l_surface * l_peak).sqrt() } else { l_surface };
        let mut y0 = old.solution.clone();
        for k in 0..old.profile.len() {
            y0[k * NVAR + I_L] *= old.l_scale / l_scale;
        }
        let ln_p: Vec<f64> = (0..old.profile.len()).map(|k| old.solution[k * NVAR + I_LNP]).collect();
        let ln_t: Vec<f64> = (0..old.profile.len()).map(|k| old.solution[k * NVAR + I_LNT]).collect();
        // The mesh of this step (the old one without remeshing).
        let q_old = &old.profile.q;
        let (q_new, capped) = match &self.opts.remesh {
            Some(o) => refine_mesh(old, &make_mesh(old.params.n_points), o),
            None => (q_old.clone(), false),
        };
        self.mesh_capped |= capped;
        let remeshed = q_new != *q_old;
        // The old solution on the new mesh: the starting guess, and the
        // reference of the structural change per step.
        let (y_old, y0) = if remeshed {
            (remap(q_old, &old.solution, NVAR, &q_new), remap(q_old, &y0, NVAR, &q_new))
        } else {
            (old.solution.clone(), y0)
        };

        // The previous model's own composition, for the energy form of ε_grav.
        let comps_old = if self.opts.eps_grav_energy { model_compositions(old) } else { Vec::new() };

        let mut attempts = 0;
        self.last_failure = None;
        loop {
            attempts += 1;
            // Anew for every attempt: how far the core may grow depends on what it
            // burns in the step (plan P.9).
            if self.opts.predictive_mixing {
                self.model.mix_core_end = None;
                self.model.partial_core = None;
                self.model.mix_core_end = predictive_core_end(&self.model, physics, dt * YEAR);
            }
            let trial = diffusion_trial(&self.model, dt * YEAR);
            if self.opts.predictive_mixing {
                self.model.partial_core = ingestion_limit(&self.model, dt * YEAR, trial.as_deref());
            }
            let old = &self.model;
            let q_old = &old.profile.q;
            // The wind: explicit, with the rate of the previous model; never
            // below the lower mass limit of the model.
            let mass_new = (mass_old + mdot * dt).max(StarParams::MASS_RANGE.0.min(mass_old));
            let (comps_burnt, network_fuel) = advance_with_trial(old, physics, dt * YEAR, trial);
            let mut j = advance_rotation(old, dt * YEAR);
            let (mut comps, mut prev) = if mass_new != mass_old {
                if !j.is_empty() {
                    j = remap_fixed_mass(q_old, &j, 1, mass_old, mass_new);
                }
                at_fixed_mass(q_old, &comps_burnt, &ln_p, &ln_t, mass_old, mass_new, dt * YEAR, old.params.f_cno)
            } else {
                (comps_burnt.clone(), PrevStep::new(ln_p.clone(), ln_t.clone(), dt * YEAR))
            };
            // The old composition goes through the same maps as the new one.
            let mut comp_old = if comps_old.is_empty() || mass_new == mass_old {
                comps_old.clone()
            } else {
                at_fixed_mass(q_old, &comps_old, &ln_p, &ln_t, mass_old, mass_new, dt * YEAR, old.params.f_cno).0
            };
            if remeshed {
                let m_old: Vec<f64> = q_old.iter().map(|q| q * mass_new).collect();
                let m_new: Vec<f64> = q_new.iter().map(|q| q * mass_new).collect();
                comps = remap_composition(&m_old, &comps, &m_new, old.params.f_cno);
                if !comp_old.is_empty() {
                    comp_old = remap_composition(&m_old, &comp_old, &m_new, old.params.f_cno);
                }
                if !j.is_empty() {
                    j = remap_conservative(&m_old, &j, &m_new);
                }
                let pt: Vec<f64> = prev.ln_p.iter().zip(&prev.ln_t).flat_map(|(p, t)| [*p, *t]).collect();
                let pt = remap(q_old, &pt, 2, &q_new);
                prev.ln_p = pt.iter().step_by(2).copied().collect();
                prev.ln_t = pt.iter().skip(1).step_by(2).copied().collect();
            }
            prev.comp_old = comp_old;
            prev.l_peak = l_peak;
            prev.staggered = self.opts.staggered;
            prev.atm_slopes = self.atm_slopes.clone();
            if prev.energy_form() {
                // The mixed zones with the gas up to the neighbouring points, over
                // which the mixing step and the remapping spread the change.
                let n = q_old.len();
                let mut zones = mixed_runs(old);
                if let Some(c) = old.partial_core {
                    zones.retain(|z| z.0 > c.end);
                    zones.insert(0, (0, c.end));
                }
                prev.mixed = zones
                    .iter()
                    .map(|&(a, b)| {
                        (if a == 0 { 0.0 } else { q_old[a - 1] }, q_old[(b + 1).min(n - 1)] * mass_old / mass_new)
                    })
                    .collect();
            }
            if self.opts.mlt_plus_plus {
                prev.mltpp_alpha = mltpp_boost(old);
            }
            let mut opts = NewtonOptions::new(40, 1e-8);
            if self.opts.min_dt_yr < MIN_DT_YR {
                opts.noise_tol = 1e-6;
                opts.backtrack_from = 6;
            }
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
                    // Largest change relative to its target: the structure
                    // (dlog_target) and the post-main-sequence limits (plan P.4).
                    // With a shell criterion of its own (post-main-sequence
                    // options) the change is that seen from the moving shell.
                    let shift = if self.opts.dlog_target_post_ms.is_some() && old.globals.x_c < X_EXHAUSTED {
                        he_core_mass_interpolated(&m) - he_core_mass_interpolated(old)
                    } else {
                        0.0
                    };
                    let shifted = (shift > 0.0).then(|| {
                        let q: Vec<f64> = q_new.iter().map(|q| (q - shift / m.globals.mass).max(q_old[0])).collect();
                        interpolate_solution(q_old, &old.solution, &q)
                    });
                    let change = max_change(&y_old, shifted.as_deref(), old.globals.luminosity, &m);
                    let dlog_target = match self.opts.dlog_target_post_ms {
                        // In a flash the limit on L_He measures the change of the
                        // star; the steep front below the convective shell would
                        // otherwise tie the step to its few points.
                        Some(d) if old.globals.phase == Phase::HeliumFlash => FLASH_DLOG_FACTOR * d,
                        Some(d) if old.globals.x_c < X_EXHAUSTED => d,
                        _ => self.opts.dlog_target,
                    };
                    let ratio = (change / dlog_target).max(phase_change_ratio(old, &m, &self.opts));
                    if ratio > self.opts.reject_factor && dt > self.opts.min_dt_yr && attempts < 12 {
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
                        let p = flash_lasts(old.globals.phase, classify(&m, self.r_zams), m.globals.eta_c);
                        Self::thermal_pulse_check(&mut self.agb_lhe_min, &mut self.pulsing, p, &m)
                    };
                    if let Some(b) = self.before.back() {
                        m.globals.accel_ratio = acceleration_ratio(&b.m, &b.r, b.age_yr, old, &m);
                    }
                    m.globals.run = Some(accumulate_run(
                        old,
                        &m,
                        &comps_burnt,
                        network_fuel,
                        physics,
                        dt * YEAR,
                        self.opts.eps_grav_energy,
                    ));
                    m.globals.mdot_msun_yr = wind_mdot(&self.opts.wind, &m);
                    if self.opts.pulsation {
                        m.pulsation = pulsation::fundamental_mode(&m, old.pulsation.as_ref()).ok();
                        m.overtones = overtone_modes(&m, self.opts.overtones, &old.overtones);
                    }
                    let grow = (1.0 / ratio.max(1e-9)).clamp(0.5, 2.0);
                    self.dt_yr = dt * grow;
                    self.steps += 1;
                    if self.before.len() == DRIFT_MODELS {
                        self.before.pop_front();
                    }
                    self.before.push_back(Before {
                        m: old.profile.m.clone(),
                        r: old.profile.r.clone(),
                        rho: old.profile.rho.clone(),
                        t: old.profile.t.clone(),
                        age_yr: old.globals.age_yr,
                    });
                    self.model = m;
                    return Ok(EvolutionStep::Advanced { dt_yr: dt, attempts });
                }
                Err(SolveError::Cancelled) => return Err(SolveError::Cancelled),
                Err(e) => {
                    self.last_failure = Some(format!("Δt = {dt:.3e} yr: {e}"));
                    dt /= 3.0;
                    if dt < self.opts.min_dt_yr || attempts >= 12 {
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
    let v: Vec<f64> = comps.iter().flat_map(|c| c.values()).collect();
    let v = remap_fixed_mass(q, &v, N_VALUES, mass_old, mass_new);
    let comps = v
        .chunks(N_VALUES)
        .map(|c| carried([c[0], c[1], c[2], c[3], c[4], c[5]], [c[6], c[7], c[8], c[9], c[10]], f_cno))
        .collect();
    let pt: Vec<f64> = ln_p.iter().zip(ln_t).flat_map(|(p, t)| [*p, *t]).collect();
    let pt = remap_fixed_mass(q, &pt, 2, mass_old, mass_new);
    let prev =
        PrevStep::new(pt.iter().step_by(2).copied().collect(), pt.iter().skip(1).step_by(2).copied().collect(), dt_s);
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

/// Helium-burning luminosity (triple-α and the α captures) of a model [L☉].
pub fn helium_luminosity_lsun(model: &StarModel) -> f64 {
    let g = &model.globals;
    g.e_nuc * (g.frac_3a + g.frac_ca + g.frac_aa) / L_SUN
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
/// per shell within limits; `dx_shell`: see [`EvolutionOptions::dx_shell_max`].
fn burn_limit_s(model: &StarModel, dx_max: f64, dx_shell: Option<f64>) -> f64 {
    let r = burning_rates(model);
    let p = &model.profile;
    let mut x_c: Vec<f64> = (0..p.len()).map(|k| p.c_o_at(k).0).collect();
    let (mut x, mut y) = (p.x.clone(), p.y.clone());
    if dx_shell.is_some() {
        // A mixed zone burns as one unit at its mean rate: hold that against its
        // mean abundance, not against that of the gas it is about to take in (a
        // trace of carbon at the edge of the core held the 5 M☉ run at 200 yr).
        let dm = point_masses(&p.m);
        for (a, b) in mixed_runs(model) {
            let mass: f64 = dm[a..=b].iter().sum::<f64>().max(f64::MIN_POSITIVE);
            for v in [&mut x, &mut y, &mut x_c] {
                let mean = (a..=b).map(|k| v[k] * dm[k]).sum::<f64>() / mass;
                v[a..=b].iter_mut().for_each(|e| *e = mean);
            }
        }
    }
    let limit = |rates: &[f64], v: &[f64], dx_shell: Option<f64>| {
        let centre = v[0];
        rates
            .iter()
            .zip(v)
            .filter(|(rate, v)| **rate > 0.0 && **v > 1e-8)
            .filter_map(|(rate, v)| match dx_shell.filter(|_| centre < X_EXHAUSTED) {
                Some(dx) => (*v > dx).then(|| dx / rate),
                None => Some(fraction_limit(*v, dx_max) / rate),
            })
            .fold(f64::INFINITY, f64::min)
    };
    // Carbon is made and burnt in the same gas: always the general rule.
    limit(&r.h, &x, dx_shell).min(limit(&r.he, &y, dx_shell)).min(limit(&r.c, &x_c, None))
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
/// composition `comps` after the composition step, on the old model's mesh;
/// `network_fuel`: the energy of the reactions counted by the full network).
#[allow(clippy::too_many_arguments)]
fn accumulate_run(
    old: &StarModel,
    new: &StarModel,
    comps: &[Composition],
    network_fuel: Option<[f64; 3]>,
    physics: &Physics,
    dt_s: f64,
    energy_form: bool,
) -> RunTotals {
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
    if let Some([h, a3, other]) = network_fuel {
        run.fuel += h;
        run.fuel_3a += a3;
        run.fuel_ca += other;
    } else {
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
    }
    let g = &new.globals;
    run.nuc_dt_h += g.e_nuc * (g.frac_pp + g.frac_cno) * dt_s;
    // The helium channels integrate the rates the composition step used (those
    // of the previous model): ε_Cα grows with X_C by up to 10% per step, and
    // the rates of the new model would leave a lag of several per cent.
    let g_old = &old.globals;
    run.nuc_dt_3a += g_old.e_nuc * g_old.frac_3a * dt_s;
    run.nuc_dt_ca += g_old.e_nuc * (g_old.frac_ca + g_old.frac_aa) * dt_s;
    // Composition term of ε_grav, −(∂h/∂X_i)_{P,T} dX_i/dt, evaluated at the
    // previous (P, T): Σ Δm [h(P, T, X_new) − h(P, T, X_old)], h = u + P/ρ.
    // The energy form of ε_grav (plan P.5) contains it: nothing to add.
    if energy_form {
        run.max_screening = run.max_screening.max(new.globals.screening.max_exponent);
        return run;
    }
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

/// Smallest superadiabaticity ∇_rad/∇_ad − 1 that predictive mixing leaves
/// anywhere inside a helium-burning core (Paxton et al. 2018, §2.4: 0.005).
pub const PREDICTIVE_SUPERAD_THRESHOLD: f64 = 0.005;

/// Last point of the convective core extended by predictive mixing (plan P.9,
/// after Paxton et al. 2018, ApJS 234, 34, §2, read 2026-12-24): the next point
/// outside the core is mixed into it tentatively (mass average of every
/// species); if it is then convective (∇_rad > ∇_ad, evaluated with the EOS and
/// opacity at its P, T, L, m and the mixed composition; the mixed gas has no
/// composition gradient, so the Ledoux criterion is the same), the core grows
/// by that point and the test is repeated. Growing helium-burning cores, whose
/// edge becomes convective only once carbon and oxygen raise the opacity, then
/// grow continuously.
///
/// While the core burns helium (X_c < 10⁻³) the extension is also given up
///
/// * where it would lower ∇_rad/∇_ad − 1 below
///   [`PREDICTIVE_SUPERAD_THRESHOLD`] at any point it makes part of the core,
///   which would split the core at the minimum of ∇_rad (§2.4);
/// * where the helium it brings in exceeds what the core burns in the coming
///   step of `dt_s` seconds, so that Y_c never rises: this suppresses the
///   core breathing pulses (their `predictive_avoid_reversal`). Whether these
///   pulses are real is open; suppressing them is a choice.
///
/// `None` without a convective core or when nothing is added.
pub fn predictive_core_end(model: &StarModel, physics: &Physics, dt_s: f64) -> Option<usize> {
    use crate::constants::{A_RAD, C as C_LIGHT, FOUR_PI as PI4, G as G_N};
    let p = &model.profile;
    let n = p.len();
    if n < 3 || !p.convective[0] {
        return None;
    }
    let mut b = p.convective.iter().take_while(|&&c| c).count() - 1;
    let start = b;
    let dm = point_masses(&p.m);
    let comp_k = |k: usize| p.composition_at(k, model.params.f_cno);
    let mut mass: f64 = dm[..=b].iter().sum();
    let mut acc = [0.0; N_VALUES];
    for (k, &dmk) in dm.iter().enumerate().take(b + 1) {
        for (a, v) in acc.iter_mut().zip(comp_k(k).values()) {
            *a += dmk * v;
        }
    }
    // ∇_rad/∇_ad − 1 of point k with composition c.
    let excess = |k: usize, c: &Composition| {
        let eos = physics.eos.eval(p.p[k], p.t[k], c);
        let kappa = physics.opacity.kappa(eos.rho, p.t[k], c);
        let nabla_rad = 3.0 * kappa * p.l[k] * p.p[k] / (4.0 * PI4 * A_RAD * C_LIGHT * G_N * p.m[k] * p.t[k].powi(4));
        nabla_rad / eos.nabla_ad - 1.0
    };
    let helium_core = p.x[0] < X_EXHAUSTED && p.y[0] > 0.0;
    // Helium the core burns in the step, per gram.
    let y_core = acc[1] / mass;
    let burnt = if helium_core {
        let r = burning_rates(model);
        (r.he[0] + r.c[0] / 3.0) * dt_s
    } else {
        f64::INFINITY
    };
    // At most half of the remaining points: a guard, not a physical limit.
    let limit = b + (n - b) / 2;
    while b + 1 < limit {
        let k = b + 1;
        let mut trial = acc;
        for (a, v) in trial.iter_mut().zip(comp_k(k).values()) {
            *a += dm[k] * v;
        }
        let m_tot = mass + dm[k];
        let mixed = Composition::from_values(trial.map(|v| v / m_tot), model.params.f_cno);
        if !(excess(k, &mixed) > 0.0) || mixed.y - y_core > burnt {
            break;
        }
        // The core must stay convective behind its edge. Points that are
        // already below the threshold do not count against the extension.
        if helium_core
            && (0..b).any(|i| {
                let now = p.nabla_rad[i] / p.nabla_ad[i] - 1.0;
                now > PREDICTIVE_SUPERAD_THRESHOLD && excess(i, &mixed) < PREDICTIVE_SUPERAD_THRESHOLD
            })
        {
            break;
        }
        acc = trial;
        mass = m_tot;
        b = k;
    }
    (b > start).then_some(b)
}

/// Central helium below which the growth of the convective core itself is
/// limited (breathing pulses). Above it the core grows because it needs to: the
/// young core of a star that has just ignited is larger than its uniform part,
/// and cutting it there starved it (3 M☉, 800 points: Y_c from 0.98 to 0.5 in
/// 2 Myr).
const BREATHING_Y: f64 = 0.1;

/// Largest excess of Y over the centre in a core that counts as mixed.
const UNIFORM_Y: f64 = 1e-6;

/// A core that mixes only partly with its extension in one step.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PartialCore {
    /// Last point of the convective core as mixed so far, which stays mixed
    /// completely.
    pub core: usize,
    /// Last point of the extension.
    pub end: usize,
    /// Weight of the fully mixed (diffusion: open-face) solution, from 0 to 1.
    pub fraction: f64,
}

/// Partial mixing of a helium-burning core in a step of `dt_s` seconds so that
/// the helium brought in does not exceed what the core burns: Y_c does not
/// rise (plan P.9). [`predictive_core_end`] obeys this for its own extension;
/// here it is imposed on step overshoot and on the merging with other zones as
/// well. With step overshoot a core reached a detached convective shell and
/// swallowed it whole: Y_c rose from 0.030 to 0.048 within one step of any
/// length, a core breathing pulse, and no model could be found (3, 5 and
/// 15 M☉ runs with α_ov = 0.2).
///
/// The convective core always mixes completely; below Y_c = [`BREATHING_Y`] only
/// as far as it is already uniform, and where it has grown is part of the
/// extension. Core and extension then move by
/// a common fraction towards their mean, chosen to bring in the helium burnt.
/// (Leaving out whole cells instead does not work: a cell with more helium than
/// one step may bring in is then never added.) `None` outside core helium
/// burning or where complete mixing stays within the limit. For diffusion
/// the fraction interpolates between a closed core face and an open one.
pub fn helium_ingestion_limit(model: &StarModel, dt_s: f64) -> Option<PartialCore> {
    ingestion_limit(model, dt_s, diffusion_trial(model, dt_s).as_deref())
}

fn diffusion_trial(model: &StarModel, dt_s: f64) -> Option<Vec<Composition>> {
    model.params.mixing.diffusive().then(|| {
        let c = super::mixing::coefficients(&model.profile, &model.zones, &model.params, model.mix_core_end);
        super::mixing::diffuse(&model.profile, &model.params, &c.d, dt_s)
    })
}

fn ingestion_limit(model: &StarModel, dt_s: f64, trial: Option<&[Composition]>) -> Option<PartialCore> {
    let p = &model.profile;
    if !(p.x[0] < X_EXHAUSTED && p.y[0] > 0.0) {
        return None;
    }
    let (a, end) = *mixed_runs(model).first()?;
    let convective = p.convective.iter().take_while(|&&c| c).count().checked_sub(1)?.min(end);
    // Late in core helium burning growth of the convective core itself counts
    // as well: the part that is already mixed has the composition of the
    // centre. (Without this a core
    // that swelled into a convective shell raised Y_c from 0.026 to 0.044 in
    // one step at 3 M☉, and the final carbon depended on that event by ±0.03.)
    let mixed = p.y.iter().take_while(|&&y| y <= p.y[0] + UNIFORM_Y).count().checked_sub(1)?;
    let core = if p.y[0] < BREATHING_Y { convective.min(mixed) } else { convective };
    if a != 0 || core + 1 == p.len() || (core == end && trial.is_none()) {
        return None;
    }
    let dm = point_masses(&p.m);
    let mean = |b: usize| {
        let mass: f64 = dm[..=b].iter().sum();
        (0..=b).map(|k| dm[k] * p.y[k]).sum::<f64>() / mass
    };
    let r = burning_rates(model);
    let burnt = (r.he[0] + r.c[0] / 3.0) * dt_s;
    // The full network homogenises the entire run before burning. Check
    // both that outcome and the core alone (if we split the run). Even
    // without step overshoot an exponential tail can transport helium.
    let rise = if let Some(open) = trial {
        let after = |b: usize| (0..=b).map(|k| dm[k] * open[k].y).sum::<f64>() / dm[..=b].iter().sum::<f64>();
        after(core).max(after(end)) - mean(core)
    } else {
        mean(end) - mean(core)
    };
    (rise > burnt).then(|| PartialCore { core, end, fraction: burnt / rise })
}

/// Index ranges [a, b] mixed as one unit: the convective runs, with a
/// convective core extended by step overshoot and predictive mixing (runs it
/// reaches are merged).
pub(crate) fn mixed_runs(model: &StarModel) -> Vec<(usize, usize)> {
    let p = &model.profile;
    let mut runs = convective_runs(&super::mixing::mixing_flags(p, &model.params));
    let k_ov = core_overshoot(p, &model.zones, model.params.alpha_ov).map(|ov| ov.k_ov);
    let k_end = match (k_ov, model.mix_core_end) {
        (Some(a), Some(b)) => Some(a.max(b)),
        (a, b) => a.or(b),
    };
    if let Some(k_end) = k_end
        && runs.first().is_some_and(|r| r.0 == 0)
    {
        let mut b = runs[0].1.max(k_end);
        let mut i = 1;
        while i < runs.len() && runs[i].0 <= b + 1 {
            b = b.max(runs[i].1);
            i += 1;
        }
        runs.splice(0..i, [(0, b)]);
    }
    // A partly mixed core: what is convective beyond it mixes on its own.
    if let Some(partial) = model.partial_core
        && let Some(&(0, b)) = runs.first()
        && partial.core < b
    {
        let rest = convective_runs(&super::mixing::mixing_flags(p, &model.params))
            .into_iter()
            .filter(|r| r.0 > partial.core && r.0 <= b);
        let mut cut = vec![(0, partial.core)];
        cut.extend(rest);
        runs.splice(0..1, cut);
    }
    runs
}

/// Mix, then burn for Δt [s]. Mixing is instant (every mixed zone, a
/// convective core including its overshoot region, takes its mass average) or,
/// if any option of [`super::model::MixingParams`] is on, the diffusion step of
/// [`super::mixing`]. A mixed zone burns as one unit at its mass-averaged rate,
/// and no point burns more than it contains.
///
/// With the full network (plan P.6) the second value is the energy released
/// by the reactions it counted over the star [erg]: hydrogen burning,
/// triple-α, α captures.
pub fn advance_composition(model: &StarModel, physics: &Physics, dt_s: f64) -> (Vec<Composition>, Option<[f64; 3]>) {
    advance_with_trial(model, physics, dt_s, diffusion_trial(model, dt_s))
}

fn limited_diffusion(model: &StarModel, dt_s: f64, mut open: Vec<Composition>) -> Vec<Composition> {
    if let Some(limit) = model.partial_core {
        let c = super::mixing::coefficients(&model.profile, &model.zones, &model.params, model.mix_core_end);
        let closed = super::mixing::diffuse_with_barrier(&model.profile, &model.params, &c.d, dt_s, Some(limit.core));
        // A common weight on the two conservative solutions limits the
        // integrated face flux without creating or losing other species.
        for (v, base) in open.iter_mut().zip(closed) {
            *v = base.lerp(v, limit.fraction);
        }
    }
    open
}

fn advance_with_trial(
    model: &StarModel,
    physics: &Physics,
    dt_s: f64,
    trial: Option<Vec<Composition>>,
) -> (Vec<Composition>, Option<[f64; 3]>) {
    let mixed = match trial {
        Some(open) => limited_diffusion(model, dt_s, open),
        None => instant_mixing(model),
    };
    if mixed.iter().any(Composition::tracked) {
        let (comps, fuel) = burn_network(model, physics, mixed, dt_s);
        (comps, Some(fuel))
    } else {
        (burn(model, mixed, dt_s), None)
    }
}

/// η at point `k` as the structure equations give it to the screening: NaN
/// (classical electrons) for an EOS without Fermi–Dirac electrons, for which the
/// profile holds an estimate. With that estimate the burning step ran 1% slower
/// than the energy generation of the same model.
fn screening_eta(model: &StarModel, physics: &Physics, k: usize) -> f64 {
    if physics.eos.degenerate_electrons() { model.profile.eta[k] } else { f64::NAN }
}

/// A hydrogen-burning shell during one step (plan P.4). The shell sweeps outward
/// in mass and takes its temperature and density profile along; burning at the
/// old profile held fixed in mass is wrong as soon as the shell moves by a good
/// part of its thickness, which forced very short steps on the red-giant
/// branch. Instead the hydrogen-burning rate coefficients at mass m and time t
/// into the step are those of the old model at m − ΔM t/Δt, with the growth of the
/// core ΔM = Δt ∫(dX/dt) dm / X_env from the old model.
struct MovingShell {
    /// ΔM / M.
    dq: f64,
    /// First and last point (with hydrogen) whose rates are shifted.
    first: usize,
    last: usize,
    /// m/M of the points the coefficients are kept for: up to `last`, from ΔM
    /// below `first`.
    q: Vec<f64>,
    /// ln k of the hydrogen reactions there, as if a trace of hydrogen were
    /// present everywhere.
    ln_k: Vec<[f64; 6]>,
}

/// Growth of the hydrogen-exhausted core in a step, in units of M: the
/// hydrogen burnt at the rates of `model` over the envelope's X. 0 while there
/// is hydrogen in the centre.
fn shell_advance(model: &StarModel, dt_s: f64) -> f64 {
    let p = &model.profile;
    if !(p.x[0] < X_EXHAUSTED) {
        return 0.0;
    }
    let rates = burning_rates(model).h;
    let burnt: f64 = rates.iter().zip(&point_masses(&p.m)).map(|(r, d)| r * d).sum::<f64>() * dt_s;
    burnt / p.x[p.len() - 1].max(X_EXHAUSTED) / model.mass_g()
}

impl MovingShell {
    /// Stages of the step: the shell moves by ΔM/`STAGES` in each.
    const STAGES: usize = 8;

    fn new(model: &StarModel, physics: &Physics, dt_s: f64) -> Option<Self> {
        let p = &model.profile;
        let n = p.len();
        let dq = shell_advance(model, dt_s);
        if !(dq > 0.0) {
            return None;
        }
        let first = (0..n).find(|&k| p.x[k] > 0.0)?;
        let rates = burning_rates(model).h;
        // Outward to where the rate has fallen to 10⁻⁶ of its peak, displaced.
        let peak = rates.iter().copied().fold(0.0, f64::max);
        let top = (0..n).rev().find(|&k| rates[k] > 1e-6 * peak)?;
        let last = p.q.partition_point(|&q| q < p.q[top] + dq).min(n - 1);
        let lo = p.q.partition_point(|&q| q < p.q[first] - dq).saturating_sub(1);
        let ln_k = (lo..=last)
            .map(|k| {
                let c = p.composition_at(k, model.params.f_cno);
                let c = Composition { x: c.x.max(1e-20), ..c };
                let v = physics.nuclear.network_coefficients(p.rho[k], p.t[k], screening_eta(model, physics, k), &c);
                std::array::from_fn(|r| v.map_or(0.0, |v| v[r]).max(1e-300).ln())
            })
            .collect();
        Some(Self { dq, first, last, q: p.q[lo..=last].to_vec(), ln_k })
    }

    fn reaches(&self, k: usize) -> bool {
        (self.first..=self.last).contains(&k)
    }

    /// The network at mass coordinate `q` over the step; `fixed`: the
    /// coefficients of the point itself, used for the helium reactions.
    fn integrate(
        &self,
        q: f64,
        fixed: &crate::physics::network::Coefficients,
        c: &Composition,
        dt_s: f64,
    ) -> ([f64; 8], [f64; 10]) {
        use crate::physics::network;
        let mut x = network::species(c);
        let mut counts = [0.0; network::NR];
        for i in 0..Self::STAGES {
            let at = q - self.dq * (i as f64 + 0.5) / Self::STAGES as f64;
            let j = self.q.partition_point(|&v| v < at).clamp(1, self.q.len() - 1);
            let w = ((at - self.q[j - 1]) / (self.q[j] - self.q[j - 1])).clamp(0.0, 1.0);
            let mut k = *fixed;
            for (r, k) in k.iter_mut().enumerate().take(6) {
                *k = (self.ln_k[j - 1][r] + w * (self.ln_k[j][r] - self.ln_k[j - 1][r])).exp();
            }
            let (new, n) = network::integrate_in(&k, x, dt_s / Self::STAGES as f64, 2);
            x = new;
            for (a, b) in counts.iter_mut().zip(&n) {
                *a += b;
            }
        }
        (x, counts)
    }
}

/// Burn the mixed composition with the full network (plan P.6) at the
/// previous model's ρ, T (extrapolated through the step while the core burns
/// quietly, [`StarModel::drift`]): a mixed zone as one unit, with uniform composition and
/// the mass average of its rate coefficients, every other point on its own.
fn burn_network(
    model: &StarModel,
    physics: &Physics,
    mut comps: Vec<Composition>,
    dt_s: f64,
) -> (Vec<Composition>, [f64; 3]) {
    use crate::physics::network::{self, ENERGY, NR};
    let p = &model.profile;
    let n = p.len();
    let f_cno = model.params.f_cno;
    let dm = point_masses(&p.m);
    // The rates at the beginning of the step and, where the drift is known, at
    // its end: with those of the beginning alone the burning lags behind.
    let coefficients = |k: usize, c: &Composition, end: bool| {
        let [d_rho, d_t] = match &model.drift {
            Some(d) if end => d[k].map(|v| (v * dt_s).clamp(-MAX_DRIFT, MAX_DRIFT)),
            _ => [0.0; 2],
        };
        let (rho, t) = (p.rho[k] * d_rho.exp(), p.t[k] * d_t.exp());
        physics.nuclear.network_coefficients(rho, t, screening_eta(model, physics, k), c).unwrap_or([0.0; NR])
    };
    let shell = MovingShell::new(model, physics, dt_s);
    let mut fuel = [0.0; 3];
    let mut zones = mixed_runs(model).into_iter().peekable();
    let mut k = 0;
    while k < n {
        let end = match zones.next_if(|z| z.0 <= k) {
            Some((_, b)) => b,
            None => k,
        };
        let mass: f64 = dm[k..=end].iter().sum::<f64>();
        if end > k {
            homogenise(&mut comps[k..=end], &dm[k..=end], f_cno);
        }
        let c = comps[k];
        let zone_mean = |at_end: bool| {
            let mut mean = [0.0; NR];
            for (i, w) in dm.iter().enumerate().take(end + 1).skip(k) {
                for (m, v) in mean.iter_mut().zip(coefficients(i, &c, at_end)) {
                    *m += v * w / mass.max(f64::MIN_POSITIVE);
                }
            }
            mean
        };
        let mean = zone_mean(false);
        let (x, counts) = match &shell {
            Some(s) if end == k && c.x > 0.0 && s.reaches(k) => s.integrate(p.q[k], &mean, &c, dt_s),
            _ if model.drift.is_some() => {
                network::integrate_changing(&mean, &zone_mean(true), network::species(&c), dt_s)
            }
            _ => network::integrate(&mean, network::species(&c), dt_s),
        };
        let e = |r: std::ops::Range<usize>| r.map(|r| counts[r] * ENERGY[r]).sum::<f64>() * mass;
        fuel[0] += e(0..6);
        fuel[1] += e(6..7);
        fuel[2] += e(7..NR);
        let burnt = carried([x[0], x[1] + x[2], c.z, 0.0, 0.0, x[1]], [x[3], x[4], x[5], x[6], x[7]], f_cno);
        comps[k..=end].iter_mut().for_each(|v| *v = burnt);
        k = end + 1;
    }
    (comps, fuel)
}

/// The composition of every point of `model`, as stored in its profile.
pub fn model_compositions(model: &StarModel) -> Vec<Composition> {
    (0..model.profile.len()).map(|k| model.profile.composition_at(k, model.params.f_cno)).collect()
}

/// Every mixed zone of `model` mixed to its mass average (no burning).
pub fn instant_mixing(model: &StarModel) -> Vec<Composition> {
    let f_cno = model.params.f_cno;
    let dm = point_masses(&model.profile.m);
    let mut comps = model_compositions(model);
    if let Some(c) = model.partial_core {
        homogenise(&mut comps[..=c.core], &dm[..=c.core], f_cno);
        let mut mean = comps[..=c.end].to_vec();
        homogenise(&mut mean, &dm[..=c.end], f_cno);
        for v in comps[..=c.end].iter_mut() {
            *v = Composition::from_values(v.lerp(&mean[0], c.fraction).values(), f_cno);
        }
    }
    for (a, b) in mixed_runs(model) {
        homogenise(&mut comps[a..=b], &dm[a..=b], f_cno);
    }
    // Normalise every point, mixed or not.
    comps.iter().map(|c| renormalised(c, f_cno)).collect()
}

/// Replace the compositions of a zone by their mass average (weights `dm`).
fn homogenise(zone: &mut [Composition], dm: &[f64], f_cno: f64) {
    let mass: f64 = dm.iter().sum::<f64>().max(f64::MIN_POSITIVE);
    let values: Vec<[f64; N_VALUES]> = zone.iter().map(Composition::values).collect();
    let avg = std::array::from_fn(|i| values.iter().zip(dm).map(|(v, d)| v[i] * d).sum::<f64>() / mass);
    let mean = Composition::from_values(avg, f_cno);
    zone.iter_mut().for_each(|c| *c = mean);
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
        let c = super::mixing::coefficients(p, &model.zones, &model.params, model.mix_core_end);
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
    let mut x3: Vec<f64> = mixed.iter().map(|c| c.x_he3).collect();
    let r = burning_rates(model);
    let p = &model.profile;
    // CNO part of the hydrogen burning rate, zone-averaged like `r.h` (the
    // network cells burn their pp share themselves).
    let cno_rate = if x3.iter().any(|v| *v > 0.0) {
        let mut h: Vec<f64> = p.eps_cno.iter().map(|e| e / Q_CNO).collect();
        let dm = point_masses(&p.m);
        for (a, b) in mixed_runs(model) {
            let mass: f64 = dm[a..=b].iter().sum::<f64>().max(f64::MIN_POSITIVE);
            let avg = (a..=b).map(|k| h[k] * dm[k]).sum::<f64>() / mass;
            h[a..=b].iter_mut().for_each(|v| *v = avg);
        }
        h
    } else {
        Vec::new()
    };
    for k in 0..n {
        if x3[k] > 0.0 && x[k] > 0.0 {
            // pp chain with ³He out of equilibrium (plan P.6), at the previous
            // model's ρ, T, η; then the CNO cycle.
            let c = mixed[k];
            let lam = crate::physics::nuclear::pp_lambdas(p.rho[k], p.t[k], p.eta[k], &c);
            let (dx, dx3, dy) = crate::physics::pp_network::step(p.rho[k], x[k], y[k], x3[k], &lam, dt_s);
            x[k] += dx;
            y[k] += dy;
            x3[k] = (x3[k] + dx3).max(0.0);
            let burnt = (cno_rate[k] * dt_s).min(x[k]).max(0.0);
            x[k] -= burnt;
            y[k] += burnt;
        } else {
            let burnt_h = (r.h[k] * dt_s).min(x[k]).max(0.0);
            x[k] -= burnt_h;
            y[k] += burnt_h;
        }
        let burnt_he = (r.he[k] * dt_s).min(y[k]).max(0.0);
        y[k] -= burnt_he;
        xc[k] += burnt_he;
        // ¹²C + α → ¹⁶O: a gram of carbon takes ⅓ g of helium.
        let burnt_c = (r.c[k] * dt_s).min(xc[k]).min(3.0 * y[k]).max(0.0);
        xc[k] -= burnt_c;
        y[k] -= burnt_c / 3.0;
        xo[k] += 4.0 / 3.0 * burnt_c;
    }
    // Network cells burn individually: mix the mixed zones again (mass
    // average, conservative), as the zone-averaged rates do for the rest.
    if x3.iter().any(|v| *v > 0.0) {
        let dm = point_masses(&p.m);
        for (a, b) in mixed_runs(model) {
            if !(a..=b).any(|k| x3[k] > 0.0) {
                continue;
            }
            let mass: f64 = dm[a..=b].iter().sum::<f64>().max(f64::MIN_POSITIVE);
            for v in [&mut x, &mut y, &mut x3] {
                let avg = (a..=b).map(|k| v[k] * dm[k]).sum::<f64>() / mass;
                v[a..=b].iter_mut().for_each(|e| *e = avg);
            }
        }
    }
    let f_cno = model.params.f_cno;
    (0..n).map(|k| with_he3(normalised(x[k], y[k], z[k], xc[k], xo[k], f_cno), x3[k])).collect()
}

/// Composition from (possibly slightly unnormalised) mass fractions, scaled
/// to sum to 1, with the CNO catalysts f_CNO Z₀ + X_C.
/// `c` with the ³He mass fraction `x3` (plan P.6), limited to Y.
pub(crate) fn with_he3(c: Composition, x3: f64) -> Composition {
    Composition { x_he3: x3.clamp(0.0, c.y), ..c }
}

/// Composition from the carried quantities X, Y, Z₀, X_C, X_O, X(³He) and the
/// tracked metals after a mixing, burning or remapping step: non-negative and
/// scaled to Σ X = 1. With tracked metals X_C and X_O follow from them and from
/// 1 − X − Y − Z₀ ([`Composition::from_values`]), whatever is passed.
pub(crate) fn carried(v: [f64; 6], net: [f64; 5], f_cno: f64) -> Composition {
    let [x, y, z, x_c, x_o, x3] = v;
    if net.iter().all(|n| *n <= 0.0) {
        return with_he3(normalised(x, y, z, x_c, x_o, f_cno), x3);
    }
    let v = [x, y, z].map(|v| v.max(0.0));
    let s = v.iter().sum::<f64>().max(1.0);
    let [x, y, z] = v.map(|v| v / s);
    let net = net.map(|n| n.max(0.0));
    let c = Composition::from_values([x, y, z, 0.0, 0.0, x3, net[0], net[1], net[2], net[3], net[4]], f_cno);
    with_he3(c, x3)
}

/// `c` normalised as after a composition step.
fn renormalised(c: &Composition, f_cno: f64) -> Composition {
    carried([c.x, c.y, c.z, c.x_c, c.x_o, c.x_he3], c.net, f_cno)
}

pub(crate) fn normalised(x: f64, y: f64, z: f64, x_c: f64, x_o: f64, f_cno: f64) -> Composition {
    let v = [x, y, z, x_c, x_o].map(|v| v.max(0.0));
    let s: f64 = v.iter().sum();
    let [x, y, z, x_c, x_o] = v.map(|v| v / s);
    Composition { x, y, z, x_cno: Composition::cno_catalysts(f_cno, z, x_c), x_c, x_o, x_he3: 0.0, net: [0.0; 5] }
}

/// Largest change of ln r, ln P, ln T over the star, and of ln L at the
/// surface, from the old solution `y_old` (on the new model's mesh) and
/// luminosity `l_old` to the new model `b`.
///
/// `shifted`: the old solution at the mass coordinates less the growth of the
/// core. A burning shell carries its steep profile outward through the mesh, so
/// at a fixed mass ln P changes by the profile of the shell even when the star
/// does not change; a point near the shell is then compared with the old point
/// at the same distance from the shell. The smaller of the two changes counts
/// (plan P.4).
fn max_change(y_old: &[f64], shifted: Option<&[f64]>, l_old: f64, b: &StarModel) -> f64 {
    let mut d: f64 = 0.0;
    for k in 0..b.profile.len() {
        let change = |y: &[f64]| {
            [I_LNR, I_LNP, I_LNT].iter().map(|j| (b.solution[k * NVAR + j] - y[k * NVAR + j]).abs()).fold(0.0, f64::max)
        };
        let here = change(y_old);
        d = d.max(shifted.map_or(here, |s| here.min(change(s))));
    }
    d.max((b.globals.luminosity / l_old).ln().abs())
}

/// The solution vector `y` on the mesh `q`, linear in q, at the points `at`.
fn interpolate_solution(q: &[f64], y: &[f64], at: &[f64]) -> Vec<f64> {
    let n = q.len();
    let mut out = Vec::with_capacity(at.len() * NVAR);
    for &x in at {
        let i = q.partition_point(|&v| v < x).clamp(1, n - 1);
        let w = ((x - q[i - 1]) / (q[i] - q[i - 1])).clamp(0.0, 1.0);
        out.extend((0..NVAR).map(|j| y[(i - 1) * NVAR + j] + w * (y[i * NVAR + j] - y[(i - 1) * NVAR + j])));
    }
    out
}

/// Largest |r̈| r²/(G m) at fixed m from three models (plan P.10): the
/// model before the previous one (`m_b`, `r_b` at `age_b`), the previous and
/// the new one, r̈ ≈ 2 (v₂ − v₁)/(Δt₁ + Δt₂) with the velocities over the two
/// steps; r interpolated linearly in m. The central point is skipped, and so
/// are layers whose dynamical time √(r³/Gm) exceeds a tenth of the step: they
/// cannot follow changes that fast, do not move, and the second difference
/// would only measure the tolerance of the solver (the envelope of a giant,
/// with a dynamical time of days, during a helium flash with steps of hours).
pub fn acceleration_ratio(m_b: &[f64], r_b: &[f64], age_b: f64, old: &StarModel, new: &StarModel) -> f64 {
    let at = |m: &[f64], r: &[f64], x: f64| -> f64 {
        let n = m.len();
        let i = m.partition_point(|&v| v < x).clamp(1, n - 1);
        let w = ((x - m[i - 1]) / (m[i] - m[i - 1])).clamp(0.0, 1.0);
        r[i - 1] + w * (r[i] - r[i - 1])
    };
    let dt1 = (old.globals.age_yr - age_b) * YEAR;
    let dt2 = (new.globals.age_yr - old.globals.age_yr) * YEAR;
    if !(dt1 > 0.0 && dt2 > 0.0) {
        return 0.0;
    }
    let p = &new.profile;
    let mut worst: f64 = 0.0;
    for k in 1..p.len() {
        let x = p.m[k];
        let (r0, r1, r2) = (at(m_b, r_b, x), at(&old.profile.m, &old.profile.r, x), p.r[k]);
        if r2 * r2 * r2 / (crate::constants::G * x) > (0.1 * dt1.min(dt2)).powi(2) {
            continue;
        }
        let acc = 2.0 * ((r2 - r1) / dt2 - (r1 - r0) / dt1) / (dt1 + dt2);
        worst = worst.max(acc.abs() * r2 * r2 / (crate::constants::G * x));
    }
    worst
}

/// λ_max = max L_rad/L_Edd and β_min = min P_gas/P of a model as MESA forms
/// them for MLT++ (plan P.17): β_min over all points, times (1 + X_c); λ_max over
/// the points outside the β minimum, with L_rad = L ∇/∇_rad and
/// L_Edd = 4πcGm/κ.
pub fn eddington_measures(model: &StarModel) -> (f64, f64) {
    use crate::constants::{C, FOUR_PI, G};
    let p = &model.profile;
    let n = p.len();
    let (k_beta, beta) = (0..n).map(|k| (k, p.beta[k])).fold((0, 1.0), |a, b| if b.1 < a.1 { b } else { a });
    let beta = beta * (1.0 + p.x[0]);
    let lambda = (k_beta.max(1)..n)
        .map(|k| {
            let l_rad = p.l[k] * (p.nabla[k] / p.nabla_rad[k]).min(1.0);
            l_rad * p.kappa[k] / (FOUR_PI * C * G * p.m[k])
        })
        .fold(0.0, f64::max)
        .min(1.0);
    (lambda, beta)
}

/// MLT++ boost fraction of a model (plan P.17).
pub fn mltpp_boost(model: &StarModel) -> f64 {
    let (lambda, beta) = eddington_measures(model);
    crate::physics::mltpp::boost_fraction(lambda, beta)
}

/// Helium-core mass [M☉] with the edge X = 10⁻³ interpolated linearly in q
/// between the last point below and the first point above it (plan P.4).
/// Unlike [`crate::structure::model::Globals::he_core_q`], which jumps by a whole
/// cell when a point crosses the threshold, it changes continuously in time;
/// a time-step limit on the point-wise value can never be met when one cell
/// holds more than the limit (the step then shrinks without end as the
/// crossing approaches).
pub fn he_core_mass_interpolated(model: &StarModel) -> f64 {
    let p = &model.profile;
    let lim = X_EXHAUSTED;
    let k = p.x.iter().take_while(|&&x| x < lim).count();
    let q = if k == 0 {
        0.0
    } else if k >= p.len() {
        1.0
    } else {
        let (x0, x1) = (p.x[k - 1], p.x[k]);
        let w = ((lim - x0) / (x1 - x0)).clamp(0.0, 1.0);
        p.q[k - 1] + w * (p.q[k] - p.q[k - 1])
    };
    q * model.globals.mass
}

/// Largest change of the post-main-sequence quantities relative to their
/// limits (plan P.4): ln L_He (where L_He > 10⁻³ L in both models), the
/// helium-core mass and η_c. 0 when the limits are off.
fn phase_change_ratio(old: &StarModel, new: &StarModel, o: &EvolutionOptions) -> f64 {
    let (a, b) = (&old.globals, &new.globals);
    let mut r: f64 = 0.0;
    if o.dlog_lhe.is_finite() && a.l_he_lsun > 1e-3 * a.luminosity && b.l_he_lsun > 1e-3 * b.luminosity {
        r = r.max((b.l_he_lsun / a.l_he_lsun).ln().abs() / o.dlog_lhe);
    }
    if o.dm_core_max.is_finite() {
        // Only the growth of an existing core: when a convective core runs out
        // of hydrogen, the whole mixed core (uniform X) crosses the threshold
        // in one step, an event that no step size can resolve (a limit on it
        // made the 5 M☉ run's step shrink without end at X_c = 10⁻³).
        let (ma, mb) = (he_core_mass_interpolated(old), he_core_mass_interpolated(new));
        if ma > 0.0 && mb > 0.0 {
            r = r.max((mb - ma).abs() / o.dm_core_max);
        }
    }
    if o.deta_max.is_finite() && a.eta_c.is_finite() && b.eta_c.is_finite() {
        r = r.max((b.eta_c - a.eta_c).abs() / o.deta_max);
    }
    r
}

/// The phase after `before`, a helium flash lasting until the core is no longer
/// degenerate (η_c < [`HELIUM_FLASH_ETA`]): between the sub-flashes L_He falls
/// below the threshold of [`classify`], which would call the star a red giant.
fn flash_lasts(before: Phase, now: Phase, eta_c: f64) -> Phase {
    match now {
        Phase::ShellHydrogen | Phase::RedGiant | Phase::CoreHelium
            if before == Phase::HeliumFlash && eta_c > HELIUM_FLASH_ETA =>
        {
            Phase::HeliumFlash
        }
        _ => now,
    }
}

/// Evolutionary phase from the model's state (plan P.8 for the phases past
/// the red-giant branch; the first thermal pulse needs the run's history, see
/// [`Evolution`]).
pub fn classify(m: &StarModel, r_zams: f64) -> Phase {
    let g = &m.globals;
    if g.x_c < X_EXHAUSTED && g.y_c < X_EXHAUSTED && g.co_core_q > 0.0 {
        Phase::EarlyAgb
    } else if g.eta_c > HELIUM_FLASH_ETA && g.l_he_lsun >= HELIUM_IGNITION_LSUN {
        Phase::HeliumFlash
    } else if g.frac_3a + g.frac_ca + g.frac_aa > 0.1 {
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

    /// Plan P.8: phases past core helium burning and the new stops, on a
    /// solar model whose globals are set to the states in question (the
    /// classification and the stops look at the globals only).
    #[test]
    fn phases_and_stops_after_core_helium_burning() {
        let base = sun();
        let r_zams = base.globals.radius;
        let with = |f: &dyn Fn(&mut crate::structure::model::Globals)| {
            let mut m = base.clone();
            f(&mut m.globals);
            m
        };
        let core_he = with(&|g| {
            g.x_c = 0.0;
            g.y_c = 0.5;
            g.frac_3a = 0.9;
        });
        assert_eq!(classify(&core_he, r_zams), Phase::CoreHelium);
        let flash = with(&|g| {
            g.x_c = 0.0;
            g.eta_c = 5.0;
            g.l_he_lsun = 1e4;
            g.frac_3a = 0.9;
        });
        assert_eq!(classify(&flash, r_zams), Phase::HeliumFlash);
        // Between two sub-flashes, and after the last.
        assert_eq!(flash_lasts(Phase::HeliumFlash, Phase::RedGiant, 15.0), Phase::HeliumFlash);
        assert_eq!(flash_lasts(Phase::HeliumFlash, Phase::CoreHelium, 2.0), Phase::CoreHelium);
        assert_eq!(flash_lasts(Phase::RedGiant, Phase::RedGiant, 15.0), Phase::RedGiant);
        let agb = with(&|g| {
            g.x_c = 0.0;
            g.y_c = 1e-4;
            g.co_core_q = 0.1;
            g.he_core_q = 0.3;
        });
        assert_eq!(classify(&agb, r_zams), Phase::EarlyAgb);
        // The end of core helium burning stops a run that asks for it.
        let opts = EvolutionOptions { stop: StopCondition::EndOfCoreHelium, ..Default::default() };
        let mut e = Evolution::resume(agb.clone(), 1e3, r_zams, opts);
        match e.step(&Physics::analytic(), &mut NoControl).unwrap() {
            EvolutionStep::Finished(r) => assert!(r.contains("end of core helium burning"), "{r}"),
            other => panic!("{other:?}"),
        }
        // A thermal pulse: L_He ten times its early-AGB minimum and above L_H.
        let (mut lmin, mut pulsing) = (f64::INFINITY, false);
        let quiet = with(&|g| {
            g.he_core_q = 0.55;
            g.co_core_q = 0.53;
            g.l_he_lsun = 10.0;
            g.l_h_lsun = 100.0;
        });
        let pulse = with(&|g| {
            g.he_core_q = 0.55;
            g.co_core_q = 0.53;
            g.l_he_lsun = 1e5;
            g.l_h_lsun = 100.0;
        });
        // The helium shell igniting around a small C/O core is not a pulse.
        let thick = |l_he: f64| {
            with(&|g| {
                g.he_core_q = 0.55;
                g.co_core_q = 0.2;
                g.l_he_lsun = l_he;
                g.l_h_lsun = 10.0;
            })
        };
        for l_he in [1.0, 100.0] {
            let m = thick(l_he);
            assert_eq!(Evolution::thermal_pulse_check(&mut lmin, &mut pulsing, Phase::EarlyAgb, &m), Phase::EarlyAgb);
        }
        assert_eq!(Evolution::thermal_pulse_check(&mut lmin, &mut pulsing, Phase::EarlyAgb, &quiet), Phase::EarlyAgb);
        assert_eq!(
            Evolution::thermal_pulse_check(&mut lmin, &mut pulsing, Phase::EarlyAgb, &pulse),
            Phase::ThermallyPulsingAgb
        );
        assert_eq!(
            Evolution::thermal_pulse_check(&mut lmin, &mut pulsing, Phase::EarlyAgb, &quiet),
            Phase::ThermallyPulsingAgb
        );
        // Carbon ignition ends runs with the red-giant core physics only.
        let hot = with(&|g| g.tc = 7e8);
        let opts = EvolutionOptions { stop: StopCondition::CarbonIgnition, ..Default::default() };
        let e = Evolution::resume(hot, 1e3, r_zams, opts);
        assert!(e.stop_reason(&Physics::analytic()).is_some_and(|r| r.contains("3 × 10⁸")));
        let rg = Physics::from_options(&crate::physics::options::PhysicsOptions::red_giant());
        assert!(e.stop_reason(&rg).is_some_and(|r| r.contains("carbon ignition")));
    }

    /// Plan P.4: the interpolated helium-core mass is continuous when a point
    /// crosses X = 10⁻³ (the point-wise one jumps by a whole cell; a limit on
    /// it made the time step shrink without end, found in the 1 M☉ run).
    #[test]
    fn interpolated_core_mass_is_continuous() {
        let mut m = sun();
        let n = m.profile.len();
        let k = n / 4;
        let set = |m: &mut StarModel, xk: f64| {
            for (j, x) in m.profile.x.iter_mut().enumerate() {
                *x = if j < k {
                    0.0
                } else if j == k {
                    xk
                } else {
                    0.7
                };
            }
        };
        set(&mut m, X_EXHAUSTED * (1.0 + 1e-9));
        let above = he_core_mass_interpolated(&m);
        set(&mut m, X_EXHAUSTED * (1.0 - 1e-9));
        let below = he_core_mass_interpolated(&m);
        let cell = (m.profile.q[k + 1] - m.profile.q[k]) * m.globals.mass;
        assert!((above - below).abs() < 1e-6 * cell, "{above} vs {below}");
        assert!((above - m.profile.q[k] * m.globals.mass).abs() < 1e-6 * cell);
    }

    /// Plan P.10: the acceleration of a homologous expansion with constant r̈/r,
    /// where the layers can follow it, and nothing from layers that cannot.
    #[test]
    fn acceleration_of_a_homologous_expansion() {
        let m0 = sun();
        let at = |factor: f64, age_s: f64| {
            let mut m = m0.clone();
            m.profile.r.iter_mut().for_each(|r| *r *= factor);
            m.globals.age_yr = age_s / YEAR;
            m
        };
        // r = r₀ (1 + ½ a t²): r̈ = a r₀; the Sun's dynamical time is 1600 s.
        let (a, dt) = (1e-14, 1e5);
        let ratio = |dt: f64| {
            let (m1, m2) = (at(1.0 + 0.5 * a * dt * dt, dt), at(1.0 + 0.5 * a * 4.0 * dt * dt, 2.0 * dt));
            acceleration_ratio(&m0.profile.m, &m0.profile.r, 0.0, &m1, &m2)
        };
        let p = &m0.profile;
        let expected = (1..p.len()).map(|k| a * p.r[k].powi(3) / (G * p.m[k])).fold(0.0, f64::max);
        assert!((ratio(dt) / expected - 1.0).abs() < 1e-3, "{:e} vs {expected:e}", ratio(dt));
        // Steps of a second: no layer can follow.
        assert_eq!(ratio(1.0), 0.0);
    }

    /// Plan P.9: a helium-burning core takes no more helium from beyond its
    /// mixed part than it burns, whether it has grown there by itself or by an
    /// extension.
    #[test]
    fn helium_ingestion_is_limited_to_what_the_core_burns() {
        let mut m = solve_model(
            &StarParams { mass: 3.0, n_points: 300, ..StarParams::sun() },
            &Physics::analytic(),
            None,
            &mut NoControl,
        )
        .unwrap();
        let n = m.profile.len();
        let core = m.profile.convective.iter().take_while(|&&c| c).count() - 1;
        let set = |m: &mut StarModel, y: &dyn Fn(usize) -> f64| {
            for k in 0..n {
                m.profile.x[k] = 0.0;
                m.profile.y[k] = y(k);
                m.profile.x_c[k] = 0.98 - y(k);
                m.profile.eps_pp[k] = 0.0;
                m.profile.eps_cno[k] = 0.0;
                m.profile.eps_3a[k] = if k <= core { 1e3 } else { 0.0 };
            }
        };
        // A uniform core: nothing to limit.
        set(&mut m, &|_| 0.1);
        assert_eq!(helium_ingestion_limit(&m, 1e6), None);
        // The convective core has grown into helium-rich gas (a breathing pulse):
        // only the part mixed before is certain to mix completely.
        set(&mut m, &|k| if k < core / 2 { 0.09 } else { 0.4 });
        let grown = helium_ingestion_limit(&m, 1e6).unwrap();
        assert!(grown.core == core / 2 - 1 && grown.end == core && grown.fraction < 1e-3);
        // With plenty of helium at the centre the core grows freely.
        set(&mut m, &|k| if k < core / 2 { 0.11 } else { 0.4 });
        assert_eq!(helium_ingestion_limit(&m, 1e6), None);
        // An extension of 20 points into gas of Y = 0.9: partial mixing that
        // brings in exactly what the core burns, complete mixing in a long step.
        set(&mut m, &|k| if k <= core { 0.1 } else { 0.9 });
        m.mix_core_end = Some(core + 20);
        let dt = 1e-3 / burning_rates(&m).he[0];
        assert_eq!(helium_ingestion_limit(&m, 1e6 * dt), None);
        let partial = helium_ingestion_limit(&m, dt).unwrap();
        assert!(partial.core == core && partial.end == core + 20 && partial.fraction > 0.0 && partial.fraction < 1.0);
        let dm = point_masses(&m.profile.m);
        let helium = |y: &dyn Fn(usize) -> f64| (0..n).map(|k| y(k) * dm[k]).sum::<f64>();
        let before = helium(&|k| m.profile.y[k]);
        m.partial_core = Some(partial);
        assert_eq!(mixed_runs(&m)[0], (0, core));
        let mixed = instant_mixing(&m);
        assert!((mixed[0].y - 0.101).abs() < 1e-9 && (mixed[core].y - mixed[0].y).abs() < 1e-14, "{}", mixed[0].y);
        assert!(mixed[core + 20].y < 0.9 && mixed[core + 21].y == 0.9);
        assert!((helium(&|k| mixed[k].y) / before - 1.0).abs() < 1e-13);
    }

    #[test]
    fn settling_does_not_create_hydrogen_at_a_helium_carbon_jump() {
        let mut m = sun();
        let p = &mut m.profile;
        let edge = p.q.partition_point(|&q| q < 0.15) - 1;
        p.x.fill(0.0);
        p.y.fill(0.93);
        p.y[..=edge].fill(0.73);
        p.x_c = p.y.iter().map(|y| 0.98 - y).collect();
        let dt = 1e5 * YEAR;
        for coefficient in [0.0, 1e12] {
            let d = vec![coefficient; p.len()];
            m.params.mixing.settling = false;
            let plain = super::super::mixing::diffuse(p, &m.params, &d, dt);
            m.params.mixing.settling = true;
            let mixed = super::super::mixing::diffuse(p, &m.params, &d, dt);
            for (a, b) in mixed.iter().zip(&plain) {
                assert!(a.x.abs() < 1e-13);
                assert!((a.z - b.z).abs() < 1e-13 && (a.y - b.y).abs() < 1e-13);
            }
            if coefficient > 0.0 {
                assert!(mixed[edge].y > p.y[edge]);
            }
        }
    }

    #[test]
    fn closed_ingestion_face_blocks_settling_too() {
        let mut m = sun();
        m.params.mixing.settling = true;
        let p = &m.profile;
        let dm = point_masses(&p.m);
        let edge = p.q.partition_point(|&q| q < 0.5) - 1;
        let d = vec![0.0; p.len()];
        let dt = 1e6 * YEAR;
        let transfer = |face| {
            let mixed = super::super::mixing::diffuse_with_barrier(p, &m.params, &d, dt, face);
            (0..=edge).map(|k| (mixed[k].y - p.y[k]) * dm[k]).sum::<f64>() / p.m[edge]
        };
        assert!(transfer(None).abs() > 1e-10);
        assert!(transfer(Some(edge)).abs() < 1e-14);
    }

    #[test]
    fn diffusive_ingestion_limits_the_integrated_flux_on_retries() {
        let physics = Physics::analytic();
        let mut m =
            solve_model(&StarParams { mass: 3.0, n_points: 300, ..StarParams::sun() }, &physics, None, &mut NoControl)
                .unwrap();
        let p = &mut m.profile;
        let core = p.convective.iter().take_while(|&&c| c).count() - 1;
        p.x.fill(0.0);
        p.y.fill(0.9);
        p.y[..=core].fill(0.2);
        p.x_c = p.y.iter().map(|y| 0.98 - y).collect();
        p.eps_pp.fill(0.0);
        p.eps_cno.fill(0.0);
        p.eps_3a.fill(0.0);
        p.eps_3a[..=core].fill(1e3);
        let dm = point_masses(&p.m);
        let mass = dm[..=core].iter().sum::<f64>();
        let total = |v: &[Composition], i: usize| v.iter().zip(&dm).map(|(c, d)| c.values()[i] * d).sum::<f64>();
        let before = model_compositions(&m);
        m.params.mixing.diffusion = true;
        for exponential in [false, true] {
            m.params.mixing.f_ov = if exponential { 0.016 } else { 0.0 };
            m.mix_core_end = (!exponential).then_some(core + 10);
            for budget in [1e-4, 1e-6] {
                m.partial_core = None;
                let dt = budget / burning_rates(&m).he[0];
                let open = diffusion_trial(&m, dt).unwrap();
                let limit = helium_ingestion_limit(&m, dt).unwrap();
                assert_eq!(limit.core, core);
                m.partial_core = Some(limit);
                assert_eq!(mixed_runs(&m)[0], (0, core));
                let mixed = limited_diffusion(&m, dt, open);
                let mean = (0..=core).map(|k| mixed[k].y * dm[k]).sum::<f64>() / mass;
                assert!(mean > 0.2 && mean <= 0.2 + budget + 1e-12, "{mean}");
                for i in 0..N_VALUES {
                    assert!((total(&mixed, i) - total(&before, i)).abs() < mass * 1e-11);
                }
            }
        }
    }

    /// Plan 1.2: wherever ε_3α > 0 the helium consumption limits the step.
    #[test]
    fn helium_burning_gets_a_finite_limit() {
        let mut m = sun();
        let n = m.profile.len();
        m.profile.eps_pp = vec![0.0; n];
        m.profile.eps_cno = vec![0.0; n];
        m.profile.eps_3a = vec![0.0; n];
        assert_eq!(burn_limit_s(&m, 0.01, None), f64::INFINITY);
        m.profile.eps_3a[0] = 1e3;
        let limit = burn_limit_s(&m, 0.01, None);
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
        let (comps, _) = advance_composition(&m, &Physics::analytic(), dt);
        for k in a..=b {
            assert!((comps[k].x - comps[0].x).abs() < 1e-15);
        }
        assert!((comps[0].x - (m.profile.x[0] - h[0] * dt)).abs() < 1e-12);
        // A step that would burn more than the zone holds empties it, uniformly.
        let (comps, _) = advance_composition(&m, &Physics::analytic(), 3.0 * dt);
        assert!((a..=b).all(|k| comps[k].x == 0.0));
    }
}
