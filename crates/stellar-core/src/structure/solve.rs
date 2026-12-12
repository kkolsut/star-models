//! Solve driver: cold start from a polytrope, warm start / continuation from a
//! previously converged model, with step halving when Newton fails.

use super::equations::{I_LNP, I_LNR, I_LNT, NVAR, PrevStep, StructureProblem};
use super::initial::{
    PRE_MS_TC, PRE_MS_TEFF_GUESS, polytrope_guess, pre_main_sequence_guess, pre_main_sequence_radius,
};
use super::mesh::{make_mesh, remap};
use super::model::{Residuals, StarModel, StarParams, build_model, sanity_check};
use crate::composition::Composition;
use crate::physics::Physics;
use crate::solver::{HenyeyNewton, NewtonOptions, StepOutcome};

#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum SolveError {
    #[error("invalid parameters: {0}")]
    InvalidParams(String),
    #[error("solver did not converge: {0}")]
    NoConvergence(String),
    #[error("cancelled")]
    Cancelled,
}

/// Progress events emitted while solving.
#[derive(Debug, Clone, PartialEq)]
pub enum SolveEvent {
    Stage(String),
    Iteration { iter: usize, max_correction: f64, residual: f64, damping: f64 },
}

/// Hook for progress reporting and cancellation.
pub trait SolveControl {
    fn cancelled(&self) -> bool {
        false
    }
    fn report(&mut self, _event: SolveEvent) {}
}

/// A [`SolveControl`] that never cancels and ignores progress.
pub struct NoControl;
impl SolveControl for NoControl {}

const COLD_START: NewtonOptions = NewtonOptions::new(250, 1e-8);
const WARM_START: NewtonOptions = NewtonOptions::new(60, 1e-8);
/// Largest residual of any discretised equation accepted in a converged model.
const MAX_RESIDUAL: f64 = 1e-6;
/// Smallest continuation step (as a fraction of the full path).
const MIN_STEP: f64 = 1.0 / 1024.0;

/// Compute a ZAMS model for `params`.
///
/// If `warm` is given, the solver continues from that converged model, which
/// is much faster and more robust for small parameter changes. Otherwise (or
/// if that fails) it starts from an n = 3 polytrope. If that also fails, it
/// solves a 1 M☉ reference model and continues from there.
pub fn solve_model(
    params: &StarParams,
    physics: &Physics,
    warm: Option<&StarModel>,
    ctl: &mut dyn SolveControl,
) -> Result<StarModel, SolveError> {
    params.validate().map_err(SolveError::InvalidParams)?;
    let model = solve_static(params, physics, warm, ctl)?;
    if params.omega > 0.0 || model.profile.j.iter().any(|&j| j != 0.0) {
        spin_up(model, params, physics, ctl)
    } else {
        Ok(model)
    }
}

/// Largest change of R between two passes of the rotating ZAMS iteration.
const SPIN_TOL: f64 = 1e-6;

/// Rotating ZAMS model (plan 5.2): solid rotation at Ω = ω Ω_crit(R) with
/// Ω_crit² = 8GM/(27R³). j = ⅔Ωr² depends on the radii, so the structure is
/// solved repeatedly, each pass warm-started from the last and with j from its
/// radii, until R changes by less than 10⁻⁶. If a pass fails, ω is approached
/// in smaller steps. ω = 0 gives the non-rotating model.
fn spin_up(
    model: StarModel,
    params: &StarParams,
    physics: &Physics,
    ctl: &mut dyn SolveControl,
) -> Result<StarModel, SolveError> {
    let target = params.omega;
    let mass = params.mass * crate::constants::M_SUN;
    let comp = params.composition().map_err(|e| SolveError::InvalidParams(e.to_string()))?;
    let mut current = model;
    let mut done = if current.profile.j.iter().any(|&j| j != 0.0) { current.globals.omega_frac } else { 0.0 };
    let mut step = target - done;
    loop {
        let w = if (target - done).abs() <= step.abs() { target } else { done + step };
        ctl.report(SolveEvent::Stage(format!("rotating model, Ω/Ω_crit = {w:.3}")));
        match spin_passes(&current, params, w, mass, comp, physics, ctl) {
            Ok(m) => {
                current = m;
                done = w;
                if w == target {
                    current.params = params.clone();
                    return Ok(current);
                }
                step *= 2.0;
            }
            Err(SolveError::Cancelled) => return Err(SolveError::Cancelled),
            Err(e) => {
                step *= 0.5;
                if step.abs() < 1e-3 {
                    return Err(e);
                }
            }
        }
    }
}

/// The passes of [`spin_up`] at one ω.
fn spin_passes(
    from: &StarModel,
    params: &StarParams,
    omega_frac: f64,
    mass: f64,
    comp: Composition,
    physics: &Physics,
    ctl: &mut dyn SolveControl,
) -> Result<StarModel, SolveError> {
    let q = from.profile.q.clone();
    let mut current = from.clone();
    for _ in 0..30 {
        let radius = current.globals.radius * crate::constants::R_SUN;
        let omega = omega_frac * crate::rotation::critical_omega(mass, radius);
        let j: Vec<f64> = current.profile.r.iter().map(|r| 2.0 / 3.0 * omega * r * r).collect();
        let next = solve_structure_rotating(
            params,
            params.mass,
            physics,
            &q,
            vec![comp; q.len()],
            None,
            j,
            current.solution.clone(),
            current.l_scale,
            WARM_START,
            ctl,
        )?;
        let change = (next.globals.radius / current.globals.radius - 1.0).abs();
        current = next;
        if change < SPIN_TOL {
            return Ok(current);
        }
    }
    Err(SolveError::NoConvergence("rotating ZAMS: R did not settle in 30 passes".into()))
}

/// The static (non-rotating) solve of [`solve_model`].
fn solve_static(
    params: &StarParams,
    physics: &Physics,
    warm: Option<&StarModel>,
    ctl: &mut dyn SolveControl,
) -> Result<StarModel, SolveError> {
    if let Some(w) = warm {
        match continuation(w, params, physics, ctl) {
            Ok(m) => return Ok(m),
            Err(SolveError::Cancelled) => return Err(SolveError::Cancelled),
            Err(_) => {} // fall back to a cold start
        }
    }

    ctl.report(SolveEvent::Stage(format!("cold start from n=3 polytrope (M = {:.3} M☉)", params.mass)));
    let mut last_err = match cold_start(params, physics, ctl) {
        Ok(m) => return Ok(m),
        Err(SolveError::Cancelled) => return Err(SolveError::Cancelled),
        Err(e) => e,
    };

    // Fall back to a 1 M☉ reference model (first with the requested
    // composition, then the default solar one) and continue from it.
    let mut references = vec![StarParams { mass: 1.0, ..params.clone() }];
    if params.x != StarParams::sun().x || params.z != StarParams::sun().z {
        references.push(StarParams { n_points: params.n_points, ..StarParams::sun() });
    }
    for reference in references {
        if reference == *params {
            continue;
        }
        ctl.report(SolveEvent::Stage(format!(
            "fallback: reference model M = 1 M☉, X = {}, Z = {}",
            reference.x, reference.z
        )));
        match cold_start(&reference, physics, ctl) {
            Ok(ref_model) => match continuation(&ref_model, params, physics, ctl) {
                Ok(m) => return Ok(m),
                Err(SolveError::Cancelled) => return Err(SolveError::Cancelled),
                Err(e) => last_err = e,
            },
            Err(SolveError::Cancelled) => return Err(SolveError::Cancelled),
            Err(e) => last_err = e,
        }
    }
    Err(last_err)
}

fn cold_start(params: &StarParams, physics: &Physics, ctl: &mut dyn SolveControl) -> Result<StarModel, SolveError> {
    let comp = params.composition().map_err(|e| SolveError::InvalidParams(e.to_string()))?;
    let q = make_mesh(params.n_points);
    let guess = polytrope_guess(physics, params.mass, &comp, &q, params.alpha_mlt);
    newton(params, physics, &q, guess.y, guess.l_scale, COLD_START, ctl)
}

/// Run Newton iterations for fixed parameters from initial guess `y0`
/// (chemically homogeneous, static model).
pub fn newton(
    params: &StarParams,
    physics: &Physics,
    q: &[f64],
    y0: Vec<f64>,
    l_scale: f64,
    opts: NewtonOptions,
    ctl: &mut dyn SolveControl,
) -> Result<StarModel, SolveError> {
    let comp = params.composition().map_err(|e| SolveError::InvalidParams(e.to_string()))?;
    solve_structure(params, params.mass, physics, q, vec![comp; q.len()], None, y0, l_scale, opts, ctl)
}

/// Solve the structure equations for a given composition profile and,
/// during evolution, the previous time step (for ε_grav). `mass_msun` is the
/// current mass [M☉]; it differs from `params.mass` (the initial mass) in an
/// evolution run with a wind.
#[allow(clippy::too_many_arguments)]
pub fn solve_structure(
    params: &StarParams,
    mass_msun: f64,
    physics: &Physics,
    q: &[f64],
    comps: Vec<Composition>,
    prev: Option<PrevStep>,
    y0: Vec<f64>,
    l_scale: f64,
    opts: NewtonOptions,
    ctl: &mut dyn SolveControl,
) -> Result<StarModel, SolveError> {
    solve_structure_rotating(params, mass_msun, physics, q, comps, prev, Vec::new(), y0, l_scale, opts, ctl)
}

/// [`solve_structure`] for a rotating star: `j` is the specific angular
/// momentum at every point [cm² s⁻¹] (empty: no rotation).
#[allow(clippy::too_many_arguments)]
pub fn solve_structure_rotating(
    params: &StarParams,
    mass_msun: f64,
    physics: &Physics,
    q: &[f64],
    comps: Vec<Composition>,
    prev: Option<PrevStep>,
    j: Vec<f64>,
    y0: Vec<f64>,
    l_scale: f64,
    opts: NewtonOptions,
    ctl: &mut dyn SolveControl,
) -> Result<StarModel, SolveError> {
    let mass = mass_msun * crate::constants::M_SUN;
    let mut problem = StructureProblem::new(physics, mass, q, comps[0], params.alpha_mlt, l_scale);
    problem.comp = comps;
    problem.prev = prev;
    problem.j = j;
    run_newton(params, &problem, q, y0, opts, ctl)
}

/// Newton iterations on a set-up structure problem, with the convergence and
/// sanity checks of a model.
fn run_newton(
    params: &StarParams,
    problem: &StructureProblem,
    q: &[f64],
    y0: Vec<f64>,
    opts: NewtonOptions,
    ctl: &mut dyn SolveControl,
) -> Result<StarModel, SolveError> {
    // Modified Newton for the expensive Fermi–Dirac physics (plan P.1); the
    // analytic physics keeps a fresh Jacobian every iteration.
    let opts =
        NewtonOptions { reuse_jacobian: opts.reuse_jacobian || problem.physics.eos.degenerate_electrons(), ..opts };
    let mut nr = HenyeyNewton::new(problem, y0, opts);
    loop {
        if ctl.cancelled() {
            return Err(SolveError::Cancelled);
        }
        match nr.step() {
            StepOutcome::Continue(info) => ctl.report(SolveEvent::Iteration {
                iter: info.iter,
                max_correction: info.max_correction,
                residual: info.residual,
                damping: info.damping,
            }),
            StepOutcome::Converged(info) => {
                ctl.report(SolveEvent::Iteration {
                    iter: info.iter,
                    max_correction: info.max_correction,
                    residual: info.residual,
                    damping: info.damping,
                });
                let iters = nr.iterations();
                let residuals = Residuals::from_summary(&nr.residual_summary());
                // Convergence is judged on the correction size; also require the
                // discretised equations themselves to be satisfied. Converged
                // models reach ~1e-14, so this only catches pathological cases.
                if !(residuals.max() < MAX_RESIDUAL) {
                    return Err(SolveError::NoConvergence(format!(
                        "residual {:.1e} above {MAX_RESIDUAL:.0e} after convergence",
                        residuals.max()
                    )));
                }
                let model = build_model(params, problem, q, nr.into_solution(), iters, info.max_correction, residuals);
                sanity_check(&model).map_err(SolveError::NoConvergence)?;
                return Ok(model);
            }
            StepOutcome::Failed(msg) => return Err(SolveError::NoConvergence(msg)),
        }
    }
}

/// Starting model of a pre-main-sequence run (plan 9.4): a fully convective
/// star contracting homologously, solved from an n = 1.5 polytrope guess.
///
/// The radius is that of an n = 1.5 polytrope with central temperature
/// [`PRE_MS_TC`] (ideal gas, the model's μ). The model has no previous step,
/// so its only energy source is the homologous-contraction term
/// ε_grav = c_P T (4∇_ad − 1)/τ. The first τ = (3/7) G M²/(R L) is the
/// contraction time of an n = 1.5 polytrope (L = −dE/dt, E = −(3/7) G M²/R)
/// with L from T_eff = [`PRE_MS_TEFF_GUESS`]; τ is then corrected until the
/// converged model has the target radius to 2%. Nuclear burning is included
/// and negligible at T_c ≈ 10⁶ K. Chemically homogeneous, not rotating (ω is
/// ignored).
pub fn solve_pre_main_sequence(
    params: &StarParams,
    physics: &Physics,
    ctl: &mut dyn SolveControl,
) -> Result<StarModel, SolveError> {
    use crate::constants::{FOUR_PI, G, M_SUN, SIGMA_SB};
    params.validate().map_err(SolveError::InvalidParams)?;
    let comp = params.composition().map_err(|e| SolveError::InvalidParams(e.to_string()))?;
    let q = make_mesh(params.n_points);
    let mass = params.mass * M_SUN;
    let radius = pre_main_sequence_radius(mass, comp.mu(), PRE_MS_TC);
    let lum = FOUR_PI * radius * radius * SIGMA_SB * PRE_MS_TEFF_GUESS.powi(4);
    ctl.report(SolveEvent::Stage(format!(
        "pre-main-sequence start: n=1.5 polytrope, R = {:.1} R☉ (M = {:.3} M☉)",
        radius / crate::constants::R_SUN,
        params.mass
    )));
    let guess = pre_main_sequence_guess(physics, params.mass, &comp, &q, params.alpha_mlt, radius, lum);
    let mut problem = StructureProblem::new(physics, mass, &q, comp, params.alpha_mlt, guess.l_scale);
    // The model's radius follows from τ through the surface condition: with a
    // roughly fixed T_eff (Hayashi track), L ∝ 1/(Rτ) ∝ R², so 1/τ ∝ R³.
    // τ is corrected until R is within PRE_MS_RADIUS_TOL of the target, in
    // steps of at most 0.3 in ln R.
    problem.contraction = 7.0 * radius * lum / (3.0 * G * mass * mass);
    let mut model = run_newton(params, &problem, &q, guess.y, COLD_START, ctl)?;
    for _ in 0..PRE_MS_RADIUS_ITERATIONS {
        let r = model.globals.radius * crate::constants::R_SUN;
        let d = (radius / r).ln();
        if d.abs() < PRE_MS_RADIUS_TOL {
            break;
        }
        // At most a factor e^0.3 per correction: larger homologous jumps fail.
        let d = d.clamp(-0.3, 0.3);
        ctl.report(SolveEvent::Stage(format!(
            "pre-main-sequence start: R = {:.2} R☉, adjusting the contraction rate",
            r / crate::constants::R_SUN
        )));
        problem.contraction *= (3.0 * d).exp();
        // Homologous guess at the target radius.
        let mut y = model.solution.clone();
        for k in 0..q.len() {
            y[k * NVAR + I_LNR] += d;
            y[k * NVAR + I_LNP] -= 4.0 * d;
            y[k * NVAR + I_LNT] -= d;
        }
        model = run_newton(params, &problem, &q, y, COLD_START, ctl)?;
    }
    Ok(model)
}

/// Relative tolerance on the radius of the pre-main-sequence starting model.
const PRE_MS_RADIUS_TOL: f64 = 0.02;
/// Largest number of corrections of the contraction rate.
const PRE_MS_RADIUS_ITERATIONS: usize = 20;

/// Homology-scaled guess for `target` built from the converged `model`.
fn homology_guess(model: &StarModel, target: &StarParams) -> (Vec<f64>, Vec<f64>, f64) {
    let q_new = make_mesh(target.n_points);
    let mut y = if model.profile.q.len() == q_new.len() {
        model.solution.clone()
    } else {
        remap(&model.profile.q, &model.solution, NVAR, &q_new)
    };
    // R ∝ M^a, P ∝ M²/R⁴, T ∝ M/R, L ∝ M^b. The unknown L/L_scale is kept;
    // only the luminosity scale changes.
    let (a, b) = (0.75, 3.5);
    let d = (target.mass / model.globals.mass).ln();
    for k in 0..q_new.len() {
        y[k * NVAR + I_LNR] += a * d;
        y[k * NVAR + I_LNP] += (2.0 - 4.0 * a) * d;
        y[k * NVAR + I_LNT] += (1.0 - a) * d;
    }
    (q_new, y, model.l_scale * (b * d).exp())
}

/// Continue from a converged model to the target parameters. The full step is
/// tried first; on failure the step is halved repeatedly.
fn continuation(
    from: &StarModel,
    target: &StarParams,
    physics: &Physics,
    ctl: &mut dyn SolveControl,
) -> Result<StarModel, SolveError> {
    // Start from the model's current mass (an evolved model may have lost mass).
    let start = StarParams { mass: from.globals.mass, ..from.params.clone() };
    // The same parameters with the same physics: nothing to do. With other
    // physics (e.g. neutrinos switched on) the loop below solves once at t = 1.
    if start == *target && !from.solution.is_empty() && from.physics == physics.describe() {
        return Ok(from.clone());
    }
    let mut current = from.clone();
    let (mut t, mut dt) = (0.0_f64, 1.0_f64);
    while t < 1.0 {
        let t_try = (t + dt).min(1.0);
        let p = start.interpolate(target, t_try);
        ctl.report(SolveEvent::Stage(format!(
            "continuation {:>3.0}% (M = {:.3} M☉, X = {:.3}, Z = {:.4})",
            t_try * 100.0,
            p.mass,
            p.x,
            p.z
        )));
        let (q, y0, l_scale) = homology_guess(&current, &p);
        match newton(&p, physics, &q, y0, l_scale, WARM_START, ctl) {
            Ok(m) => {
                current = m;
                t = t_try;
                dt = (dt * 2.0).min(1.0);
            }
            Err(SolveError::Cancelled) => return Err(SolveError::Cancelled),
            Err(e) => {
                dt *= 0.5;
                if dt < MIN_STEP {
                    return Err(e);
                }
            }
        }
    }
    // The last step was made with the interpolated parameters; make sure the
    // stored parameters are exactly the target.
    current.params = target.clone();
    Ok(current)
}
