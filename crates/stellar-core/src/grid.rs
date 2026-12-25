//! Batch model grids (plan O.4): a JSON grid specification with fixed and
//! varied parameters, its expansion into grid points, running one point, and
//! the text formats of a grid directory (index and track files).
//!
//! ```json
//! {
//!   "fixed": { "z": 0.014, "alpha_mlt": 1.8, "eos": "ideal" },
//!   "vary": [
//!     { "param": "mass", "min": 1.6, "max": 2.4, "step": 0.2 },
//!     { "param": "alpha_ov", "values": [0.0, 0.2] },
//!     { "param": "f_ov", "min": 0.001, "max": 0.1, "step": 1, "scale": "log" }
//!   ],
//!   "run": { "mode": "evolve", "until": "tams", "overtones": 1 }
//! }
//! ```
//!
//! Every point starts from [`StarParams::sun`] and the analytic physics, then
//! takes the fixed values, then its varied values. A range includes both
//! ends: min, min + step, …, and max even when (max − min) is not a multiple
//! of the step; with `"scale": "log"` the step is in dex. The points are the
//! Cartesian product, the first varied parameter outermost.
//!
//! Running and storing points (threads, files) is left to the caller: the
//! core has no file or thread access.

use std::fmt::Write as _;

use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::fitting::{MAX_MODES, ModelPoint};
use crate::physics::Physics;
use crate::physics::mass_loss::{REIMERS_ETA_DEFAULT, Wind};
use crate::physics::options::{AtmosphereChoice, EosChoice, OpacityChoice, PhysicsOptions};
use crate::structure::evolve::{Evolution, EvolutionOptions, EvolutionStep, StopCondition, overtone_modes};
use crate::structure::model::{StarModel, StarParams};
use crate::structure::solve::{SolveControl, SolveError, solve_model, solve_pre_main_sequence};

/// Largest number of points of a grid.
pub const MAX_POINTS: usize = 100_000;

/// Primordial helium and ΔY/ΔZ of `helium_from_z` (MIST, Choi et al. 2016).
pub const Y_PRIMORDIAL: f64 = 0.249;
pub const DY_DZ: f64 = 1.5;

/// X for a given Z with Y = Y_p + (ΔY/ΔZ) Z.
pub fn x_from_z(z: f64) -> f64 {
    1.0 - (Y_PRIMORDIAL + DY_DZ * z) - z
}

/// Kind of a grid parameter.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ParamKind {
    Number,
    Integer,
    Bool,
    /// One of the keys listed.
    Choice(&'static [&'static str]),
}

/// A parameter a grid can fix or vary.
#[derive(Clone, Copy, Debug)]
pub struct GridParam {
    pub name: &'static str,
    pub kind: ParamKind,
    pub description: &'static str,
}

const EOS_KEYS: &[&str] = &["ideal", "degenerate", "ionisation", "full", "paczynski"];
const OPACITY_KEYS: &[&str] = &["analytic", "tables"];
const ATMOSPHERE_KEYS: &[&str] = &["grey", "integrated", "krishna-swamy"];

/// Every grid parameter: [`StarParams`], [`crate::structure::model::MixingParams`],
/// [`PhysicsOptions`] and the helium-from-Z switch.
pub const GRID_PARAMS: &[GridParam] = &[
    GridParam { name: "mass", kind: ParamKind::Number, description: "mass [M☉]" },
    GridParam { name: "x", kind: ParamKind::Number, description: "hydrogen mass fraction X" },
    GridParam { name: "z", kind: ParamKind::Number, description: "metallicity Z" },
    GridParam { name: "alpha_mlt", kind: ParamKind::Number, description: "mixing-length parameter α_MLT" },
    GridParam { name: "f_cno", kind: ParamKind::Number, description: "fraction of Z in C, N, O" },
    GridParam { name: "n_points", kind: ParamKind::Integer, description: "mesh points" },
    GridParam { name: "alpha_ov", kind: ParamKind::Number, description: "step overshoot α_ov" },
    GridParam { name: "omega", kind: ParamKind::Number, description: "initial Ω/Ω_crit" },
    GridParam { name: "diffusion", kind: ParamKind::Bool, description: "mixing by diffusion" },
    GridParam { name: "f_ov", kind: ParamKind::Number, description: "exponential overshoot f" },
    GridParam { name: "f_ov_env", kind: ParamKind::Number, description: "exponential overshoot f below the envelope" },
    GridParam {
        name: "f_ov_pulse",
        kind: ParamKind::Number,
        description: "exponential overshoot f at the base of thermal-pulse convection",
    },
    GridParam { name: "f0_ov", kind: ParamKind::Number, description: "overshoot reference f₀" },
    GridParam { name: "d_ov_min", kind: ParamKind::Number, description: "overshoot cut-off D_min [cm² s⁻¹]" },
    GridParam { name: "ledoux", kind: ParamKind::Bool, description: "Ledoux criterion, semiconvection" },
    GridParam { name: "alpha_sc", kind: ParamKind::Number, description: "semiconvection α_sc" },
    GridParam { name: "rotational_mixing", kind: ParamKind::Bool, description: "rotational mixing" },
    GridParam { name: "f_c", kind: ParamKind::Number, description: "rotational mixing f_c" },
    GridParam { name: "f_mu", kind: ParamKind::Number, description: "rotational mixing f_μ" },
    GridParam { name: "settling", kind: ParamKind::Bool, description: "gravitational settling" },
    GridParam { name: "eos", kind: ParamKind::Choice(EOS_KEYS), description: "equation of state" },
    GridParam { name: "opacity", kind: ParamKind::Choice(OPACITY_KEYS), description: "opacity" },
    GridParam { name: "atmosphere", kind: ParamKind::Choice(ATMOSPHERE_KEYS), description: "atmosphere" },
    GridParam { name: "neutrinos", kind: ParamKind::Bool, description: "thermal neutrinos" },
    GridParam {
        name: "helium_from_z",
        kind: ParamKind::Bool,
        description: "Y = 0.249 + 1.5 Z, X = 1 − Y − Z (x is ignored)",
    },
];

/// Look up a grid parameter (aliases: `alpha`, `points`).
pub fn grid_param(name: &str) -> Option<&'static GridParam> {
    let name = match name {
        "alpha" => "alpha_mlt",
        "points" => "n_points",
        n => n,
    };
    GRID_PARAMS.iter().find(|p| p.name == name)
}

/// Spacing of a range.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Scale {
    #[default]
    Linear,
    /// Step in dex.
    Log,
}

/// A varied parameter: a range (min, max, step, scale) or a list of values.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct VariedParam {
    pub param: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub values: Option<Vec<Value>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub step: Option<f64>,
    #[serde(default)]
    pub scale: Scale,
}

impl VariedParam {
    pub fn range(param: &str, min: f64, max: f64, step: f64, scale: Scale) -> Self {
        Self { param: param.into(), min: Some(min), max: Some(max), step: Some(step), scale, values: None }
    }

    pub fn list(param: &str, values: Vec<Value>) -> Self {
        Self { param: param.into(), values: Some(values), ..Default::default() }
    }

    /// The values of this parameter, in order.
    pub fn expand(&self) -> Result<Vec<Value>, String> {
        let p = grid_param(&self.param).ok_or_else(|| format!("unknown grid parameter \"{}\"", self.param))?;
        if let Some(v) = &self.values {
            if self.min.is_some() || self.max.is_some() || self.step.is_some() {
                return Err(format!("{}: give either values or min/max/step, not both", self.param));
            }
            if v.is_empty() {
                return Err(format!("{}: empty list of values", self.param));
            }
            for x in v {
                check_value(p, x)?;
            }
            return Ok(v.clone());
        }
        let (Some(min), Some(max), Some(step)) = (self.min, self.max, self.step) else {
            return Err(format!("{}: needs values, or min, max and step", self.param));
        };
        if !matches!(p.kind, ParamKind::Number | ParamKind::Integer) {
            return Err(format!("{}: a range needs a numeric parameter; use a list of values", self.param));
        }
        if !(step > 0.0) || !min.is_finite() || !max.is_finite() || max < min {
            return Err(format!("{}: needs min ≤ max and step > 0", self.param));
        }
        let (lo, hi) = match self.scale {
            Scale::Linear => (min, max),
            Scale::Log => {
                if !(min > 0.0) {
                    return Err(format!("{}: a log range needs min > 0", self.param));
                }
                (min.log10(), max.log10())
            }
        };
        let n = ((hi - lo) / step * (1.0 + 1e-12) + 1e-9).floor() as usize;
        if n >= MAX_POINTS {
            return Err(format!("{}: too many values", self.param));
        }
        let mut out: Vec<f64> = (0..=n).map(|k| lo + k as f64 * step).collect();
        let last = *out.last().unwrap();
        if (hi - last).abs() <= 1e-9 * step {
            *out.last_mut().unwrap() = hi;
        } else {
            out.push(hi);
        }
        let mut out: Vec<f64> = match self.scale {
            Scale::Linear => out,
            Scale::Log => out.into_iter().map(|v| 10f64.powf(v)).collect(),
        };
        if self.scale == Scale::Log {
            out[0] = min;
            *out.last_mut().unwrap() = max;
        }
        Ok(match p.kind {
            ParamKind::Integer => {
                let mut ints: Vec<i64> = out.iter().map(|v| v.round() as i64).collect();
                ints.dedup();
                ints.into_iter().map(Value::from).collect()
            }
            _ => out.into_iter().map(Value::from).collect(),
        })
    }
}

fn check_value(p: &GridParam, v: &Value) -> Result<(), String> {
    let ok = match p.kind {
        ParamKind::Number => v.as_f64().is_some(),
        ParamKind::Integer => v.as_f64().is_some_and(|x| x >= 0.0 && x.fract() == 0.0),
        ParamKind::Bool => v.is_boolean() || v.as_i64().is_some_and(|i| i == 0 || i == 1),
        ParamKind::Choice(keys) => v.as_str().is_some_and(|s| keys.contains(&s)),
    };
    if ok {
        Ok(())
    } else {
        let want = match p.kind {
            ParamKind::Number => "a number".to_string(),
            ParamKind::Integer => "a non-negative integer".to_string(),
            ParamKind::Bool => "true or false".to_string(),
            ParamKind::Choice(keys) => format!("one of {}", keys.join(", ")),
        };
        Err(format!("{} = {v}: must be {want}", p.name))
    }
}

/// What to compute at each point.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum RunMode {
    /// The ZAMS model only.
    #[default]
    Zams,
    /// An evolution run.
    Evolve,
}

/// How each point is run.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct RunSpec {
    pub mode: RunMode,
    /// Stop condition of an evolution: tams, age (needs `max_age_gyr`), max or
    /// zams (needs `pre_ms`), as `--until` of the CLI.
    pub until: String,
    /// Age to stop at with `until = "age"`, else a safety limit [Gyr].
    pub max_age_gyr: Option<f64>,
    /// Start on the pre-main sequence.
    pub pre_ms: bool,
    /// Mass loss by a wind, its efficiency and the Reimers η.
    pub wind: bool,
    pub wind_efficiency: f64,
    pub reimers_eta: f64,
    /// Remeshing during the evolution.
    pub remesh: bool,
    /// Fundamental radial mode of every model.
    pub pulsation: bool,
    /// Radial overtones of every model (0–2).
    pub overtones: usize,
    /// Safety limit on the steps of a run.
    pub max_steps: Option<usize>,
}

impl Default for RunSpec {
    fn default() -> Self {
        Self {
            mode: RunMode::Zams,
            until: "tams".into(),
            max_age_gyr: None,
            pre_ms: false,
            wind: false,
            wind_efficiency: 1.0,
            reimers_eta: REIMERS_ETA_DEFAULT,
            remesh: true,
            pulsation: true,
            overtones: 0,
            max_steps: None,
        }
    }
}

impl RunSpec {
    /// Evolution options, as the CLI builds them for `--evolve`.
    pub fn evolution_options(&self) -> Result<EvolutionOptions, String> {
        let stop = match self.until.as_str() {
            "tams" => StopCondition::EndOfMainSequence,
            "age" => StopCondition::Age(self.max_age_gyr.ok_or("until = age needs max_age_gyr")? * 1e9),
            "max" => StopCondition::AsFarAsPossible,
            "zams" if self.pre_ms => StopCondition::Zams,
            "zams" => return Err("until = zams needs pre_ms".into()),
            "he-end" => StopCondition::EndOfCoreHelium,
            "tp" => StopCondition::FirstThermalPulse,
            "c-ign" => StopCondition::CarbonIgnition,
            other => return Err(format!("unknown until = {other} (use tams, age, max, zams, he-end, tp or c-ign)")),
        };
        let wind = if self.wind {
            Wind::Standard { efficiency: self.wind_efficiency, reimers_eta: self.reimers_eta }
        } else {
            Wind::Off
        };
        wind.validate()?;
        if self.overtones > MAX_MODES - 1 {
            return Err(format!("overtones must be at most {}", MAX_MODES - 1));
        }
        let mut opts = EvolutionOptions {
            stop,
            wind,
            pulsation: self.pulsation,
            overtones: if self.pulsation { self.overtones } else { 0 },
            ..Default::default()
        };
        if !self.remesh {
            opts.remesh = None;
        }
        if let (Some(a), false) = (self.max_age_gyr, matches!(stop, StopCondition::Age(_))) {
            opts.max_age_yr = a * 1e9;
        }
        if let Some(n) = self.max_steps {
            opts.max_steps = n;
        }
        Ok(opts)
    }
}

/// A grid specification.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct GridSpec {
    /// Parameter name → value, applied to every point.
    pub fixed: serde_json::Map<String, Value>,
    pub vary: Vec<VariedParam>,
    pub run: RunSpec,
}

/// One point of a grid.
#[derive(Clone, Debug, PartialEq)]
pub struct GridPoint {
    pub index: usize,
    /// The varied parameters and their values at this point.
    pub varied: Vec<(String, Value)>,
    pub params: StarParams,
    pub physics: PhysicsOptions,
    /// Why the parameters are not valid (the point fails without computing).
    pub invalid: Option<String>,
}

impl GridPoint {
    /// Name of the point: `p00012`.
    pub fn name(&self) -> String {
        point_name(self.index)
    }

    /// Short description of the varied values.
    pub fn label(&self) -> String {
        self.varied.iter().map(|(k, v)| format!("{k} = {}", fmt_value(v))).collect::<Vec<_>>().join(", ")
    }
}

/// Name of point `index`.
pub fn point_name(index: usize) -> String {
    format!("p{index:05}")
}

/// A value as text: numbers in shortest form, strings without quotes.
pub fn fmt_value(v: &Value) -> String {
    match v {
        Value::String(s) => s.clone(),
        v => v.to_string(),
    }
}

/// Every grid parameter of `params` and `physics` as fixed values (for a spec
/// made from the current model of the app).
pub fn fixed_values(params: &StarParams, physics: &PhysicsOptions) -> serde_json::Map<String, Value> {
    let mx = &params.mixing;
    let entries: [(&str, Value); 24] = [
        ("mass", params.mass.into()),
        ("x", params.x.into()),
        ("z", params.z.into()),
        ("alpha_mlt", params.alpha_mlt.into()),
        ("f_cno", params.f_cno.into()),
        ("n_points", params.n_points.into()),
        ("alpha_ov", params.alpha_ov.into()),
        ("omega", params.omega.into()),
        ("diffusion", mx.diffusion.into()),
        ("f_ov", mx.f_ov.into()),
        ("f_ov_env", mx.f_ov_env.into()),
        ("f_ov_pulse", mx.f_ov_pulse.into()),
        ("f0_ov", mx.f0_ov.into()),
        ("d_ov_min", mx.d_ov_min.into()),
        ("ledoux", mx.ledoux.into()),
        ("alpha_sc", mx.alpha_sc.into()),
        ("rotational_mixing", mx.rotational.into()),
        ("f_c", mx.f_c.into()),
        ("f_mu", mx.f_mu.into()),
        ("settling", mx.settling.into()),
        ("eos", physics.eos.key().into()),
        ("opacity", physics.opacity.key().into()),
        ("atmosphere", physics.atmosphere.key().into()),
        ("neutrinos", physics.neutrinos.into()),
    ];
    entries.into_iter().map(|(k, v)| (k.to_string(), v)).collect()
}

/// Apply one parameter value.
fn apply(
    params: &mut StarParams,
    physics: &mut PhysicsOptions,
    he_from_z: &mut bool,
    name: &str,
    v: &Value,
) -> Result<(), String> {
    let p = grid_param(name).ok_or_else(|| format!("unknown grid parameter \"{name}\""))?;
    check_value(p, v)?;
    let num = || v.as_f64().unwrap_or(0.0);
    let flag = || v.as_bool().unwrap_or_else(|| v.as_i64() == Some(1));
    let key = || v.as_str().unwrap_or("");
    let mx = &mut params.mixing;
    match p.name {
        "mass" => params.mass = num(),
        "x" => params.x = num(),
        "z" => params.z = num(),
        "alpha_mlt" => params.alpha_mlt = num(),
        "f_cno" => params.f_cno = num(),
        "n_points" => params.n_points = num() as usize,
        "alpha_ov" => params.alpha_ov = num(),
        "omega" => params.omega = num(),
        "diffusion" => mx.diffusion = flag(),
        "f_ov" => mx.f_ov = num(),
        "f_ov_env" => mx.f_ov_env = num(),
        "f_ov_pulse" => mx.f_ov_pulse = num(),
        "f0_ov" => mx.f0_ov = num(),
        "d_ov_min" => mx.d_ov_min = num(),
        "ledoux" => mx.ledoux = flag(),
        "alpha_sc" => mx.alpha_sc = num(),
        "rotational_mixing" => mx.rotational = flag(),
        "f_c" => mx.f_c = num(),
        "f_mu" => mx.f_mu = num(),
        "settling" => mx.settling = flag(),
        "eos" => physics.eos = EosChoice::from_key(key()).ok_or("bad eos")?,
        "opacity" => physics.opacity = OpacityChoice::from_key(key()).ok_or("bad opacity")?,
        "atmosphere" => physics.atmosphere = AtmosphereChoice::from_key(key()).ok_or("bad atmosphere")?,
        "neutrinos" => physics.neutrinos = flag(),
        "helium_from_z" => *he_from_z = flag(),
        _ => unreachable!("every grid parameter is handled"),
    }
    Ok(())
}

impl GridSpec {
    pub fn from_json(text: &str) -> Result<Self, String> {
        serde_json::from_str(text).map_err(|e| format!("grid spec: {e}"))
    }

    pub fn to_json(&self) -> String {
        serde_json::to_string_pretty(self).expect("grid spec is serialisable")
    }

    /// The values of every varied parameter.
    pub fn axes(&self) -> Result<Vec<Vec<Value>>, String> {
        self.vary.iter().map(VariedParam::expand).collect()
    }

    /// Number of points (validates the varied parameters).
    pub fn count(&self) -> Result<usize, String> {
        let mut n: usize = 1;
        for a in self.axes()? {
            n = n.checked_mul(a.len()).filter(|&n| n <= MAX_POINTS).ok_or(format!("more than {MAX_POINTS} points"))?;
        }
        Ok(n)
    }

    /// Check the spec: parameters, values, run options and point count.
    pub fn validate(&self) -> Result<usize, String> {
        for (k, v) in &self.fixed {
            let p = grid_param(k).ok_or_else(|| format!("unknown fixed parameter \"{k}\""))?;
            check_value(p, v)?;
        }
        let mut names: Vec<&str> = Vec::new();
        for v in &self.vary {
            let p = grid_param(&v.param).ok_or_else(|| format!("unknown grid parameter \"{}\"", v.param))?;
            if names.contains(&p.name) {
                return Err(format!("{} is varied twice", p.name));
            }
            names.push(p.name);
        }
        if self.run.mode == RunMode::Evolve {
            self.run.evolution_options()?;
        } else if self.run.overtones > MAX_MODES - 1 {
            return Err(format!("overtones must be at most {}", MAX_MODES - 1));
        }
        self.count()
    }

    /// Every point of the grid, the first varied parameter outermost.
    pub fn expand(&self) -> Result<Vec<GridPoint>, String> {
        let n = self.validate()?;
        let axes = self.axes()?;
        let mut base = StarParams::sun();
        let mut base_physics = PhysicsOptions::default();
        let mut base_he = false;
        for (k, v) in &self.fixed {
            apply(&mut base, &mut base_physics, &mut base_he, k, v)?;
        }
        let mut points = Vec::with_capacity(n);
        let mut idx = vec![0usize; axes.len()];
        for index in 0..n {
            let mut params = base.clone();
            let mut physics = base_physics;
            let mut he = base_he;
            let mut varied = Vec::with_capacity(axes.len());
            for (a, vp) in self.vary.iter().enumerate() {
                let v = &axes[a][idx[a]];
                apply(&mut params, &mut physics, &mut he, &vp.param, v)?;
                varied.push((grid_param(&vp.param).unwrap().name.to_string(), v.clone()));
            }
            if he {
                params.x = x_from_z(params.z);
            }
            let invalid = params.validate().err();
            points.push(GridPoint { index, varied, params, physics, invalid });
            // Odometer: the last axis changes fastest.
            for a in (0..axes.len()).rev() {
                idx[a] += 1;
                if idx[a] < axes[a].len() {
                    break;
                }
                idx[a] = 0;
            }
        }
        Ok(points)
    }
}

/// How a point ended.
#[derive(Clone, Debug, PartialEq)]
pub struct PointOutcome {
    /// Number of models written.
    pub models: usize,
    /// Why the run ended (evolution) or "ZAMS".
    pub reason: String,
}

/// Run one grid point: the ZAMS model, or an evolution run from the ZAMS (or
/// the pre-main sequence), exactly as the CLI's `--evolve` does. Every model
/// is handed to `on_model` in order, starting with the first.
pub fn run_point(
    point: &GridPoint,
    run: &RunSpec,
    physics: &Physics,
    ctl: &mut dyn SolveControl,
    on_model: &mut dyn FnMut(&StarModel),
) -> Result<PointOutcome, String> {
    if let Some(e) = &point.invalid {
        return Err(format!("invalid parameters: {e}"));
    }
    let err = |e: SolveError| e.to_string();
    match run.mode {
        RunMode::Zams => {
            let mut m = solve_model(&point.params, physics, None, ctl).map_err(err)?;
            if run.pulsation {
                m.pulsation = crate::pulsation::fundamental_mode(&m, None).ok();
                m.overtones = overtone_modes(&m, run.overtones.min(MAX_MODES - 1), &[]);
            }
            on_model(&m);
            Ok(PointOutcome { models: 1, reason: "ZAMS".into() })
        }
        RunMode::Evolve => {
            let opts = run.evolution_options()?;
            let mut evo = if run.pre_ms {
                Evolution::pre_main_sequence(solve_pre_main_sequence(&point.params, physics, ctl).map_err(err)?, opts)
            } else {
                Evolution::new(solve_model(&point.params, physics, None, ctl).map_err(err)?, opts)
            };
            on_model(&evo.model);
            let mut models = 1;
            loop {
                match evo.step(physics, ctl).map_err(err)? {
                    EvolutionStep::Advanced { .. } => {
                        on_model(&evo.model);
                        models += 1;
                    }
                    EvolutionStep::Finished(reason) => return Ok(PointOutcome { models, reason }),
                }
            }
        }
    }
}

/// State of a point in the index.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Status {
    Pending,
    Done,
    Failed,
}

impl Status {
    pub fn key(self) -> &'static str {
        match self {
            Status::Pending => "pending",
            Status::Done => "done",
            Status::Failed => "failed",
        }
    }

    pub fn from_key(s: &str) -> Option<Self> {
        [Status::Pending, Status::Done, Status::Failed].into_iter().find(|v| v.key() == s)
    }
}

/// A row of the index.
#[derive(Clone, Debug, PartialEq)]
pub struct PointStatus {
    pub status: Status,
    pub models: usize,
    pub elapsed_s: f64,
    /// End reason (done) or error (failed).
    pub message: String,
}

impl Default for PointStatus {
    fn default() -> Self {
        Self { status: Status::Pending, models: 0, elapsed_s: 0.0, message: String::new() }
    }
}

/// Columns of the index after the varied parameters.
const INDEX_FIXED_COLUMNS: [&str; 4] = ["mass", "x", "z", "alpha_mlt"];

/// The index of a grid directory as CSV: point, status, track file, number of
/// models, time, mass, X, Z, α_MLT, the other varied parameters, message.
pub fn index_csv(points: &[GridPoint], status: &[PointStatus]) -> String {
    let extra: Vec<String> = points
        .first()
        .map(|p| {
            p.varied.iter().map(|(k, _)| k.clone()).filter(|k| !INDEX_FIXED_COLUMNS.contains(&k.as_str())).collect()
        })
        .unwrap_or_default();
    let mut s = String::from("point,status,file,models,elapsed_s,mass,x,z,alpha_mlt");
    for k in &extra {
        let _ = write!(s, ",{k}");
    }
    s.push_str(",message\n");
    for (p, st) in points.iter().zip(status) {
        let file = if st.status == Status::Done { format!("{}.csv", p.name()) } else { String::new() };
        let _ = write!(
            s,
            "{},{},{file},{},{:.2},{},{},{},{}",
            p.index,
            st.status.key(),
            st.models,
            st.elapsed_s,
            p.params.mass,
            p.params.x,
            p.params.z,
            p.params.alpha_mlt
        );
        for k in &extra {
            let v = p.varied.iter().find(|(n, _)| n == k).map(|(_, v)| fmt_value(v)).unwrap_or_default();
            let _ = write!(s, ",{v}");
        }
        let msg: String = st
            .message
            .chars()
            .map(|c| {
                if c == ',' {
                    ';'
                } else if c == '\n' {
                    ' '
                } else {
                    c
                }
            })
            .collect();
        let _ = writeln!(s, ",{msg}");
    }
    s
}

/// Status of every point from an index (points missing from it are pending).
pub fn parse_index_csv(text: &str, n_points: usize) -> Vec<PointStatus> {
    let mut out = vec![PointStatus::default(); n_points];
    for line in text.lines().skip(1) {
        let f: Vec<&str> = line.split(',').collect();
        if f.len() < 5 {
            continue;
        }
        let (Ok(i), Some(status)) = (f[0].parse::<usize>(), Status::from_key(f[1])) else { continue };
        if i < n_points {
            out[i] = PointStatus {
                status,
                models: f[3].parse().unwrap_or(0),
                elapsed_s: f[4].parse().unwrap_or(0.0),
                message: f.last().unwrap_or(&"").to_string(),
            };
        }
    }
    out
}

/// The models of a track CSV ([`crate::output::track_csv`]) as fit points.
pub fn parse_track_csv(text: &str) -> Result<Vec<ModelPoint>, String> {
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().ok_or("empty track file")?.split(',').collect();
    let col = |name: &str| header.iter().position(|h| *h == name);
    let need = |name: &str| col(name).ok_or_else(|| format!("track file has no column {name}"));
    let (age, mass, lum, teff, logg) =
        (need("age_yr")?, need("M_msun")?, need("L_lsun")?, need("Teff_K")?, need("log_g")?);
    let periods = [col("P_fund_days"), col("P_1O_days"), col("P_2O_days")];
    let mut out = Vec::new();
    for line in lines {
        if line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        let num = |i: usize| f.get(i).and_then(|s| s.parse::<f64>().ok());
        let opt = |i: Option<usize>| i.and_then(num).filter(|v| v.is_finite() && *v > 0.0);
        out.push(ModelPoint {
            age_yr: num(age).ok_or("bad age")?,
            mass: num(mass).ok_or("bad mass")?,
            teff: num(teff).ok_or("bad T_eff")?,
            lum: num(lum).ok_or("bad L")?,
            log_g: num(logg).ok_or("bad log g")?,
            periods_days: periods.map(opt),
        });
    }
    Ok(out)
}

/// A computed grid read back from its directory.
#[derive(Clone, Debug)]
pub struct LoadedGrid {
    pub spec: GridSpec,
    pub points: Vec<GridPoint>,
    pub status: Vec<PointStatus>,
    /// Models of every point (empty unless done).
    pub tracks: Vec<Vec<ModelPoint>>,
}

/// File names in a grid directory.
pub const SPEC_FILE: &str = "grid.json";
pub const INDEX_FILE: &str = "index.csv";

impl LoadedGrid {
    /// Read a grid from the texts of its directory: the spec (`grid.json`),
    /// the index (`index.csv`, if any) and, through `read`, the track file of
    /// every finished point (`p00012.csv`). Unreadable tracks are reported as
    /// failed points.
    pub fn from_texts(
        spec_text: &str,
        index_text: Option<&str>,
        read: &mut dyn FnMut(&str) -> Option<String>,
    ) -> Result<Self, String> {
        let spec = GridSpec::from_json(spec_text)?;
        let points = spec.expand()?;
        let mut status = index_text
            .map(|t| parse_index_csv(t, points.len()))
            .unwrap_or_else(|| vec![PointStatus::default(); points.len()]);
        let mut tracks = vec![Vec::new(); points.len()];
        for (i, p) in points.iter().enumerate() {
            if status[i].status != Status::Done {
                continue;
            }
            match read(&format!("{}.csv", p.name()))
                .ok_or("track file missing".to_string())
                .and_then(|t| parse_track_csv(&t))
            {
                Ok(t) => tracks[i] = t,
                Err(e) => {
                    status[i] = PointStatus { status: Status::Failed, message: e, ..Default::default() };
                }
            }
        }
        Ok(Self { spec, points, status, tracks })
    }

    /// Every model of every point, with its point index and Z.
    pub fn models(&self) -> Vec<crate::fitting::TrackModel> {
        self.tracks
            .iter()
            .enumerate()
            .flat_map(|(i, t)| {
                let z = self.points[i].params.z;
                t.iter().map(move |p| crate::fitting::TrackModel { track: i, z, point: *p })
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ranges_include_both_ends() {
        let v = VariedParam::range("mass", 1.0, 2.0, 0.25, Scale::Linear).expand().unwrap();
        assert_eq!(v, [1.0, 1.25, 1.5, 1.75, 2.0].map(Value::from));
        let v = VariedParam::range("mass", 1.0, 2.0, 0.3, Scale::Linear).expand().unwrap();
        let v: Vec<f64> = v.iter().map(|x| x.as_f64().unwrap()).collect();
        assert_eq!(v.len(), 5);
        assert!((v[3] - 1.9).abs() < 1e-12 && v[4] == 2.0);
        // 0.1 steps accumulate no rounding drift.
        let v = VariedParam::range("z", 0.01, 0.03, 0.001, Scale::Linear).expand().unwrap();
        assert_eq!(v.len(), 21);
        assert_eq!(v[20].as_f64(), Some(0.03));
        let v = VariedParam::range("f_ov", 0.001, 0.1, 1.0, Scale::Log).expand().unwrap();
        let v: Vec<f64> = v.iter().map(|x| x.as_f64().unwrap()).collect();
        assert_eq!(v.len(), 3);
        assert!((v[1] - 0.01).abs() < 1e-15 && v[0] == 0.001 && v[2] == 0.1);
        let v = VariedParam::range("n_points", 200.0, 400.0, 100.0, Scale::Linear).expand().unwrap();
        assert_eq!(v, [200, 300, 400].map(Value::from));
        assert!(VariedParam::range("mass", 2.0, 1.0, 0.1, Scale::Linear).expand().is_err());
        assert!(VariedParam::range("eos", 2.0, 1.0, 0.1, Scale::Linear).expand().is_err());
        assert!(VariedParam::range("nope", 1.0, 2.0, 0.1, Scale::Linear).expand().is_err());
    }

    #[test]
    fn spec_expansion() {
        let spec = GridSpec::from_json(
            r#"{ "fixed": { "z": 0.014, "helium_from_z": true, "eos": "ideal", "n_points": 300 },
                 "vary": [ { "param": "mass", "min": 1.0, "max": 2.0, "step": 0.5 },
                           { "param": "opacity", "values": ["analytic", "tables"] },
                           { "param": "settling", "values": [false, true] } ],
                 "run": { "mode": "evolve", "until": "age", "max_age_gyr": 0.1, "overtones": 1 } }"#,
        )
        .unwrap();
        assert_eq!(spec.validate(), Ok(12));
        let pts = spec.expand().unwrap();
        assert_eq!(pts.len(), 12);
        assert_eq!(pts[0].params.mass, 1.0);
        assert_eq!(pts[11].params.mass, 2.0);
        assert!(pts[1].params.mixing.settling);
        assert_eq!(pts[2].physics.opacity, OpacityChoice::Tables);
        assert!((pts[0].params.x - x_from_z(0.014)).abs() < 1e-15);
        assert_eq!(pts[5].params.n_points, 300);
        assert_eq!(pts[5].label(), "mass = 1.5, opacity = analytic, settling = true");
        assert!(pts.iter().all(|p| p.invalid.is_none()));
        let opts = spec.run.evolution_options().unwrap();
        assert_eq!(opts.overtones, 1);
        assert_eq!(opts.stop, StopCondition::Age(1e8));
        // Round trip.
        assert_eq!(GridSpec::from_json(&spec.to_json()).unwrap(), spec);
        // Invalid combinations are points that fail, not errors of the spec.
        let bad = GridSpec { vary: vec![VariedParam::list("x", vec![0.7.into(), 0.99.into()])], ..Default::default() };
        let pts = bad.expand().unwrap();
        assert!(pts[0].invalid.is_none() && pts[1].invalid.is_some());
        let bad =
            GridSpec { fixed: [("eos".to_string(), Value::from("vdw"))].into_iter().collect(), ..Default::default() };
        assert!(bad.validate().is_err());
        // Fixed values reproduce the parameters they came from.
        let mut p = StarParams { mass: 2.3, alpha_ov: 0.15, ..StarParams::sun() };
        p.mixing.settling = true;
        let o = PhysicsOptions::red_giant();
        let spec = GridSpec { fixed: fixed_values(&p, &o), ..Default::default() };
        let pts = spec.expand().unwrap();
        assert_eq!((&pts[0].params, &pts[0].physics), (&p, &o));
    }

    #[test]
    fn index_round_trip() {
        let spec =
            GridSpec { vary: vec![VariedParam::list("alpha_ov", vec![0.0.into(), 0.2.into()])], ..Default::default() };
        let pts = spec.expand().unwrap();
        let st = vec![
            PointStatus { status: Status::Done, models: 12, elapsed_s: 1.5, message: "end, of MS".into() },
            PointStatus { status: Status::Failed, models: 0, elapsed_s: 0.1, message: "no convergence".into() },
        ];
        let text = index_csv(&pts, &st);
        assert!(text.starts_with("point,status,file,models,elapsed_s,mass,x,z,alpha_mlt,alpha_ov,message\n"));
        let back = parse_index_csv(&text, 3);
        assert_eq!(back[0].status, Status::Done);
        assert_eq!(back[0].models, 12);
        assert_eq!(back[0].message, "end; of MS");
        assert_eq!(back[1].status, Status::Failed);
        assert_eq!(back[2].status, Status::Pending);
    }
}
