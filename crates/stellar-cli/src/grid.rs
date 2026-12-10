//! Batch model grids on the command line (plan O.4): `--grid spec.json --out dir`.
//!
//! The output directory holds a copy of the spec (`grid.json`), one track CSV
//! per finished point (`p00012.csv`, the format of `--track`) and an index
//! (`index.csv`) with the parameters and status of every point, rewritten
//! after each point. A second run with the same spec and directory skips the
//! finished points (resume); failed points are recorded and skipped unless
//! `--retry-failed`. Points run in parallel worker threads; the default
//! number is limited by the processor count and the available memory.

use std::fs;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::mpsc::channel;
use std::sync::{Arc, Mutex};
use std::time::Instant;

use anyhow::{Context, Result, bail};
use stellar_core::grid::{
    GridPoint, GridSpec, INDEX_FILE, LoadedGrid, PointStatus, RunSpec, SPEC_FILE, Status, index_csv, parse_index_csv,
    run_point,
};
use stellar_core::output::{TRACK_CSV_HEADER, track_csv_row};
use stellar_core::physics::options::PhysicsOptions;
use stellar_core::{NoControl, Physics};

/// Options of a grid run.
#[derive(Clone, Debug, Default)]
pub struct GridRunOptions {
    /// Worker threads; `None` chooses from processors and memory.
    pub jobs: Option<usize>,
    /// Compute at most this many points in this run (the rest stay pending).
    pub max_points: Option<usize>,
    /// Run failed points again.
    pub retry_failed: bool,
    pub quiet: bool,
}

/// Counts after a run.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct GridSummary {
    pub total: usize,
    /// Points computed in this run.
    pub computed: usize,
    pub done: usize,
    pub failed: usize,
    pub pending: usize,
}

/// Memory one worker may need [bytes]: a few models, the Jacobian and the
/// track text; more with the tabulated physics.
fn worker_memory(points: &[GridPoint]) -> u64 {
    let heavy = points.iter().any(|p| p.physics.is_expensive() || p.physics != PhysicsOptions::default());
    if heavy { 128 << 20 } else { 48 << 20 }
}

/// Memory available to this process [bytes]: the cgroup limit or MemAvailable.
fn available_memory() -> Option<u64> {
    let cgroup = fs::read_to_string("/sys/fs/cgroup/memory.max").ok().and_then(|s| s.trim().parse::<u64>().ok());
    let meminfo = fs::read_to_string("/proc/meminfo").ok().and_then(|s| {
        s.lines()
            .find(|l| l.starts_with("MemAvailable:"))
            .and_then(|l| l.split_whitespace().nth(1))
            .and_then(|kb| kb.parse::<u64>().ok())
            .map(|kb| kb * 1024)
    });
    match (cgroup, meminfo) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (a, b) => a.or(b),
    }
}

/// Default number of workers: processors, limited to half the available
/// memory divided by the memory of one worker.
pub fn default_jobs(points: &[GridPoint], todo: usize) -> usize {
    let cpus = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1);
    let by_memory = available_memory().map(|m| (m / 2 / worker_memory(points)) as usize).unwrap_or(cpus);
    cpus.min(by_memory).min(todo).max(1)
}

/// Write a file atomically (temporary file + rename).
fn write_atomic(path: &Path, content: &str) -> Result<()> {
    let tmp = path.with_extension("tmp");
    fs::write(&tmp, content).with_context(|| format!("writing {}", tmp.display()))?;
    fs::rename(&tmp, path).with_context(|| format!("renaming {}", tmp.display()))?;
    Ok(())
}

/// Shared physics instances, one per set of options.
#[derive(Default)]
struct PhysicsCache(Mutex<Vec<(PhysicsOptions, Arc<Physics>)>>);

impl PhysicsCache {
    fn get(&self, o: &PhysicsOptions) -> Arc<Physics> {
        let mut v = self.0.lock().expect("physics cache");
        if let Some((_, p)) = v.iter().find(|(k, _)| k == o) {
            return p.clone();
        }
        let p = Arc::new(Physics::from_options(o));
        v.push((*o, p.clone()));
        p
    }
}

/// Run one point and write its track file; never panics.
fn compute_point(point: &GridPoint, run: &RunSpec, physics: &PhysicsCache, out: &Path) -> PointStatus {
    let t0 = Instant::now();
    let result = catch_unwind(AssertUnwindSafe(|| {
        let ph = physics.get(&point.physics);
        let mut text = String::from(TRACK_CSV_HEADER);
        let outcome = run_point(point, run, &ph, &mut NoControl, &mut |m| text.push_str(&track_csv_row(m)))?;
        write_atomic(&out.join(format!("{}.csv", point.name())), &text).map_err(|e| e.to_string())?;
        Ok::<_, String>(outcome)
    }));
    let elapsed_s = t0.elapsed().as_secs_f64();
    match result {
        Ok(Ok(o)) => PointStatus { status: Status::Done, models: o.models, elapsed_s, message: o.reason },
        Ok(Err(e)) => PointStatus { status: Status::Failed, models: 0, elapsed_s, message: e },
        Err(panic) => {
            let msg = panic
                .downcast_ref::<String>()
                .cloned()
                .or_else(|| panic.downcast_ref::<&str>().map(|s| s.to_string()))
                .unwrap_or_else(|| "unknown".into());
            PointStatus { status: Status::Failed, models: 0, elapsed_s, message: format!("panic: {msg}") }
        }
    }
}

/// Run (or resume) the grid of `spec` into `out`.
pub fn run_grid(spec: &GridSpec, out: &Path, opts: &GridRunOptions) -> Result<GridSummary> {
    let points = spec.expand().map_err(anyhow::Error::msg)?;
    fs::create_dir_all(out).with_context(|| format!("creating {}", out.display()))?;
    let spec_path = out.join(SPEC_FILE);
    if spec_path.exists() {
        let old = GridSpec::from_json(&fs::read_to_string(&spec_path)?).map_err(anyhow::Error::msg)?;
        if old != *spec {
            bail!("{} holds a different grid ({}); use another --out directory", out.display(), spec_path.display());
        }
    } else {
        write_atomic(&spec_path, &spec.to_json())?;
    }
    // Leftovers of an interrupted run.
    for e in fs::read_dir(out)?.flatten() {
        if e.path().extension().is_some_and(|x| x == "tmp") {
            let _ = fs::remove_file(e.path());
        }
    }
    let index_path = out.join(INDEX_FILE);
    let mut status = match fs::read_to_string(&index_path) {
        Ok(t) => parse_index_csv(&t, points.len()),
        Err(_) => vec![PointStatus::default(); points.len()],
    };
    for (p, s) in points.iter().zip(status.iter_mut()) {
        let file_ok = out.join(format!("{}.csv", p.name())).exists();
        if (s.status == Status::Done && !file_ok) || (s.status == Status::Failed && opts.retry_failed) {
            *s = PointStatus::default();
        }
    }
    let mut todo: Vec<usize> = (0..points.len()).filter(|&i| status[i].status == Status::Pending).collect();
    if let Some(m) = opts.max_points {
        todo.truncate(m);
    }
    let jobs = opts.jobs.unwrap_or_else(|| default_jobs(&points, todo.len())).max(1).min(todo.len().max(1));
    if !opts.quiet {
        let done = status.iter().filter(|s| s.status != Status::Pending).count();
        eprintln!(
            "grid: {} points ({} finished before, {} to compute now) with {jobs} worker{}; output in {}",
            points.len(),
            done,
            todo.len(),
            if jobs == 1 { "" } else { "s" },
            out.display()
        );
    }
    write_atomic(&index_path, &index_csv(&points, &status))?;
    let physics = PhysicsCache::default();
    let next = AtomicUsize::new(0);
    let (tx, rx) = channel::<(usize, PointStatus)>();
    let mut computed = 0;
    std::thread::scope(|scope| -> Result<()> {
        for _ in 0..jobs {
            let tx = tx.clone();
            let (points, todo, next, physics, run) = (&points, &todo, &next, &physics, &spec.run);
            scope.spawn(move || {
                loop {
                    let k = next.fetch_add(1, Ordering::Relaxed);
                    let Some(&i) = todo.get(k) else { break };
                    let st = compute_point(&points[i], run, physics, out);
                    if tx.send((i, st)).is_err() {
                        break;
                    }
                }
            });
        }
        drop(tx);
        for (i, st) in rx {
            computed += 1;
            if !opts.quiet {
                eprintln!(
                    "[{computed}/{}] {} ({}): {} after {:.1}s, {} models: {}",
                    todo.len(),
                    points[i].name(),
                    points[i].label(),
                    st.status.key(),
                    st.elapsed_s,
                    st.models,
                    st.message
                );
            }
            status[i] = st;
            write_atomic(&index_path, &index_csv(&points, &status))?;
        }
        Ok(())
    })?;
    let count = |s: Status| status.iter().filter(|x| x.status == s).count();
    Ok(GridSummary {
        total: points.len(),
        computed,
        done: count(Status::Done),
        failed: count(Status::Failed),
        pending: count(Status::Pending),
    })
}

/// Read a grid directory.
pub fn load_grid(dir: &Path) -> Result<LoadedGrid> {
    let spec = fs::read_to_string(dir.join(SPEC_FILE))
        .with_context(|| format!("reading {}", dir.join(SPEC_FILE).display()))?;
    let index = fs::read_to_string(dir.join(INDEX_FILE)).ok();
    let dir: PathBuf = dir.to_path_buf();
    LoadedGrid::from_texts(&spec, index.as_deref(), &mut |name| fs::read_to_string(dir.join(name)).ok())
        .map_err(anyhow::Error::msg)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::Value;
    use stellar_core::fitting::{FitSetup, chi2_all, rank};
    use stellar_core::grid::{RunMode, VariedParam};
    use stellar_core::output::track_csv;
    use stellar_core::photometry::TimeSeries;
    use stellar_core::{Evolution, EvolutionOptions, EvolutionStep, StarModel, StarParams, StopCondition, solve_model};

    fn temp_dir(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("stellar-grid-test-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        d
    }

    fn quiet(jobs: usize) -> GridRunOptions {
        GridRunOptions { jobs: Some(jobs), quiet: true, ..Default::default() }
    }

    /// A 2×2 grid (mass × α_ov, short evolution) writes the same track files,
    /// byte for byte, as single runs with the same parameters.
    #[test]
    fn grid_reproduces_single_runs() {
        let dir = temp_dir("bitwise");
        let spec = GridSpec {
            fixed: [("n_points".to_string(), Value::from(300))].into_iter().collect(),
            vary: vec![
                VariedParam::list("mass", vec![1.6.into(), 2.0.into()]),
                VariedParam::list("alpha_ov", vec![0.0.into(), 0.2.into()]),
            ],
            run: RunSpec {
                mode: RunMode::Evolve,
                until: "age".into(),
                max_age_gyr: Some(0.05),
                overtones: 1,
                ..Default::default()
            },
        };
        let s = run_grid(&spec, &dir, &quiet(2)).unwrap();
        assert_eq!(s, GridSummary { total: 4, computed: 4, done: 4, failed: 0, pending: 0 });
        let physics = Physics::analytic();
        for (i, (mass, alpha_ov)) in [(1.6, 0.0), (1.6, 0.2), (2.0, 0.0), (2.0, 0.2)].into_iter().enumerate() {
            let params = StarParams { mass, alpha_ov, n_points: 300, ..StarParams::sun() };
            let opts = EvolutionOptions { stop: StopCondition::Age(0.05e9), overtones: 1, ..Default::default() };
            let mut evo = Evolution::new(solve_model(&params, &physics, None, &mut NoControl).unwrap(), opts);
            let mut models: Vec<StarModel> = vec![evo.model.clone()];
            while let EvolutionStep::Advanced { .. } = evo.step(&physics, &mut NoControl).unwrap() {
                models.push(evo.model.clone());
            }
            let refs: Vec<&StarModel> = models.iter().collect();
            let single = track_csv(&refs);
            let grid = fs::read_to_string(dir.join(format!("p{i:05}.csv"))).unwrap();
            assert_eq!(grid, single, "point {i}");
            assert!(models.len() > 3 && models.iter().all(|m| m.overtones.len() == 1));
        }
        // Fit across the grid (plan O.5): data made at the period of one
        // model select that model and its grid point.
        let g = load_grid(&dir).unwrap();
        let models = g.models();
        assert_eq!(models.len(), g.tracks.iter().map(Vec::len).sum::<usize>());
        let target = models.iter().position(|m| m.track == 2 && m.point.age_yr > 0.0).unwrap();
        let p = models[target].point.periods_days[0].unwrap();
        let time: Vec<f64> = (0..300).map(|i| 0.0371 * i as f64 + 0.01 * ((i * 7) % 13) as f64).collect();
        let mag: Vec<f64> = time.iter().map(|t| 4.0 + 0.1 * (std::f64::consts::TAU * t / p).cos()).collect();
        let setup = FitSetup {
            data: Some(TimeSeries::from_arrays(time, mag, Some(vec![0.005; 300]), "V")),
            modes: vec![0],
            harmonics: 1,
            ..Default::default()
        };
        let chi2 = chi2_all(&setup, &models.iter().map(|m| m.point).collect::<Vec<_>>());
        let best = rank(&chi2)[0];
        assert_eq!(best, target);
        assert_eq!(models[best].track, 2);
        let _ = fs::remove_dir_all(&dir);
    }

    /// An interrupted run resumes: finished points are kept, the rest are
    /// computed; an invalid point is recorded as failed and does not stop the grid.
    #[test]
    fn interrupted_run_resumes() {
        let dir = temp_dir("resume");
        let spec = GridSpec {
            fixed: [("n_points".to_string(), Value::from(200))].into_iter().collect(),
            vary: vec![VariedParam::list("mass", vec![1.0.into(), 1.5.into(), 2.0.into(), 500.0.into()])],
            run: RunSpec::default(),
        };
        let s = run_grid(&spec, &dir, &GridRunOptions { max_points: Some(2), ..quiet(1) }).unwrap();
        assert_eq!((s.computed, s.done, s.pending), (2, 2, 2));
        let first = fs::read_to_string(dir.join("index.csv")).unwrap();
        let first = parse_index_csv(&first, 4);
        // A crash while writing point 2 leaves a temporary file behind.
        fs::write(dir.join("p00002.tmp"), "partial").unwrap();
        let s = run_grid(&spec, &dir, &quiet(2)).unwrap();
        assert_eq!(s, GridSummary { total: 4, computed: 2, done: 3, failed: 1, pending: 0 });
        assert!(!dir.join("p00002.tmp").exists());
        let index = parse_index_csv(&fs::read_to_string(dir.join("index.csv")).unwrap(), 4);
        // Points 0 and 1 were not recomputed.
        assert_eq!(index[0], first[0]);
        assert_eq!(index[1], first[1]);
        assert_eq!(index[3].status, Status::Failed);
        assert!(index[3].message.contains("mass"), "{}", index[3].message);
        // Nothing left to do; a lost track file is recomputed.
        assert_eq!(run_grid(&spec, &dir, &quiet(1)).unwrap().computed, 0);
        fs::remove_file(dir.join("p00001.csv")).unwrap();
        assert_eq!(run_grid(&spec, &dir, &quiet(1)).unwrap().computed, 1);
        assert_eq!(run_grid(&spec, &dir, &GridRunOptions { retry_failed: true, ..quiet(1) }).unwrap().computed, 1);
        // A different spec is refused.
        let other = GridSpec { vary: vec![VariedParam::list("mass", vec![1.0.into()])], ..spec.clone() };
        assert!(run_grid(&other, &dir, &quiet(1)).is_err());
        // ZAMS tracks carry one model each, with its period.
        let g = load_grid(&dir).unwrap();
        assert_eq!(g.tracks[0].len(), 1);
        assert!(g.tracks[0][0].periods_days[0].is_some());
        let _ = fs::remove_dir_all(&dir);
    }
}
