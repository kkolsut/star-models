//! Generic Henyey-type relaxation solver for two-point boundary-value problems.
//!
//! The problem is discretised on `npts` mesh points with `nvar` unknowns per
//! point. The equations are ordered as
//!
//! ```text
//! [ inner BC (n_inner rows) | interval 0 (nvar rows) | … | interval npts−2 | outer BC (nvar − n_inner rows) ]
//! ```
//!
//! Interval k couples only points k and k+1, so the Jacobian is banded with
//! kl = n_inner + nvar − 1 and ku = 2 nvar − 1 − n_inner. Each Newton step
//! builds the Jacobian by local central finite differences (no analytic
//! derivatives are needed), solves it with a banded LU, and applies a damped
//! correction.
//!
//! [`HenyeyNewton::step`] performs one Newton iteration at a time. Native
//! callers loop over it on a worker thread; a future WASM build can run a few
//! steps per frame.

use super::banded::{BandedLu, BandedMatrix};

/// A discretised two-point boundary-value problem.
pub trait BvpProblem {
    /// Unknowns per mesh point.
    fn nvar(&self) -> usize;
    /// Number of boundary conditions at the inner (first) point.
    fn n_inner(&self) -> usize;
    /// Number of mesh points.
    fn npts(&self) -> usize;
    /// Inner boundary residuals (`n_inner` values) from the first point.
    fn inner_bc(&self, y0: &[f64], out: &mut [f64]);
    /// Outer boundary residuals (`nvar − n_inner` values) from the last point.
    fn outer_bc(&self, yn: &[f64], out: &mut [f64]);
    /// Difference-equation residuals (`nvar` values) between points k and k+1.
    fn interval(&self, k: usize, yk: &[f64], yk1: &[f64], out: &mut [f64]);
    /// For equations of the form (y_{k+1} − y_k)_j − G((y_k + y_{k+1})/2) = 0: the
    /// variable j whose difference stands in each row. The Jacobian blocks of
    /// both ends of an interval then follow from the derivatives of G, at half
    /// the evaluations (plan P.1). `None`: no such form.
    fn midpoint_rows(&self) -> Option<&[usize]> {
        None
    }
    /// Jacobian blocks of interval `k` from the problem itself, `nvar × nvar`
    /// row by row with respect to the points k (`da`) and k+1 (`db`), where it
    /// can avoid repeated evaluations (plan P.1). `false`: not provided.
    fn interval_jacobian(&self, _k: usize, _a: &[f64], _b: &[f64], _da: &mut [f64], _db: &mut [f64]) -> bool {
        false
    }
    /// Derivatives of the outer boundary conditions, `(nvar − n_inner) × nvar`
    /// row by row. An approximation changes the path of the iteration only, not
    /// its solution. `false`: not provided.
    fn outer_jacobian(&self, _yn: &[f64], _d: &mut [f64]) -> bool {
        false
    }
    /// Largest allowed absolute correction of variable `var` per iteration
    /// (used for damping).
    fn max_correction(&self, _var: usize) -> f64 {
        f64::INFINITY
    }
    /// Weight of a correction of variable `var` in the noise-floor test
    /// ([`NewtonOptions::noise_tol`]).
    fn noise_weight(&self, _var: usize) -> f64 {
        1.0
    }
    /// Finite-difference step for variable `var` at its current value.
    fn fd_step(&self, _var: usize, value: f64) -> f64 {
        1e-7 * value.abs().max(1.0)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct NewtonOptions {
    pub max_iter: usize,
    /// Convergence threshold on the largest (undamped) correction.
    pub tol: f64,
    /// Modified Newton (plan P.1): keep the factorised Jacobian for the next
    /// iteration while the residual falls by more than [`REUSE_FACTOR`] per
    /// iteration with full steps. The converged solution satisfies the same
    /// equations to the same tolerance; only the path changes.
    pub reuse_jacobian: bool,
    /// Also accept a solution whose corrections have stopped falling (by less
    /// than a factor 3 from one full step to the next) below this size, with
    /// every residual below [`NOISE_RESIDUAL`]: the noise floor. With the time
    /// steps of a helium flash ε_grav = −Δu/Δt turns the rounding of u into
    /// corrections of L of about 10⁻⁷ that never reach `tol`. 0 = off (the
    /// default).
    pub noise_tol: f64,
    /// From this iteration on, take a fresh Jacobian every time and shorten a
    /// step (by halves, at most [`MAX_HALVINGS`]) until the norm of the
    /// residuals falls. Newton can cycle where a layer changes between
    /// convective and radiative transport, a kink of the equations.
    /// `usize::MAX` = never (the default).
    pub backtrack_from: usize,
}

/// Largest number of halvings of a step.
pub const MAX_HALVINGS: usize = 6;

/// Largest residual of a solution accepted at the noise floor.
pub const NOISE_RESIDUAL: f64 = 1e-7;

/// Required drop of the largest residual per iteration to keep a Jacobian.
pub const REUSE_FACTOR: f64 = 0.1;

impl Default for NewtonOptions {
    fn default() -> Self {
        Self { max_iter: 100, tol: 1e-9, reuse_jacobian: false, noise_tol: 0.0, backtrack_from: usize::MAX }
    }
}

impl NewtonOptions {
    pub const fn new(max_iter: usize, tol: f64) -> Self {
        Self { max_iter, tol, reuse_jacobian: false, noise_tol: 0.0, backtrack_from: usize::MAX }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct IterInfo {
    pub iter: usize,
    /// Largest absolute correction proposed by Newton (before damping).
    pub max_correction: f64,
    /// Largest absolute residual before the correction was applied.
    pub residual: f64,
    /// Damping factor applied (1 = full Newton step).
    pub damping: f64,
}

/// Largest absolute residuals of a solution (see [`HenyeyNewton::residual_summary`]).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ResidualSummary {
    /// Per difference equation (one entry per unknown), over all intervals.
    pub interval: Vec<f64>,
    /// Over all inner and outer boundary conditions.
    pub boundary: f64,
}

impl ResidualSummary {
    pub fn max(&self) -> f64 {
        self.interval.iter().fold(self.boundary, |a, v| a.max(*v))
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum StepOutcome {
    Continue(IterInfo),
    Converged(IterInfo),
    Failed(String),
}

pub struct HenyeyNewton<'a, P: BvpProblem + ?Sized> {
    problem: &'a P,
    y: Vec<f64>,
    opts: NewtonOptions,
    iter: usize,
    jac: BandedMatrix,
    /// Factors of the last Jacobian and the residual of the iteration that
    /// last used them (modified Newton).
    lu: Option<BandedLu>,
    last_residual: f64,
    last_damping: f64,
    last_correction: f64,
    /// Jacobians assembled so far.
    jacobians: usize,
    res: Vec<f64>,
    nv: usize,
    ni: usize,
    np: usize,
}

impl<'a, P: BvpProblem + ?Sized> HenyeyNewton<'a, P> {
    pub fn new(problem: &'a P, y0: Vec<f64>, opts: NewtonOptions) -> Self {
        let nv = problem.nvar();
        let ni = problem.n_inner();
        let np = problem.npts();
        assert!(np >= 2, "need at least two mesh points");
        assert!(ni <= nv, "too many inner boundary conditions");
        assert_eq!(y0.len(), nv * np, "initial guess has wrong length");
        let n = nv * np;
        let kl = ni + nv - 1;
        let ku = 2 * nv - 1 - ni;
        Self {
            problem,
            y: y0,
            opts,
            iter: 0,
            jac: BandedMatrix::new(n, kl, ku),
            lu: None,
            last_residual: f64::INFINITY,
            last_damping: 0.0,
            last_correction: f64::INFINITY,
            jacobians: 0,
            res: vec![0.0; n],
            nv,
            ni,
            np,
        }
    }

    fn jac_kl(&self) -> usize {
        self.ni + self.nv - 1
    }

    fn jac_ku(&self) -> usize {
        2 * self.nv - 1 - self.ni
    }

    /// Number of Jacobians assembled so far.
    pub fn jacobians(&self) -> usize {
        self.jacobians
    }

    pub fn solution(&self) -> &[f64] {
        &self.y
    }

    pub fn into_solution(self) -> Vec<f64> {
        self.y
    }

    pub fn iterations(&self) -> usize {
        self.iter
    }

    #[inline]
    fn row_interval(&self, k: usize) -> usize {
        self.ni + self.nv * k
    }

    #[inline]
    fn row_outer(&self) -> usize {
        self.ni + self.nv * (self.np - 1)
    }

    /// Evaluate all residuals for state `y`.
    pub fn residual(&self, y: &[f64], f: &mut [f64]) {
        let (nv, ni, np, p) = (self.nv, self.ni, self.np, self.problem);
        p.inner_bc(&y[0..nv], &mut f[0..ni]);
        for k in 0..np - 1 {
            let r = self.row_interval(k);
            p.interval(k, &y[nv * k..nv * (k + 1)], &y[nv * (k + 1)..nv * (k + 2)], &mut f[r..r + nv]);
        }
        let r = self.row_outer();
        p.outer_bc(&y[nv * (np - 1)..], &mut f[r..r + (nv - ni)]);
    }

    /// Largest absolute residuals of the current solution, per difference
    /// equation and for the boundary conditions. Unlike the correction size
    /// used as the convergence test, this measures directly how well the
    /// discretised equations are satisfied.
    pub fn residual_summary(&self) -> ResidualSummary {
        let mut f = vec![0.0; self.nv * self.np];
        self.residual(&self.y, &mut f);
        let mut interval = vec![0.0_f64; self.nv];
        for k in 0..self.np - 1 {
            let r = self.row_interval(k);
            for (i, m) in interval.iter_mut().enumerate() {
                *m = m.max(f[r + i].abs());
            }
        }
        let boundary = f[..self.ni].iter().chain(&f[self.row_outer()..]).fold(0.0_f64, |a, v| a.max(v.abs()));
        ResidualSummary { interval, boundary }
    }

    fn assemble_jacobian(&mut self) {
        let (nv, ni, np, p) = (self.nv, self.ni, self.np, self.problem);
        self.jac.zero();
        let mut plus = vec![0.0; nv];
        let mut minus = vec![0.0; nv];
        let mut fp = vec![0.0; nv];
        let mut fm = vec![0.0; nv];
        let midpoint = p.midpoint_rows();
        if let Some(rows) = midpoint {
            let (mut a, mut b) = (vec![0.0; nv], vec![0.0; nv]);
            for k in 0..np - 1 {
                let (ya, yb) = (&self.y[nv * k..nv * (k + 1)], &self.y[nv * (k + 1)..nv * (k + 2)]);
                let r0 = nv * k + ni;
                for j in 0..nv {
                    let h = p.fd_step(j, 0.5 * (ya[j] + yb[j]));
                    // Moving both ends by h moves the midpoint by h and leaves
                    // the difference alone.
                    a.copy_from_slice(ya);
                    b.copy_from_slice(yb);
                    a[j] = ya[j] + h;
                    b[j] = yb[j] + h;
                    p.interval(k, &a, &b, &mut fp);
                    a[j] = ya[j] - h;
                    b[j] = yb[j] - h;
                    p.interval(k, &a, &b, &mut fm);
                    for i in 0..nv {
                        let half = 0.5 * (fp[i] - fm[i]) / (2.0 * h);
                        let own = if rows[i] == j { 1.0 } else { 0.0 };
                        self.jac.set(r0 + i, nv * k + j, half - own);
                        self.jac.set(r0 + i, nv * (k + 1) + j, half + own);
                    }
                }
            }
        }
        // Blocks the problem provides itself.
        let mut own = false;
        if midpoint.is_none() {
            let (mut da, mut db) = (vec![0.0; nv * nv], vec![0.0; nv * nv]);
            for k in 0..np - 1 {
                let (ya, yb) = (&self.y[nv * k..nv * (k + 1)], &self.y[nv * (k + 1)..nv * (k + 2)]);
                own = p.interval_jacobian(k, ya, yb, &mut da, &mut db);
                if !own {
                    break;
                }
                let r0 = nv * k + ni;
                for i in 0..nv {
                    for j in 0..nv {
                        self.jac.set(r0 + i, nv * k + j, da[nv * i + j]);
                        self.jac.set(r0 + i, nv * (k + 1) + j, db[nv * i + j]);
                    }
                }
            }
        }
        let by_ends = midpoint.is_none() && !own;
        let mut outer = vec![0.0; (nv - ni) * nv];
        let own_outer = p.outer_jacobian(&self.y[nv * (np - 1)..], &mut outer);
        if own_outer {
            let r0 = self.row_outer();
            for i in 0..nv - ni {
                for j in 0..nv {
                    self.jac.set(r0 + i, nv * (np - 1) + j, outer[nv * i + j]);
                }
            }
        }
        for k in 0..np {
            if !by_ends && k > 0 && (own_outer || k < np - 1) {
                continue;
            }
            for j in 0..nv {
                let col = nv * k + j;
                let v = self.y[col];
                let h = p.fd_step(j, v);
                plus.copy_from_slice(&self.y[nv * k..nv * (k + 1)]);
                minus.copy_from_slice(&plus);
                plus[j] = v + h;
                minus[j] = v - h;
                let inv = 1.0 / (plus[j] - minus[j]);

                if k == 0 {
                    p.inner_bc(&plus, &mut fp[..ni]);
                    p.inner_bc(&minus, &mut fm[..ni]);
                    for i in 0..ni {
                        self.jac.set(i, col, (fp[i] - fm[i]) * inv);
                    }
                }
                if k >= 1 && by_ends {
                    let prev = &self.y[nv * (k - 1)..nv * k];
                    p.interval(k - 1, prev, &plus, &mut fp);
                    p.interval(k - 1, prev, &minus, &mut fm);
                    let r0 = self.row_interval(k - 1);
                    for i in 0..nv {
                        self.jac.set(r0 + i, col, (fp[i] - fm[i]) * inv);
                    }
                }
                if k + 1 < np && by_ends {
                    let next = &self.y[nv * (k + 1)..nv * (k + 2)];
                    p.interval(k, &plus, next, &mut fp);
                    p.interval(k, &minus, next, &mut fm);
                    let r0 = self.row_interval(k);
                    for i in 0..nv {
                        self.jac.set(r0 + i, col, (fp[i] - fm[i]) * inv);
                    }
                }
                if k == np - 1 && !own_outer {
                    let no = nv - ni;
                    p.outer_bc(&plus, &mut fp[..no]);
                    p.outer_bc(&minus, &mut fm[..no]);
                    let r0 = self.row_outer();
                    for i in 0..no {
                        self.jac.set(r0 + i, col, (fp[i] - fm[i]) * inv);
                    }
                }
            }
        }
    }

    /// Perform one damped Newton iteration.
    pub fn step(&mut self) -> StepOutcome {
        if self.iter >= self.opts.max_iter {
            return StepOutcome::Failed(format!("no convergence after {} Newton iterations", self.opts.max_iter));
        }
        self.iter += 1;

        let mut res = std::mem::take(&mut self.res);
        self.residual(&self.y, &mut res);
        if let Some(i) = res.iter().position(|v| !v.is_finite()) {
            self.res = res;
            return StepOutcome::Failed(format!(
                "non-finite residual at equation {i} (mesh point ~{})",
                i.saturating_sub(self.ni) / self.nv
            ));
        }
        let residual = res.iter().fold(0.0_f64, |a, v| a.max(v.abs()));

        let mut dy: Vec<f64> = res.iter().map(|v| -v).collect();
        self.res = res;
        let struggling = self.iter >= self.opts.backtrack_from;
        let reuse = self.opts.reuse_jacobian
            && !struggling
            && self.lu.is_some()
            && self.last_damping == 1.0
            && residual < REUSE_FACTOR * self.last_residual;
        if !reuse {
            self.assemble_jacobian();
            self.jacobians += 1;
            if self.opts.reuse_jacobian {
                let n = self.jac.n();
                let (kl, ku) = (self.jac_kl(), self.jac_ku());
                let jac = std::mem::replace(&mut self.jac, BandedMatrix::new(n, kl, ku));
                match jac.factor() {
                    Ok(lu) => self.lu = Some(lu),
                    Err(e) => {
                        self.lu = None;
                        return StepOutcome::Failed(format!("linear solve failed: {e}"));
                    }
                }
            } else if let Err(e) = self.jac.solve_in_place(&mut dy) {
                return StepOutcome::Failed(format!("linear solve failed: {e}"));
            }
        }
        if self.opts.reuse_jacobian {
            self.lu.as_ref().expect("factorised Jacobian").solve(&mut dy);
        }
        self.last_residual = residual;
        if dy.iter().any(|v| !v.is_finite()) {
            return StepOutcome::Failed("non-finite Newton correction".into());
        }

        // Damping: limit the largest correction of each variable.
        let mut damping: f64 = 1.0;
        for j in 0..self.nv {
            let limit = self.problem.max_correction(j);
            if limit.is_finite() {
                let biggest = (0..self.np).fold(0.0_f64, |a, k| a.max(dy[self.nv * k + j].abs()));
                if biggest > limit {
                    damping = damping.min(limit / biggest);
                }
            }
        }
        let max_correction = dy.iter().fold(0.0_f64, |a, v| a.max(v.abs()));
        if struggling && residual > NOISE_RESIDUAL {
            let norm = |f: &[f64]| f.iter().map(|v| v * v).sum::<f64>();
            let old = norm(&self.res);
            let mut f = vec![0.0; self.res.len()];
            let mut trial = damping;
            for _ in 0..=MAX_HALVINGS {
                let y: Vec<f64> = self.y.iter().zip(&dy).map(|(y, d)| y + trial * d).collect();
                self.residual(&y, &mut f);
                if norm(&f) < old {
                    break;
                }
                trial *= 0.5;
            }
            damping = trial;
        }
        self.last_damping = damping;
        for (y, d) in self.y.iter_mut().zip(&dy) {
            *y += damping * d;
        }

        let info = IterInfo { iter: self.iter, max_correction, residual, damping };
        let weighted = (0..self.nv)
            .map(|j| {
                let biggest = (0..self.np).fold(0.0_f64, |a, k| a.max(dy[self.nv * k + j].abs()));
                biggest * self.problem.noise_weight(j)
            })
            .fold(0.0_f64, f64::max);
        let at_floor =
            weighted < self.opts.noise_tol && residual < NOISE_RESIDUAL && weighted > self.last_correction / 3.0;
        self.last_correction = weighted;
        if (max_correction < self.opts.tol || at_floor) && damping == 1.0 {
            StepOutcome::Converged(info)
        } else {
            StepOutcome::Continue(info)
        }
    }

    /// Iterate until convergence or failure.
    pub fn run(&mut self) -> Result<IterInfo, String> {
        loop {
            match self.step() {
                StepOutcome::Continue(_) => {}
                StepOutcome::Converged(info) => return Ok(info),
                StepOutcome::Failed(msg) => return Err(msg),
            }
        }
    }
}
