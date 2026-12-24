//! Linear adiabatic non-radial oscillations (plans 9.1, 9.2, 9.8).
//!
//! Variables of Dziembowski (1971), as in Unno et al. (1989, §18.1) and
//! Christensen-Dalsgaard (2014, eqs. 4.61–4.68, rewritten in these variables;
//! see docs/physics/09-pulsations.md), with x = r/R and ω̄² = ω² R³/(G M):
//!
//!   y₁ = ξ_r / r,  y₂ = (p′/ρ + Φ′)/(g r),  y₃ = Φ′/(g r),  y₄ = (dΦ′/dr)/g
//!
//!   x dy₁/dx = (V_g − 3) y₁ + [l(l+1)/(c₁ω̄²) − V_g] y₂ + V_g y₃
//!   x dy₂/dx = (c₁ω̄² − A*) y₁ + (A* − U + 1) y₂ − A* y₃
//!   x dy₃/dx = (1 − U) y₃ + y₄
//!   x dy₄/dx = U A* y₁ + U V_g y₂ + [l(l+1) − U V_g] y₃ − U y₄
//!
//! with V_g = g r ρ/(Γ₁ P), U = 4π r³ ρ/m, c₁ = (r/R)³/(m/M), A* = r N²/g.
//! The Cowling approximation (plan 9.1) drops Φ′ and keeps y₁, y₂; it is the
//! pair of docs/physics/09 in these variables.
//!
//! Boundary conditions (l ≥ 1): c₁ω̄² y₁ − l y₂ = 0 and y₄ − l y₃ = 0 at the
//! centre; y₁ − y₂ + y₃ = 0 (δP = 0) and U y₁ + (l+1) y₃ + y₄ = 0 (Φ′ joins the
//! vacuum solution) at the surface. Radial modes (l = 0, full problem only):
//! (3 − V_g) y₁ + V_g (y₂ − y₃) = 0 (3ξ + δP/(Γ₁P) = 0) and y₄ = 0 at the centre.
//!
//! Discretisation: the second-order Magnus scheme on the model mesh in ln r,
//! y_{k+1} = exp(Δ_k M_{k+½}) y_k with the coefficient matrix averaged over the
//! interval. It is exact for constant coefficients, so it neither damps nor
//! creates sign changes in strongly evanescent layers.
//!
//! Mode finding (docs/physics/09, "Finding the modes"): for trial ω̄ the
//! solutions regular at the centre and at the surface are carried to a fitting
//! point at r ≈ R/2; their determinant there is the discriminant D(ω̄). The
//! starting vectors are continuous in ω̄, and the solutions are only rescaled
//! (Gram–Schmidt, positive factors) on the way, so D is continuous for ω̄ > 0
//! and has no poles. Roots are bracketed by a scan whose step follows the local
//! asymptotic mode spacing, refined by Brent's method, and labelled by the
//! Eckart–Scuflaire–Osaki scheme (dipole modes of the full problem by Takata's
//! 2006 form of it); a jump of the order between neighbouring modes
//! triggers a finer scan of that interval, and whatever is still missing is
//! reported. The eigenfunction is the null vector of the banded system of the
//! same difference equations ([`NonRadialBvp`]), found by inverse iteration.

use serde::{Deserialize, Serialize};

use crate::constants::{FOUR_PI, G};
use crate::solver::BvpProblem;
use crate::solver::banded::BandedMatrix;
use crate::structure::model::{Profile, StarModel};

/// Which equations are solved.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Approximation {
    /// Φ′ neglected: two unknowns (plan 9.1). Needs l ≥ 1.
    #[default]
    Cowling,
    /// With the perturbed gravitational potential: four unknowns (plan 9.2).
    Full,
}

impl Approximation {
    pub fn label(self) -> &'static str {
        match self {
            Approximation::Cowling => "Cowling",
            Approximation::Full => "full",
        }
    }
    fn nvar(self) -> usize {
        match self {
            Approximation::Cowling => 2,
            Approximation::Full => 4,
        }
    }
}

/// Dimensionless structure coefficients on the model mesh.
#[derive(Clone, Debug)]
pub struct Coefficients {
    /// r/R and m/M.
    pub x: Vec<f64>,
    pub q: Vec<f64>,
    ln_x: Vec<f64>,
    /// V/Γ₁ = g r ρ/(Γ₁ P).
    pub vg: Vec<f64>,
    /// U = 4π r³ ρ/m.
    pub u: Vec<f64>,
    /// c₁ = (r/R)³/(m/M).
    pub c1: Vec<f64>,
    /// A* = r N²/g.
    pub astar: Vec<f64>,
    /// M [g], R [cm].
    pub mass: f64,
    pub radius: f64,
}

impl Coefficients {
    /// From the profiles of a model. Uses `n2` (the production N² of plan 2.2);
    /// when it is empty, the definition N² = g(dlnP/dr/Γ₁ − dlnρ/dr).
    pub fn from_profile(pr: &Profile) -> Self {
        let n = pr.len();
        let mass = pr.m[n - 1];
        let radius = pr.r[n - 1];
        let gravity: Vec<f64> = (0..n).map(|k| G * pr.m[k] / (pr.r[k] * pr.r[k])).collect();
        let n2 = if pr.n2.len() == n { pr.n2.clone() } else { crate::seismic::n2_from_definition(pr, &gravity) };
        let mut c = Coefficients {
            x: Vec::with_capacity(n),
            q: Vec::with_capacity(n),
            ln_x: Vec::with_capacity(n),
            vg: Vec::with_capacity(n),
            u: Vec::with_capacity(n),
            c1: Vec::with_capacity(n),
            astar: Vec::with_capacity(n),
            mass,
            radius,
        };
        for k in 0..n {
            let (r, m, g) = (pr.r[k], pr.m[k], gravity[k]);
            let x = r / radius;
            c.x.push(x);
            c.q.push(m / mass);
            c.ln_x.push(x.ln());
            c.vg.push(g * r * pr.rho[k] / (pr.gamma1[k] * pr.p[k]));
            c.u.push(FOUR_PI * r.powi(3) * pr.rho[k] / m);
            c.c1.push(x.powi(3) * mass / m);
            c.astar.push(r * n2[k] / g);
        }
        c
    }

    pub fn len(&self) -> usize {
        self.x.len()
    }

    pub fn is_empty(&self) -> bool {
        self.x.is_empty()
    }

    /// √(G M / R³) [rad s⁻¹]: the unit of ω̄.
    pub fn omega_unit(&self) -> f64 {
        (G * self.mass / self.radius.powi(3)).sqrt()
    }
}

/// Local coefficients (V_g, U, c₁, A*).
#[derive(Clone, Copy)]
struct Local {
    vg: f64,
    u: f64,
    c1: f64,
    astar: f64,
}

/// The coefficient matrix of x dy/dx = M y, top-left N×N of the 4×4 form.
fn matrix<const N: usize>(c: Local, l: u32, w2: f64) -> [[f64; N]; N] {
    let ll = f64::from(l) * f64::from(l + 1);
    let Local { vg, u, c1, astar } = c;
    let full = [
        [vg - 3.0, ll / (c1 * w2) - vg, vg, 0.0],
        [c1 * w2 - astar, astar - u + 1.0, -astar, 0.0],
        [0.0, 0.0, 1.0 - u, 1.0],
        [u * astar, u * vg, ll - u * vg, -u],
    ];
    let mut m = [[0.0; N]; N];
    for i in 0..N {
        for j in 0..N {
            m[i][j] = full[i][j];
        }
    }
    m
}

fn matmul<const N: usize>(a: &[[f64; N]; N], b: &[[f64; N]; N]) -> [[f64; N]; N] {
    let mut c = [[0.0; N]; N];
    for i in 0..N {
        for k in 0..N {
            let aik = a[i][k];
            for j in 0..N {
                c[i][j] += aik * b[k][j];
            }
        }
    }
    c
}

fn matvec<const N: usize>(a: &[[f64; N]; N], v: &[f64; N]) -> [f64; N] {
    let mut out = [0.0; N];
    for i in 0..N {
        out[i] = (0..N).map(|j| a[i][j] * v[j]).sum();
    }
    out
}

/// Matrix exponential by scaling and squaring with a Taylor series
/// (‖A/2ˢ‖ ≤ 1/4, degree 12: truncation below 10⁻¹⁵).
fn expm<const N: usize>(a: &[[f64; N]; N]) -> [[f64; N]; N] {
    let norm = a.iter().map(|row| row.iter().map(|v| v.abs()).sum::<f64>()).fold(0.0, f64::max);
    let s = if norm > 0.25 { (norm / 0.25).log2().ceil() as i32 } else { 0 };
    let scale = 0.5f64.powi(s);
    let mut b = *a;
    b.iter_mut().flatten().for_each(|v| *v *= scale);
    let mut e = [[0.0; N]; N];
    for (i, row) in e.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    // Horner: I + B(I + B/2(I + B/3(…))).
    for deg in (1..=12).rev() {
        let mut t = matmul(&b, &e);
        t.iter_mut().flatten().for_each(|v| *v /= deg as f64);
        for (i, row) in t.iter_mut().enumerate() {
            row[i] += 1.0;
        }
        e = t;
    }
    for _ in 0..s {
        e = matmul(&e, &e);
    }
    e
}

fn determinant<const N: usize>(mut a: [[f64; N]; N]) -> f64 {
    let mut det = 1.0;
    for k in 0..N {
        let p = (k..N).max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs())).unwrap();
        if a[p][k] == 0.0 {
            return 0.0;
        }
        if p != k {
            a.swap(p, k);
            det = -det;
        }
        det *= a[k][k];
        for i in k + 1..N {
            let f = a[i][k] / a[k][k];
            for j in k..N {
                a[i][j] -= f * a[k][j];
            }
        }
    }
    det
}

/// Orthonormalise a set of vectors in order (classical Gram–Schmidt, applied
/// twice). The span and its orientation are kept: every factor is positive.
fn orthonormalise<const N: usize>(vs: &mut [[f64; N]]) {
    for i in 0..vs.len() {
        for _ in 0..2 {
            for j in 0..i {
                let d: f64 = (0..N).map(|t| vs[i][t] * vs[j][t]).sum();
                for t in 0..N {
                    vs[i][t] -= d * vs[j][t];
                }
            }
        }
        let norm = vs[i].iter().map(|v| v * v).sum::<f64>().sqrt();
        vs[i].iter_mut().for_each(|v| *v /= norm);
    }
}

/// The discretised problem for a fixed frequency: the propagators of every
/// interval and the boundary conditions.
struct Discrete<'a, const N: usize> {
    c: &'a Coefficients,
    l: u32,
    w2: f64,
}

impl<const N: usize> Discrete<'_, N> {
    fn local(&self, k: usize) -> Local {
        let c = self.c;
        Local { vg: c.vg[k], u: c.u[k], c1: c.c1[k], astar: c.astar[k] }
    }

    /// Δ_k M_{k+½}: interval average of the coefficient matrices times Δ ln x.
    fn interval_generator(&self, k: usize) -> [[f64; N]; N] {
        let a = matrix::<N>(self.local(k), self.l, self.w2);
        let b = matrix::<N>(self.local(k + 1), self.l, self.w2);
        let h = self.c.ln_x[k + 1] - self.c.ln_x[k];
        let mut m = [[0.0; N]; N];
        for i in 0..N {
            for j in 0..N {
                m[i][j] = 0.5 * h * (a[i][j] + b[i][j]);
            }
        }
        m
    }

    /// Propagator from point k to k+1.
    fn propagator(&self, k: usize) -> [[f64; N]; N] {
        expm(&self.interval_generator(k))
    }

    /// Propagator from point k+1 to k.
    fn inverse_propagator(&self, k: usize) -> [[f64; N]; N] {
        let mut m = self.interval_generator(k);
        m.iter_mut().flatten().for_each(|v| *v = -*v);
        expm(&m)
    }

    /// Basis of the solutions regular at the centre, continuous in ω̄.
    fn inner_basis(&self) -> Vec<[f64; N]> {
        let Local { vg, c1, .. } = self.local(0);
        let l = f64::from(self.l);
        let mut out = Vec::new();
        if self.l == 0 {
            // (3 − V_g) y₁ + V_g (y₂ − y₃) = 0, y₄ = 0. V_g > 0 at the innermost point.
            let mut a = [0.0; N];
            a[0] = vg;
            a[1] = vg - 3.0;
            out.push(a);
            if N == 4 {
                let mut b = [0.0; N];
                b[1] = 1.0;
                b[2] = 1.0;
                out.push(b);
            }
        } else {
            let mut a = [0.0; N];
            a[0] = 1.0;
            a[1] = c1 * self.w2 / l;
            out.push(a);
            if N == 4 {
                let mut b = [0.0; N];
                b[2] = 1.0;
                b[3] = l;
                out.push(b);
            }
        }
        orthonormalise(&mut out);
        out
    }

    /// Basis of the solutions that satisfy the surface conditions.
    fn outer_basis(&self) -> Vec<[f64; N]> {
        let u = self.c.u[self.c.len() - 1];
        let l = f64::from(self.l);
        let mut out = Vec::new();
        let mut a = [0.0; N];
        a[0] = 1.0;
        a[1] = 1.0;
        if N == 4 {
            a[3] = -u;
        }
        out.push(a);
        if N == 4 {
            let mut b = [0.0; N];
            b[1] = 1.0;
            b[2] = 1.0;
            b[3] = -(l + 1.0);
            out.push(b);
        }
        orthonormalise(&mut out);
        out
    }

    /// The matching discriminant at the fitting point `kf`.
    fn discriminant(&self, kf: usize) -> f64 {
        let n = self.c.len();
        let mut inner = self.inner_basis();
        for k in 0..kf {
            let e = self.propagator(k);
            for v in inner.iter_mut() {
                *v = matvec(&e, v);
            }
            orthonormalise(&mut inner);
        }
        let mut outer = self.outer_basis();
        for k in (kf..n - 1).rev() {
            let e = self.inverse_propagator(k);
            for v in outer.iter_mut() {
                *v = matvec(&e, v);
            }
            orthonormalise(&mut outer);
        }
        let mut m = [[0.0; N]; N];
        for (j, v) in inner.iter().chain(outer.iter()).enumerate() {
            for i in 0..N {
                m[i][j] = v[i];
            }
        }
        determinant(m)
    }
}

/// The non-radial (or, in the full problem with l = 0, radial) oscillation
/// equations at a fixed ω̄², as a linear two-point boundary-value problem on
/// the model mesh: `nvar` = 2 (Cowling) or 4 (full) unknowns y₁ … y₄ per point.
/// The residuals are linear in y; their Jacobian is the banded matrix whose
/// null vector is the eigenfunction when ω̄² is an eigenvalue.
pub struct NonRadialBvp<'a> {
    coeffs: &'a Coefficients,
    l: u32,
    w2: f64,
    approximation: Approximation,
    /// Propagators of every interval (N×N, row-major).
    propagators: Vec<Vec<f64>>,
}

impl<'a> NonRadialBvp<'a> {
    pub fn new(coeffs: &'a Coefficients, l: u32, omega2: f64, approximation: Approximation) -> Self {
        let n = coeffs.len();
        let propagators = match approximation {
            Approximation::Cowling => {
                let d = Discrete::<2> { c: coeffs, l, w2: omega2 };
                (0..n - 1).map(|k| d.propagator(k).iter().flatten().copied().collect()).collect()
            }
            Approximation::Full => {
                let d = Discrete::<4> { c: coeffs, l, w2: omega2 };
                (0..n - 1).map(|k| d.propagator(k).iter().flatten().copied().collect()).collect()
            }
        };
        Self { coeffs, l, w2: omega2, approximation, propagators }
    }
}

impl BvpProblem for NonRadialBvp<'_> {
    fn nvar(&self) -> usize {
        self.approximation.nvar()
    }
    fn n_inner(&self) -> usize {
        self.nvar() / 2
    }
    fn npts(&self) -> usize {
        self.coeffs.len()
    }
    fn inner_bc(&self, y: &[f64], out: &mut [f64]) {
        let (vg, c1) = (self.coeffs.vg[0], self.coeffs.c1[0]);
        let l = f64::from(self.l);
        if self.l == 0 {
            let y3 = if self.nvar() == 4 { y[2] } else { 0.0 };
            out[0] = (3.0 - vg) * y[0] + vg * (y[1] - y3);
        } else {
            out[0] = c1 * self.w2 * y[0] - l * y[1];
        }
        if self.nvar() == 4 {
            out[1] = y[3] - l * y[2];
        }
    }
    fn outer_bc(&self, y: &[f64], out: &mut [f64]) {
        let u = self.coeffs.u[self.coeffs.len() - 1];
        if self.nvar() == 4 {
            out[0] = y[0] - y[1] + y[2];
            out[1] = u * y[0] + (f64::from(self.l) + 1.0) * y[2] + y[3];
        } else {
            out[0] = y[0] - y[1];
        }
    }
    fn interval(&self, k: usize, a: &[f64], b: &[f64], out: &mut [f64]) {
        let nv = self.nvar();
        let e = &self.propagators[k];
        for i in 0..nv {
            out[i] = b[i] - (0..nv).map(|j| e[i * nv + j] * a[j]).sum::<f64>();
        }
    }
}

/// Banded matrix of a linear [`BvpProblem`] (its residuals are A y), assembled
/// from the residuals of unit vectors, with the row order of the Henyey solver.
fn assemble_linear(p: &dyn BvpProblem) -> BandedMatrix {
    let (nv, ni, np) = (p.nvar(), p.n_inner(), p.npts());
    let n = nv * np;
    let mut a = BandedMatrix::new(n, ni + nv - 1, 2 * nv - 1 - ni);
    let zero = vec![0.0; nv];
    let mut unit = vec![0.0; nv];
    let mut out = vec![0.0; nv];
    for j in 0..nv {
        unit.fill(0.0);
        unit[j] = 1.0;
        p.inner_bc(&unit, &mut out[..ni]);
        for (i, v) in out[..ni].iter().enumerate() {
            a.set(i, j, *v);
        }
        p.outer_bc(&unit, &mut out[..nv - ni]);
        for (i, v) in out[..nv - ni].iter().enumerate() {
            a.set(n - (nv - ni) + i, (np - 1) * nv + j, *v);
        }
    }
    for k in 0..np - 1 {
        for j in 0..nv {
            unit.fill(0.0);
            unit[j] = 1.0;
            p.interval(k, &unit, &zero, &mut out);
            for (i, v) in out.iter().enumerate() {
                a.set(ni + k * nv + i, k * nv + j, *v);
            }
            p.interval(k, &zero, &unit, &mut out);
            for (i, v) in out.iter().enumerate() {
                a.set(ni + k * nv + i, (k + 1) * nv + j, *v);
            }
        }
    }
    a
}

/// Largest residual of a solution y (all points, `nvar` values each) of a
/// linear problem, relative to max |y|.
pub fn relative_residual(p: &dyn BvpProblem, y: &[f64]) -> f64 {
    let (nv, ni, np) = (p.nvar(), p.n_inner(), p.npts());
    let scale = y.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let mut out = vec![0.0; nv];
    let mut worst = 0.0f64;
    p.inner_bc(&y[..nv], &mut out[..ni]);
    worst = out[..ni].iter().fold(worst, |m, v| m.max(v.abs()));
    p.outer_bc(&y[(np - 1) * nv..], &mut out[..nv - ni]);
    worst = out[..nv - ni].iter().fold(worst, |m, v| m.max(v.abs()));
    for k in 0..np - 1 {
        p.interval(k, &y[k * nv..(k + 1) * nv], &y[(k + 1) * nv..(k + 2) * nv], &mut out);
        worst = out.iter().fold(worst, |m, v| m.max(v.abs()));
    }
    worst / scale
}

/// Null vector of the (nearly singular) system at an eigenvalue, by inverse
/// iteration with the banded solver.
fn null_vector(p: &dyn BvpProblem) -> Result<Vec<f64>, String> {
    let n = p.nvar() * p.npts();
    let mut y: Vec<f64> = (0..n).map(|i| 1.0 + 0.1 * ((i * 7919) % 13) as f64).collect();
    for _ in 0..3 {
        let mut a = assemble_linear(p);
        a.solve_in_place(&mut y).map_err(|e| e.to_string())?;
        let norm = y.iter().map(|v| v * v).sum::<f64>().sqrt();
        if !(norm > 0.0) || !norm.is_finite() {
            return Err("inverse iteration failed".into());
        }
        y.iter_mut().for_each(|v| *v /= norm);
    }
    Ok(y)
}

/// A non-radial mode (or, in the full problem with l = 0, a radial one).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct NonRadialMode {
    pub l: u32,
    /// Radial order n = n_p − n_g (Eckart–Scuflaire–Osaki): n > 0 p modes,
    /// n = 0 the f mode, n < 0 g modes. Dipole modes of the full problem: Takata
    /// (2006), n = n_p − n_g + 1 for n_p ≥ n_g and n_p − n_g otherwise (no f mode).
    pub n: i32,
    pub n_p: u32,
    pub n_g: u32,
    /// Dimensionless eigenvalue ω̄² = ω² R³/(G M).
    pub omega2: f64,
    /// Cyclic frequency [μHz] and period [s].
    pub freq_uhz: f64,
    pub period_s: f64,
    pub approximation: Approximation,
    /// Normalised mode inertia E = ∫(ξ_r² + l(l+1)ξ_h²) dm / (M ξ_r(R)²).
    pub inertia: f64,
    /// Ledoux constant C_nl (plan 9.8).
    pub ledoux_c: f64,
    /// Largest residual of the difference equations, relative to max |y|.
    pub residual: f64,
    /// ξ_r/R and ξ_h/R on the model mesh, normalised to
    /// ∫(ξ_r² + l(l+1)ξ_h²) dm = M R² and ξ_r(R) ≥ 0.
    #[serde(skip)]
    pub xi_r: Vec<f64>,
    #[serde(skip)]
    pub xi_h: Vec<f64>,
}

impl NonRadialMode {
    /// Short label: p₅, f, g₁₂.
    pub fn label(&self) -> String {
        match self.n {
            0 => "f".to_string(),
            n if n > 0 => format!("p{n}"),
            n => format!("g{}", -n),
        }
    }

    /// First-order rotational splitting δν = m (1 − C_nl) Ω/2π [μHz] for solid,
    /// slow rotation with angular velocity `omega` [rad s⁻¹]; convention
    /// exp[i(mφ − ωt)], m > 0 prograde (plan 9.8).
    pub fn splitting_uhz(&self, m: i32, omega: f64) -> f64 {
        f64::from(m) * (1.0 - self.ledoux_c) * omega / std::f64::consts::TAU * 1e6
    }

    /// First-order splitting for a rotation rate Ω(r) that depends on radius
    /// only [μHz]: δν = m/(2π) ∫ K Ω dm with the kernel
    /// K = (ξ_r² + l(l+1)ξ_h² − 2ξ_rξ_h − ξ_h²) / ∫(ξ_r² + l(l+1)ξ_h²) dm
    /// (∫K dm = 1 − C_nl). `q` = m/M and `omega` [rad s⁻¹] on the model mesh.
    /// Needs the eigenfunctions; `None` without them.
    pub fn splitting_profile_uhz(&self, m: i32, q: &[f64], omega: &[f64]) -> Option<f64> {
        let n = self.xi_r.len();
        if n < 2 || q.len() != n || omega.len() != n {
            return None;
        }
        let ll = f64::from(self.l) * f64::from(self.l + 1);
        let (xr, xh) = (&self.xi_r, &self.xi_h);
        let k = |i: usize| xr[i] * xr[i] + ll * xh[i] * xh[i] - 2.0 * xr[i] * xh[i] - xh[i] * xh[i];
        let e = |i: usize| xr[i] * xr[i] + ll * xh[i] * xh[i];
        let (mut num, mut den) = (0.0, 0.0);
        for i in 1..n {
            let dq = q[i] - q[i - 1];
            num += 0.5 * (k(i) * omega[i] + k(i - 1) * omega[i - 1]) * dq;
            den += 0.5 * (e(i) + e(i - 1)) * dq;
        }
        Some(f64::from(m) * num / den / std::f64::consts::TAU * 1e6)
    }
}

/// What to compute: degree, approximation and frequency range.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct ScanOptions {
    pub l: u32,
    pub approximation: Approximation,
    /// Frequency range [μHz].
    pub freq_min_uhz: f64,
    pub freq_max_uhz: f64,
}

/// Asymptotic quantities that set the scan step.
struct Asymptotic {
    /// Large separation Δν [μHz].
    delta_nu_uhz: f64,
    /// ∫ N dr/r over every point with N² > 0 [s⁻¹] (0 without g modes).
    n_integral: f64,
}

fn asymptotic(pr: &Profile) -> Asymptotic {
    let n = pr.len();
    let cs: Vec<f64> = (0..n).map(|k| (pr.gamma1[k] * pr.p[k] / pr.rho[k]).sqrt()).collect();
    let delta_nu_uhz = crate::seismic::delta_nu_asymptotic_uhz(&pr.r, &cs);
    let coeffs = Coefficients::from_profile(pr);
    // N/r from A* and g: N² = A* g / r.
    let nf = |k: usize| {
        let g = G * pr.m[k] / (pr.r[k] * pr.r[k]);
        (coeffs.astar[k] * g / pr.r[k]).max(0.0).sqrt() / pr.r[k]
    };
    let n_integral = (1..n).map(|k| 0.5 * (nf(k) + nf(k - 1)) * (pr.r[k] - pr.r[k - 1])).sum();
    Asymptotic { delta_nu_uhz, n_integral }
}

impl ScanOptions {
    /// A default range for degree `l`: from the asymptotic frequency of the
    /// g mode of order 20 (or a quarter of Δν without g modes) to the acoustic
    /// cut-off at the photosphere.
    pub fn default_for(model: &StarModel, l: u32, approximation: Approximation) -> Self {
        let pr = &model.profile;
        let a = asymptotic(pr);
        let k = pr.len() - 1;
        let cs = (pr.gamma1[k] * pr.p[k] / pr.rho[k]).sqrt();
        let hp = pr.p[k] / (pr.rho[k] * G * pr.m[k] / (pr.r[k] * pr.r[k]));
        let nu_ac = cs / (2.0 * hp) / std::f64::consts::TAU * 1e6;
        let lf = (f64::from(l) * f64::from(l + 1)).sqrt().max(1.0);
        let mut lo = 0.25 * a.delta_nu_uhz;
        if a.n_integral > 0.0 {
            let delta_pi = 2.0 * std::f64::consts::PI.powi(2) / lf / a.n_integral;
            lo = lo.min(1e6 / (20.0 * delta_pi));
        }
        Self { l, approximation, freq_min_uhz: lo, freq_max_uhz: nu_ac }
    }
}

/// The modes found in a frequency range.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct ModeSpectrum {
    pub l: u32,
    pub approximation: Approximation,
    pub freq_min_uhz: f64,
    pub freq_max_uhz: f64,
    /// Modes in increasing frequency.
    pub modes: Vec<NonRadialMode>,
    /// Orders that are missing between modes found (after refinement).
    pub missing: Vec<i32>,
    /// Orders found more than once (the labelling is then unreliable there).
    pub duplicates: Vec<i32>,
    /// Number of evaluations of the discriminant.
    pub evaluations: usize,
}

/// The mode solver for one model, degree and approximation.
pub struct ModeSolver<'a> {
    pub coeffs: Coefficients,
    profile: &'a Profile,
    l: u32,
    approximation: Approximation,
    kf: usize,
    evaluations: std::cell::Cell<usize>,
}

impl<'a> ModeSolver<'a> {
    pub fn new(profile: &'a Profile, l: u32, approximation: Approximation) -> Result<Self, String> {
        if profile.len() < 10 {
            return Err("profile too short".into());
        }
        if l == 0 && approximation == Approximation::Cowling {
            return Err("the Cowling central condition needs l ≥ 1; use the full problem for l = 0".into());
        }
        let coeffs = Coefficients::from_profile(profile);
        let kf = coeffs.x.iter().position(|&x| x >= 0.5).unwrap_or(coeffs.len() / 2).clamp(1, coeffs.len() - 2);
        Ok(Self { coeffs, profile, l, approximation, kf, evaluations: std::cell::Cell::new(0) })
    }

    /// Discriminant D(ω̄) (continuous, no poles; zero at the eigenvalues).
    pub fn discriminant(&self, omega_bar: f64) -> f64 {
        self.evaluations.set(self.evaluations.get() + 1);
        let w2 = omega_bar * omega_bar;
        match self.approximation {
            Approximation::Cowling => Discrete::<2> { c: &self.coeffs, l: self.l, w2 }.discriminant(self.kf),
            Approximation::Full => Discrete::<4> { c: &self.coeffs, l: self.l, w2 }.discriminant(self.kf),
        }
    }

    /// Root of D in a bracket [a, b] with a sign change (Brent's method).
    fn refine(&self, mut a: f64, mut b: f64, mut fa: f64, mut fb: f64) -> f64 {
        let tol = 1e-13;
        let (mut c, mut fc) = (a, fa);
        let (mut d, mut e) = (b - a, b - a);
        for _ in 0..100 {
            if fb.signum() == fc.signum() {
                c = a;
                fc = fa;
                d = b - a;
                e = d;
            }
            if fc.abs() < fb.abs() {
                (a, b, c) = (b, c, b);
                (fa, fb, fc) = (fb, fc, fb);
            }
            let tol1 = 2.0 * f64::EPSILON * b.abs() + 0.5 * tol * b.abs();
            let xm = 0.5 * (c - b);
            if xm.abs() <= tol1 || fb == 0.0 {
                return b;
            }
            if e.abs() >= tol1 && fa.abs() > fb.abs() {
                let s = fb / fa;
                let (mut p, mut q);
                if a == c {
                    p = 2.0 * xm * s;
                    q = 1.0 - s;
                } else {
                    let qq = fa / fc;
                    let r = fb / fc;
                    p = s * (2.0 * xm * qq * (qq - r) - (b - a) * (r - 1.0));
                    q = (qq - 1.0) * (r - 1.0) * (s - 1.0);
                }
                if p > 0.0 {
                    q = -q;
                }
                p = p.abs();
                if 2.0 * p < (3.0 * xm * q - (tol1 * q).abs()).min((e * q).abs()) {
                    e = d;
                    d = p / q;
                } else {
                    d = xm;
                    e = d;
                }
            } else {
                d = xm;
                e = d;
            }
            a = b;
            fa = fb;
            b += if d.abs() > tol1 { d } else { tol1.copysign(xm) };
            fb = self.discriminant(b);
        }
        b
    }

    /// The mode at an eigenvalue ω̄ (from [`Self::refine`]).
    pub fn mode_at(&self, omega_bar: f64) -> Result<NonRadialMode, String> {
        let w2 = omega_bar * omega_bar;
        let bvp = NonRadialBvp::new(&self.coeffs, self.l, w2, self.approximation);
        let y = null_vector(&bvp)?;
        let residual = relative_residual(&bvp, &y);
        let nv = bvp.nvar();
        let n = self.coeffs.len();
        let c = &self.coeffs;
        let y1: Vec<f64> = (0..n).map(|k| y[k * nv]).collect();
        let y2: Vec<f64> = (0..n).map(|k| y[k * nv + 1]).collect();
        let mut xi_r: Vec<f64> = (0..n).map(|k| c.x[k] * y1[k]).collect();
        let mut xi_h: Vec<f64> = (0..n).map(|k| c.x[k] * y2[k] / (c.c1[k] * w2)).collect();
        let ll = f64::from(self.l) * f64::from(self.l + 1);
        let integrate =
            |f: &dyn Fn(usize) -> f64| -> f64 { (1..n).map(|k| 0.5 * (f(k) + f(k - 1)) * (c.q[k] - c.q[k - 1])).sum() };
        let norm = integrate(&|k| xi_r[k] * xi_r[k] + ll * xi_h[k] * xi_h[k]);
        let sign = if xi_r[n - 1] < 0.0 { -1.0 } else { 1.0 };
        let s = sign / norm.sqrt();
        xi_r.iter_mut().for_each(|v| *v *= s);
        xi_h.iter_mut().for_each(|v| *v *= s);
        let num = integrate(&|k| 2.0 * xi_r[k] * xi_h[k] + xi_h[k] * xi_h[k]);
        let ledoux_c = if self.l == 0 { 0.0 } else { num }; // the denominator is 1 now
        let inertia = 1.0 / (xi_r[n - 1] * xi_r[n - 1]);
        let dipole = self.l == 1 && self.approximation == Approximation::Full;
        let (n_p, n_g) = if dipole { self.takata_nodes(&y, w2) } else { eso_nodes(&y1, &y2) };
        // Radial modes of the full problem count the centre; dipole modes have
        // no f mode (Takata 2006).
        let shift = i32::from(self.l == 0 && self.approximation == Approximation::Full || dipole && n_p >= n_g);
        let omega = omega_bar * c.omega_unit();
        let freq_uhz = omega / std::f64::consts::TAU * 1e6;
        Ok(NonRadialMode {
            l: self.l,
            n: n_p as i32 - n_g as i32 + shift,
            n_p,
            n_g,
            omega2: w2,
            freq_uhz,
            period_s: 1e6 / freq_uhz,
            approximation: self.approximation,
            inertia,
            ledoux_c,
            residual,
            xi_r,
            xi_h,
        })
    }

    /// Node counts of a dipole mode of the full problem after Takata (2006,
    /// PASJ 58, 893): the Eckart–Scuflaire–Osaki rule, which fails for the mixed
    /// dipole modes of centrally condensed stars, applied to
    ///
    ///   𝒴₁ = (1 − U/3) y₁ + (y₃ − y₄)/3,  𝒴₂ = y₂ − y₃ − y₁
    ///
    /// (eqs. 69, 70 as in GYRE 7.0, `gyre_wave.fpp`; both vanish for a rigid
    /// displacement of the star). The count starts at the inner turning point:
    /// below it the solution is evanescent and 𝒴₁ is a small difference.
    fn takata_nodes(&self, y: &[f64], w2: f64) -> (u32, u32) {
        let c = &self.coeffs;
        let n = c.len();
        let inside = |k: usize| {
            let (w, ll) = (c.c1[k] * w2, 2.0);
            (ll / w - c.vg[k]) * (w - c.astar[k]) < 0.0
        };
        let start = (0..n).find(|&k| inside(k)).unwrap_or(0);
        let (a, b): (Vec<f64>, Vec<f64>) = (start..n)
            .map(|k| {
                let v = &y[4 * k..4 * k + 4];
                ((1.0 - c.u[k] / 3.0) * v[0] + (v[2] - v[3]) / 3.0, v[1] - v[2] - v[0])
            })
            .unzip();
        eso_nodes(&a, &b)
    }

    /// Order following `n` (dipole modes of the full problem have no n = 0).
    fn next_order(&self, n: i32) -> i32 {
        if n == -1 && self.l == 1 && self.approximation == Approximation::Full { 1 } else { n + 1 }
    }

    fn uhz_to_omega_bar(&self, f: f64) -> f64 {
        f * 1e-6 * std::f64::consts::TAU / self.coeffs.omega_unit()
    }

    /// Scan points in ω̄ between `lo` and `hi`; the step is `frac` times the
    /// local asymptotic spacing of p or g modes (whichever is smaller), and at
    /// most 3% of ω̄.
    fn scan_grid(&self, lo: f64, hi: f64, frac: f64) -> Vec<f64> {
        let a = asymptotic(self.profile);
        let unit = self.coeffs.omega_unit();
        let dw_p = std::f64::consts::TAU * a.delta_nu_uhz * 1e-6 / unit;
        let lf = (f64::from(self.l) * f64::from(self.l + 1)).sqrt().max(1.0);
        let mut grid = vec![lo];
        let mut w = lo;
        while w < hi {
            let mut step = dw_p.min(0.03 * w);
            if a.n_integral > 0.0 {
                // ω² ΔΠ_l / 2π in units of ω̄, with ΔΠ_l = 2π²/(L ∫N dr/r).
                let delta_pi = 2.0 * std::f64::consts::PI.powi(2) / lf / a.n_integral;
                let dw_g = (w * unit).powi(2) * delta_pi / std::f64::consts::TAU / unit;
                step = step.min(dw_g);
            }
            w = (w + frac * step).min(hi);
            grid.push(w);
        }
        grid
    }

    /// Roots of D on a grid.
    fn roots_on(&self, grid: &[f64]) -> Vec<f64> {
        let f: Vec<f64> = grid.iter().map(|&w| self.discriminant(w)).collect();
        let mut roots = Vec::new();
        for i in 0..grid.len() - 1 {
            if f[i] == 0.0 {
                roots.push(grid[i]);
            } else if f[i].signum() != f[i + 1].signum() && f[i + 1] != 0.0 {
                roots.push(self.refine(grid[i], grid[i + 1], f[i], f[i + 1]));
            }
        }
        roots
    }

    /// All modes in the frequency range of `opts`.
    pub fn scan(&self, freq_min_uhz: f64, freq_max_uhz: f64) -> ModeSpectrum {
        let (lo, hi) = (self.uhz_to_omega_bar(freq_min_uhz), self.uhz_to_omega_bar(freq_max_uhz));
        let mut roots = self.roots_on(&self.scan_grid(lo, hi, 0.25));
        let mut modes: Vec<NonRadialMode> = roots.iter().filter_map(|&w| self.mode_at(w).ok()).collect();
        // Refine the scan where the order jumps by more than one.
        for frac in [0.05, 0.01] {
            let gaps: Vec<(f64, f64)> = modes
                .windows(2)
                .filter(|p| p[1].n > self.next_order(p[0].n))
                .map(|p| (p[0].omega2.sqrt(), p[1].omega2.sqrt()))
                .collect();
            if gaps.is_empty() {
                break;
            }
            for (a, b) in gaps {
                let grid = self.scan_grid(a * (1.0 + 1e-9), b * (1.0 - 1e-9), frac);
                for w in self.roots_on(&grid) {
                    if roots.iter().all(|r| (r / w - 1.0).abs() > 1e-9)
                        && let Ok(m) = self.mode_at(w)
                    {
                        roots.push(w);
                        modes.push(m);
                    }
                }
            }
            modes.sort_by(|a, b| a.omega2.total_cmp(&b.omega2));
        }
        let mut missing = Vec::new();
        let mut duplicates = Vec::new();
        for p in modes.windows(2) {
            if p[1].n == p[0].n {
                duplicates.push(p[0].n);
            }
            missing.extend(self.next_order(p[0].n)..p[1].n);
        }
        ModeSpectrum {
            l: self.l,
            approximation: self.approximation,
            freq_min_uhz,
            freq_max_uhz,
            modes,
            missing,
            duplicates,
            evaluations: self.evaluations.get(),
        }
    }
}

/// Eckart–Scuflaire–Osaki node count: at each zero of y₁ (ξ_r), moving
/// outward, the point (y₁, y₂) turns counter-clockwise in a p-mode region
/// (y₁ falls where y₂ > 0) and clockwise in a g-mode region. Returns (n_p, n_g).
fn eso_nodes(y1: &[f64], y2: &[f64]) -> (u32, u32) {
    let (mut np, mut ng) = (0, 0);
    for k in 0..y1.len() - 1 {
        let (a, b) = (y1[k], y1[k + 1]);
        if a == 0.0 || a.signum() == b.signum() || b == 0.0 && k + 2 == y1.len() {
            continue;
        }
        let t = a / (a - b);
        let y2c = y2[k] + t * (y2[k + 1] - y2[k]);
        if (b - a) * y2c < 0.0 {
            np += 1;
        } else {
            ng += 1;
        }
    }
    (np, ng)
}

/// The modes of several spectra as CSV, one row per mode. With a rotation
/// profile Ω(r) [rad s⁻¹] on the mesh `q`, the m = 1 splitting is included.
pub fn modes_csv(spectra: &[ModeSpectrum], q: &[f64], omega: Option<&[f64]>) -> String {
    let mut s = String::from(
        "l,n,label,n_p,n_g,approximation,omega2_dimensionless,freq_uHz,period_s,inertia,ledoux_C,split_m1_uHz,residual\n",
    );
    for sp in spectra {
        for m in &sp.modes {
            let split = omega
                .filter(|_| m.l > 0)
                .and_then(|om| m.splitting_profile_uhz(1, q, om))
                .map(|v| format!("{v:.6e}"))
                .unwrap_or_default();
            s.push_str(&format!(
                "{},{},{},{},{},{},{:.10e},{:.8e},{:.8e},{:.6e},{:.6e},{},{:.2e}\n",
                m.l,
                m.n,
                m.label(),
                m.n_p,
                m.n_g,
                m.approximation.label(),
                m.omega2,
                m.freq_uhz,
                m.period_s,
                m.inertia,
                m.ledoux_c,
                split,
                m.residual
            ));
        }
    }
    s
}

/// All modes of degree `l` in the given range (see [`ModeSolver`]).
pub fn scan_modes(model: &StarModel, opts: &ScanOptions) -> Result<ModeSpectrum, String> {
    let solver = ModeSolver::new(&model.profile, opts.l, opts.approximation)?;
    Ok(solver.scan(opts.freq_min_uhz, opts.freq_max_uhz))
}

/// Surface displacement pattern of a spherical harmonic: the real part of
/// Y_l^m(θ, φ) e^{−iωt}, i.e. N_lm P_l^|m|(cos θ) cos(mφ − ωt), normalised so
/// that the largest value on the sphere is about 1. θ is the colatitude.
pub fn ylm_real(l: u32, m: i32, theta: f64, phi: f64, phase: f64) -> f64 {
    let am = m.unsigned_abs();
    if am > l {
        return 0.0;
    }
    legendre_normalised(l, am, theta.cos()) * (f64::from(m) * phi - phase).cos()
}

/// Associated Legendre function P_l^m(x) (no Condon–Shortley phase), scaled by
/// √((l−m)!/(l+m)!) so that the values stay of order one for every m.
pub fn legendre_normalised(l: u32, m: u32, x: f64) -> f64 {
    // Start: P_m^m ∝ (1 − x²)^{m/2} with the scaled factor √((2m)!)/(2^m m!)·… built stably.
    let s = (1.0 - x * x).max(0.0).sqrt();
    let mut pmm = 1.0;
    for i in 1..=m {
        // Multiply by (2i − 1) s / √((2i − 1)(2i)) for the scaling √(1/(2m)!).
        let fi = f64::from(i);
        pmm *= s * ((2.0 * fi - 1.0) / (2.0 * fi)).sqrt();
    }
    if l == m {
        return pmm;
    }
    // Scaled recurrence: P̃_{l}^m = [(2l−1) x P̃_{l−1}^m − √((l−1)²−m²) P̃_{l−2}^m] / √(l²−m²).
    let fm = f64::from(m);
    let mut p_prev = pmm;
    let mut p = x * (2.0 * fm + 1.0).sqrt() * pmm;
    for ll in m + 2..=l {
        let fl = f64::from(ll);
        let next =
            ((2.0 * fl - 1.0) * x * p - ((fl - 1.0).powi(2) - fm * fm).sqrt() * p_prev) / (fl * fl - fm * fm).sqrt();
        p_prev = p;
        p = next;
    }
    p
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn expm_of_rotation_and_diagonal() {
        let t = 1.3;
        let e = expm(&[[0.0, -t], [t, 0.0]]);
        assert!((e[0][0] - t.cos()).abs() < 1e-14 && (e[1][0] - t.sin()).abs() < 1e-14);
        let e = expm(&[[40.0, 0.0], [0.0, -3.0]]);
        assert!((e[0][0] / 40f64.exp() - 1.0).abs() < 1e-12 && (e[1][1] / (-3f64).exp() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn legendre_values() {
        // Scaled P_l^m: P̃ = √((l−m)!/(l+m)!) P_l^m.
        let x: f64 = 0.3;
        let s = (1.0 - x * x).sqrt();
        let cases = [
            (2, 0, 0.5 * (3.0 * x * x - 1.0)),
            (2, 1, 3.0 * x * s / 6f64.sqrt()),
            (2, 2, 3.0 * s * s / 24f64.sqrt()),
            (3, 1, 1.5 * (5.0 * x * x - 1.0) * s / 12f64.sqrt()),
        ];
        for (l, m, v) in cases {
            assert!((legendre_normalised(l, m, x) - v).abs() < 1e-14, "l={l} m={m}");
        }
    }
}
