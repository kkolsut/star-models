//! Mixed dipole modes of an evolved model (plan P.15): load a checkpoint
//! written by `post_ms_validation` (`ckpt=`), compute the l = 1 modes with the
//! full non-radial solver within ν_max ± `width`·Δν, and compare the period
//! spacing of the g-dominated modes with the asymptotic ΔΠ₁ of the core
//! cavity. Red-giant-branch stars and core-helium-burning (clump) stars of
//! the same Δν separate in ΔΠ₁ (Bedding et al. 2011).
//!
//! `cargo run --release -p stellar-core --example mixed_modes -- <ckpt.json> [width]`

use stellar_core::StarModel;
use stellar_core::nonradial::{Approximation, ModeSolver};

#[derive(serde::Deserialize)]
struct Checkpoint {
    model: StarModel,
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let path = args.get(1).expect("checkpoint path");
    let width: f64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(1.0);
    let c: Checkpoint = serde_json::from_slice(&std::fs::read(path).expect("read")).expect("parse");
    let m = c.model;
    let g = &m.globals;
    let asym = g.g_cavities.first().map(|c| c.delta_pi1_s).unwrap_or(f64::NAN);
    println!(
        "{path}: phase {:?}, age {:.4} Gyr, L {:.2} L☉, T_eff {:.0} K, ν_max {:.2} μHz, Δν {:.3} μHz, asymptotic ΔΠ₁ {:.1} s",
        g.phase,
        g.age_yr / 1e9,
        g.luminosity,
        g.teff,
        g.nu_max_uhz,
        g.delta_nu_uhz,
        asym
    );
    let solver = ModeSolver::new(&m.profile, 1, Approximation::Full).expect("solver");
    let (lo, hi) = (g.nu_max_uhz - width * g.delta_nu_uhz, g.nu_max_uhz + width * g.delta_nu_uhz);
    let spec = solver.scan(lo.max(0.1), hi);
    let mut modes = spec.modes;
    modes.sort_by(|a, b| a.period_s.total_cmp(&b.period_s));
    println!("{} dipole modes in {lo:.2}–{hi:.2} μHz (missing orders: {})", modes.len(), spec.missing.len());
    for m in &modes {
        println!("  {:>5}  ν = {:9.3} μHz  P = {:9.1} s  inertia {:.3e}", m.label(), m.freq_uhz, m.period_s, m.inertia);
    }
    let periods: Vec<f64> = modes.iter().map(|m| m.period_s).collect();
    match fit(&periods, g.delta_nu_uhz) {
        Some(f) => println!(
            "fit of the mixed-mode relation: ΔΠ₁ {:.1} s (asymptotic {asym:.1} s), coupling q {:.3}, Δν {:.3} μHz, rms {:.1} s",
            f.delta_pi, f.q, f.delta_nu, f.rms
        ),
        None => println!("too few modes for a fit"),
    }
}

struct Fit {
    delta_pi: f64,
    q: f64,
    delta_nu: f64,
    rms: f64,
}

/// Fit of the asymptotic relation of mixed dipole modes (Shibahashi 1979;
/// Mosser et al. 2012), tan θ_p = q tan θ_g with θ_p = π(ν/Δν − ε_p) and
/// θ_g = π(P/ΔΠ₁ − ε_g), to consecutive modes (periods increasing). Taking the
/// arctangent on its continuous branch, the j-th mode has
/// P_j = ΔΠ₁ [j + const + φ_j/π], φ = arctan(tan θ_p/q), which is linear in ΔΠ₁
/// for given q, ε_p, Δν; those three are searched on a grid.
fn fit(p: &[f64], delta_nu: f64) -> Option<Fit> {
    use std::f64::consts::PI;
    let n = p.len();
    if n < 6 {
        return None;
    }
    let mut best: Option<Fit> = None;
    for i in 0..=16 {
        let dnu = delta_nu * (0.92 + 0.01 * i as f64);
        for j in 0..100 {
            let eps = 0.01 * j as f64;
            for k in 0..50 {
                let q = 0.01 * 1.09f64.powi(k);
                if q > 0.6 {
                    break;
                }
                let f: Vec<f64> = p
                    .iter()
                    .enumerate()
                    .map(|(j, p)| {
                        let t = 1e6 / p / dnu - eps;
                        let near = t.round();
                        j as f64 + near + ((PI * (t - near)).tan() / q).atan() / PI
                    })
                    .collect();
                let (mf, mp) = (f.iter().sum::<f64>() / n as f64, p.iter().sum::<f64>() / n as f64);
                let sxy: f64 = f.iter().zip(p).map(|(f, p)| (f - mf) * (p - mp)).sum();
                let sxx: f64 = f.iter().map(|f| (f - mf).powi(2)).sum();
                let slope = sxy / sxx;
                let ss: f64 = f.iter().zip(p).map(|(f, p)| (p - mp - slope * (f - mf)).powi(2)).sum();
                let rms = (ss / n as f64).sqrt();
                if slope > 0.0 && best.as_ref().is_none_or(|b| rms < b.rms) {
                    best = Some(Fit { delta_pi: slope, q, delta_nu: dnu, rms });
                }
            }
        }
    }
    best
}
