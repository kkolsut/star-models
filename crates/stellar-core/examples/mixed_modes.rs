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
    // Period spacings of consecutive modes; g-dominated modes (inertia above
    // the median) have spacings close to ΔΠ₁, p-dominated ones smaller.
    let mut inertia: Vec<f64> = modes.iter().map(|m| m.inertia).collect();
    inertia.sort_by(f64::total_cmp);
    let median = inertia.get(inertia.len() / 2).copied().unwrap_or(0.0);
    let mut dps: Vec<f64> = modes
        .windows(2)
        .filter(|w| w[0].inertia > median && w[1].inertia > median)
        .map(|w| w[1].period_s - w[0].period_s)
        .collect();
    dps.sort_by(f64::total_cmp);
    let top = dps.len().div_ceil(4).max(1);
    let est = if dps.is_empty() { f64::NAN } else { dps[dps.len() - top..].iter().sum::<f64>() / top as f64 };
    println!(
        "period spacing of g-dominated modes (mean of the largest quarter of {} spacings): {est:.1} s; asymptotic ΔΠ₁ {asym:.1} s",
        dps.len()
    );
}
