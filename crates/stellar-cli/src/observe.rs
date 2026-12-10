//! Light curves and observations on the command line (plans O.1–O.3, O.5).

use std::fmt::Write as _;
use std::path::Path;

use anyhow::{Context, Result, bail};
use stellar_core::fitting::{
    Constraint, Constraints, FitSetup, ModelChi2, ModelPoint, TrackModel, chi2_all, degeneracy, delta_chi2_1sigma, rank,
};
use stellar_core::lightcurve::{Component, SurfaceResponse, curve_csv, light_curve, mode_of, phase_grid};
use stellar_core::photometry::{
    PeriodogramOptions, TimeSeries, ValueKind, analyse, fit_harmonics, fold, parse_time_series,
};
use stellar_core::{StarModel, fmt_age};

use crate::Args;

/// Write the synthetic light curve of `model`.
pub fn write_light_curve(args: &Args, model: &StarModel, path: &str) -> Result<()> {
    if args.lc_modes.is_empty() {
        bail!("--lc-modes needs at least one mode");
    }
    let mut comps = Vec::new();
    for (i, &n) in args.lc_modes.iter().enumerate() {
        let mode = mode_of(model, n).map_err(|e| anyhow::anyhow!("mode with {n} nodes: {e}"))?;
        let r = SurfaceResponse::of(model, &mode).map_err(anyhow::Error::msg)?;
        let amp = args.lc_amp.get(i).or(args.lc_amp.last()).copied().unwrap_or(0.2);
        let phase0 = args.lc_phase.get(i).copied().unwrap_or(0.0);
        println!(
            "light curve, mode {n} ({}): P = {:.6} d, δL/L = {:.3} ξ_s, δT_eff/T_eff = {:.3} ξ_s (∇_ad = {:.3}); \
             {amp} mag needs ξ_s = δR/R = {:.4}, v_puls = {:.2} km/s",
            if n == 0 { "fundamental".to_string() } else { format!("overtone {n}") },
            r.period_days(),
            r.dl,
            r.dteff,
            r.nabla_ad,
            r.xi_for_magnitude(amp),
            r.xi_for_magnitude(amp) * r.velocity_per_xi_km_s()
        );
        comps.push(Component { response: r, xi_amp: r.xi_for_magnitude(amp), phase0 });
    }
    let p_ref = comps[0].response.period_s;
    let pts = light_curve(&comps, p_ref, &phase_grid(0.0, 2.0, 401), args.p_factor);
    std::fs::write(path, curve_csv(&pts)).with_context(|| format!("writing {path}"))?;
    eprintln!(
        "light curve written to {path} (bolometric, linear adiabatic; phase in units of {:.6} d)",
        p_ref / 86400.0
    );
    Ok(())
}

/// Read --obs; errors are assigned from the scatter when the file has none.
fn load(args: &Args) -> Result<Option<TimeSeries>> {
    let Some(path) = &args.obs else { return Ok(None) };
    let text = std::fs::read_to_string(path).with_context(|| format!("reading {path}"))?;
    let kind = if args.obs_flux { ValueKind::Flux } else { ValueKind::Magnitude };
    let mut ts = parse_time_series(&text, kind, &args.band).map_err(anyhow::Error::msg)?;
    let pg = analyse(&mut ts, &PeriodogramOptions::default(), args.harmonics).map_err(anyhow::Error::msg)?;
    println!(
        "observations: {} points over {:.2} d{}{}; periodogram peak P_obs = {:.7} ± {:.1e} d (power {:.3})",
        ts.len(),
        ts.span_days(),
        if args.band.is_empty() { String::new() } else { format!(", band {}", args.band) },
        if ts.skipped > 0 { format!(", {} lines skipped", ts.skipped) } else { String::new() },
        pg.best_period,
        pg.best_period_err,
        pg.best_power
    );
    if !ts.has_errors {
        println!("  no error column: every error set to the rms residual at P_obs, {:.4} mag", ts.err[0]);
    }
    Ok(Some(ts))
}

fn constraints(args: &Args) -> Result<Constraints> {
    let parse = |s: &Option<String>| s.as_deref().map(Constraint::parse).transpose().map_err(anyhow::Error::msg);
    Ok(Constraints { teff: parse(&args.fit_teff)?, log_l: parse(&args.fit_logl)?, log_g: parse(&args.fit_logg)? })
}

fn setup(args: &Args) -> Result<FitSetup> {
    if args.obs_modes.is_empty() || args.obs_modes.len() > 2 || args.obs_modes.iter().any(|&m| m > 2) {
        bail!("--obs-modes takes one or two of 0, 1, 2");
    }
    let s = FitSetup {
        data: load(args)?,
        modes: args.obs_modes.clone(),
        harmonics: args.harmonics.max(1),
        constraints: constraints(args)?,
    };
    if s.is_empty() {
        bail!("nothing to fit: give --obs and/or --fit-teff, --fit-logl, --fit-logg");
    }
    if s.modes.iter().any(|&m| m > args.overtones) && args.fit_grid.is_none() {
        bail!("--obs-modes {:?} needs --overtones {}", s.modes, s.modes.iter().max().unwrap());
    }
    Ok(s)
}

/// Fit the observations at the period(s) of a static model.
pub fn fit_static(args: &Args, model: &StarModel) -> Result<()> {
    let s = setup(args)?;
    let ts = s.data.as_ref().context("--obs needed")?;
    let pt = ModelPoint::of(model);
    let periods: Vec<f64> = s
        .modes
        .iter()
        .map(|&m| pt.periods_days[m].with_context(|| format!("the model has no mode {m}")))
        .collect::<Result<_>>()?;
    let t0 = ts.first_time();
    let fit = fit_harmonics(ts, &periods, s.harmonics, t0).map_err(anyhow::Error::msg)?;
    println!("fit at the model period(s) (T₀ = {t0}):");
    for (j, p) in periods.iter().enumerate() {
        let (a, sa) = fit.amplitude(j, 1);
        let (ph, sph) = fit.phase(j, 1);
        println!(
            "  P_model = {p:.7} d (mode {}): A = {a:.4} ± {sa:.4} mag, φ₁ = {ph:.4} ± {sph:.4}, peak-to-peak {:.4} mag",
            s.modes[j],
            fit.peak_to_peak(j)
        );
    }
    println!(
        "  mean {:.4} mag, χ² = {:.1} for {} degrees of freedom, χ²_ν = {:.3}",
        fit.mean(),
        fit.chi2,
        fit.dof,
        fit.chi2_nu()
    );
    if let Some(path) = &args.fold_csv {
        let mut out = String::from("time,phase,mag,err,fit,residual\n");
        for i in 0..ts.len() {
            let _ = writeln!(
                out,
                "{},{:.6},{:.6},{:.6},{:.6},{:.6}",
                ts.time[i],
                fold(ts.time[i], periods[0], t0),
                ts.mag[i],
                ts.err[i],
                fit.eval(ts.time[i]),
                fit.residuals[i]
            );
        }
        std::fs::write(path, out).with_context(|| format!("writing {path}"))?;
        eprintln!("folded observations written to {path}");
    }
    Ok(())
}

fn print_table(
    title: &str,
    models: &[TrackModel],
    chi2: &[Option<ModelChi2>],
    labels: &dyn Fn(usize) -> String,
    top: usize,
) {
    let order = rank(chi2);
    println!("\n{title}: {} of {} models have a χ²", order.len(), models.len());
    println!(
        "{:>4} {:>24} {:>11} {:>8} {:>7} {:>9} {:>7} {:>11} {:>11} {:>10} {:>10}",
        "rank", "track", "age", "M/M☉", "Teff", "L/L☉", "log g", "P₀ [d]", "P₁ [d]", "χ²", "χ²_phot"
    );
    for (r, &i) in order.iter().take(top).enumerate() {
        let (m, c) = (&models[i].point, chi2[i].unwrap());
        let p = |k: usize| m.periods_days[k].map(|p| format!("{p:.6}")).unwrap_or_else(|| "-".into());
        println!(
            "{:>4} {:>24} {:>11} {:8.4} {:7.0} {:9.3} {:7.3} {:>11} {:>11} {:10.2} {:10.2}",
            r + 1,
            labels(models[i].track),
            fmt_age(m.age_yr),
            m.mass,
            m.teff,
            m.lum,
            m.log_g,
            p(0),
            p(1),
            c.total,
            c.photometric
        );
    }
}

fn write_fit_csv(
    path: &str,
    models: &[TrackModel],
    chi2: &[Option<ModelChi2>],
    labels: &dyn Fn(usize) -> String,
) -> Result<()> {
    let mut s = String::from(
        "rank,track,age_yr,M_msun,Z,Teff_K,L_lsun,log_g,P0_days,P1_days,P2_days,chi2,chi2_phot,chi2_constraints,amplitude_mag\n",
    );
    for (r, &i) in rank(chi2).iter().enumerate() {
        let (m, c) = (&models[i].point, chi2[i].unwrap());
        let p = |k: usize| m.periods_days[k].map(|p| format!("{p:.8e}")).unwrap_or_default();
        let _ = writeln!(
            s,
            "{},{},{:.6e},{:.6},{},{:.2},{:.6e},{:.4},{},{},{},{:.6e},{:.6e},{:.6e},{:.5}",
            r + 1,
            labels(models[i].track),
            m.age_yr,
            m.mass,
            models[i].z,
            m.teff,
            m.lum,
            m.log_g,
            p(0),
            p(1),
            p(2),
            c.total,
            c.photometric,
            c.constraints,
            c.amplitude
        );
    }
    std::fs::write(path, s).with_context(|| format!("writing {path}"))?;
    eprintln!("fit written to {path}");
    Ok(())
}

/// Fit along the track of an evolution run (plan O.3).
pub fn fit_track(args: &Args, track: &[StarModel]) -> Result<()> {
    let s = setup(args)?;
    let z = track.first().map(|m| m.params.z).unwrap_or(0.0);
    let models: Vec<TrackModel> = track.iter().map(|m| TrackModel { track: 0, z, point: ModelPoint::of(m) }).collect();
    let points: Vec<ModelPoint> = models.iter().map(|m| m.point).collect();
    let chi2 = chi2_all(&s, &points);
    let label = |_: usize| format!("M₀ = {}", track[0].params.mass);
    print_table("fit along the track", &models, &chi2, &label, args.fit_top);
    if let Some(path) = &args.fit_csv {
        write_fit_csv(path, &models, &chi2, &label)?;
    }
    Ok(())
}

/// Fit across every model of a computed grid (plan O.5).
pub fn fit_grid(args: &Args, dir: &Path) -> Result<()> {
    let g = crate::grid::load_grid(dir)?;
    let s = setup(args)?;
    let models = g.models();
    let points: Vec<ModelPoint> = models.iter().map(|m| m.point).collect();
    let chi2 = chi2_all(&s, &points);
    let labels = |i: usize| {
        let l = g.points[i].label();
        if l.is_empty() { g.points[i].name() } else { format!("{} {l}", g.points[i].name()) }
    };
    let done = g.status.iter().filter(|s| s.status == stellar_core::grid::Status::Done).count();
    println!("grid {}: {done} of {} points done, {} models", dir.display(), g.points.len(), models.len());
    print_table("fit across the grid", &models, &chi2, &labels, args.fit_top);
    let order = rank(&chi2);
    if let Some(&best) = order.first() {
        let c = chi2[best].unwrap();
        let nu = c.n_data.saturating_sub(1 + 2 * s.harmonics * s.modes.len()).max(1) as f64;
        // Free parameters of the grid: the varied ones plus the age.
        let k = g.spec.vary.len() + 1;
        let delta = delta_chi2_1sigma(k) * (c.total / nu).max(1.0);
        if let Some(d) = degeneracy(&models, &chi2, delta) {
            println!(
                "\ndegeneracy: {} models on {} track(s) within Δχ² = {:.2} of the best (Δχ² for {k} parameters at 1σ, \
                 scaled by χ²_ν = {:.2} when > 1)",
                d.count,
                d.tracks,
                delta,
                c.total / nu
            );
            println!(
                "  mass {:.4}–{:.4} M☉, age {} – {}, Z {}–{}",
                d.mass.min,
                d.mass.max,
                fmt_age(d.age_yr.min),
                fmt_age(d.age_yr.max),
                d.z.min,
                d.z.max
            );
        }
    }
    if let Some(path) = &args.fit_csv {
        write_fit_csv(path, &models, &chi2, &labels)?;
    }
    Ok(())
}
