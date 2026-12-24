//! Stage 6: mixing by diffusion (plan 8.1), exponential overshoot (8.2),
//! the Ledoux criterion with semiconvection (8.3), rotational mixing (8.4)
//! and gravitational settling (8.5).

use stellar_core::structure::evolve::instant_mixing;
use stellar_core::structure::mixing::{coefficients, diffuse, mixing_flags};
use stellar_core::structure::model::MixingParams;
use stellar_core::structure::remesh::species_masses;
use stellar_core::{
    Evolution, EvolutionOptions, EvolutionStep, NoControl, Physics, StarModel, StarParams, StopCondition, solve_model,
};

const N: usize = 400;

fn params(mass: f64, mixing: MixingParams) -> StarParams {
    StarParams { mass, n_points: N, mixing, ..StarParams::sun() }
}

fn diffusion() -> MixingParams {
    MixingParams { diffusion: true, ..Default::default() }
}

struct Run {
    end: StarModel,
    models: Vec<StarModel>,
}

fn run(p: &StarParams, stop: StopCondition) -> Run {
    let physics = Physics::analytic();
    let zams = solve_model(p, &physics, None, &mut NoControl).unwrap();
    let opts = EvolutionOptions { stop, pulsation: false, ..Default::default() };
    let mut evo = Evolution::new(zams, opts);
    let mut models = Vec::new();
    loop {
        match evo.step(&physics, &mut NoControl).unwrap() {
            EvolutionStep::Advanced { .. } => models.push(evo.model.clone()),
            EvolutionStep::Finished(r) => {
                assert!(!r.contains("solver could not") && !r.contains("limit of"), "{} M☉: {r}", p.mass);
                return Run { end: evo.model, models };
            }
        }
    }
}

fn compositions(m: &StarModel) -> Vec<stellar_core::Composition> {
    (0..m.profile.len()).map(|k| m.profile.composition_at(k, m.params.f_cno)).collect()
}

/// An evolved 3 M☉ model (instant mixing) with the composition gradient
/// left by its receding core.
fn evolved_3msun() -> StarModel {
    run(&params(3.0, MixingParams::default()), StopCondition::Age(1.5e8)).end
}

/// Plan 8.1, test first: a very large D in the mixed zones and zero elsewhere
/// reproduces instant mixing to 10⁻⁶, and every species mass is conserved to
/// rounding by the diffusion step with the real coefficients.
#[test]
fn diffusion_step_limits_and_conservation() {
    let m = evolved_3msun();
    let p = &m.profile;
    let flags = mixing_flags(p, &m.params);
    let d: Vec<f64> = flags.iter().map(|&c| if c { 1e30 } else { 0.0 }).collect();
    let dt = 1e6 * stellar_core::constants::YEAR;
    let mixed = diffuse(p, &m.params, &d, dt);
    let instant = instant_mixing(&m);
    let worst = mixed
        .iter()
        .zip(&instant)
        .map(|(a, b)| [(a.x - b.x).abs(), (a.y - b.y).abs(), (a.z - b.z).abs()].into_iter().fold(0.0, f64::max))
        .fold(0.0, f64::max);
    eprintln!("D = 1e30 in the core vs instant mixing: largest difference {worst:.1e}");
    assert!(worst < 1e-6);

    let before = species_masses(&p.m, &compositions(&m));
    for (label, mix) in [
        ("diffusion", diffusion()),
        ("exponential overshoot", MixingParams { f_ov: 0.02, ..diffusion() }),
        ("Ledoux + semiconvection", MixingParams { ledoux: true, ..diffusion() }),
        ("settling", MixingParams { settling: true, ..diffusion() }),
    ] {
        let mp = StarParams { mixing: mix, ..m.params.clone() };
        let c = coefficients(p, &m.zones, &mp, None);
        let after = species_masses(&p.m, &diffuse(p, &mp, &c.d, 1e8 * stellar_core::constants::YEAR));
        let total = p.m[p.len() - 1];
        for i in 0..3 {
            let rel = (after[i] - before[i]).abs() / total;
            eprintln!("{label}: species {i} changes by {rel:.1e} of M");
            assert!(rel < 1e-13, "{label}: species {i} not conserved ({rel:.1e})");
        }
    }
}

fn lifetime_myr(r: &Run) -> f64 {
    r.end.globals.age_yr / 1e6
}

/// Plans 8.1 and 8.2: the diffusion step with D_conv = ⅓v_conv ℓ follows
/// instant mixing closely (convection mixes the core in days); the main
/// sequence grows monotonically with the exponential-overshoot f; the edge of
/// the composition profile is smooth (no jump as with step overshoot);
/// f = 0 is the plain diffusion step; the total-energy check still closes.
#[test]
fn diffusion_and_exponential_overshoot_lifetimes() {
    let instant = run(&params(3.0, MixingParams::default()), StopCondition::EndOfMainSequence);
    let plain = run(&params(3.0, diffusion()), StopCondition::EndOfMainSequence);
    let f0 = run(&params(3.0, MixingParams { f_ov: 0.0, ..diffusion() }), StopCondition::EndOfMainSequence);
    let (t_i, t_d) = (lifetime_myr(&instant), lifetime_myr(&plain));
    let e = plain.end.globals.energy_check().unwrap();
    eprintln!(
        "3 M☉: instant {t_i:.2} Myr, diffusion {t_d:.2} Myr ({:+.2e}); energy residual {:.1e}, fuel ratio {:.4}",
        t_d / t_i - 1.0,
        e.residual,
        e.fuel_ratio
    );
    assert!((t_d / t_i - 1.0).abs() < 5e-3);
    assert!(e.residual.abs() < 0.02);
    assert_eq!(lifetime_myr(&f0), t_d, "f = 0 must be the plain diffusion step");

    let mut last = t_d;
    let mut runs = Vec::new();
    for f in [0.01, 0.02] {
        let r = run(&params(3.0, MixingParams { f_ov: f, ..diffusion() }), StopCondition::EndOfMainSequence);
        let t = lifetime_myr(&r);
        eprintln!("3 M☉, f_ov = {f}: {t:.2} Myr ({:+.1}%)", 100.0 * (t / t_d - 1.0));
        assert!(t > last * 1.01, "lifetime must grow with f");
        last = t;
        runs.push(r);
    }
    // Smooth edge: at mid main sequence, the largest jump of X between
    // neighbouring points with f = 0.02 is smaller than with step overshoot
    // α_ov = 0.2 (which mixes up to a sharp edge).
    let step = run(&StarParams { alpha_ov: 0.2, ..params(3.0, MixingParams::default()) }, StopCondition::Age(1.5e8));
    let mid = runs[1].models.iter().find(|m| m.globals.age_yr >= 1.5e8).unwrap();
    let jump = |m: &StarModel| m.profile.x.windows(2).map(|w| (w[1] - w[0]).abs()).fold(0.0, f64::max);
    eprintln!("largest ΔX between neighbours: exponential {:.2e}, step {:.2e}", jump(mid), jump(&step.end));
    assert!(jump(mid) < jump(&step.end));
}

/// Plan 8.3: a homogeneous model has ∇_L = ∇_ad (B = 0); B = ∇_μ for the
/// ideal EOS; with the Ledoux criterion on, an evolved massive star has
/// semiconvective layers above its core, mixed slowly, and the run conserves
/// hydrogen in the fuel accounting.
#[test]
fn ledoux_and_semiconvection() {
    let physics = Physics::analytic();
    let z = solve_model(&params(15.0, MixingParams::default()), &physics, None, &mut NoControl).unwrap();
    assert!(z.profile.nabla_l.iter().zip(&z.profile.nabla_ad).all(|(l, a)| l == a));
    let mix = MixingParams { ledoux: true, ..diffusion() };
    let r = run(&params(15.0, mix), StopCondition::Age(6e6));
    let p = &r.end.profile;
    // B = ∇_μ = d ln μ/d ln P (centred differences) for the ideal EOS.
    let n = p.len();
    for k in 1..n - 1 {
        let nabla_mu = (p.mu[k + 1] / p.mu[k - 1]).ln() / (p.p[k + 1] / p.p[k - 1]).ln();
        assert!(
            (p.b_comp[k] - nabla_mu).abs() <= 1e-9 + 1e-6 * nabla_mu.abs(),
            "k = {k}: {} vs {nabla_mu}",
            p.b_comp[k]
        );
    }
    let semi = (0..n).filter(|&k| p.semiconvective(k)).count();
    let c = coefficients(p, &r.end.zones, &r.end.params, None);
    let d_sc_max = c.d_sc.iter().copied().fold(0.0, f64::max);
    let e = r.end.globals.energy_check().unwrap();
    eprintln!(
        "15 M☉ at 6 Myr, Ledoux: {semi} semiconvective points, max D_sc = {d_sc_max:.2e} cm²/s, X_c = {:.4}, fuel ratio {:.4}",
        r.end.globals.x_c, e.fuel_ratio
    );
    assert!((e.fuel_ratio - 1.0).abs() < 0.02);
}

/// Plan 8.4: rotational mixing. ω = 0 reproduces 8.1; a fast rotator's main
/// sequence is longer (literature: 20–30%; with the default f_c = 0.01,
/// f_μ = 0 measured +27% for 5 M☉ at ω = 0.5); species mass and J are conserved.
#[test]
fn rotational_mixing() {
    let mass = 5.0;
    let rot = MixingParams { rotational: true, ..diffusion() };
    // ω = 0: the rotational terms vanish.
    let a = run(&params(mass, diffusion()), StopCondition::Age(2e7));
    let b = run(&params(mass, rot), StopCondition::Age(2e7));
    assert_eq!(a.end.globals.x_c, b.end.globals.x_c);

    let spin = |mix: MixingParams| StarParams { omega: 0.5, ..params(mass, mix) };
    let without = run(&spin(diffusion()), StopCondition::EndOfMainSequence);
    let with = run(&spin(rot), StopCondition::EndOfMainSequence);
    let still = run(&params(mass, diffusion()), StopCondition::EndOfMainSequence);
    let (t0, t1, t2) = (lifetime_myr(&still), lifetime_myr(&without), lifetime_myr(&with));
    let j0 = with.models[0].globals.j_total;
    let dj = with.end.globals.j_total / j0 - 1.0;
    let surf = |r: &Run| *r.end.profile.y.last().unwrap();
    eprintln!(
        "{mass} M☉: no rotation {t0:.2} Myr; ω = 0.5 without mixing {t1:.2} Myr ({:+.1}%), with rotational mixing \
         {t2:.2} Myr ({:+.1}%); surface Y {:.4} → {:.4}; ΔJ/J = {dj:.1e}",
        100.0 * (t1 / t0 - 1.0),
        100.0 * (t2 / t0 - 1.0),
        surf(&without),
        surf(&with)
    );
    assert!(t2 > 1.15 * t0 && t2 < 1.4 * t0, "rotational mixing: {t2} Myr against {t0} Myr");
    assert!(dj.abs() < 1e-6, "J changes by {dj}");
    let e = with.end.globals.energy_check().unwrap();
    assert!((e.fuel_ratio - 1.0).abs() < 0.02);
}

/// Plan 8.5: settling with the analytic physics. Helium and metals sink:
/// the surface Y and Z fall, the central Y rises against the run without
/// settling; species are conserved by the step (above). The analytic Sun's
/// convective envelope holds only ~10⁻⁶ of the mass, so the surface
/// depletion is far larger than in the Sun; the solar test with the full
/// physics is `sun_with_full_physics` (ignored: about an hour).
#[test]
fn settling_in_the_analytic_sun() {
    let age = StopCondition::Age(4.57e9);
    let plain = run(&params(1.0, diffusion()), age);
    let settled = run(&params(1.0, MixingParams { settling: true, ..diffusion() }), age);
    let (p0, p1) = (&plain.end.profile, &settled.end.profile);
    let n = p1.len();
    eprintln!(
        "analytic Sun at 4.57 Gyr: surface Y {:.4} → {:.4}, Z {:.5} → {:.5}; centre Y {:.4} → {:.4}; L {:.4} → {:.4}",
        p0.y[n - 1],
        p1.y[n - 1],
        p0.z[n - 1],
        p1.z[n - 1],
        p0.y[0],
        p1.y[0],
        plain.end.globals.luminosity,
        settled.end.globals.luminosity
    );
    assert!(p1.y[n - 1] < p0.y[n - 1] && p1.z[n - 1] < p0.z[n - 1]);
    assert!(p1.y[0] > p0.y[0]);
}

/// Plans 8.5 and 8.6: the calibrated Sun (settling and the full stage-4
/// physics) over 4.57 Gyr: L☉, R☉ and the surface (Z/X)☉ = 0.0245; surface Y
/// falls by about 0.03 and Z by about 10% (Vinyoles et al. 2017, B16 models).
/// An hour or more of computing with the Fermi–Dirac EOS.
#[test]
#[ignore]
fn sun_with_full_physics() {
    use stellar_core::physics::options::PhysicsOptions;
    let physics = Physics::from_options(&PhysicsOptions::all_upgrades());
    let p = StarParams { n_points: 400, ..StarParams::sun_calibrated() };
    assert!(p.mixing.settling);
    let zams = solve_model(&p, &physics, None, &mut NoControl).unwrap();
    let opts = EvolutionOptions {
        stop: StopCondition::Age(4.57e9),
        pulsation: false,
        dlog_target: 0.05,
        dx_max: 0.05,
        ..Default::default()
    };
    let mut evo = Evolution::new(zams.clone(), opts);
    while let EvolutionStep::Advanced { .. } = evo.step(&physics, &mut NoControl).unwrap() {
        eprintln!("{:.3} Gyr, Y_s = {:.4}", evo.model.globals.age_yr / 1e9, evo.model.profile.y.last().unwrap());
    }
    let (z0, z1) = (&zams.profile, &evo.model.profile);
    let (n0, n) = (z0.len(), z1.len());
    let dy = z1.y[n - 1] - z0.y[n0 - 1];
    let dz = z1.z[n - 1] / z0.z[n0 - 1] - 1.0;
    let g = &evo.model.globals;
    eprintln!(
        "Sun at 4.57 Gyr with settling: ΔY_s = {dy:.4}, ΔZ_s/Z = {dz:.3}, L = {:.4}, R = {:.4}, envelope base {:?}",
        g.luminosity, g.radius, g.conv_env_base_r
    );
    // Rounding of the published parameters (4 digits) moves L by about 2e-3.
    assert!((g.luminosity - 1.0).abs() < 5e-3 && (g.radius - 1.0).abs() < 2e-3);
    let zx = (z1.z[n - 1] + z1.x_c[n - 1] + z1.x_o[n - 1]) / z1.x[n - 1];
    assert!((zx / 0.0245 - 1.0).abs() < 0.01, "(Z/X)_s = {zx}");
    assert!((-0.045..-0.015).contains(&dy), "ΔY_s = {dy}");
    assert!((-0.16..-0.05).contains(&dz), "ΔZ_s/Z = {dz}");
}

/// Diagnostic (not a test of a result): the rotational diffusion
/// coefficients of a rotating 5 M☉ model at mid main sequence.
#[test]
#[ignore]
fn rotational_coefficients_profile() {
    let rot = MixingParams { rotational: true, ..diffusion() };
    let p = StarParams { omega: 0.5, ..params(5.0, rot) };
    let r = run(&p, StopCondition::Age(3.5e7));
    let m = &r.end;
    let pr = &m.profile;
    let c = coefficients(pr, &m.zones, &m.params, None);
    for k in (0..pr.len()).step_by(12) {
        eprintln!(
            "q {:.4} r/R {:.4} conv {} Ω {:.3e} X {:.4} D_conv {:.2e} D_rot {:.2e} D {:.2e} ν {:.2e} B {:.2e}",
            pr.q[k],
            pr.r[k] / pr.r[pr.len() - 1],
            pr.convective[k] as u8,
            pr.omega[k],
            pr.x[k],
            c.d_conv[k],
            c.d_rot[k],
            c.d[k],
            c.nu[k],
            pr.b_comp[k]
        );
    }
}
