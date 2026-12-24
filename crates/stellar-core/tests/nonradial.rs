//! Non-radial modes (plans 9.1, 9.2, 9.8): polytrope benchmarks from the
//! literature, the full problem against the Cowling approximation and against
//! the radial solver, asymptotic spacings of a solar model, Ledoux constants
//! and rotational splitting.

use stellar_core::nonradial::{Approximation, ModeSolver, ModeSpectrum, NonRadialMode};
use stellar_core::pulsation::radial_mode;
use stellar_core::{NoControl, Physics, StarModel, StarParams, solve_model};

mod common;
use common::{polytrope, polytrope_g1};

/// Scan a range of ω̄² (dimensionless) with a solver.
fn scan_w2(s: &ModeSolver<'_>, w2_min: f64, w2_max: f64) -> ModeSpectrum {
    let unit = s.coeffs.omega_unit();
    let to_uhz = |w2: f64| w2.sqrt() * unit / std::f64::consts::TAU * 1e6;
    s.scan(to_uhz(w2_min), to_uhz(w2_max))
}

fn find(spec: &ModeSpectrum, n: i32) -> &NonRadialMode {
    spec.modes.iter().find(|m| m.n == n).unwrap_or_else(|| panic!("no mode with n = {n} (l = {})", spec.l))
}

/// Robe (1968), n = 2 polytrope, Γ₁ = 5/3, l = 2, Cowling approximation, as
/// tabulated in Kazemi et al. (2021, arXiv:2107.13339, Table V), in units of
/// πGρ̄ (= 3/4 of GM/R³, so ω̄² = 0.75 × the tabulated value). Robe does not
/// list g₂. Every mode of the range is found, in order, with no gaps.
#[test]
fn robe_n2_polytrope_cowling_l2() {
    let robe: [(i32, f64); 12] = [
        (-6, 0.09265),
        (-5, 0.1220),
        (-4, 0.1682),
        (-3, 0.2473),
        (-1, 0.7761),
        (0, 6.074),
        (1, 18.39),
        (2, 36.02),
        (3, 58.85),
        (4, 86.77),
        (5, 119.8),
        (6, 157.8),
    ];
    let model = polytrope(2.0, 3000);
    let s = ModeSolver::new(&model.profile, 2, Approximation::Cowling).unwrap();
    let spec = scan_w2(&s, 0.06, 125.0);
    assert!(spec.missing.is_empty() && spec.duplicates.is_empty(), "{:?} {:?}", spec.missing, spec.duplicates);
    let orders: Vec<i32> = spec.modes.iter().map(|m| m.n).collect();
    assert_eq!(orders, (-6..=6).collect::<Vec<_>>());
    for (n, value) in robe {
        let m = find(&spec, n);
        let ours = m.omega2 / 0.75;
        eprintln!("n = 2 polytrope, l = 2, {}: ω²/(πGρ̄) = {ours:.5} (Robe {value})", m.label());
        // Robe's values have four significant digits.
        assert!((ours / value - 1.0).abs() < 6e-4, "{}: {ours} vs {value}", m.label());
        assert!(m.residual < 1e-10, "residual {}", m.residual);
    }
}

/// Full problem, n = 3 polytrope, Γ₁ = 5/3: l = 2 p₁ and l = 3 g₁ from a 1D
/// shooting calculation quoted by arXiv:2610.21105 (appendix; their units
/// G = M = R = 1, so these are ω̄): 3.90698854 and 2.60134109.
#[test]
fn full_problem_n3_polytrope() {
    let model = polytrope(3.0, 3000);
    for (l, n, reference) in [(2u32, 1i32, 3.90698854f64), (3, -1, 2.60134109)] {
        let s = ModeSolver::new(&model.profile, l, Approximation::Full).unwrap();
        let w2 = reference * reference;
        let spec = scan_w2(&s, 0.7 * w2, 1.3 * w2);
        let m = find(&spec, n);
        let ours = m.omega2.sqrt();
        eprintln!("n = 3 polytrope, full, l = {l} {}: ω̄ = {ours:.6} (reference {reference})", m.label());
        assert!((ours / reference - 1.0).abs() < 2e-4, "l = {l}: {ours} vs {reference}");
        assert!(m.residual < 1e-10);
        // The Cowling approximation is off for these low-order modes.
        let c = ModeSolver::new(&model.profile, l, Approximation::Cowling).unwrap();
        let cs = scan_w2(&c, 0.5 * w2, 2.0 * w2);
        if let Some(mc) = cs.modes.iter().find(|x| x.n == n) {
            eprintln!("  Cowling: ω̄ = {:.6} ({:+.2}%)", mc.omega2.sqrt(), 100.0 * (mc.omega2.sqrt() / ours - 1.0));
        }
    }
}

/// The full equations at l = 0 with the radial central condition give the
/// radial modes of the Henyey radial solver (another discretisation).
#[test]
fn full_problem_at_l0_matches_the_radial_solver() {
    let model = polytrope(3.0, 3000);
    let s = ModeSolver::new(&model.profile, 0, Approximation::Full).unwrap();
    let spec = scan_w2(&s, 5.0, 35.0);
    for nodes in 0..3 {
        let radial = radial_mode(&model, nodes, None).unwrap();
        let m = find(&spec, nodes as i32 + 1);
        eprintln!("n = 3 polytrope, l = 0: full {:.6}, radial solver {:.6}", m.omega2, radial.omega2);
        assert!((m.omega2 / radial.omega2 - 1.0).abs() < 2e-4, "{} vs {}", m.omega2, radial.omega2);
        assert_eq!(m.n_g, 0);
    }
}

/// The Cowling approximation converges to the full problem at high order.
#[test]
fn cowling_approaches_full_at_high_order() {
    let model = polytrope(3.0, 3000);
    let full = ModeSolver::new(&model.profile, 2, Approximation::Full).unwrap();
    let cow = ModeSolver::new(&model.profile, 2, Approximation::Cowling).unwrap();
    let (fs, cs) = (scan_w2(&full, 0.3, 700.0), scan_w2(&cow, 0.3, 700.0));
    let diff = |n: i32| (find(&cs, n).omega2 / find(&fs, n).omega2 - 1.0).abs();
    for n in [-8, -4, -2, 1, 2, 4, 8, 12] {
        eprintln!("n = 3 polytrope, l = 2, n = {n}: Cowling − full = {:.2e} (relative ω̄²)", diff(n));
    }
    assert!(diff(12) < diff(8) && diff(8) < diff(4) && diff(4) < diff(2));
    assert!(diff(-8) < diff(-4) && diff(-4) < diff(-2));
    assert!(diff(12) < 3e-2, "{}", diff(12));
    assert!(diff(-8) < 5e-3, "{}", diff(-8));
}

fn sun(points: usize) -> StarModel {
    solve_model(&StarParams { n_points: points, ..StarParams::sun() }, &Physics::analytic(), None, &mut NoControl)
        .unwrap()
}

/// ZAMS Sun, l = 1 and 2: high-order p modes are spaced by the asymptotic Δν
/// of plan 2.2, high-order dipole g modes by ΔΠ₁ of the radiative core; the
/// Ledoux constant goes to 0 for p modes and to 1/[l(l+1)] for g modes.
#[test]
fn solar_spacings_and_ledoux_constants() {
    let model = sun(1600);
    let g = &model.globals;
    let core = g.g_cavities.iter().find(|c| !c.thin).expect("radiative core");
    for l in [1u32, 2] {
        let s = ModeSolver::new(&model.profile, l, Approximation::Cowling).unwrap();
        let spec = s.scan(10.0, 4000.0);
        eprintln!(
            "ZAMS Sun l = {l}: {} modes, orders {}…{}, missing {:?}, {} evaluations",
            spec.modes.len(),
            spec.modes.first().unwrap().n,
            spec.modes.last().unwrap().n,
            spec.missing,
            spec.evaluations
        );
        assert!(spec.missing.is_empty(), "missing {:?}", spec.missing);
        for m in &spec.modes {
            assert!(m.residual < 1e-9, "{}: residual {}", m.label(), m.residual);
        }
        // p modes 18…24: mean spacing against Δν.
        let dnu = (find(&spec, 24).freq_uhz - find(&spec, 18).freq_uhz) / 6.0;
        eprintln!("  Δν(p18–p24) = {dnu:.2} μHz, asymptotic {:.2}", g.delta_nu_asym_uhz);
        assert!((dnu / g.delta_nu_asym_uhz - 1.0).abs() < 0.03);
        // g modes 15…20: mean period spacing against ΔΠ_l.
        let dpi_l = core.delta_pi1_s * 2f64.sqrt() / (f64::from(l * (l + 1))).sqrt();
        let dp = (find(&spec, -20).period_s - find(&spec, -15).period_s) / 5.0;
        eprintln!("  ΔΠ(g15–g20) = {dp:.1} s, asymptotic ΔΠ_l {dpi_l:.1} s");
        assert!((dp / dpi_l - 1.0).abs() < 0.05);
        let ll = f64::from(l * (l + 1));
        let (cp, cg) = (find(&spec, 24).ledoux_c, find(&spec, -20).ledoux_c);
        eprintln!("  C(p24) = {cp:.5}, C(g20) = {cg:.5}, 1/l(l+1) = {:.5}", 1.0 / ll);
        assert!(cp.abs() < 0.01);
        assert!((cg * ll - 1.0).abs() < 0.05);
    }
}

/// The eigenfunctions satisfy the difference equations of the BvpProblem, and
/// the splitting with a uniform Ω(r) equals m(1 − C)Ω/2π.
#[test]
fn eigenfunction_and_splitting() {
    let model = polytrope_g1(3.0, 5.0 / 3.0, 1500);
    let s = ModeSolver::new(&model.profile, 2, Approximation::Full).unwrap();
    let spec = scan_w2(&s, 1.0, 60.0);
    let omega = 1e-5;
    for m in &spec.modes {
        assert!(m.residual < 1e-8, "{}: residual {:.1e}", m.label(), m.residual);
        let profile = vec![omega; model.profile.len()];
        let a = m.splitting_profile_uhz(1, &model.profile.q, &profile).unwrap();
        let b = m.splitting_uhz(1, omega);
        assert!((a / b - 1.0).abs() < 1e-10, "{a} vs {b}");
        assert!(m.ledoux_c > -1.0 && m.ledoux_c < 1.0);
    }
}

/// Plan P.15: dipole modes of an evolved, centrally condensed star with the
/// full equations. Takata's (2006) labels are unique and without gaps through
/// the avoided crossings, and there is no f mode; on the ZAMS they agree with
/// the Eckart–Scuflaire–Osaki labels of the Cowling approximation (which has
/// a spurious dipole f mode).
#[test]
fn dipole_labels_of_a_subgiant() {
    use stellar_core::{Evolution, EvolutionOptions, EvolutionStep, StopCondition};
    let physics = Physics::analytic();
    let zams = solve_model(&StarParams { n_points: 600, ..StarParams::sun() }, &physics, None, &mut NoControl).unwrap();
    let full = ModeSolver::new(&zams.profile, 1, Approximation::Full).unwrap().scan(120.0, 2500.0);
    let cowling = ModeSolver::new(&zams.profile, 1, Approximation::Cowling).unwrap().scan(120.0, 2500.0);
    for n in [-1, 2, 5, 10, 18] {
        let (a, b) = (find(&full, n).freq_uhz, find(&cowling, n).freq_uhz);
        assert!((a / b - 1.0).abs() < 0.1, "n = {n}: {a} vs {b}");
    }
    let opts = EvolutionOptions { stop: StopCondition::AsFarAsPossible, pulsation: false, ..Default::default() };
    let mut evo = Evolution::new(zams, opts);
    while evo.model.globals.he_core_q < 0.05 {
        let step = evo.step(&physics, &mut NoControl).unwrap();
        assert!(matches!(step, EvolutionStep::Advanced { .. }), "{step:?}");
    }
    let m = &evo.model;
    let g = &m.globals;
    let spec =
        ModeSolver::new(&m.profile, 1, Approximation::Full).unwrap().scan(0.5 * g.nu_max_uhz, 1.3 * g.nu_max_uhz);
    let orders: Vec<i32> = spec.modes.iter().map(|m| m.n).collect();
    eprintln!("subgiant (q_He {:.3}, ν_max {:.0} μHz): dipole orders {orders:?}", g.he_core_q, g.nu_max_uhz);
    assert!(spec.modes.len() > 8 && !orders.contains(&0));
    assert!(spec.missing.is_empty() && spec.duplicates.is_empty(), "{:?} {:?}", spec.missing, spec.duplicates);
}
