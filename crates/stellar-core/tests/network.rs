//! Plans P.6 and P.14: the pp chain with ³He out of equilibrium and
//! thermohaline mixing.

use stellar_core::physics::nuclear::pp_lambdas;
use stellar_core::physics::pp_network::x3_equilibrium;
use stellar_core::structure::evolve::HE3_INITIAL;
use stellar_core::structure::mixing::thermohaline;
use stellar_core::{
    Evolution, EvolutionOptions, EvolutionStep, NoControl, Physics, StarModel, StarParams, StopCondition, solve_model,
};

fn sun(network: bool) -> StarModel {
    let physics = Physics::analytic();
    let params = StarParams { n_points: 400, ..StarParams::sun() };
    let zams = solve_model(&params, &physics, None, &mut NoControl).unwrap();
    let opts = EvolutionOptions { stop: StopCondition::Age(4.57e9), he3_network: network, ..Default::default() };
    let mut evo = Evolution::new(zams, opts);
    loop {
        if let EvolutionStep::Finished(_) = evo.step(&physics, &mut NoControl).unwrap() {
            return evo.model;
        }
    }
}

/// The Sun at 4.57 Gyr with the ³He network: a ³He peak outside the core,
/// equilibrium at the centre, and L, R, T_c within 1% of the equilibrium run.
#[test]
fn helium3_in_the_sun() {
    let (eq, net) = (sun(false), sun(true));
    let p = &net.profile;
    let (k_max, x3_max) =
        p.x_he3.iter().copied().enumerate().fold((0, 0.0), |a, (k, v)| if v > a.1 { (k, v) } else { a });
    let lam = pp_lambdas(p.rho[0], p.t[0], f64::NAN, &p.composition_at(0, net.params.f_cno));
    let x3_eq_c = x3_equilibrium(p.rho[0], p.x[0], p.y[0], &lam);
    let (a, b) = (&eq.globals, &net.globals);
    let e = b.energy_check().unwrap();
    eprintln!(
        "³He peak {x3_max:.3e} at m/M = {:.3}, r/R = {:.3}; centre {:.3e} (equilibrium {x3_eq_c:.3e}); \
         L {:.5} → {:.5}, R {:.5} → {:.5}, T_c {:.4e} → {:.4e}; energy residual {:.2e}",
        p.q[k_max],
        p.r[k_max] / p.r[p.len() - 1],
        p.x_he3[0],
        a.luminosity,
        b.luminosity,
        a.radius,
        b.radius,
        a.tc,
        b.tc,
        e.residual
    );
    assert!(x3_max > 10.0 * HE3_INITIAL, "{x3_max}");
    assert!(p.q[k_max] > 0.3 && p.q[k_max] < 0.9, "{}", p.q[k_max]);
    assert!((p.x_he3[0] / x3_eq_c - 1.0).abs() < 0.05);
    for (u, v) in [(a.luminosity, b.luminosity), (a.radius, b.radius), (a.tc, b.tc)] {
        assert!((v / u - 1.0).abs() < 0.01, "{u} vs {v}");
    }
    assert!(e.residual.abs() < 2e-3, "{}", e.residual);
}

/// Plan P.14: D_th > 0 only where μ increases outwards in a radiative layer.
#[test]
fn thermohaline_only_in_a_mu_inversion() {
    let physics = Physics::analytic();
    let mut m =
        solve_model(&StarParams { n_points: 300, ..StarParams::sun() }, &physics, None, &mut NoControl).unwrap();
    let n = m.profile.len();
    let conv = m.profile.convective.clone();
    // A homogeneous radiative interior has no μ gradient: no mixing.
    assert!(thermohaline(&m.profile, &conv, 667.0).iter().all(|d| *d == 0.0));
    // A ³He-rich layer above ³He-poor gas: μ decreases outwards into it, then
    // increases outwards above it (the inversion).
    let k0 = (0..n).find(|&k| m.profile.q[k] > 0.5).unwrap();
    m.profile.x_he3 = (0..n).map(|k| if k <= k0 { 2e-3 } else { 0.0 }).collect();
    let d = thermohaline(&m.profile, &conv, 667.0);
    assert!(d[k0] > 0.0 || d[k0 + 1] > 0.0, "{} {}", d[k0], d[k0 + 1]);
    assert!(d.iter().enumerate().all(|(k, v)| *v == 0.0 || (k + 1 >= k0 && k <= k0 + 1)));
    // Linear in α_th.
    let d2 = thermohaline(&m.profile, &conv, 2.0 * 667.0);
    assert!((d2[k0].max(d2[k0 + 1]) / d[k0].max(d[k0 + 1]) - 2.0).abs() < 1e-12);
}
