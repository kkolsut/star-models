//! Plans P.6 and P.14: the pp chain with ³He out of equilibrium, the full
//! reaction network and thermohaline mixing.

use stellar_core::physics::Nuclear;
use stellar_core::physics::network::initial_metals;
use stellar_core::physics::nuclear::{AnalyticNuclear, pp_lambdas};
use stellar_core::physics::pp_network::x3_equilibrium;
use stellar_core::structure::evolve::HE3_INITIAL;
use stellar_core::structure::mixing::thermohaline;
use stellar_core::{
    Composition, Evolution, EvolutionOptions, EvolutionStep, NoControl, Physics, StarModel, StarParams, StopCondition,
    solve_model,
};

#[derive(Clone, Copy, PartialEq)]
enum Net {
    Equilibrium,
    He3,
    Full,
}

fn sun(net: Net) -> StarModel {
    let physics = Physics::analytic();
    let params = StarParams { n_points: 400, ..StarParams::sun() };
    let zams = solve_model(&params, &physics, None, &mut NoControl).unwrap();
    let opts = EvolutionOptions {
        stop: StopCondition::Age(4.57e9),
        he3_network: net == Net::He3,
        full_network: net == Net::Full,
        ..Default::default()
    };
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
    let (eq, net) = (sun(Net::Equilibrium), sun(Net::He3));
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

/// The Sun at 4.57 Gyr with the full network: C, N, O nuclei conserved, ¹²C burnt
/// to ¹⁴N in the core only, ε_CNO at the centre 0.37 of the equilibrium
/// treatment's (which counts all of C, N, O as ¹⁴N), the energy budget closed and
/// the fuel counted by the network equal to the energy released.
#[test]
fn full_network_in_the_sun() {
    let (eq, net) = (sun(Net::Equilibrium), sun(Net::Full));
    let p = &net.profile;
    let n = p.len();
    let start = initial_metals(net.params.z, net.params.f_cno);
    let nuclei = |m: &[f64; 5]| m[0] / 12.0 + m[1] / 14.003_074 + m[2] / 15.994_915;
    for k in 0..n {
        assert!((nuclei(&p.net[k]) / nuclei(&start) - 1.0).abs() < 1e-6, "k = {k}");
        let c = p.composition_at(k, net.params.f_cno);
        assert!((c.sum() - 1.0).abs() < 1e-12);
    }
    let (g, e) = (&net.globals, net.globals.energy_check().unwrap());
    eprintln!(
        "CNO share of L: equilibrium {:.4}, network {:.4}; L {:.5} → {:.5}, R {:.5} → {:.5}, T_c {:.4e} → {:.4e}; \
         centre C {:.2e}, N {:.3e}, O {:.3e}; surface C/N {:.3}; energy residual {:.2e}, fuel {:?}",
        eq.globals.frac_cno,
        g.frac_cno,
        eq.globals.luminosity,
        g.luminosity,
        eq.globals.radius,
        g.radius,
        eq.globals.tc,
        g.tc,
        p.net[0][0],
        p.net[0][1],
        p.net[0][2],
        p.net[n - 1][0] / p.net[n - 1][1],
        e.residual,
        e.fuel_by_channel
    );
    // Centre: CN equilibrium at a few per cent of ¹²C; surface: unchanged.
    assert!(p.net[0][0] < 0.02 * p.net[0][1]);
    assert!((p.net[n - 1][0] / start[0] - 1.0).abs() < 1e-3);
    assert!((p.net[0][2] / start[2] - 1.0).abs() < 0.05);
    // Only C + N of the CNO nuclei cycle at the centre; the equilibrium
    // treatment counts all of them, by mass, as ¹⁴N. (The CNO share of L is not
    // lower in this cool analytic Sun: ¹²C still burns to ¹⁴N further out.)
    let c = p.composition_at(0, net.params.f_cno);
    let all = Composition { net: [0.0; 5], x_he3: 0.0, ..c };
    let rates = AnalyticNuclear::default();
    let ratio = rates.eps(p.rho[0], p.t[0], &c).cno / rates.eps(p.rho[0], p.t[0], &all).cno;
    assert!((0.33..0.42).contains(&ratio), "{ratio}");
    assert!(e.residual.abs() < 2e-3, "{}", e.residual);
    let h = e.fuel_by_channel[0].unwrap();
    // The burning step uses the previous model's ρ, T: a lag of first order in
    // the step (0.963 here, 0.987 with three times smaller ΔX).
    assert!((h - 1.0).abs() < 0.05, "{h}");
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
