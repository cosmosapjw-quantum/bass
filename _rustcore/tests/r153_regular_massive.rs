//! R153 verification: resolved initial data, the regular mode and massive
//! collisionless species in the general solver (THEORY V1b, V4-V8).
use bianchi_rustcore::geom::group::BianchiGroup;
use bianchi_rustcore::homogeneous_sky::{
    field::Route,
    initial,
    initial::{
        regular_coefficients, Closure, Composition, InitialData, InitialSpec, Screen, ShearSpec,
    },
    massive::{fermi_dirac_rule, MassiveOptions},
    material::Material,
    replay::arrival_with_screen,
    solve::{
        solve_extended, solve_general, Chemistry, Extensions, Settings, Solution, SolveOptions,
    },
    CollisionScheme,
};
use bianchi_rustcore::kinetic::lie_history::LieInitial;
use bianchi_rustcore::kinetic::radiation_feedback::{ExpansionEquation, LieUpdate};
use nalgebra::Matrix3;

type Tensor = [[f64; 3]; 3];

fn sym(v: [f64; 6]) -> Tensor {
    [[v[0], v[3], v[4]], [v[3], v[1], v[5]], [v[4], v[5], v[2]]]
}
fn mat(t: &Tensor) -> Matrix3<f64> {
    Matrix3::from_fn(|i, j| t[i][j])
}
fn packed(t: &Tensor) -> [f64; 6] {
    [t[0][0], t[1][1], t[2][2], t[0][1], t[0][2], t[1][2]]
}
fn norm3(v: &[f64; 3]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}
fn trace_third(t: &Tensor) -> f64 {
    (t[0][0] + t[1][1] + t[2][2]) / 3.0
}

fn settings(duration: f64, steps: usize, dust_fraction: f64, recoil: bool) -> Settings<'static> {
    Settings {
        family: "I",
        shear: 0.,
        duration,
        steps,
        nmu: 12,
        nphi: 28,
        active: true,
        recoil,
        dust_fraction,
        dust_beta: [0.; 3],
        collision: CollisionScheme::Sdirk2,
        omega_lambda: 0.,
        lie_update: LieUpdate::Congruence,
    }
}

fn spec(n: Tensor, a: [f64; 3], shear: ShearSpec) -> InitialSpec {
    let regular = matches!(shear, ShearSpec::Regular { .. });
    InitialSpec {
        n,
        a,
        shear,
        photon: Screen::default(),
        neutrino: Screen::default(),
        neutrino_regular: regular,
        baryon_beta: [0.; 3],
        cdm_beta: [0.; 3],
        closure: Closure::Check,
    }
}

fn regular(n: Tensor, a: [f64; 3]) -> InitialSpec {
    spec(
        n,
        a,
        ShearSpec::Regular {
            extra: [[0.; 3]; 3],
        },
    )
}

fn resolve(
    spec: &InitialSpec,
    cfg: &Settings,
    f_b: f64,
    f_nu: f64,
    massive: &[MassiveOptions],
    grid: (usize, usize),
) -> InitialData {
    spec.resolve(&Composition {
        omega_lambda: cfg.omega_lambda,
        dust_fraction: cfg.dust_fraction,
        baryon_fraction: f_b,
        neutrino_fraction: f_nu,
        massive,
        nmu: grid.0,
        nphi: grid.1,
    })
    .unwrap()
}

fn with(data: InitialData, massive: Vec<MassiveOptions>) -> Extensions {
    Extensions {
        initial: Some(data),
        massive,
    }
}

#[allow(clippy::too_many_arguments)]
fn run(
    cfg: &Settings,
    material: &Material,
    f_b: f64,
    f_nu: f64,
    route: Route,
    expansion: ExpansionEquation,
    ext: &Extensions,
) -> Result<Solution, String> {
    solve_extended(
        cfg,
        material,
        None,
        Chemistry::Table(None),
        expansion,
        f_b,
        &SolveOptions {
            route,
            neutrino_fraction: f_nu,
            recombination: None,
        },
        ext,
    )
}

fn empty(duration: f64) -> Material {
    Material::constant(duration, 0., [0.; 3]).unwrap()
}

/// Constant bare Thomson rate per e-fold.
fn thomson(duration: f64, rate: f64) -> Material {
    Material::constant(duration, rate * duration, [0.; 3]).unwrap()
}

/// V1b: explicit initial data are the legacy `lie` initial slice.
#[test]
fn explicit_initial_data_reproduce_the_legacy_lie_initial_solve() {
    let lie = LieInitial {
        shear: sym([0.02, -0.013, -0.007, 0., 0., 0.]),
        n: sym([-0.035, 0.053, 0.072, 0., 0., 0.]),
        a: [0.; 3],
    };
    let cfg = settings(0.4, 12, 0.3, false);
    let material = empty(cfg.duration);
    let opts = SolveOptions {
        route: Route::Rays,
        neutrino_fraction: 0.4,
        recombination: None,
    };
    let legacy = solve_general(
        &cfg,
        &material,
        Some(&lie),
        None,
        ExpansionEquation::Raychaudhuri,
        0.157,
        &opts,
    )
    .unwrap();
    let data = resolve(
        &spec(lie.n, lie.a, ShearSpec::Explicit(lie.shear)),
        &cfg,
        0.157,
        0.4,
        &[],
        (12, 28),
    );
    assert_eq!(data.lie.shear, lie.shear);
    let new = run(
        &cfg,
        &material,
        0.157,
        0.4,
        Route::Rays,
        ExpansionEquation::Raychaudhuri,
        &with(data, Vec::new()),
    )
    .unwrap();
    assert_eq!(new.initial_dust_mode, "initial_data");
    assert_eq!(legacy.history.len(), new.history.len());
    let mut worst = 0.0_f64;
    for (a, b) in legacy.history.iter().zip(&new.history) {
        worst = worst
            .max((mat(&a.node.shear) - mat(&b.node.shear)).norm())
            .max((mat(&a.node.n) - mat(&b.node.n)).norm())
            .max((a.node.hubble_ratio / b.node.hubble_ratio - 1.0).abs())
            .max((a.radiation.energy / b.radiation.energy - 1.0).abs())
            .max((a.omega_dust - b.omega_dust).abs())
            .max((a.omega_neutrino - b.omega_neutrino).abs());
    }
    println!("V1b legacy vs explicit initial data: {worst:e}");
    assert!(worst < 1e-14, "{worst:e}");
}

/// The solver measures the constraints on its own species and refuses data that
/// were tampered with; conflicting legacy inputs are rejected.
#[test]
fn solver_fails_closed_on_inconsistent_initial_data() {
    let cfg = settings(0.1, 4, 0.3, false);
    let material = empty(cfg.duration);
    let n = sym([0., 0.036, 0.024, 0., 0., 0.]);
    let good = resolve(&regular(n, [0.; 3]), &cfg, 0.157, 0.4, &[], (12, 28));
    let go = |cfg: &Settings, f_nu: f64, ext: &Extensions| {
        run(
            cfg,
            &material,
            0.157,
            f_nu,
            Route::Rays,
            ExpansionEquation::Raychaudhuri,
            ext,
        )
    };
    assert!(go(&cfg, 0.4, &with(good.clone(), Vec::new())).is_ok());
    // A boosted neutrino gas carries momentum the resolved shear does not.
    let mut tampered = good.clone();
    tampered.neutrino.beta = [1e-3, 0., 0.];
    let err = go(&cfg, 0.4, &with(tampered, Vec::new())).err().unwrap();
    assert!(err.contains("violate the constraints"), "{err}");
    // A shear that is not the resolved one breaks the momentum constraint
    // (rank 3 here), although Gauss is recomputed from it.
    let mut sheared = good.clone();
    sheared.lie.shear[0][1] = 1e-4;
    sheared.lie.shear[1][0] = 1e-4;
    let err = go(&cfg, 0.4, &with(sheared, Vec::new())).err().unwrap();
    assert!(err.contains("violate the constraints"), "{err}");
    // Legacy inputs that the data replace.
    let mut legacy_shear = settings(0.1, 4, 0.3, false);
    legacy_shear.shear = 0.01;
    assert!(go(&legacy_shear, 0.4, &with(good.clone(), Vec::new())).is_err());
    let mut tilt = settings(0.1, 4, 0.3, false);
    tilt.dust_beta = [0.01, 0., 0.];
    assert!(go(&tilt, 0.4, &with(good.clone(), Vec::new())).is_err());
    let lie = LieInitial {
        shear: [[0.; 3]; 3],
        n,
        a: [0.; 3],
    };
    assert!(solve_extended(
        &cfg,
        &material,
        Some(&lie),
        Chemistry::Table(None),
        ExpansionEquation::Raychaudhuri,
        0.157,
        &SolveOptions::default(),
        &with(good.clone(), Vec::new()),
    )
    .is_err());
    // Massive species need active geometry and a positive photon share.
    let heavy = |fraction: f64| Extensions {
        initial: None,
        massive: vec![MassiveOptions {
            fraction,
            mass_over_temperature: 1.0,
            n_momentum: 8,
            n_mu: 6,
            n_phi: 12,
        }],
    };
    let mut tracer = settings(0.1, 4, 0., false);
    tracer.active = false;
    tracer.lie_update = LieUpdate::Additive;
    let err = go(&tracer, 0., &heavy(0.1)).err().unwrap();
    assert!(err.contains("active geometry"), "{err}");
    let err = go(&cfg, 0.5, &heavy(0.5)).err().unwrap();
    assert!(err.contains("positive photon share"), "{err}");
}

/// Relative distance of the evolved shear from the regular state of its own
/// evolved algebra and composition, and the final matter-to-radiation ratio.
fn regular_gap(sol: &Solution, f_free: f64) -> (f64, f64) {
    let last = sol.history.last().unwrap();
    let node = &last.node;
    let y = last.omega_dust / (node.omega_radiation + last.omega_neutrino + last.omega_massive);
    let k = regular_coefficients(y, f_free).unwrap();
    let (_, s) = BianchiGroup::new(packed(&node.n), node.a).curvature();
    let target = -k.c_sigma * s;
    ((mat(&node.shear) - target).norm() / target.norm(), y)
}

/// V4: in tight coupling the regular state is carried into the regular state of
/// the evolved algebra, on class A and class B algebras; a zero-shear start of
/// the same algebra is not.
#[test]
fn regular_mode_tracks_the_curvature_slaved_shear_in_tight_coupling() {
    let f_nu = 0.4089;
    let y0: f64 = 0.05;
    let d = y0 / (1.0 + y0);
    let duration = 1.0;
    let cases: [(&str, Tensor, [f64; 3]); 5] = [
        ("VII0", sym([0., 1.2e-3, 0.8e-3, 0., 0., 0.]), [0.; 3]),
        ("VIII", sym([-1.0e-3, 1.2e-3, 0.8e-3, 0., 0., 0.]), [0.; 3]),
        ("IX", sym([1.0e-3, 1.3e-3, 0.7e-3, 0., 0., 0.]), [0.; 3]),
        ("IV", sym([0., 0., 1.0e-3, 0., 0., 0.]), [1.0e-3, 0., 0.]),
        (
            "VIIh",
            sym([0., 1.2e-3, 0.8e-3, 0., 0., 0.]),
            [6e-4, 0., 0.],
        ),
    ];
    for (name, n, a) in cases {
        let go = |steps: usize, s: &InitialSpec| {
            let cfg = settings(duration, steps, d, true);
            let ext = with(resolve(s, &cfg, 0.157, f_nu, &[], (12, 28)), Vec::new());
            run(
                &cfg,
                &thomson(duration, 4000.0),
                0.157,
                f_nu,
                Route::Rays,
                ExpansionEquation::GaussReduced,
                &ext,
            )
            .unwrap()
        };
        let mut gaps = Vec::new();
        for steps in [64, 128] {
            let sol = go(steps, &regular(n, a));
            let last = &sol.history.last().unwrap().node;
            assert!(last.gauss_residual.abs() < 1e-6, "{name}");
            assert!(norm3(&last.codazzi_residual) < 1e-9, "{name}");
            gaps.push(regular_gap(&sol, f_nu));
        }
        // Zero shear and isotropic neutrinos on the same algebra: an irregular
        // admixture of the size of the regular shear itself.
        let control = go(128, &spec(n, a, ShearSpec::Explicit([[0.; 3]; 3])));
        let (control_gap, _) = regular_gap(&control, f_nu);
        println!(
            "V4 {name}: regular gap {:e} (64 steps), {:e} (128 steps), y_end {:.4}; zero-shear control {:e}",
            gaps[0].0, gaps[1].0, gaps[1].1, control_gap
        );
        // The gap is the residual photon quadrupole left by the stiff Thomson
        // cells (first order in the step while rate x step >~ 1; README_KO).
        let ratio = gaps[0].0 / gaps[1].0;
        let limit = 2.0 * gaps[1].0 - gaps[0].0;
        assert!(gaps[1].0 < 4e-4, "{name}: {:e}", gaps[1].0);
        assert!((1.7..2.2).contains(&ratio), "{name}: ratio {ratio}");
        assert!(limit.abs() < 5e-5, "{name}: extrapolated gap {limit:e}");
        assert!(control_gap > 20.0 * gaps[1].0, "{name}");
    }
}

/// V6: a massless particle species is the collisionless neutrino field.
#[test]
fn massless_particle_species_reproduce_the_neutrino_field() {
    let cfg = settings(0.5, 32, 0.3, false);
    let material = empty(cfg.duration);
    let n = sym([0., 0.036, 0.024, 0., 0., 0.]);
    let field = with(
        resolve(&regular(n, [0.; 3]), &cfg, 0.157, 0.4, &[], (12, 28)),
        Vec::new(),
    );
    let species = vec![MassiveOptions {
        fraction: 0.4,
        mass_over_temperature: 0.0,
        n_momentum: 4,
        n_mu: 12,
        n_phi: 28,
    }];
    let particles = with(
        resolve(&regular(n, [0.; 3]), &cfg, 0.157, 0.0, &species, (12, 28)),
        species,
    );
    let go = |f_nu: f64, ext: &Extensions| {
        run(
            &cfg,
            &material,
            0.157,
            f_nu,
            Route::Rays,
            ExpansionEquation::Raychaudhuri,
            ext,
        )
        .unwrap()
    };
    let a = go(0.4, &field);
    let b = go(0.0, &particles);
    let (la, lb) = (a.history.last().unwrap(), b.history.last().unwrap());
    let shear = (mat(&la.node.shear) - mat(&lb.node.shear)).norm() / mat(&la.node.shear).norm();
    let hubble = (la.node.hubble_ratio / lb.node.hubble_ratio - 1.0).abs();
    let omega = (la.omega_neutrino - lb.omega_massive).abs() / la.omega_neutrino;
    let stress =
        (mat(&la.neutrino.as_ref().unwrap().pressure) - mat(&lb.massive[0].pressure)).norm();
    println!("V6 massless species vs neutrino field: shear {shear:e}, H {hubble:e}, Omega {omega:e}, P/E {stress:e}");
    assert!(shear < 1e-8 && hubble < 1e-11 && omega < 1e-10 && stress < 1e-10);
    assert!((trace_third(&lb.massive[0].pressure) - 1.0 / 3.0).abs() < 1e-14);
}

/// V7: FLRW expansion with a species that turns non-relativistic. H(eta) is
/// compared with the Friedmann quadrature of the same Fermi-Dirac rule; both
/// expansion equations converge at second order.
#[test]
fn massive_species_interpolate_the_friedmann_expansion() {
    let (d, f, mu) = (0.2, 0.3, 2.0);
    let duration = 3.0;
    let (y, g) = fermi_dirac_rule(16).unwrap();
    let rho = |a: f64| -> f64 {
        y.iter()
            .zip(&g)
            .map(|(y, g)| g * f64::hypot(mu, y / a))
            .sum::<f64>()
            / a.powi(3)
    };
    let exact = |eta: f64| -> f64 {
        let a = eta.exp();
        (d * a.powi(-3) + (1.0 - d) * (1.0 - f) * a.powi(-4) + (1.0 - d) * f * rho(a) / rho(1.0))
            .sqrt()
    };
    for expansion in [
        ExpansionEquation::Raychaudhuri,
        ExpansionEquation::GaussReduced,
    ] {
        let mut errors = Vec::new();
        for steps in [48, 96] {
            let cfg = settings(duration, steps, d, false);
            let ext = Extensions {
                initial: None,
                massive: vec![MassiveOptions {
                    fraction: f,
                    mass_over_temperature: mu,
                    n_momentum: 16,
                    n_mu: 4,
                    n_phi: 8,
                }],
            };
            let sol = run(
                &cfg,
                &empty(duration),
                0.5,
                0.0,
                Route::Rays,
                expansion,
                &ext,
            )
            .unwrap();
            let worst = sol
                .history
                .iter()
                .map(|s| (s.node.hubble_ratio / exact(s.node.eta) - 1.0).abs())
                .fold(0.0, f64::max);
            let last = sol.history.last().unwrap();
            let w = trace_third(&last.massive[0].pressure);
            assert!(w < 0.02, "non-relativistic at the end: w = {w}");
            assert!(mat(&last.node.shear).norm() < 1e-14);
            errors.push((worst, last.node.gauss_residual.abs()));
        }
        let order = (errors[0].0 / errors[1].0).log2();
        println!(
            "V7 {}: max |H/H_exact - 1| = {:e} -> {:e} (order {order:.2}); final Gauss {:e} -> {:e}",
            expansion.name(),
            errors[0].0,
            errors[1].0,
            errors[0].1,
            errors[1].1
        );
        assert!(errors[1].0 < 2e-3);
        assert!((1.6..2.4).contains(&order), "order {order}");
    }
}

/// V6: a cold species gravitates as dust on a curved, shearing background.
#[test]
fn cold_massive_species_gravitate_as_dust() {
    let n = sym([0., 0.036, 0.024, 0., 0., 0.]);
    let duration = 0.6;
    // Reference: dust fraction 0.5. Split: dust 0.3 plus a cold species carrying
    // the remaining 0.2 of the total (2/7 of the non-dust energy).
    let reference = settings(duration, 24, 0.5, false);
    let split = settings(duration, 24, 0.3, false);
    let cold = vec![MassiveOptions {
        fraction: 2.0 / 7.0,
        mass_over_temperature: 2e4,
        n_momentum: 8,
        n_mu: 6,
        n_phi: 12,
    }];
    // The regular coefficients depend on the composition, so both runs use the
    // same explicit shear (the regular one of the reference composition).
    let base = resolve(&regular(n, [0.; 3]), &reference, 0.157, 0.0, &[], (12, 28));
    let explicit = spec(n, [0.; 3], ShearSpec::Explicit(base.lie.shear));
    let go = |cfg: &Settings, massive: Vec<MassiveOptions>| {
        let data = resolve(&explicit, cfg, 0.157, 0.0, &massive, (12, 28));
        run(
            cfg,
            &empty(duration),
            0.157,
            0.0,
            Route::Rays,
            ExpansionEquation::Raychaudhuri,
            &with(data, massive),
        )
        .unwrap()
    };
    let a = go(&reference, Vec::new());
    let b = go(&split, cold);
    let (la, lb) = (a.history.last().unwrap(), b.history.last().unwrap());
    let shear = (mat(&la.node.shear) - mat(&lb.node.shear)).norm() / mat(&la.node.shear).norm();
    let hubble = (la.node.hubble_ratio / lb.node.hubble_ratio - 1.0).abs();
    let cold_total = (la.omega_dust - lb.omega_dust - lb.omega_massive).abs();
    println!("V6 cold species vs dust: shear {shear:e}, H {hubble:e}, Omega_cold {cold_total:e}");
    assert!(shear < 1e-7 && hubble < 1e-7 && cold_total < 1e-7);
}

/// V8: screened initial data (boosts, quadrupole, octupole; the momentum is
/// carried by the minimal shear) on rays and on the spin-harmonic hierarchy.
#[test]
fn screened_initial_data_agree_between_rays_and_the_harmonic_route() {
    let cfg = settings(0.3, 24, 0.3, false);
    let material = empty(cfg.duration);
    let mut s = regular(sym([0., 0.36, 0.24, 0., 0., 0.]), [0.; 3]);
    s.closure = Closure::Shear;
    s.neutrino.beta = [2e-3, -1e-3, 1.5e-3];
    s.neutrino.modes = vec![(3, 1, [2e-3, -1e-3]), (3, 0, [1e-3, 0.0])];
    s.photon.quadrupole = sym([1e-3, -4e-4, -6e-4, 2e-4, 0., 1e-4]);
    s.photon.beta = [-1e-3, 5e-4, 0.];
    let lmax = 12;
    let go = |route: Route, grid: (usize, usize)| {
        let data = resolve(&s, &cfg, 0.157, 0.4, &[], grid);
        assert!(data.report.shear_correction_norm > 0.0 && data.report.iterations >= 1);
        let sol = run(
            &cfg,
            &material,
            0.157,
            0.4,
            route,
            ExpansionEquation::Raychaudhuri,
            &with(data.clone(), Vec::new()),
        )
        .unwrap();
        (data, sol)
    };
    let (ray_data, rays) = go(Route::Rays, (12, 28));
    let (harmonic_data, harmonic) = go(Route::harmonic(lmax), (lmax + 3, 2 * lmax + 6));
    let resolved = (mat(&ray_data.lie.shear) - mat(&harmonic_data.lie.shear)).norm()
        / mat(&ray_data.lie.shear).norm();
    let (lr, lh) = (
        rays.history.last().unwrap(),
        harmonic.history.last().unwrap(),
    );
    let shear = (mat(&lr.node.shear) - mat(&lh.node.shear)).norm() / mat(&lr.node.shear).norm();
    let flux = (0..3)
        .map(|i| (lr.radiation.flux[i] - lh.radiation.flux[i]).abs())
        .fold(0.0, f64::max);
    let stress = (mat(&lr.radiation.pressure) - mat(&lh.radiation.pressure)).norm();
    let codazzi = |s: &Solution| {
        s.history
            .iter()
            .map(|h| norm3(&h.node.codazzi_residual))
            .fold(0.0, f64::max)
    };
    println!(
        "V8 rays vs harmonic: resolved shear {resolved:e}, final shear {shear:e}, photon flux {flux:e}, P/E {stress:e}; max |Codazzi| {:e} / {:e}",
        codazzi(&rays),
        codazzi(&harmonic)
    );
    assert!(resolved < 1e-11 && shear < 1e-6 && flux < 1e-7 && stress < 1e-7);
    assert!(codazzi(&rays) < 1e-6 && codazzi(&harmonic) < 1e-6);
}

/// Tilt on an early slice: a CDM velocity balanced by the photon-baryon plasma
/// (zero net flux, no extra shear). The solver accepts the data, keeps the
/// momentum constraint, the stream redshifts as 1/a and the baryons stay with
/// the photons.
#[test]
fn balanced_relative_velocity_is_a_consistent_tilt_without_extra_shear() {
    let f_nu = 0.4089;
    let d = 0.05 / 1.05;
    let duration = 1.0;
    let n = sym([0., 2.4e-5, 1.6e-5, 0., 0., 0.]);
    let a = [(0.25_f64 * 2.4e-5 * 1.6e-5).sqrt(), 0., 0.];
    let mut s = regular(n, a);
    s.cdm_beta = [3e-4, 1e-4, -2e-4];
    s.closure = Closure::Balance(initial::Carrier::Plasma);
    let cfg = settings(duration, 128, d, true);
    let data = resolve(&s, &cfg, 0.157, f_nu, &[], (12, 28));
    let plasma = data.report.balance_beta.unwrap();
    assert_eq!(data.report.shear_correction_norm, 0.0);
    assert!(mat(&data.lie.shear).norm() < 1e-9);
    assert_eq!(data.photon.beta, plasma);
    assert_eq!(data.baryon_beta, plasma);
    let sol = run(
        &cfg,
        &thomson(duration, 4000.0),
        0.157,
        f_nu,
        Route::Rays,
        ExpansionEquation::GaussReduced,
        &with(data.clone(), Vec::new()),
    )
    .unwrap();
    let codazzi = sol
        .history
        .iter()
        .map(|h| norm3(&h.node.codazzi_residual))
        .fold(0.0, f64::max);
    let momentum = 3.0 * d * norm3(&s.cdm_beta);
    let dust = sol.final_dust.as_ref().unwrap();
    let (host, cdm) = (dust.beam(0).unwrap().beta, dust.beam(1).unwrap().beta);
    let decay = norm3(&cdm) / norm3(&s.cdm_beta) * duration.exp();
    let last = sol.history.last().unwrap();
    // Photon energy-frame velocity 3F/4 against the host at the end.
    let photon_frame: [f64; 3] = std::array::from_fn(|i| 0.75 * last.radiation.flux[i]);
    let slip = (0..3)
        .map(|i| (photon_frame[i] - host[i]).abs())
        .fold(0.0, f64::max)
        / norm3(&host);
    println!(
        "tilt: plasma beta {:e}, max |Codazzi| {codazzi:e} (stream momentum {momentum:e}), CDM beta x a {decay:.9}, photon-baryon slip {slip:e}",
        norm3(&plasma)
    );
    assert_eq!(sol.history[0].host_beta, plasma);
    assert!(codazzi < 1e-8 * momentum, "{codazzi:e}");
    assert!((decay - 1.0).abs() < 1e-6, "{decay}");
    assert!(slip < 1e-2, "{slip:e}");
}

/// The line-of-sight replay started from the photon screen reproduces the
/// forward rays; without the screen it does not.
#[test]
fn screened_replay_reproduces_the_forward_rays() {
    let cfg = settings(0.3, 12, 0.4, true);
    let material = thomson(cfg.duration, 1.5);
    let mut s = regular(sym([0., 0.36, 0.24, 0., 0., 0.]), [0.; 3]);
    s.closure = Closure::Shear;
    s.photon.quadrupole = sym([4e-3, -1e-3, -3e-3, 1e-3, 0., 5e-4]);
    s.photon.modes = vec![(3, 2, [2e-3, 1e-3])];
    let data = resolve(&s, &cfg, 0.157, 0.4, &[], (12, 28));
    let sol = run(
        &cfg,
        &material,
        0.157,
        0.4,
        Route::Rays,
        ExpansionEquation::Raychaudhuri,
        &with(data.clone(), Vec::new()),
    )
    .unwrap();
    let theta = data.photon.evaluator();
    let (mut screened, mut bare) = (0.0_f64, 0.0_f64);
    for forward in &sol.photons {
        let d = forward.direction();
        let outward = [-d[0], -d[1], -d[2]];
        let scale = mat(&forward.screen()).norm();
        let seen = arrival_with_screen(&sol.records, [0.; 3], outward, Some(&theta)).unwrap();
        screened = screened.max((mat(&seen.screen) - mat(&forward.screen())).norm() / scale);
        let plain = arrival_with_screen(&sol.records, [0.; 3], outward, None).unwrap();
        bare = bare.max((mat(&plain.screen) - mat(&forward.screen())).norm() / scale);
    }
    println!("screened replay vs forward rays: {screened:e}; unscreened replay: {bare:e}");
    assert!(screened < 1e-12, "{screened:e}");
    assert!(bare > 1e-3);
}
