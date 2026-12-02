use bianchi_rustcore::kinetic::{
    collide_exact::Kernel,
    qevolve::{Config, QState},
    radial::{RadialGrid, Tail},
    sphere::SphereGrid,
};

fn photon_number(state: &QState, sphere: &SphereGrid) -> f64 {
    let radial = state.rad.as_ref().unwrap();
    let p = radial.p();
    state
        .lg
        .chunks_exact(p.len())
        .zip(&sphere.w)
        .map(|(row, w)| {
            let number: f64 = row
                .iter()
                .zip(&p)
                .enumerate()
                .map(|(j, (v, q))| {
                    let end_weight = if j == 0 || j + 1 == p.len() { 0.5 } else { 1.0 };
                    end_weight * v.exp() * q.powi(3)
                })
                .sum();
            w * number * radial.dlnp
        })
        .sum()
}

fn planck(sphere: &SphereGrid, s: f64, nr: usize) -> QState {
    let rad = RadialGrid::new(-7.0, 4.5, nr);
    let spec: Vec<f64> = rad.p().iter().map(|p| -p.exp_m1().ln()).collect();
    let lg = spec.repeat(sphere.len());
    let mut state = QState {
        s6: [s, s, -2.0 * s, 0.0, 0.0, 0.0],
        n6: [0.0; 6],
        a3: [0.0; 3],
        ln_h: 0.0,
        m: [1., 0., 0., 0., 1., 0., 0., 0., 1.],
        lg,
        rot: [0.0; 3],
        residual: true,
        jac_min: 1.0,
        n_p: nr,
        rad: Some(rad),
        tail: Tail::Wien,
        k_rad: 8,
        v_b: None,
    };
    state.ln_h = 0.5 * (state.sources(sphere).0 / (1.0 - s * s)).ln();
    state
}

#[test]
fn elastic_thomson_respects_common_momentum_scale_with_tilt() {
    let grid = SphereGrid::new(12, 16);
    let mut first = planck(&grid, 0.18, 64);
    first.m = [0.8, 0., 0., 0., 0.96, 0., 0., 0., 1.12];
    first.v_b = Some([0.05, 0., -0.09]);
    let mut second = first.clone();
    for z in &mut second.m {
        *z *= 0.42;
    }
    first.collide(&grid, 0.8, Kernel::Thomson);
    second.collide(&grid, 0.8, Kernel::Thomson);
    let error = first
        .lg
        .iter()
        .zip(&second.lg)
        .map(|(a, b)| (a - b).abs())
        .fold(0.0, f64::max);
    println!("frequency_scale_max_logf_error {error:e}");
    assert!(error < 2e-11);
}

#[test]
fn einstein_planck_collision_evolution() {
    for (s, nu, nt, nr, steps) in [
        (0.0, 2., 16, 64, 32),
        (0.25, 0., 16, 64, 64),
        (0.25, 2., 16, 64, 32),
        (0.25, 2., 16, 64, 64),
        (0.25, 2., 16, 128, 64),
        (0.25, 2., 32, 128, 64),
        (0.25, 2., 32, 128, 128),
        (0.25, 2., 32, 192, 128),
    ] {
        let grid = SphereGrid::new(nt, 8);
        let mut state = planck(&grid, s, nr);
        let initial_n = photon_number(&state, &grid);
        let initial_h = state.ln_h;
        let initial_f = state.lg.clone();
        let cfg = Config {
            v_b: None,
            dtau: 0.3 / steps as f64,
            nsteps: steps,
            nu,
            kernel: Kernel::Thomson,
            k_theta: 6,
            k_phi: 6,
            sub: 2,
            keep_every: 0,
            nu_sched: vec![],
            h_anchor: 0.0,
        };
        state.evolve(&grid, &cfg);
        let (omega, pi, _) = state.sources(&grid);
        let drift = photon_number(&state, &grid) / initial_n - 1.;
        let gauss = state.gauss_residual(&grid);
        println!("CASE {s} {nu} {nt} {nr} {steps} {:.15e} {:.15e} {:.15e} {:.15e} {drift:.15e} {gauss:.15e}",
                  state.s6[0], state.ln_h-initial_h, omega, pi[2]);
        if s == 0.0 {
            let err = state
                .lg
                .iter()
                .zip(&initial_f)
                .map(|(a, b)| (a - b).abs())
                .fold(0.0, f64::max);
            println!("isotropic_max_logf_error {err:e}");
            assert!(drift.abs() < 2e-12 && err < 2e-10);
        } else if nu == 0.0 {
            assert_eq!(initial_f, state.lg);
        }
    }
}

#[test]
fn tiny_optical_depth_preserves_finite_momentum_occupation() {
    let grid = SphereGrid::new(12, 16);
    let mut state = planck(&grid, 0.18, 48);
    state.m = [0.8, 0., 0., 0., 1.01, 0., 0., 0., 1.12];
    let before = state.lg.clone();
    state.collide(&grid, 1e-14, Kernel::Thomson);
    let p = state.rad.as_ref().unwrap().p();
    let error = state
        .lg
        .iter()
        .zip(&before)
        .enumerate()
        .filter(|(i, _)| (0.01..3.0).contains(&p[i % p.len()]))
        .map(|(_, (a, b))| (a - b).abs())
        .fold(0.0, f64::max);
    println!("tiny_optical_depth_max_logf_error {error:e}");
    assert!(error < 1e-12);
}
