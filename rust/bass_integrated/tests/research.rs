use bass_integrated::{geometry, math::*, resonance, scalar, tensor::*, tilted};
#[test]
fn linear_transpose() {
    let a = vec![4., 2., -1., 3., 5., 2., -2., 1., 6.];
    let l = Lu::new(a.clone(), 3).unwrap();
    let b = [1., 2., 3.];
    let c = [-2., 1., 4.];
    let x = l.solve(&b);
    let y = l.transpose(&c);
    assert!((dot(&x, &c) - dot(&b, &y)).abs() < 1e-13);
    assert!(
        relative(
            &a.chunks_exact(3).map(|v| dot(v, &x)).collect::<Vec<_>>(),
            &b
        ) < 1e-13
    );
}
#[test]
fn bessel_recurrence_and_limits() {
    for x in [0.1, 1., 6., 50., 500.] {
        for l in [2, 4, 10, 20] {
            let [j, jp, jpp] = scalar::bessel(x, l);
            let p = scalar::bessel(x, l - 1)[0];
            let q = scalar::bessel(x, l + 1)[0];
            assert!((p + q - (2 * l + 1) as f64 / x * j).abs() < 1e-12);
            assert!(
                (jpp + 2. * jp / x + (1. - (l * (l + 1)) as f64 / x.powi(2)) * j).abs() < 1e-12
            );
        }
    }
}
#[test]
fn lowrank_collision_dense() {
    assert!(collision_oracle().unwrap() < 1e-12);
}
#[test]
fn collision_invariance() {
    let mut r = rays(8, 16);
    let (a, _, p) = scatter(&mut r, 300.).unwrap();
    assert!(a < 1e-10 && p > 0.);
    assert!((brightness(&r) - 1.).abs() < 1e-10);
}
#[test]
fn non_diagonal_constraint_convergence() {
    let a = geometry::evolve(8, 16, 64, 0., false, std::io::sink()).unwrap();
    let b = geometry::evolve(8, 16, 128, 0., false, std::io::sink()).unwrap();
    assert!(b.constraint().abs() < 0.27 * a.constraint().abs());
    assert!((det(b.d) - 1.).abs() < 1e-10);
}
#[test]
fn actual_causal_memory() {
    let a = scalar::memory(0.14, 12, 64).unwrap();
    assert!(a[0] < 1e-12 && a[1] > 1e-6);
    let b = scalar::memory_window(0.14, 12, 64, 64).unwrap();
    assert!(b[0] < 1e-12);
}
#[test]
fn source_graph_moments() {
    for n in [8, 16] {
        resonance::graph_audit(std::io::sink(), n).unwrap();
    }
}
#[test]
fn frozen_native_and_dual() {
    for f in [false, true] {
        let mut a = vec![];
        resonance::replay(f, &mut a).unwrap();
        let s = String::from_utf8(a).unwrap();
        for l in s.lines() {
            let z: Vec<_> = l.split(',').collect();
            if z[0] == "step" {
                assert!(z[3].parse::<f64>().unwrap() < 1e-10);
                assert!(z[5].parse::<f64>().unwrap() < 1e-7);
            } else if z[0] == "total" {
                assert!(z[7].parse::<f64>().unwrap() < 1e-16);
                assert!(z[8].parse::<f64>().unwrap() < 1e-10);
            }
        }
    }
}
#[test]
fn moving_screen_force() {
    let mut a = vec![];
    tilted::run(16, 100, &mut a).unwrap();
    for l in String::from_utf8(a).unwrap().lines() {
        let z: Vec<f64> = l.split(',').map(|v| v.parse().unwrap()).collect();
        assert!(z[3] < 1e-7 && z[4] < 1e-7 && z[5] < 1e-12 && z[6] < 1e-7 && z[7] > 0.);
    }
}
