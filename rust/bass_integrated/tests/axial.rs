use bass_integrated::axial::*;
#[test]
fn gauge_pullback_and_homogeneous_limit() {
    let g = gauge_audit(32, 512, 0.18, 30.).unwrap();
    assert!(g[0] < 2e-12 && g[1] < 2e-12 && g[2] < 2e-12);
    let v = separate_universe(48, 512, 0.18, 1e-4).unwrap();
    assert!(v[0] < 2e-7 && v[1] < 2e-7 && v[2] < 2e-8);
}
#[test]
fn flrw_kernel_and_nonstationary_memory() {
    let r = evolve(0., 3., 48, 512, false, false).unwrap();
    assert!(r.max_gauss < 1e-8);
    assert!(flrw_memory_error(&r) < 3e-6);
    let x = evolve(0.18, 3., 48, 512, false, false).unwrap();
    let a = memory_audit(&x).unwrap();
    assert!(a[0] < 2e-5 && a[1] < 2e-13);
}
#[test]
fn phase_integrator_converges() {
    let a = evolve(0.18, 3., 48, 128, true, false).unwrap();
    let b = evolve(0.18, 3., 48, 256, true, false).unwrap();
    let r = evolve(0.18, 3., 48, 1024, false, false).unwrap();
    let e = |v: &Run| (v.final_h() - r.final_h()).abs();
    assert!(e(&b) < 0.3 * e(&a));
}

#[test]
fn source_qualified_rei_signed_optical_receiver() {
    let (r, q) = bass_integrated::receivers::signed_visibility(1).unwrap();
    assert_eq!(r.len(), 8193);
    assert!(q[0].abs() < 1e-13 && q[1].abs() < 1e-13);
    assert!(q[2] < 1e-14 && q[3].abs() < 1e-9);
    assert!(q[4] > 0.);
}

#[cfg(feature = "rec-owner")]
#[test]
fn imported_rec_actual_reference_and_graph_identity() {
    use bass_integrated::rec_owner::{bass_bridge, rec_integrated::autonomous::reference_audit};
    let v = reference_audit().unwrap();
    assert_eq!(v.len(), 16);
    for r in v {
        assert!(
            r[0] < 1e-12
                && r[1] < 1e-12
                && r[2].abs() < 1e-15
                && r[3].abs() < 1e-10
                && r[4].abs() < 1e-14
        );
    }
    for mesh in [8, 16] {
        let a = bass_bridge::patch(mesh, "old").unwrap().unwrap();
        let b = bass_bridge::patch(mesh, "new").unwrap().unwrap();
        assert_eq!(a.len(), b.len());
        assert_ne!(a, b);
    }
}

#[test]
fn independent_sampled_constraint_budget() {
    let r = adaptive_budgeted(0.18, 3., 48, 1e-5, false, 1e-8).unwrap();
    let raw = adaptive(0.18, 3., 48, 1e-5, false).unwrap();
    let c = |b: Bg| (b.h * b.h - b.rho - 0.48 * (-3. * b.u).exp() - b.s * b.s) / (b.h * b.h);
    let spent: f64 = r
        .points
        .windows(2)
        .map(|p| (c(p[1].bg) - c(p[0].bg)).abs())
        .sum();
    assert!(r.max_gauss <= 1.0001e-8 && spent <= 1.0001e-8 && raw.max_gauss > 1e-6);
}
