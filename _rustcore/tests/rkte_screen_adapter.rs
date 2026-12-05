use bianchi_rustcore::kinetic::spin_sht::{index, modes, RkteScreenCoefficients, SpinSht, C64};

fn independent_coefficients(lmax: usize) -> [Vec<C64>; 3] {
    let mut native: [Vec<C64>; 3] = std::array::from_fn(|_| vec![C64::new(0., 0.); modes(lmax)]);
    native[0][index(0, 0)] = C64::new(0.4, -0.2);
    native[1][index(2, 1)] = C64::new(0.3, 0.7);
    native[2][index(2, -1)] = C64::new(-0.6, 0.1);
    native[2][index(3, 2)] = C64::new(0.2, -0.8);
    native
}

#[test]
fn canonical_slots_preserve_independent_complex_fourier_helicities() {
    let native = independent_coefficients(3);
    let canonical = RkteScreenCoefficients::from_native(&native).unwrap();
    assert_eq!(canonical.lmax(), 3);
    assert_eq!(canonical.intensity(), native[0]);
    assert_eq!(canonical.plus(), native[2]);
    assert_eq!(canonical.minus(), native[1]);
    // A name/convention adapter cannot impose a reality constraint or conjugate
    // either Fourier amplitude. The inverse is exactly the same slot exchange.
    let storage = canonical.canonical_slots().map(|a| a.to_vec());
    let inverse = RkteScreenCoefficients::from_canonical(&storage).unwrap();
    for (actual, expected) in inverse.native_slots().iter().zip(&native) {
        assert_eq!(*actual, expected);
    }
}

#[test]
fn nonzero_u_and_passive_screen_rotation_keep_the_declared_sign() {
    let sht = SpinSht::new(3, 9, 13).unwrap();
    let mut native = independent_coefficients(3);
    // Construct a real screen field with U != 0 from one native +2 amplitude.
    native[0].fill(C64::new(0., 0.));
    native[2].fill(C64::new(0., 0.));
    native[2][index(2, -1)] = -native[1][index(2, 1)].conj();
    let (i, q, u) = sht.to_stokes(&native[0], Some((&native[1], &native[2])));
    assert!(u.iter().any(|x| x.abs() > 0.01));
    let recovered = sht.from_stokes(&i, &q, &u);
    let canonical = RkteScreenCoefficients::from_native(&recovered).unwrap();
    let p_plus = sht.synthesize(-2, canonical.plus());
    let p_minus = sht.synthesize(2, canonical.minus());
    for j in 0..sht.len() {
        assert!((p_plus[j] - C64::new(q[j], -u[j])).norm() < 2e-13);
        assert!((p_minus[j] - C64::new(q[j], u[j])).norm() < 2e-13);
    }
    // Passive screen rotation: native Q+iU -> exp(-2 i psi)(Q+iU),
    // hence canonical P+ -> exp(+2 i psi) P+.
    let psi: f64 = 0.37;
    let phase = C64::from_polar(1., 2. * psi);
    let rotated: [Vec<C64>; 3] = [
        recovered[0].clone(),
        recovered[1].iter().map(|z| z * phase.conj()).collect(),
        recovered[2].iter().map(|z| z * phase).collect(),
    ];
    let r = RkteScreenCoefficients::from_native(&rotated).unwrap();
    let r_plus = sht.synthesize(-2, r.plus());
    let r_minus = sht.synthesize(2, r.minus());
    for j in 0..sht.len() {
        assert!((r_plus[j] - phase * p_plus[j]).norm() < 2e-13);
        assert!((r_minus[j] - phase.conj() * p_minus[j]).norm() < 2e-13);
    }
    for (actual, expected) in canonical.native_slots().iter().zip(&native) {
        for (a, b) in actual.iter().zip(expected) {
            assert!((*a - *b).norm() < 2e-13);
        }
    }
}

#[test]
fn checked_adapter_rejects_malformed_or_nonfinite_blocks() {
    let valid = independent_coefficients(3);
    assert!(RkteScreenCoefficients::from_native(&valid[..2]).is_err());
    let mut mismatched = valid.clone();
    mismatched[1].pop();
    assert!(RkteScreenCoefficients::from_native(&mismatched).is_err());
    let non_square = [
        vec![C64::new(0., 0.); 8],
        vec![C64::new(0., 0.); 8],
        vec![C64::new(0., 0.); 8],
    ];
    assert!(RkteScreenCoefficients::from_canonical(&non_square).is_err());
    let empty: [Vec<C64>; 3] = std::array::from_fn(|_| vec![]);
    assert!(RkteScreenCoefficients::from_native(&empty).is_err());
    let mut nonfinite = valid;
    nonfinite[2][index(2, 0)].im = f64::NAN;
    assert!(RkteScreenCoefficients::from_native(&nonfinite).is_err());
}
