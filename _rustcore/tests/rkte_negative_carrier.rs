use bianchi_rustcore::geom::lie::{photon_potentials, LieData};
use bianchi_rustcore::kinetic::lie_hierarchy::LieHierarchy;
use bianchi_rustcore::kinetic::spin_sht::{index, C64};
use nalgebra::{DMatrix, DVector};

#[test]
fn negative_carrier_stream_agrees_with_independent_matrix_exponential() {
    // A finite, axisymmetric Mellin carrier is a linear autonomous system.
    // Its matrix exponential supplies a time-integrator-independent reference.
    let hierarchy = LieHierarchy::new(6, false, -80.0).unwrap();
    let data = LieData {
        shear: [[0.2, 0.0, 0.0], [0.0, 0.2, 0.0], [0.0, 0.0, -0.4]],
        n: [[0.0; 3]; 3],
        a: [0.0; 3],
        rotation: [0.0; 3],
    };
    let dt = 0.2;
    let pot = photon_potentials(&data);
    let mut matrix = DMatrix::zeros(7, 7);
    for j in 0..7 {
        let mut unit = hierarchy.zero_state();
        unit[0][index(j, 0)] = C64::new(1.0, 0.0);
        let mut out = hierarchy.zero_state();
        hierarchy.rhs(&pot, &unit, &mut out);
        for i in 0..7 {
            matrix[(i, j)] = out[0][index(i, 0)].re;
        }
    }
    let mut unit = DVector::zeros(7);
    unit[0] = 1.0;
    let expected = (matrix * dt).exp() * unit;
    let mut actual = hierarchy.zero_state();
    actual[0][index(0, 0)] = C64::new(1.0, 0.0);
    hierarchy
        .stream_centered(&mut actual, &data, &data, dt)
        .unwrap();
    let error = (0..7)
        .map(|i| (actual[0][index(i, 0)].re - expected[i]).powi(2))
        .sum::<f64>()
        .sqrt()
        / expected.norm();
    println!("negative carrier relative finite-system error = {error:.12e}");
    assert!(
        error < 2.0e-5,
        "signed-carrier subdivision lost accuracy: {error}"
    );
}
