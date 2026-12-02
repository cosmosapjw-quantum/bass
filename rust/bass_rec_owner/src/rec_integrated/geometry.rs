//! RKTE finite-shear higher angular moments and finite-tilt material-frame
//! event transport, using existing REC frame bridge. No dynamical Bianchi
//! production feedback is activated.
use super::{material, math::*};
use crate::frame::MaterialVelocity;
fn p4(u: f64) -> f64 {
    (35. * u.powi(4) - 30. * u * u + 3.) / 8.
}
fn matter(y: [f64; 4], sg: f64, g: &[(f64, f64)]) -> (f64, f64) {
    let a = (-2. * y[0]).exp();
    let b = (-2. * y[1]).exp();
    let v = (2. * y[0] + y[1]).exp();
    let (mut r, mut p) = (0., 0.);
    for &(u, w) in g {
        let z = (a * (1. - u * u) + b * u * u).sqrt();
        let wt = w * (1. + sg * 0.5 * p4(u)) / 2.;
        r += wt * z;
        p += wt * b * u * u / z;
    }
    (0.36 * r / v, 0.36 * p / v)
}
pub fn witness(steps: usize, n: usize) -> [f64; 7] {
    let g = gauss(n);
    let d = 1e-3;
    let con = |t: f64| {
        let y = [0.2 * t, 0.8 * t, 0., 0.];
        let a = matter(y, 1., &g);
        let b = matter(y, -1., &g);
        [(a.0 - b.0) / 0.36, (a.1 - b.1) / 0.36]
    };
    let a = con(d);
    let b = con(-d);
    let z = con(0.);
    let dp = (a[1] - b[1]) / (2. * d);
    let dr = (a[0] + b[0] - 2. * z[0]) / (d * d);
    let rhs = |y: [f64; 4], sg: f64| {
        let (r, p) = matter(y, sg, &g);
        let h = y[2];
        let s = y[3];
        [
            h - s / 2.,
            h + s,
            -2. * r / 3. - 3. * s * s / 4.,
            -3. * h * s + p - r / 3.,
        ]
    };
    let add = |a: [f64; 4], b: [f64; 4], f: f64| std::array::from_fn(|j| a[j] + f * b[j]);
    let mut y = [[0., 0., 0.4, 0.4]; 2];
    let dt = 1. / steps as f64;
    let mut c = 0_f64;
    for i in 0..=steps {
        for (j, sg) in [1., -1.].into_iter().enumerate() {
            let a = y[j];
            let (r, _) = matter(a, sg, &g);
            c = c.max((3. * a[2] * a[2] - 3. * a[3] * a[3] / 4. - r).abs());
            if i == steps {
                continue;
            }
            let k1 = rhs(a, sg);
            let k2 = rhs(add(a, k1, dt / 2.), sg);
            let k3 = rhs(add(a, k2, dt / 2.), sg);
            let k4 = rhs(add(a, k3, dt), sg);
            y[j] =
                std::array::from_fn(|i| a[i] + dt * (k1[i] + 2. * k2[i] + 2. * k3[i] + k4[i]) / 6.);
        }
    }
    [
        dp,
        dr,
        dp - 16. * 0.5 * 0.6 / 315.,
        dr + 0.6 * 16. * 0.5 * 0.6 / 315.,
        c,
        y[0][3] - y[1][3],
        y[0][2] - y[1][2],
    ]
}
/// Continuum photoabsorption at finite tilt. One normal-frame photon stock and
/// rest density; optical clock uses D not gamma alone. Check the complete
/// deposited normal/material four-vector and binding+heat identity.
pub fn tilt() -> Result<[f64; 6], String> {
    let mut emax = 0_f64;
    let mut fmax = 0_f64;
    let mut de = 0_f64;
    let mut n0 = 0_f64;
    let mut n1 = 0_f64;
    let mut crossings = 0.;
    for b in [0., 0.02, 0.2, 0.6] {
        let v = MaterialVelocity::new([0., 0., b]).map_err(|e| format!("{e:?}"))?;
        for (mu, w) in gauss(128) {
            let d = [(1. - mu * mu).sqrt(), 0., mu];
            for e in [13.59, 13.61, 24.58, 24.61, 54.41, 54.45, 65.] {
                let r = v
                    .normal_to_material_ray(e, d)
                    .map_err(|e| format!("{e:?}"))?;
                let em = r.energy_material_ev();
                let dop = r.doppler();
                for k in 0..3 {
                    let s = material::verner(k, em)?;
                    let s0 = material::verner(k, e)?;
                    if (s == 0.) != (s0 == 0.) {
                        crossings += 1.
                    }
                    let n = -(-2e8 * C * 1000. * dop * s).exp_m1() * w / 2.;
                    let a = -(-2e8 * C * 1000. * s0).exp_m1() * w / 2.;
                    n0 += a;
                    n1 += n;
                    if n == 0. {
                        continue;
                    }
                    let ev = material::photo(k, n, em)?;
                    emax = emax.max((ev.radiation + ev.binding + ev.heat).abs());
                    de = de.max((ev.de - (ev.dhii + ev.dheii + 2. * ev.dheiii)).abs());
                    let p = [n * e, n * e * d[0], 0., n * e * d[2]];
                    let pr = v
                        .normal_to_material_four_vector(p)
                        .map_err(|e| format!("{e:?}"))?;
                    let dir = r.direction_material();
                    let p2 = [n * em, n * em * dir[0], n * em * dir[1], n * em * dir[2]];
                    for j in 0..4 {
                        fmax = fmax.max((pr[j] - p2[j]).abs() / p2[0].max(1e-300));
                    }
                }
            }
        }
    }
    Ok([emax, fmax, de, n0, n1, crossings])
}
