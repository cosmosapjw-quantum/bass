//! Independent finite-matrix/characteristic control of the scoped RKTE bound.
//! Run with `cargo run --offline --locked --release --example rkte_flat_streaming`.
//! This is source-free flat streaming on a fixed orthonormal observer sphere;
//! it does not certify a curved Bianchi solve, source integration, or collisions.
use bianchi_rustcore::kinetic::flat_streaming::{flat_single_rank_bounds, FlatStreamingBounds};
use bianchi_rustcore::kinetic::spin_sht::{index, modes, SpinSht, C64};
use nalgebra::DMatrix;

#[derive(Clone, Copy)]
struct Case {
    s: i64,
    m: i64,
    l0: usize,
    lmax: usize,
    x: f64,
}

fn mu_matrix(s: i64, m: i64, lmax: usize) -> DMatrix<f64> {
    let first = s.unsigned_abs().max(m.unsigned_abs()) as usize;
    let mut a = DMatrix::zeros(lmax + 1 - first, lmax + 1 - first);
    for l in first..=lmax {
        let row = l - first;
        if l > 0 {
            a[(row, row)] = -(s * m) as f64 / (l * (l + 1)) as f64;
        }
        // The absent lower endpoint is never evaluated at its singular formula.
        if l > first {
            let q = l as f64;
            let down = ((q * q - (m * m) as f64) * (q * q - (s * s) as f64)).sqrt()
                / (q * (4. * q * q - 1.).sqrt());
            a[(row, row - 1)] = down;
            a[(row - 1, row)] = down;
        }
    }
    a
}

fn finite_solution(c: Case) -> Vec<C64> {
    let first = c.s.unsigned_abs().max(c.m.unsigned_abs()) as usize;
    let eig = mu_matrix(c.s, c.m, c.lmax).symmetric_eigen();
    let mut out = vec![C64::new(0., 0.); modes(c.lmax)];
    for l in first..=c.lmax {
        out[index(l, c.m)] = eig
            .eigenvalues
            .iter()
            .enumerate()
            .map(|(j, lambda)| {
                C64::from_polar(1., -c.x * lambda)
                    * eig.eigenvectors[(l - first, j)]
                    * eig.eigenvectors[(c.l0 - first, j)]
            })
            .sum();
    }
    out
}

struct Measurement {
    projected: f64,
    tail: f64,
    whole: f64,
    finite_norm: f64,
    #[cfg(test)]
    reference_coefficients: Vec<C64>,
    bound: FlatStreamingBounds,
}

fn measure(c: Case, n_theta: usize) -> Measurement {
    let bound = flat_single_rank_bounds(c.s, c.m, c.l0, c.lmax, c.x).unwrap();
    let sht = SpinSht::new(c.lmax, n_theta, 2 * c.lmax + 3).unwrap();
    let mut initial = vec![C64::new(0., 0.); modes(c.lmax)];
    initial[index(c.l0, c.m)] = C64::new(1., 0.);
    let mut exact = sht.synthesize(c.s, &initial);
    for (i, z) in exact.iter_mut().enumerate() {
        *z *= C64::from_polar(1., -c.x * sht.grid.ct[i / sht.grid.n_phi]);
    }
    // This reference uses BASS's transform/quadrature, not the tridiagonal
    // recurrence or an ODE time step. Refinement is checked separately below.
    let projected = sht.analyze(c.s, &exact);
    let projected_field = sht.synthesize(c.s, &projected);
    let finite = finite_solution(c);
    let finite_field = sht.synthesize(c.s, &finite);
    let norm_difference = |a: &[C64], b: &[C64]| {
        a.iter()
            .zip(b)
            .zip(&sht.grid.w)
            .map(|((u, v), w)| (*u - *v).norm_sqr() * w)
            .sum::<f64>()
            .sqrt()
    };
    Measurement {
        projected: projected
            .iter()
            .zip(&finite)
            .map(|(a, b)| (*a - *b).norm_sqr())
            .sum::<f64>()
            .sqrt(),
        tail: norm_difference(&exact, &projected_field),
        whole: norm_difference(&exact, &finite_field),
        finite_norm: finite.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt(),
        #[cfg(test)]
        reference_coefficients: projected,
        bound,
    }
}

fn check_bounds(r: &Measurement) {
    // Explicit numerical allowance: neither the positive-series evaluation nor
    // the characteristic quadrature/eigendecomposition uses interval rounding.
    let numerical_allowance = 3e-11;
    assert!(r.tail <= r.bound.angular_tail + numerical_allowance);
    assert!(r.projected <= r.bound.projected_state + numerical_allowance);
    assert!(r.whole <= r.bound.whole_state + numerical_allowance);
    assert!((r.finite_norm - 1.).abs() < 3e-13);
}

fn main() {
    println!("# scope=unit_initial_single_rank_source_free_flat; x=c|k|Delta_eta_conf; d_eta_conf=dt/a; Fourier=exp(+ik.x)");
    println!("# exact_operator_bounds; floating_evaluation=not_interval_certified; quadrature_n_theta=192");
    println!("s,m,l0,L,x,projected_l2,tail_l2,whole_l2,finite_norm,projected_bound_estimate,tail_bound_estimate,whole_bound_estimate,evaluation");
    let mut cases: Vec<Case> = [6, 14, 20, 28, 40]
        .into_iter()
        .map(|lmax| Case {
            s: 2,
            m: 2,
            l0: 2,
            lmax,
            x: 10.,
        })
        .collect();
    cases.extend([
        Case {
            s: 2,
            m: 2,
            l0: 2,
            lmax: 6,
            x: 14.,
        },
        Case {
            s: 0,
            m: 0,
            l0: 0,
            lmax: 14,
            x: 6.,
        },
        Case {
            s: -2,
            m: 1,
            l0: 2,
            lmax: 14,
            x: 6.,
        },
    ]);
    for c in cases {
        let r = measure(c, 192);
        check_bounds(&r);
        println!(
            "{},{},{},{},{:.1},{:.12e},{:.12e},{:.12e},{:.15e},{:.12e},{:.12e},{:.12e},{:?}",
            c.s,
            c.m,
            c.l0,
            c.lmax,
            c.x,
            r.projected,
            r.tail,
            r.whole,
            r.finite_norm,
            r.bound.projected_state,
            r.bound.angular_tail,
            r.bound.whole_state,
            r.bound.evaluation
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spin_mu_recurrence_matches_independent_quadrature_including_endpoints() {
        for (s, m) in [(0i64, 0i64), (2, 2), (2, -2), (-2, 1)] {
            let first = s.unsigned_abs().max(m.unsigned_abs()) as usize;
            let lmax = first + 4;
            let sht = SpinSht::new(lmax, lmax + 5, 2 * lmax + 3).unwrap();
            let mu = mu_matrix(s, m, lmax);
            for l in [first, first + 3] {
                let mut a = vec![C64::new(0., 0.); modes(lmax)];
                a[index(l, m)] = C64::new(1., 0.);
                let mut f = sht.synthesize(s, &a);
                for (i, z) in f.iter_mut().enumerate() {
                    *z *= sht.grid.ct[i / sht.grid.n_phi];
                }
                let actual = sht.analyze(s, &f);
                for ll in first..=lmax {
                    let expected = C64::new(mu[(ll - first, l - first)], 0.);
                    assert!(
                        (actual[index(ll, m)] - expected).norm() < 2e-13,
                        "s={s},m={m},l={l},ll={ll}"
                    );
                }
            }
        }
    }

    #[test]
    fn norm_conservation_does_not_certify_the_projected_state() {
        let coarse = measure(
            Case {
                s: 2,
                m: 2,
                l0: 2,
                lmax: 6,
                x: 14.,
            },
            192,
        );
        check_bounds(&coarse);
        assert!(coarse.projected > 0.7);
        let fine = measure(
            Case {
                s: 2,
                m: 2,
                l0: 2,
                lmax: 28,
                x: 10.,
            },
            192,
        );
        check_bounds(&fine);
        assert!(fine.projected < 5e-10);
        assert!(fine.bound.projected_state < 2e-7);
    }

    #[test]
    fn characteristic_reference_is_stable_when_quadrature_is_refined() {
        let case = Case {
            s: -2,
            m: 1,
            l0: 2,
            lmax: 14,
            x: 10.,
        };
        let low = measure(case, 96);
        let high = measure(case, 192);
        check_bounds(&low);
        check_bounds(&high);
        let coefficient_change = low
            .reference_coefficients
            .iter()
            .zip(&high.reference_coefficients)
            .map(|(a, b)| (*a - *b).norm())
            .fold(0., f64::max);
        assert!(coefficient_change < 2e-12);
        assert!((low.tail - high.tail).abs() < 2e-12);
        assert!((low.whole - high.whole).abs() < 2e-12);
    }
}
