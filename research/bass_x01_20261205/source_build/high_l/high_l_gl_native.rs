#![allow(dead_code)]
use rayon::prelude::*;
mod thermo {
    #[cfg(not(feature = "fixed"))]
    #[path = "before.rs"]
    pub mod fd;
    #[cfg(feature = "fixed")]
    #[path = "fixed.rs"]
    pub mod fd;
}
mod kinetic {
    pub mod pstf;
    pub mod pstf_gen;
    pub mod quad;
}

fn add(sum: &mut f64, residual: &mut f64, x: f64) {
    let term = x - *residual;
    let next = *sum + term;
    *residual = (next - *sum) - term;
    *sum = next;
}

fn scalar_rule(nodes: &[f64], weights: &[f64], degrees: usize) -> Vec<f64> {
    let mut sums = vec![0.0; degrees];
    let mut corrections = vec![0.0; degrees];
    for (&x, &w) in nodes.iter().zip(weights) {
        let mut term = w;
        for (sum, correction) in sums.iter_mut().zip(&mut corrections) {
            add(sum, correction, term);
            term *= x;
        }
    }
    sums
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn avx_rule(nodes: &[f64], weights: &[f64], degrees: usize) -> Vec<f64> {
    use std::arch::x86_64::*;
    // Each lane traverses one residue class of the native GL nodes. The final
    // 0..3 terms are accumulated using exactly the same polynomial recurrence.
    let mut sums = vec![_mm256_setzero_pd(); degrees];
    let mut corrections = vec![_mm256_setzero_pd(); degrees];
    let full = nodes.len() / 4 * 4;
    for i in (0..full).step_by(4) {
        let x = _mm256_loadu_pd(nodes.as_ptr().add(i));
        let mut term = _mm256_loadu_pd(weights.as_ptr().add(i));
        for (s, c) in sums.iter_mut().zip(&mut corrections) {
            let part = _mm256_sub_pd(term, *c);
            let next = _mm256_add_pd(*s, part);
            *c = _mm256_sub_pd(_mm256_sub_pd(next, *s), part);
            *s = next;
            term = _mm256_mul_pd(term, x);
        }
    }
    let mut out = scalar_rule(&nodes[full..], &weights[full..], degrees);
    for (result, partial) in out.iter_mut().zip(sums) {
        let mut lanes = [0.0; 4];
        _mm256_storeu_pd(lanes.as_mut_ptr(), partial);
        let mut correction = 0.0;
        for value in lanes {
            add(result, &mut correction, value);
        }
    }
    out
}

fn rule(n: usize) -> (usize, f64, f64, f64, &'static str) {
    let (x, w) = thermo::fd::gauss_legendre_nodes(n);
    let serial = scalar_rule(&x, &w, 2 * n);
    #[cfg(target_arch = "x86_64")]
    let parallel = if is_x86_feature_detected!("avx2") {
        Some(unsafe { avx_rule(&x, &w, 2 * n) })
    } else {
        None
    };
    #[cfg(not(target_arch = "x86_64"))]
    let parallel: Option<Vec<f64>> = None;
    let lane = if parallel.is_some() && x.len() >= 4 {
        "avx2x4"
    } else {
        "scalar"
    };
    let values = parallel.as_ref().unwrap_or(&serial);
    let mut largest: f64 = 0.0;
    let mut diff: f64 = 0.0;
    for (k, (&computed, &other)) in values.iter().zip(&serial).enumerate() {
        let analytic = if k % 2 == 0 {
            2.0 / (k + 1) as f64
        } else {
            0.0
        };
        largest = largest.max((computed - analytic).abs());
        diff = diff.max((computed - other).abs());
    }
    assert!(
        diff <= 4.0 * f64::EPSILON && x.iter().zip(&w).all(|(&p, &q)| p.abs() < 1.0 && q > 0.0)
    );
    (n, values[0] - 2.0, largest, diff, lane)
}

fn main() {
    // Fixed represented input from the original R5b fixture. Evaluation is
    // parallel across rows and deterministic within each native quadrature.
    let geometry: Vec<Vec<f64>> = include_str!("../geometry.txt")
        .lines()
        .map(|line| {
            line.split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect()
        })
        .collect();
    let controls: Vec<_> = [1, 3, 7, 24, 64, 95, 96]
        .par_iter()
        .map(|&n| rule(n))
        .collect();
    for (n, norm, error, difference, lane) in controls {
        println!("rule n={n} lane={lane} constant_error={norm:.17e} max_monomial_error={error:.17e} scalar_gap={difference:.17e}");
        if cfg!(feature = "fixed") {
            assert!(error <= 5.0 * f64::EPSILON);
        }
    }
    let moments: Vec<_> = geometry
        .par_iter()
        .map(|a| {
            let axes = [a[0], a[1], a[2]];
            let v = [a[3], a[4], a[5]];
            let val = |l| kinetic::quad::j_moment_tilted(&axes, &v, 0.7, l, 0, 0.0, 0);
            [val(0)[0], val(1)[2], val(2)[8]]
        })
        .collect();
    for (i, [rho, qz, pizz]) in moments.into_iter().enumerate() {
        assert!(rho.is_finite() && rho > 0.0 && qz.is_finite() && pizz.is_finite());
        println!("physical row={i} rho={rho:.17e} qz={qz:.17e} pi_zz={pizz:.17e}");
    }
}
