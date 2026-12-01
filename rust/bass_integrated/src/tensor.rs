//! Small tensor algebra and basis-covariant positive real Thomson screens.
//! No closure of the pressure in terms of density. The finite-angle gain/loss
//! is a conservative discretization of the continuum rank-six real kernel.
use crate::{math::*, Result};
pub type V = [f64; 3];
pub type M = [[f64; 3]; 3];
pub type P = [f64; 3]; // (B11,B22,B12)
pub const I: M = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
pub fn add(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] + b[i])
}
pub fn mul(a: V, s: f64) -> V {
    a.map(|v| v * s)
}
pub fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
pub fn unit(a: V) -> V {
    mul(a, 1. / norm(&a))
}
pub fn mv(a: M, b: V) -> V {
    a.map(|r| dot(&r, &b))
}
pub fn mm(a: M, b: M) -> M {
    std::array::from_fn(|i| std::array::from_fn(|j| sum((0..3).map(|k| a[i][k] * b[k][j]))))
}
pub fn mscale(a: M, s: f64) -> M {
    a.map(|r| r.map(|v| v * s))
}
pub fn ma(a: M, b: M) -> M {
    std::array::from_fn(|i| add(a[i], b[i]))
}
pub fn outer(a: V, b: V) -> M {
    std::array::from_fn(|i| mul(b, a[i]))
}
pub fn tr(a: M) -> f64 {
    a[0][0] + a[1][1] + a[2][2]
}
pub fn inner(a: M, b: M) -> f64 {
    sum((0..3).map(|i| dot(&a[i], &b[i])))
}
pub fn stf(a: M) -> M {
    ma(a, mscale(I, -tr(a) / 3.))
}
pub fn det(a: M) -> f64 {
    dot(&a[0], &cross(a[1], a[2]))
}
pub fn expm(a: M) -> M {
    let mut s = I;
    let mut t = I;
    for k in 1..=24 {
        t = mscale(mm(t, a), 1. / k as f64);
        s = ma(s, t);
    }
    s
}
pub fn screen(n: V) -> (V, V) {
    let a = if n[2].abs() < 0.9 {
        [0., 0., 1.]
    } else {
        [1., 0., 0.]
    };
    let e = unit(add(a, mul(n, -dot(&a, &n))));
    (e, cross(n, e))
}
pub fn carry(e: V, n: V, np: V) -> V {
    let d = 1. + dot(&n, &np);
    unit(add(e, mul(add(n, np), -dot(&e, &np) / d)))
}
pub fn embed(e: V, f: V, p: P) -> M {
    ma(
        ma(mscale(outer(e, e), p[0]), mscale(outer(f, f), p[1])),
        mscale(ma(outer(e, f), outer(f, e)), p[2]),
    )
}
pub fn pull(a: M, e: V, f: V) -> P {
    [dot(&e, &mv(a, e)), dot(&f, &mv(a, f)), dot(&e, &mv(a, f))]
}
pub fn pack(a: M) -> [f64; 6] {
    [a[0][0], a[1][1], a[2][2], a[0][1], a[0][2], a[1][2]]
}
pub fn unpack(a: &[f64]) -> M {
    [[a[0], a[3], a[4]], [a[3], a[1], a[5]], [a[4], a[5], a[2]]]
}
pub fn eigmin(p: P) -> f64 {
    0.5 * (p[0] + p[1] - (p[0] - p[1]).hypot(2. * p[2]))
}
#[derive(Clone, Copy, Debug)]
pub struct Ray {
    pub n0: V,
    pub w0: f64,
    pub n: V,
    pub e: V,
    pub f: V,
    pub r: f64,
    pub w: f64,
    pub b: P,
}
pub fn rays(nt: usize, np: usize) -> Vec<Ray> {
    let mut r = vec![];
    for (z, w) in gauss(nt) {
        for j in 0..np {
            let p = 2. * PI * (j as f64 + 0.5) / np as f64;
            let n = [
                (1. - z * z).sqrt() * p.cos(),
                (1. - z * z).sqrt() * p.sin(),
                z,
            ];
            let (e, f) = screen(n);
            let w = w / (2. * np as f64);
            r.push(Ray {
                n0: n,
                w0: w,
                n,
                e,
                f,
                r: 1.,
                w,
                b: [0.5, 0.5, 0.],
            });
        }
    }
    r
}
pub fn brightness(r: &[Ray]) -> f64 {
    sum(r.iter().map(|a| a.w * (a.b[0] + a.b[1])))
}
pub fn stress(r: &[Ray]) -> M {
    r.iter().fold([[0.; 3]; 3], |a, r| {
        ma(a, mscale(outer(r.n, r.n), r.w * (r.b[0] + r.b[1])))
    })
}
pub fn scatter(r: &mut [Ray], tau: f64) -> Result<(f64, f64, f64)> {
    if tau == 0. {
        return Ok((0., 0., 0.));
    }
    if !tau.is_finite() || tau < 0. {
        return Err("tau".into());
    }
    let before = brightness(r);
    let proj = r.iter().fold([[0.; 3]; 3], |a, r| {
        ma(a, mscale(ma(I, mscale(outer(r.n, r.n), -1.)), r.w))
    });
    let mut d = vec![];
    let mut a0 = [[0.; 3]; 3];
    let mut a = vec![0.; 36];
    for x in r.iter() {
        let l = pull(mscale(proj, 1.5), x.e, x.f);
        let v = vec![
            1. + tau * l[0],
            0.,
            tau * l[2],
            0.,
            1. + tau * l[1],
            tau * l[2],
            0.5 * tau * l[2],
            0.5 * tau * l[2],
            1. + 0.5 * tau * (l[0] + l[1]),
        ];
        let lu = Lu::new(v, 3)?;
        let b = lu.solve(&x.b);
        a0 = ma(a0, mscale(embed(x.e, x.f, [b[0], b[1], b[2]]), x.w));
        for j in 0..6 {
            let mut s = [0.; 6];
            s[j] = 1.;
            let q = lu.solve(&pull(mscale(unpack(&s), 1.5 * tau), x.e, x.f));
            let p = pack(embed(x.e, x.f, [q[0], q[1], q[2]]));
            for i in 0..6 {
                a[i * 6 + j] -= x.w * p[i];
            }
        }
        d.push((lu, l));
    }
    for i in 0..6 {
        a[i * 6 + i] += 1.;
    }
    let rhs = pack(a0);
    let core = Lu::new(a.clone(), 6)?.solve(&rhs);
    let m = unpack(&core);
    let mut res: f64 = 0.;
    for (x, (lu, l)) in r.iter_mut().zip(d) {
        let old = x.b;
        let g = pull(mscale(m, 1.5), x.e, x.f);
        let v = lu.solve(&std::array::from_fn::<_, 3, _>(|i| old[i] + tau * g[i]));
        x.b = [v[0], v[1], v[2]];
        let loss = [
            l[0] * v[0] + l[2] * v[2],
            l[1] * v[1] + l[2] * v[2],
            0.5 * ((l[0] + l[1]) * v[2] + l[2] * (v[0] + v[1])),
        ];
        let q = (0..3)
            .map(|i| (v[i] - old[i] - tau * (g[i] - loss[i])).abs())
            .fold(0., f64::max);
        res = res.max(q);
    }
    let er = (brightness(r) - before).abs() / before;
    let mn = r.iter().map(|a| eigmin(a.b)).fold(f64::INFINITY, f64::min);
    if er > 1e-10 || mn < -1e-12 || !res.is_finite() {
        return Err(format!("collision {er:e} {mn:e} {res:e}"));
    }
    Ok((er, res, mn))
}
/// Independent dense gain-loss assembly and direct solve, on deliberately
/// non-isotropic positive quadrature. This tests the low-rank algebra.
pub fn collision_oracle() -> Result<f64> {
    let mut r = rays(4, 8);
    for (j, x) in r.iter_mut().enumerate() {
        x.w *= 1. + 0.15 * x.n[0];
        x.b = [
            0.5 + 0.1 * x.n[1],
            0.4 + 0.1 * x.n[2],
            0.05 * (j as f64).sin(),
        ];
    }
    let old = r.clone();
    let tau = 2.3;
    scatter(&mut r, tau)?;
    let n = 3 * r.len();
    let proj = old.iter().fold([[0.; 3]; 3], |a, r| {
        ma(a, mscale(ma(I, mscale(outer(r.n, r.n), -1.)), r.w))
    });
    let mut a = vec![0.; n * n];
    let b: Vec<_> = old.iter().flat_map(|x| x.b).collect();
    for i in 0..n {
        a[i * n + i] = 1.;
    }
    for j in 0..n {
        let q = j / 3;
        let mut p = [0.; 3];
        p[j % 3] = 1.;
        let m = mscale(embed(old[q].e, old[q].f, p), old[q].w * 1.5);
        for (i, x) in old.iter().enumerate() {
            let g = pull(m, x.e, x.f);
            for k in 0..3 {
                a[(3 * i + k) * n + j] -= tau * g[k];
            }
            if i == q {
                let l = pull(mscale(proj, 1.5), x.e, x.f);
                let loss = [
                    l[0] * p[0] + l[2] * p[2],
                    l[1] * p[1] + l[2] * p[2],
                    0.5 * ((l[0] + l[1]) * p[2] + l[2] * (p[0] + p[1])),
                ];
                for k in 0..3 {
                    a[(3 * i + k) * n + j] += tau * loss[k];
                }
            }
        }
    }
    let y = Lu::new(a, n)?.solve(&b);
    Ok(relative(
        &r.iter().flat_map(|x| x.b).collect::<Vec<_>>(),
        &y,
    ))
}

/// Matrix-free frozen-screen exponential action. Positive input checked without
/// projecting the result. Work counts applications of the discrete generator.
pub fn scatter_exp(r: &mut [Ray], tau: f64) -> Result<(f64, usize, f64)> {
    if !tau.is_finite()
        || tau < 0.
        || r.is_empty()
        || r.iter()
            .any(|x| !x.w.is_finite() || x.w <= 0. || eigmin(x.b) < -1e-13)
    {
        return Err("exponential collision domain".into());
    }
    let before = brightness(r);
    let proj = r.iter().fold([[0.; 3]; 3], |a, x| {
        ma(a, mscale(ma(I, mscale(outer(x.n, x.n), -1.)), x.w))
    });
    let l: Vec<_> = r
        .iter()
        .map(|x| pull(mscale(proj, 1.5), x.e, x.f))
        .collect();
    let n = (6. * sum(r.iter().map(|x| x.w)) * tau).ceil().max(1.) as usize;
    if n > 100000 {
        return Err("action substep cap".into());
    }
    let h = tau / n as f64;
    let mut y: Vec<_> = r.iter().map(|x| x.b).collect();
    let mut p = y.clone();
    for _ in 0..n {
        p.copy_from_slice(&y);
        for j in 1..=16 {
            let m = r.iter().zip(&p).fold([[0.; 3]; 3], |a, (x, b)| {
                ma(a, mscale(embed(x.e, x.f, *b), 1.5 * x.w))
            });
            for i in 0..r.len() {
                let x = &r[i];
                let v = p[i];
                let l = l[i];
                let g = pull(m, x.e, x.f);
                let loss = [
                    l[0] * v[0] + l[2] * v[2],
                    l[1] * v[1] + l[2] * v[2],
                    0.5 * ((l[0] + l[1]) * v[2] + l[2] * (v[0] + v[1])),
                ];
                p[i] = std::array::from_fn(|k| h * (g[k] - loss[k]) / j as f64);
                for k in 0..3 {
                    y[i][k] += p[i][k];
                }
            }
        }
    }
    let er = (sum(r.iter().zip(&y).map(|(x, b)| x.w * (b[0] + b[1]))) - before).abs()
        / before.abs().max(1e-300);
    let mn = y.iter().map(|b| eigmin(*b)).fold(f64::INFINITY, f64::min);
    if er > 1e-10 || mn < -1e-12 || y.iter().flatten().any(|v| !v.is_finite()) {
        return Err(format!("collision exponential {er:e} {mn:e}"));
    }
    for (x, b) in r.iter_mut().zip(y) {
        x.b = b;
    }
    Ok((er, if tau == 0. { 0 } else { 16 * n }, mn))
}
