//! Collisionless spin-2 Einstein--Vlasov benchmark on finite LRS Bianchi I.
//! A0=H0=c=8piG/3=1 are dimensionless research units. The massless
//! distribution is initially isotropic in conserved covariant momenta.
//! No Thomson collision, arbitrary-k scalar sector or observed CMB C_l here.
use crate::{math::*, tensor::*, Result};
use std::io::Write;
const M0: f64 = 0.48;
const END: f64 = 1.3;
type Z = [f64; 2];
fn zm(a: Z, b: Z) -> Z {
    [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]]
}
fn rot(x: f64) -> Z {
    [x.cos(), -x.sin()]
}
fn zadd(a: Z, b: Z) -> Z {
    [a[0] + b[0], a[1] + b[1]]
}
fn zscale(a: Z, b: f64) -> Z {
    [a[0] * b, a[1] * b]
}
fn sinc(x: f64) -> f64 {
    if x.abs() < 1e-4 {
        1. - x * x / 6. + x.powi(4) / 120.
    } else {
        x.sin() / x
    }
}
fn avgrot(x: f64) -> Z {
    zscale(rot(0.5 * x), sinc(0.5 * x))
}
#[derive(Clone, Copy, Debug)]
pub struct Bg {
    pub u: f64,
    pub h: f64,
    pub b: f64,
    pub s: f64,
    pub rho: f64,
    pub pi: f64,
}
fn ray(b: f64, mu: f64) -> (f64, f64) {
    let x = (2. * b).exp() * (1. - mu * mu);
    let z = (-4. * b).exp() * mu * mu;
    let r = (x + z).sqrt();
    (r, x / (x + z))
}
fn matter(b: f64, u: f64, r0: f64, g: &[(f64, f64)]) -> (f64, f64) {
    let f = r0 * (-4. * u).exp();
    (
        f * sum(g.iter().map(|&(m, w)| 0.5 * w * ray(b, m).0)),
        f * sum(g.iter().map(|&(m, w)| {
            let (r, x) = ray(b, m);
            0.5 * w * r * (2. / 3. - x)
        })),
    )
}
fn bg_rhs(u: f64, y: [f64; 3], r0: f64, g: &[(f64, f64)]) -> [f64; 3] {
    let [h, b, s] = y;
    let (r, p) = matter(b, u, r0, g);
    [
        -(1.5 * M0 * (-3. * u).exp() + 2. * r + 3. * s * s) / h,
        s / h,
        -3. * s + 1.5 * p / h,
    ]
}
fn ax<const N: usize>(a: [f64; N], b: [f64; N], h: f64) -> [f64; N] {
    std::array::from_fn(|i| a[i] + h * b[i])
}
fn rk<const N: usize>(
    f: impl Fn(f64, [f64; N]) -> [f64; N],
    u: f64,
    y: [f64; N],
    h: f64,
) -> [f64; N] {
    let a = f(u, y);
    let b = f(u + h / 2., ax(y, a, h / 2.));
    let c = f(u + h / 2., ax(y, b, h / 2.));
    let d = f(u + h, ax(y, c, h));
    std::array::from_fn(|i| y[i] + h * (a[i] + 2. * b[i] + 2. * c[i] + d[i]) / 6.)
}
fn make(u: f64, y: [f64; 3], r0: f64, g: &[(f64, f64)]) -> Bg {
    let (r, p) = matter(y[1], u, r0, g);
    Bg {
        u,
        h: y[0],
        b: y[1],
        s: y[2],
        rho: r,
        pi: p,
    }
}
fn omega(b: Bg, k: f64, mu: f64) -> f64 {
    k * mu * (-b.u - 4. * b.b).exp() / ray(b.b, mu).0 / b.h
}
fn aa(b: Bg, mu: f64) -> f64 {
    0.5 * (6. * b.b).exp() * (1. - mu * mu)
}
fn kp(b: Bg, k: f64) -> f64 {
    k * (-b.u - 2. * b.b).exp()
}
fn rec(b: Bg, mu: f64, w: f64, r0: f64) -> f64 {
    let (r, p) = ray(b.b, mu);
    0.5 * w * r0 * (-4. * b.u).exp() * r * p
}
fn stress(b: Bg, r0: f64, g: &[(f64, f64)], h: f64, psi: &[Z]) -> f64 {
    sum(g.iter().zip(psi).map(|(&(m, w), z)| {
        let (_, p) = ray(b.b, m);
        rec(b, m, w, r0) * (z[0] + h * (-0.5 + p / 8.))
    }))
}
fn strans(b: Bg, r0: f64, g: &[(f64, f64)], h: f64, z: &[Z]) -> f64 {
    sum(g.iter().zip(z).map(|(&(m, w), z)| {
        let (_, p) = ray(b.b, m);
        rec(b, m, w, r0) * (z[0] + h * (aa(b, m) - 0.5 + p / 8.))
    }))
}
#[derive(Clone, Debug)]
pub struct Point {
    pub bg: Bg,
    pub h: f64,
    pub v: f64,
    pub pi: f64,
    pub phase: Vec<f64>,
    pub z: Vec<Z>,
}
pub struct Run {
    pub points: Vec<Point>,
    pub g: Vec<(f64, f64)>,
    pub r0: f64,
    pub k: f64,
    pub max_gauss: f64,
    pub work: usize,
    pub rejected: usize,
}
impl Run {
    pub fn final_h(&self) -> f64 {
        self.points.last().unwrap().h
    }
    pub fn write(&self, mut out: impl Write) -> Result<()> {
        writeln!(out, "u,H,b,s,rho,pi_bg,h,hdot,pi_tensor").map_err(|e| e.to_string())?;
        for p in &self.points {
            let b = p.bg;
            let v = [b.u, b.h, b.b, b.s, b.rho, b.pi, p.h, p.v, p.pi];
            writeln!(
                out,
                "{}",
                v.iter()
                    .map(|x| format!("{x:.17e}"))
                    .collect::<Vec<_>>()
                    .join(",")
            )
            .map_err(|e| e.to_string())?;
        }
        Ok(())
    }
}
fn initial(s: f64, g: &[(f64, f64)], velocity: bool) -> Result<(Bg, f64, Vec<f64>)> {
    let r0 = 1. - M0 - s * s;
    if !(r0 > 0.) {
        return Err("initial Gauss".into());
    }
    let b = make(0., [1., 0., s], r0, g);
    let mut y = vec![
        if velocity { 0. } else { 1. },
        if velocity { 1. } else { 0. },
    ];
    y.resize(2 + 2 * g.len(), 0.);
    for (i, &(m, _)) in g.iter().enumerate() {
        y[2 + 2 * i] = aa(b, m) * y[0];
    }
    Ok((b, r0, y))
}
fn explicit(b: Bg, r0: f64, k: f64, g: &[(f64, f64)], y: &[f64]) -> Vec<f64> {
    let h = y[0];
    let v = y[1];
    let p: Vec<Z> = y[2..].chunks_exact(2).map(|v| [v[0], v[1]]).collect();
    let pi = stress(b, r0, g, h, &p);
    let mut a = vec![
        v / b.h,
        -3. * v - kp(b, k).powi(2) * h / b.h + 6. * pi / b.h,
    ];
    for (&(m, _), z) in g.iter().zip(p) {
        let om = omega(b, k, m);
        a.extend([om * z[1], om * (aa(b, m) * h - z[0])]);
    }
    a
}
fn solve_phase(
    b: Bg,
    m: Bg,
    e: Bg,
    r0: f64,
    k: f64,
    g: &[(f64, f64)],
    y: &[f64],
    du: f64,
) -> Result<Vec<f64>> {
    let (h, v) = (y[0], y[1]);
    let old: Vec<_> = y[2..].chunks_exact(2).map(|v| [v[0], v[1]]).collect();
    let mut constz = vec![];
    let mut coeff = vec![];
    for (&(mu, _), psi) in g.iter().zip(&old) {
        let p = du * (omega(b, k, mu) + 4. * omega(m, k, mu) + omega(e, k, mu)) / 6.;
        let a = aa(b, mu);
        let z = zadd(*psi, [-a * h, 0.]);
        constz.push(zadd(zm(rot(p), z), zscale(avgrot(p), a * h)));
        coeff.push(zscale(avgrot(p), -aa(e, mu)));
    }
    let p0 = stress(b, r0, g, h, &old);
    let p1 = strans(e, r0, g, 0., &constz);
    let pcoef = strans(e, r0, g, 1., &coeff);
    let dv0 = -3. * v - kp(b, k).powi(2) * h / b.h + 6. * p0 / b.h;
    // Implicit trapezoid in h,v, analytical affine radiation endpoint.
    let a = h + 0.5 * du * v / b.h;
    let bb = v + 0.5 * du * (dv0 + 6. * p1 / e.h);
    let c = 0.5 * du / e.h;
    let d = 0.5 * du * (kp(e, k).powi(2) - 6. * pcoef) / e.h;
    let vn = (bb - d * a) / (1. + 1.5 * du + d * c);
    let hn = a + c * vn;
    if !hn.is_finite() || !vn.is_finite() {
        return Err("phase solve".into());
    }
    let mut y = vec![hn, vn];
    for ((z, c), &(mu, _)) in constz.iter().zip(coeff).zip(g) {
        y.extend(zadd(zadd(*z, zscale(c, hn)), [aa(e, mu) * hn, 0.]));
    }
    Ok(y)
}
fn advance(
    b: Bg,
    r0: f64,
    k: f64,
    g: &[(f64, f64)],
    y: &[f64],
    du: f64,
    phase: bool,
) -> Result<(Bg, Vec<f64>, Vec<f64>)> {
    let f = |u, v| bg_rhs(u, v, r0, g);
    let v = [b.h, b.b, b.s];
    let mid = make(b.u + du / 2., rk(f, b.u, v, du / 2.), r0, g);
    let e = make(b.u + du, rk(f, b.u, v, du), r0, g);
    if e.h <= 0. || !e.h.is_finite() {
        return Err("background domain".into());
    }
    let phase_increment = g
        .iter()
        .map(|&(m, _)| du * (omega(b, k, m) + 4. * omega(mid, k, m) + omega(e, k, m)) / 6.)
        .collect();
    if phase {
        return Ok((e, solve_phase(b, mid, e, r0, k, g, y, du)?, phase_increment));
    }
    let f = |b, y: &[f64]| explicit(b, r0, k, g, y);
    let ax =
        |y: &[f64], z: &[f64], a: f64| y.iter().zip(z).map(|(y, z)| y + a * z).collect::<Vec<_>>();
    let a = f(b, y);
    let bb = f(mid, &ax(y, &a, du / 2.));
    let cc = f(mid, &ax(y, &bb, du / 2.));
    let d = f(e, &ax(y, &cc, du));
    let v = (0..y.len())
        .map(|i| y[i] + du * (a[i] + 2. * bb[i] + 2. * cc[i] + d[i]) / 6.)
        .collect::<Vec<_>>();
    if v.iter().any(|v| !v.is_finite()) {
        return Err("explicit domain".into());
    }
    Ok((e, v, phase_increment))
}
fn store(r: &mut Run, b: Bg, y: &[f64], theta: &[f64]) {
    let g = &r.g;
    let p: Vec<_> = y[2..].chunks_exact(2).map(|v| [v[0], v[1]]).collect();
    let z = p
        .iter()
        .zip(g)
        .map(|(p, &(m, _))| zadd(*p, [-aa(b, m) * y[0], 0.]))
        .collect();
    let pi = stress(b, r.r0, g, y[0], &p);
    r.max_gauss = r
        .max_gauss
        .max(((b.h * b.h - b.rho - M0 * (-3. * b.u).exp() - b.s * b.s) / (b.h * b.h)).abs());
    r.points.push(Point {
        bg: b,
        h: y[0],
        v: y[1],
        pi,
        phase: theta.to_vec(),
        z,
    });
}
pub fn evolve(s: f64, k: f64, n: usize, steps: usize, phase: bool, velocity: bool) -> Result<Run> {
    if steps == 0 || n < 4 || k < 0. {
        return Err("parameters".into());
    }
    let g = gauss(n);
    let (mut b, r0, mut y) = initial(s, &g, velocity)?;
    let mut r = Run {
        points: vec![],
        g,
        r0,
        k,
        max_gauss: 0.,
        work: 0,
        rejected: 0,
    };
    let mut theta = vec![0.; n];
    store(&mut r, b, &y, &theta);
    for _ in 0..steps {
        let (e, v, p) = advance(b, r0, k, &r.g, &y, END / steps as f64, phase)?;
        b = e;
        y = v;
        for (i, p) in p.into_iter().enumerate() {
            theta[i] += p;
        }
        r.work += 1;
        store(&mut r, b, &y, &theta);
    }
    Ok(r)
}
/// VigilODE-style trial transaction, local receiver included in the error
/// norm; no history append on a rejected coarse/fine pair.
pub fn adaptive(s: f64, k: f64, n: usize, tol: f64, phase: bool) -> Result<Run> {
    adaptive_impl(s, k, n, tol, phase, None)
}
/// Allocate a separate, additive budget to the actual accepted change of
/// the sampled normalized background constraint. This bounds the recorded
/// constraint by the initial defect plus the budget, not the full ODE error.
pub fn adaptive_budgeted(
    s: f64,
    k: f64,
    n: usize,
    tol: f64,
    phase: bool,
    budget: f64,
) -> Result<Run> {
    if !budget.is_finite() || budget <= 0. {
        return Err("constraint budget".into());
    }
    adaptive_impl(s, k, n, tol, phase, Some(budget))
}
fn adaptive_impl(
    s: f64,
    k: f64,
    n: usize,
    tol: f64,
    phase: bool,
    budget: Option<f64>,
) -> Result<Run> {
    let g = gauss(n);
    let (mut b, r0, mut y) = initial(s, &g, false)?;
    let mut r = Run {
        points: vec![],
        g,
        r0,
        k,
        max_gauss: 0.,
        work: 0,
        rejected: 0,
    };
    let mut theta = vec![0.; n];
    store(&mut r, b, &y, &theta);
    let order = if phase { 2. } else { 4. };
    let cap = if budget.is_some() {
        2. * END / 1024.
    } else {
        END
    };
    let mut h = 0.01_f64.min(cap);
    let mut spent = 0_f64;
    while b.u < END - 1e-14 {
        if h < 1e-10 || r.work > 200_000 {
            return Err("adaptive cap".into());
        }
        let du = h.min(END - b.u);
        let (e, a, _) = advance(b, r0, k, &r.g, &y, du, phase)?;
        let (m, v, p) = advance(b, r0, k, &r.g, &y, du / 2., phase)?;
        let (f, c, q) = advance(m, r0, k, &r.g, &v, du / 2., phase)?;
        r.work += 3;
        let pa = stress(
            e,
            r0,
            &r.g,
            a[0],
            &a[2..]
                .chunks_exact(2)
                .map(|v| [v[0], v[1]])
                .collect::<Vec<_>>(),
        );
        let pc = stress(
            f,
            r0,
            &r.g,
            c[0],
            &c[2..]
                .chunks_exact(2)
                .map(|v| [v[0], v[1]])
                .collect::<Vec<_>>(),
        );
        let scale = tol * (2_f64.powf(order) - 1.);
        let err = ((a[0] - c[0]).abs() / (0.01 + c[0].abs()))
            .max((a[1] - c[1]).abs() / (0.01 + kp(f, k) + c[1].abs()))
            .max((pa - pc).abs() / (1e-8 + f.rho))
            / scale;
        let err =
            err.max(relative(&a[2..], &c[2..]) * norm(&c[2..]) / (1. + norm(&c[2..])) / scale);
        let charge = |x: Bg| (x.h * x.h - x.rho - M0 * (-3. * x.u).exp() - x.s * x.s) / (x.h * x.h);
        let actual = (charge(m) - charge(b)).abs() + (charge(f) - charge(m)).abs();
        let err = if let Some(limit) = budget {
            // Explicit running global ledger and a reserved floating-point
            // floor for very short steps. Rejected trials charge no budget.
            let available = (limit - spent).max(0.);
            let allowance = (0.9 * limit * du / END + 1e-14).min(available);
            if allowance == 0. {
                return Err("sampled constraint budget exhausted".into());
            }
            err.max(actual / allowance)
        } else {
            err
        };
        if err.is_finite() && err <= 1. {
            spent += actual;
            for (i, p) in p.iter().enumerate() {
                theta[i] += p;
            }
            store(&mut r, m, &v, &theta);
            for (i, q) in q.iter().enumerate() {
                theta[i] += q;
            }
            store(&mut r, f, &c, &theta);
            b = f;
            y = c;
        } else {
            r.rejected += 1;
        }
        h = (du * (0.9 * err.max(1e-12).powf(-1. / (order + 1.))).clamp(0.1, 2.)).min(cap);
    }
    Ok(r)
}
/// Independently reconstruct actual finite-background stress from the
/// time-dependent kernel, using the recorded phase and piecewise-linear Ah.
pub fn memory_audit(r: &Run) -> Result<[f64; 7]> {
    let p = &r.points;
    let n = p.len();
    let g = &r.g;
    let mut z = p[0].z.clone();
    let mut error = 0_f64;
    for i in 1..n {
        for (j, &(m, _)) in g.iter().enumerate() {
            let q = p[i].phase[j] - p[i - 1].phase[j];
            let d = aa(p[i].bg, m) * p[i].h - aa(p[i - 1].bg, m) * p[i - 1].h;
            z[j] = zadd(zm(rot(q), z[j]), zscale(avgrot(q), -d));
        }
        let t = strans(p[i].bg, r.r0, g, p[i].h, &z);
        error = error.max((t - p[i].pi).abs() / p[i].bg.rho.max(1e-300));
    }
    // Exact discrete transpose for the terminal stress receiver and its
    // signed contributions, including all unequal-time cross terms.
    let last = p.last().unwrap();
    let mut direct = vec![0.; n - 1];
    let mut diag = 0.;
    let mut cross = 0.;
    let mut prep = 0.;
    for (j, &(m, w)) in g.iter().enumerate() {
        let c = rec(last.bg, m, w, r.r0);
        let mut adj = [c, 0.];
        let mut dj = vec![0.; n - 1];
        for i in (1..n).rev() {
            let q = p[i].phase[j] - p[i - 1].phase[j];
            let d = aa(p[i].bg, m) * p[i].h - aa(p[i - 1].bg, m) * p[i - 1].h;
            let val = -d * dot(&adj, &avgrot(q));
            dj[i - 1] = val;
            adj = zm(rot(-q), adj);
        }
        prep += dot(&adj, &p[0].z[j]);
        for (i, v) in dj.into_iter().enumerate() {
            direct[i] += v;
        }
    }
    let forward = sum(z
        .iter()
        .zip(g)
        .map(|(z, &(m, w))| rec(last.bg, m, w, r.r0) * z[0]));
    let signed = sum(direct.iter().copied()) + prep;
    let gross = sum(direct.iter().map(|v| v.abs())) + prep.abs();
    diag += sum(direct.iter().map(|v| v * v));
    cross += signed * signed;
    let mut tail = vec![];
    for frac in [0.125, 0.25, 0.5] {
        let start = (n - 1) - ((n - 1) as f64 * frac).ceil() as usize;
        tail.push(sum(direct[..start].iter().copied()).abs() / last.bg.rho);
    }
    Ok([
        error,
        (signed - forward).abs() / gross.max(1e-300),
        diag / cross.max(1e-300),
        tail[0],
        tail[1],
        tail[2],
        gross,
    ])
}
pub fn flrw_memory_error(r: &Run) -> f64 {
    // Weinberg kernel, independent spherical Bessel evaluation. Integral
    // of h' du, with trapezoidal integration in u. k=0 limit K(0)=1/15.
    let p = &r.points;
    let mut err = 0_f64;
    for i in 1..p.len() {
        let ker = |j: usize| {
            let x =
                (p[i].phase.last().unwrap() - p[j].phase.last().unwrap()) / r.g.last().unwrap().0;
            if x.abs() < 1e-3 {
                1. / 15. - x * x / 210. + x.powi(4) / 7560.
            } else {
                crate::scalar::bessel(x.abs(), 2)[0] / (x * x)
            }
        };
        let v = sum((1..=i).map(|j| {
            0.5 * (p[j].bg.u - p[j - 1].bg.u)
                * (ker(j) * p[j].v / p[j].bg.h + ker(j - 1) * p[j - 1].v / p[j - 1].bg.h)
        }));
        err = err.max((p[i].pi + 4. * p[i].bg.rho * v).abs() / p[i].bg.rho);
    }
    err
}
/// Independent nonlinear diagonal Einstein--Vlasov solution and derivative
/// of two complete initial data sets, not a projection of the axial solver.
fn diagonal(g: &[(V, f64)], s: f64, eps: f64, steps: usize) -> [f64; 7] {
    let ss = [-s + eps / 2., -s - eps / 2., 2. * s];
    let r0 = 1. - M0 - dot(&ss, &ss) / 6.;
    let rhs = |u: f64, y: [f64; 7]| {
        let b = [y[1], y[2], y[3]];
        let s = [y[4], y[5], y[6]];
        let h = y[0];
        let mut p = [0.; 3];
        let mut rho = 0.;
        for &(n, w) in g {
            let v: V = std::array::from_fn(|i| n[i] * (-b[i]).exp());
            let rr = norm(&v);
            rho += w * rr;
            for i in 0..3 {
                p[i] += w * v[i] * v[i] / rr;
            }
        }
        let c = r0 * (-4. * u).exp();
        let mut z = [
            -(1.5 * M0 * (-3. * u).exp() + 2. * c * rho + 0.5 * dot(&s, &s)) / h,
            0.,
            0.,
            0.,
            0.,
            0.,
            0.,
        ];
        for i in 0..3 {
            z[1 + i] = s[i] / h;
            z[4 + i] = -3. * s[i] + 3. * c * (p[i] - rho / 3.) / h;
        }
        z
    };
    let mut y = [1., 0., 0., 0., ss[0], ss[1], ss[2]];
    let h = END / steps as f64;
    for i in 0..steps {
        y = rk(rhs, h * i as f64, y, h);
    }
    y
}
fn grid(n: usize, np: usize) -> Vec<(V, f64)> {
    let mut g = vec![];
    for (m, w) in gauss(n) {
        for j in 0..np {
            let p = 2. * PI * (j as f64 + 0.5) / np as f64;
            g.push((
                [
                    (1. - m * m).sqrt() * p.cos(),
                    (1. - m * m).sqrt() * p.sin(),
                    m,
                ],
                w / (2. * np as f64),
            ));
        }
    }
    g
}
pub fn separate_universe(n: usize, steps: usize, s: f64, eps: f64) -> Result<[f64; 5]> {
    let g = grid(n, 12);
    let a = diagonal(&g, s, eps, steps);
    let b = diagonal(&g, s, -eps, steps);
    let r = evolve(s, 0., n, steps, false, true)?;
    let last = r.points.last().unwrap();
    let h = ((a[1] - a[2]) - (b[1] - b[2])) / (2. * eps);
    let v = ((a[4] - a[5]) - (b[4] - b[5])) / (2. * eps);
    let p = last.pi;
    // Separate independent exact nonlinear stress at endpoint, differentiate.
    let pressure = |y: [f64; 7]| {
        let r0 = 1. - M0 - s * s - eps * eps / 12.;
        0.5 * r0
            * (-4. * END).exp()
            * sum(g.iter().map(|&(n, w)| {
                let a = n[0] * (-y[1]).exp();
                let b = n[1] * (-y[2]).exp();
                let c = n[2] * (-y[3]).exp();
                w * (a * a - b * b) / (a * a + b * b + c * c).sqrt()
            }))
    };
    let q = (pressure(a) - pressure(b)) / (2. * eps);
    Ok([(h - last.h).abs(), (v - last.v).abs(), (q - p).abs(), h, v])
}
/// Exact pure spatial gauge mode in canonical covectors. The source has
/// i*omega*psi_g, so the perturbation residual after pullback is zero.
pub fn gauge_audit(n: usize, steps: usize, s: f64, k: f64) -> Result<[f64; 5]> {
    if k <= 0. {
        return Err("gauge k".into());
    }
    let r = evolve(s, 0., n, steps, false, false)?;
    let gg = grid(n, 48);
    let kk = mul([0.36, -0.48, 0.8], k);
    let xi = mul([0.4, 0.7, -0.2], 1. / k);
    let mut es = 0_f64;
    let mut er = 0_f64;
    let mut ep = 0_f64;
    let mut maxsource = 0_f64;
    let mut maxrot = 0_f64;
    for pt in r.points.iter().step_by((steps / 16).max(1)) {
        let b = pt.bg;
        let d = [
            (-b.u + b.b).exp(),
            (-b.u + b.b).exp(),
            (-b.u - 2. * b.b).exp(),
        ];
        let kphys: V = std::array::from_fn(|i| d[i] * kk[i]);
        let xphys: V = std::array::from_fn(|i| xi[i] / d[i]);
        let a = outer(xphys, kphys);
        let at = outer(kphys, xphys);
        let h = ma(a, at);
        let om = mscale(ma(a, mscale(at, -1.)), 0.5);
        let mut dr = 0.;
        let mut dt = [[0.; 3]; 3];
        let mut bg = [[0.; 3]; 3];
        let mut rho = 0.;
        for &(m, w) in &gg {
            let p: V = std::array::from_fn(|i| d[i] * m[i]);
            let e = norm(&p);
            let n = mul(p, 1. / e);
            let psi = dot(&xi, &m) * dot(&kk, &m);
            let hn = mv(h, n);
            let q = dot(&n, &hn);
            let a1 = dot(&kphys, &n) * psi / b.h;
            let b1 = e * dot(&kk, &m) * q / (2. * b.h);
            es = es.max((a1 - b1).abs() / (1. + a1.abs() + b1.abs()));
            maxsource = maxsource.max(a1.abs());
            let weight = w * e;
            rho += weight;
            let nn = outer(n, n);
            bg = ma(bg, mscale(nn, weight));
            dr += weight * (4. * psi - 0.5 * tr(h) - 0.5 * q);
            dt = ma(
                dt,
                mscale(
                    ma(
                        mscale(nn, 4. * psi - 0.5 * tr(h) + 0.5 * q),
                        mscale(ma(outer(hn, n), outer(n, hn)), -0.5),
                    ),
                    weight,
                ),
            );
        }
        let want = ma(mm(bg, om), mscale(mm(om, bg), -1.));
        er = er.max(dr.abs() / rho);
        ep = ep.max(inner(ma(dt, mscale(want, -1.)), ma(dt, mscale(want, -1.))).sqrt() / rho);
        maxrot = maxrot.max(inner(want, want).sqrt() / rho);
    }
    Ok([es, er, ep, maxsource, maxrot])
}
