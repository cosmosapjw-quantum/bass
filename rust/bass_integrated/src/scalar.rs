//! Controlled flat no-neutrino linear photon-baryon-CDM model, conformal length
//! c*eta in Mpc, v=theta/k; phi initial 1 is transfer normalization.
//! Source identity: previous BASS classical.py and tight_switch.py.
//! L-stable SDIRK2 and Schur elimination of hierarchy tails (VigilODE idea).
use crate::{math::*, Result};
const H0: f64 = 67.35837 * 1000. / 299792458.;
const OG: f64 = 2.4728e-5 / (0.6735837 * 0.6735837);
const OB: f64 = 0.02242 / (0.6735837 * 0.6735837);
const OM: f64 = 0.31242079216478097;
const OC: f64 = OM - OB;
const OL: f64 = 1. - OM - OG;
const SIG: f64 = 6.6524587051e-29;
const MPC: f64 = 3.085677581491367e22;
#[derive(Clone)]
pub struct Opacity {
    u: Vec<f64>,
    y: Vec<f64>,
    m: Vec<f64>,
}
impl Opacity {
    pub fn new() -> Self {
        let z = read_f64(include_bytes!("../data/opacity.bin"));
        let u: Vec<_> = z.chunks_exact(2).map(|v| v[0]).collect();
        let y: Vec<_> = z.chunks_exact(2).map(|v| v[1]).collect();
        let n = u.len();
        let h: Vec<_> = u.windows(2).map(|v| v[1] - v[0]).collect();
        let s: Vec<_> = y
            .windows(2)
            .zip(&h)
            .map(|(v, h)| (v[1] - v[0]) / h)
            .collect();
        let mut m = vec![0.; n];
        for i in 1..n - 1 {
            if s[i - 1] * s[i] > 0. {
                let a = 2. * h[i] + h[i - 1];
                let b = h[i] + 2. * h[i - 1];
                m[i] = (a + b) / (a / s[i - 1] + b / s[i]);
            }
        }
        let edge = |h0: f64, h1: f64, s0: f64, s1: f64| {
            let x = ((2. * h0 + h1) * s0 - h0 * s1) / (h0 + h1);
            if x * s0 <= 0. {
                0.
            } else if s0 * s1 < 0. && x.abs() > 3. * s0.abs() {
                3. * s0
            } else {
                x
            }
        };
        m[0] = edge(h[0], h[1], s[0], s[1]);
        m[n - 1] = edge(h[n - 2], h[n - 3], s[n - 2], s[n - 3]);
        Self { u, y, m }
    }
    pub fn eval(&self, u: f64) -> (f64, f64) {
        let n = self.u.len();
        let (v, d) = if u <= self.u[0] {
            (self.y[0] - 3. * (u - self.u[0]), -3.)
        } else if u >= self.u[n - 1] {
            (self.y[n - 1] - 3. * (u - self.u[n - 1]), -3.)
        } else {
            let i = self.u.partition_point(|x| *x <= u) - 1;
            let h = self.u[i + 1] - self.u[i];
            let t = (u - self.u[i]) / h;
            let x = self.y[i];
            let y = self.y[i + 1];
            let s = self.m[i] * h;
            let r = self.m[i + 1] * h;
            (
                x + (y - x) * t * t * (3. - 2. * t) + t * (1. - t) * ((1. - t) * s - t * r),
                (6. * t * (1. - t) * (y - x)
                    + (1. - 4. * t + 3. * t * t) * s
                    + (3. * t * t - 2. * t) * r)
                    / h,
            )
        };
        ((u + v).exp() * SIG * MPC, 1. + d)
    }
}
#[derive(Clone, Copy, Debug)]
pub struct Bg {
    pub a: f64,
    pub h: f64,
    pub g: f64,
    pub b: f64,
    pub c: f64,
    pub r: f64,
    pub op: f64,
    pub dop: f64,
}
pub fn bg(o: &Opacity, u: f64) -> Bg {
    let a = u.exp();
    let g = 1.5 * H0 * H0 * OG / a.powi(2);
    let b = 1.5 * H0 * H0 * OB / a;
    let c = 1.5 * H0 * H0 * OC / a;
    let h = H0 * (OG / a.powi(2) + OM / a + OL * a * a).sqrt();
    let (op, dop) = o.eval(u);
    Bg {
        a,
        h,
        g,
        b,
        c,
        r: 3. * b / (4. * g),
        op,
        dop,
    }
}
#[derive(Clone, Copy, Debug)]
pub struct Case {
    pub k: f64,
    pub l: usize,
    pub order: usize,
    pub threshold: f64,
    pub derivative_aware: bool,
}
fn ids(l: usize) -> (usize, usize) {
    (6, 6 + l)
}
fn psi(b: Bg, k: f64, y: &[f64], l: usize) -> f64 {
    y[5] - 2. * b.g * y[ids(l).0 + 1] / (k * k)
}
// Full coordinates [dg,db,dc,v,vc,phi,slip,F2..FL,P0..PL].
pub fn full_rhs(b: Bg, k: f64, l: usize, y: &[f64]) -> Vec<f64> {
    let (f, p) = ids(l);
    let s = y[f];
    let f2 = y[f + 1];
    let vg = y[3] + b.r / (1. + b.r) * s;
    let vb = y[3] - s / (1. + b.r);
    let ps = psi(b, k, y, l);
    let m = ((4. * b.g / 3. + b.b) * y[3] + b.c * y[4]) / k;
    let ph = -b.h * ps + m;
    let mut a = vec![0.; y.len()];
    a[0] = -4. * k * vg / 3. + 4. * ph;
    a[1] = -k * vb + 3. * ph;
    a[2] = -k * y[4] + 3. * ph;
    a[3] = (k * (y[0] / 4. - f2 / 2.) - b.h * b.r * y[3]) / (1. + b.r) + k * ps;
    a[4] = -b.h * y[4] + k * ps;
    a[5] = ph;
    a[f] = k * (y[0] / 4. - f2 / 2.) + b.h * vb - b.op * (1. + 1. / b.r) * s;
    let ss = f2 + y[p] + y[p + 2];
    for j in 2..=l {
        let last = if j == 2 { 4. * vg / 3. } else { y[f + j - 2] };
        let next = if j == l { 0. } else { y[f + j] };
        a[f + j - 1] = k / (2 * j + 1) as f64 * (j as f64 * last - (j + 1) as f64 * next)
            - b.op * y[f + j - 1];
    }
    a[f + 1] += b.op * ss / 10.;
    a[p] = -k * y[p + 1] - b.op * (y[p] - ss / 2.);
    for j in 1..=l {
        let next = if j == l { 0. } else { y[p + j + 1] };
        a[p + j] = k / (2 * j + 1) as f64 * (j as f64 * y[p + j - 1] - (j + 1) as f64 * next)
            - b.op * y[p + j];
    }
    a[p + 2] += b.op * ss / 10.;
    for v in &mut a {
        *v /= b.h
    }
    a
}
fn fast1(b: Bg, k: f64, l: usize, y: &[f64]) -> Vec<f64> {
    let mut z = vec![0.; 2 * l + 7];
    z[..6].copy_from_slice(&y[..6]);
    let (f, p) = ids(l);
    z[f] = (k * y[0] / 4. + b.h * y[3]) / (b.op * (1. + 1. / b.r));
    z[f + 1] = 32. / 45. * k * y[3] / b.op;
    z[p] = 1.25 * z[f + 1];
    z[p + 2] = 0.25 * z[f + 1];
    z
}
pub fn lift(o: &Opacity, u: f64, k: f64, l: usize, y: &[f64], order: usize) -> Vec<f64> {
    let b = bg(o, u);
    if order == 0 {
        let mut z = vec![0.; 2 * l + 7];
        z[..6].copy_from_slice(&y[..6]);
        return z;
    }
    let mut z = fast1(b, k, l, y);
    if order == 1 {
        return z;
    }
    let d = full_rhs(b, k, l, &z);
    let h = 2e-5;
    let up: Vec<_> = (0..6).map(|j| y[j] + h * d[j]).collect();
    let dn: Vec<_> = (0..6).map(|j| y[j] - h * d[j]).collect();
    let a = fast1(bg(o, u + h), k, l, &up);
    let c = fast1(bg(o, u - h), k, l, &dn);
    let mut e: Vec<_> = d
        .iter()
        .zip(a.iter().zip(&c))
        .map(|(d, (a, c))| d - (a - c) / (2. * h))
        .collect();
    let (f, p) = ids(l);
    e[f] *= b.h / (b.op * (1. + 1. / b.r));
    for j in f + 1..e.len() {
        e[j] *= b.h / b.op;
    }
    let v = (e[f + 1] + e[p] + e[p + 2]) / 0.3;
    e[f + 1] += 0.1 * v;
    e[p] += 0.5 * v;
    e[p + 2] += 0.1 * v;
    for j in 6..z.len() {
        z[j] += e[j];
    }
    z
}
pub fn slow_rhs(o: &Opacity, u: f64, k: f64, l: usize, y: &[f64], order: usize) -> Vec<f64> {
    full_rhs(bg(o, u), k, l, &lift(o, u, k, l, y, order))[..6].to_vec()
}
pub fn init(o: &Opacity, u: f64, k: f64, l: usize, consistent: bool) -> Vec<f64> {
    let b = bg(o, u);
    let m = 4. * b.g / 3. + b.b + b.c;
    let v = if consistent {
        k * b.h / (m + 2. * b.g * b.h * 32. / (45. * b.op))
    } else {
        k * b.h / m
    };
    let ps = if consistent {
        1. - 2. * b.g * (32. / 45. * k * v / b.op) / (k * k)
    } else {
        1.
    };
    let dg = -(k * k + 3. * b.h * b.h * ps) / (b.g + 0.75 * (b.b + b.c));
    let y = [dg, 0.75 * dg, 0.75 * dg, v, v, 1.];
    lift(o, u, k, l, &y, if consistent { 1 } else { 0 })
}
#[derive(Clone, Copy, Default, Debug)]
pub struct Work {
    pub steps: usize,
    pub reject: usize,
    pub factors: usize,
    pub core_flops: usize,
    pub tail_flops: usize,
    pub rhs: usize,
    pub max_res: f64,
}
/// Tridiagonal tails with one coupling to the core, eliminated once per stage.
/// Stage is I - h_gamma A; all low-multipole couplings retained, no truncation
/// beyond the stated L. The construction does not import generic RODAS stages.
fn stage(
    o: &Opacity,
    u: f64,
    k: f64,
    l: usize,
    order: Option<usize>,
    h: f64,
    b: &[f64],
    w: &mut Work,
) -> Result<Vec<f64>> {
    let bg0 = bg(o, u);
    let n = b.len();
    if let Some(ord) = order {
        let mut a = vec![0.; 36];
        for j in 0..6 {
            let mut e = vec![0.; 6];
            e[j] = 1.;
            let v = slow_rhs(o, u, k, l, &e, ord);
            w.rhs += 1;
            for i in 0..6 {
                a[i * 6 + j] = if i == j { 1. } else { 0. } - h * v[i];
            }
        }
        let lu = Lu::new(a.clone(), 6)?;
        let y = lu.solve(b);
        w.factors += 1;
        w.core_flops += 216;
        let r = relative(
            &a.chunks_exact(6).map(|v| dot(v, &y)).collect::<Vec<_>>(),
            b,
        );
        w.max_res = w.max_res.max(r);
        return Ok(y);
    }
    let (f, p) = ids(l);
    let core: Vec<_> = (0..8).chain(p..p + 3).collect();
    let nc = core.len();
    let mut mat = vec![0.; nc * nc];
    let mut rhs: Vec<_> = core.iter().map(|&j| b[j]).collect();
    for (j, &idx) in core.iter().enumerate() {
        let mut e = vec![0.; n];
        e[idx] = 1.;
        let v = full_rhs(bg0, k, l, &e);
        w.rhs += 1;
        for (i, &i0) in core.iter().enumerate() {
            mat[i * nc + j] = if i == j { 1. } else { 0. } - h * v[i0];
        }
    }
    let mut tails = vec![];
    for (start, ci) in [(f + 2, 7), (p + 3, 10)] {
        let len = l - 2;
        let mut d = vec![1. + h * bg0.op / bg0.h; len];
        let mut up = vec![0.; len];
        let mut low = vec![0.; len];
        let mut r: Vec<_> = b[start..start + len].to_vec();
        let mut q = vec![0.; len];
        for j in 0..len {
            let ell = j + 3;
            low[j] = -h * k * ell as f64 / ((2 * ell + 1) as f64 * bg0.h);
            up[j] = h * k * (ell + 1) as f64 / ((2 * ell + 1) as f64 * bg0.h);
        }
        q[0] = -low[0]; // tail = inv(T) (rhs - column*core)
        for j in 1..len {
            let v = low[j] / d[j - 1];
            d[j] -= v * up[j - 1];
            r[j] -= v * r[j - 1];
            q[j] -= v * q[j - 1];
        }
        for j in (0..len).rev() {
            if j + 1 < len {
                r[j] -= up[j] * r[j + 1];
                q[j] -= up[j] * q[j + 1];
            }
            r[j] /= d[j];
            q[j] /= d[j];
        }
        let u2 = h * k * 3. / (5. * bg0.h);
        mat[ci * nc + ci] += u2 * q[0];
        rhs[ci] -= u2 * r[0];
        tails.push((start, ci, r, q));
        w.tail_flops += len * 12;
    }
    let lu = Lu::new(mat, nc)?;
    let yc = lu.solve(&rhs);
    let mut y = vec![0.; n];
    for (i, &j) in core.iter().enumerate() {
        y[j] = yc[i];
    }
    for (start, ci, r, q) in tails {
        for j in 0..r.len() {
            y[start + j] = r[j] + q[j] * yc[ci]
        }
    }
    // Original uneliminated residual, not a Schur residual.
    let v = full_rhs(bg0, k, l, &y);
    w.rhs += 1;
    let scale = norm(b).max(1e-300);
    let res = norm(&(0..n).map(|i| y[i] - h * v[i] - b[i]).collect::<Vec<_>>()) / scale;
    w.max_res = w.max_res.max(res);
    w.factors += 1;
    w.core_flops += nc * nc * nc;
    if !res.is_finite() || res > 2e-6 {
        return Err(format!("original hierarchy stage residual {res:e} at {u}"));
    }
    Ok(y)
}
fn sdirk(
    o: &Opacity,
    u: f64,
    k: f64,
    l: usize,
    order: Option<usize>,
    h: f64,
    y: &[f64],
    w: &mut Work,
) -> Result<Vec<f64>> {
    let g = 1. - std::f64::consts::FRAC_1_SQRT_2;
    let v = stage(o, u + g * h, k, l, order, g * h, y, w)?;
    let a = match order {
        None => full_rhs(bg(o, u + g * h), k, l, &v),
        Some(q) => slow_rhs(o, u + g * h, k, l, &v, q),
    };
    w.rhs += 1;
    let b: Vec<_> = y.iter().zip(a).map(|(x, a)| x + (1. - g) * h * a).collect();
    stage(o, u + h, k, l, order, g * h, &b, w)
}
fn integrate(
    o: &Opacity,
    k: f64,
    l: usize,
    order: Option<usize>,
    u: &mut f64,
    target: f64,
    y: &mut Vec<f64>,
    h: &mut f64,
    rtol: f64,
    w: &mut Work,
) -> Result<()> {
    while *u < target - 2e-14 {
        let step = (*h).min(target - *u);
        if step < 1e-13 {
            return Err("step floor".into());
        }
        let a = sdirk(o, *u, k, l, order, step, y, w)?;
        let b = sdirk(o, *u, k, l, order, step * 0.5, y, w)?;
        let z = sdirk(o, *u + step * 0.5, k, l, order, step * 0.5, &b, w)?;
        let err = (a
            .iter()
            .zip(&z)
            .zip(y.iter())
            .map(|((a, z), y)| ((a - z) / (3. * rtol * (1e-2 + z.abs().max(y.abs())))).powi(2))
            .sum::<f64>()
            / (y.len() as f64))
            .sqrt();
        let fac = if err == 0. {
            2.
        } else {
            (0.9 * err.powf(-1. / 3.)).clamp(0.15, 2.)
        };
        if err <= 1. {
            *u += step;
            *y = z;
            w.steps += 2;
            *h = step * fac;
        } else {
            w.reject += 1;
            *h = step * fac.min(0.8);
        }
        if w.steps + w.reject > 2_000_000 {
            return Err("integration work cap".into());
        }
    }
    *u = target;
    Ok(())
}
pub fn clock() -> Vec<[f64; 4]> {
    read_f64(include_bytes!("../data/los.bin"))
        .chunks_exact(4)
        .map(|v| [v[0], v[1], v[2], v[3]])
        .collect()
}
pub fn switch(o: &Opacity, c: Case) -> f64 {
    let z = clock();
    if c.threshold == 0. {
        return z[0][0];
    }
    let r = |u: f64| {
        let b = bg(o, u);
        let mut r = b.h.max(c.k);
        if c.derivative_aware {
            r = r.max(b.dop.abs() * b.h)
        }
        r / b.op
    };
    let j = z.partition_point(|x| r(x[0]) < c.threshold);
    assert!(j > 0 && j < z.len());
    let (mut a, mut b) = (z[j - 1][0], z[j][0]);
    for _ in 0..48 {
        let m = 0.5 * (a + b);
        if r(m) < c.threshold {
            a = m
        } else {
            b = m
        }
    }
    0.5 * (a + b)
}
pub fn run(
    o: &Opacity,
    c: Case,
    rtol: f64,
    consistent: bool,
) -> Result<(Vec<Vec<f64>>, Work, f64, f64)> {
    let time = clock();
    let sw = switch(o, c);
    let mut u = time[0][0];
    let y0 = init(o, u, c.k, c.l, consistent);
    let mut tight = sw > u;
    let mut y = if tight { y0[..6].to_vec() } else { y0 };
    let mut w = Work::default();
    let mut h = 0.001;
    let mut out = vec![];
    let mut ham = 0_f64;
    for v in time {
        let to = v[0];
        if tight && to >= sw {
            integrate(
                o,
                c.k,
                c.l,
                Some(c.order),
                &mut u,
                sw,
                &mut y,
                &mut h,
                rtol,
                &mut w,
            )?;
            y = lift(o, sw, c.k, c.l, &y, c.order);
            tight = false;
            h = h.min(0.001);
        }
        integrate(
            o,
            c.k,
            c.l,
            if tight { Some(c.order) } else { None },
            &mut u,
            to,
            &mut y,
            &mut h,
            rtol,
            &mut w,
        )?;
        let z = if tight {
            lift(o, u, c.k, c.l, &y, c.order)
        } else {
            y.clone()
        };
        let b = bg(o, u);
        let (f, p) = ids(c.l);
        let ps = psi(b, c.k, &z, c.l);
        let m = ((4. * b.g / 3. + b.b) * z[3] + b.c * z[4]) / c.k;
        let terms = [
            c.k * c.k * z[5],
            3. * b.h * m,
            b.g * z[0],
            b.b * z[1],
            b.c * z[2],
        ];
        ham = ham.max(sum(terms).abs() / sum(terms.map(f64::abs)).max(1e-300));
        out.push(vec![
            u,
            z[0],
            z[1],
            z[2],
            z[3] - z[f] / (1. + b.r),
            z[3] + b.r * z[f] / (1. + b.r),
            z[4],
            z[5],
            ps,
            z[f + 1] + z[p] + z[p + 2],
            z[f],
            ham,
        ]);
    }
    Ok((out, w, sw, ham))
}
/// Spherical Bessel values and first/second derivatives, with Miller scaling
/// normalized by the less cancellation-prone of j0 and j1. For x>L+50 use
/// upward recurrence, otherwise backward to sufficiently large order.
pub fn bessel(x: f64, l: usize) -> [f64; 3] {
    if x == 0. {
        return [
            if l == 0 { 1. } else { 0. },
            if l == 1 { 1. / 3. } else { 0. },
            if l == 0 {
                -1. / 3.
            } else if l == 2 {
                2. / 15.
            } else {
                0.
            },
        ];
    }
    let j0 = x.sin() / x;
    let j1 = j0 / x - x.cos() / x;
    let (j, jm) = if l == 0 {
        (j0, 0.)
    } else if l == 1 {
        (j1, j0)
    } else if x > l as f64 + 50. {
        let (mut a, mut b) = (j0, j1);
        for i in 1..l {
            let c = (2 * i + 1) as f64 / x * b - a;
            a = b;
            b = c;
        }
        (b, a)
    } else {
        let top = l.max(x.ceil() as usize) + 100 + (l as f64).sqrt() as usize;
        let (mut a, mut b) = (0., 1.);
        let (mut jl, mut jp) = (0., 0.);
        for i in (1..=top).rev() {
            let c = (2 * i + 1) as f64 / x * b - a;
            a = b;
            b = c;
            if i == l {
                jl = a;
                jp = b;
            }
            if b.abs() > 1e150 {
                a *= 1e-150;
                b *= 1e-150;
                jl *= 1e-150;
                jp *= 1e-150;
            }
        }
        let q = if j0.abs() > j1.abs() { j0 / b } else { j1 / a };
        (jl * q, jp * q)
    };
    let jp = if l == 0 {
        -j1
    } else {
        jm - (l + 1) as f64 * j / x
    };
    let jpp = -2. * jp / x - (1. - (l * (l + 1)) as f64 / (x * x)) * j;
    [j, jp, jpp]
}
pub fn los(o: &Opacity, c: Case, y: &[Vec<f64>], ls: &[usize]) -> Vec<f64> {
    let cl = clock();
    let n = y.len();
    let g: Vec<_> = y.iter().map(|a| a[7] + a[8]).collect();
    let mut gp = vec![0.; n];
    for i in 1..n - 1 {
        gp[i] = (g[i + 1] - g[i - 1]) / (y[i + 1][0] - y[i - 1][0]);
    }
    let h = y[1][0] - y[0][0];
    gp[0] = (-3. * g[0] + 4. * g[1] - g[2]) / (2. * h);
    gp[n - 1] = (3. * g[n - 1] - 4. * g[n - 2] + g[n - 3]) / (2. * h);
    ls.iter()
        .map(|&l| {
            let vals: Vec<_> = (0..n)
                .map(|i| {
                    let a = &y[i];
                    let b = bg(o, a[0]);
                    let [j, jp, jpp] = bessel(c.k * cl[i][1], l);
                    cl[i][2] * ((a[1] / 4. + a[8]) * j + a[4] * jp + a[9] * (3. * jpp + j) / 16.)
                        / b.h
                        + (-cl[i][3]).exp() * gp[i] * j
                })
                .collect();
            sum((0..n - 1).map(|i| 0.5 * (vals[i] + vals[i + 1]) * (y[i + 1][0] - y[i][0])))
        })
        .collect()
}

/// Exact finite-memory elimination on the actual non-autonomous hierarchy
/// time-step map. QF-QK receiver-loss principle, not a quantum CAR port.
/// The six retained variables are slow, the rest are actual hierarchy modes.
pub fn memory(k: f64, l: usize, steps: usize) -> Result<[f64; 8]> {
    let o = Opacity::new();
    let mut u = clock()[0][0];
    let start = -7.6;
    let end = -6.6;
    let h = (end - start) / steps as f64;
    let mut y = init(&o, u, k, l, true);
    let mut hh = 1e-3;
    let mut w = Work::default();
    integrate(
        &o, k, l, None, &mut u, start, &mut y, &mut hh, 2e-10, &mut w,
    )?;
    let n = y.len();
    let nf = n - 6;
    let z0 = y[6..].to_vec();
    let mut full = y.clone();
    let mut slow = y[..6].to_vec();
    let mut init_term = z0.clone();
    let mut initial_less = slow.clone();
    let mut init_zero = vec![0.; nf];
    let mut memory_terms: Vec<Vec<f64>> = vec![];
    let mut zero_terms: Vec<Vec<f64>> = vec![];
    let mut markov = slow.clone();
    let mut err: f64 = 0.;
    let mut miss: f64 = 0.;
    let mut local: f64 = 0.;
    let mut prep: f64 = 0.;
    let mut fast: f64 = 0.;
    let mut goal: f64 = 0.;
    let mut goalerr: f64 = 0.;
    for step in 0..steps {
        let t = start + step as f64 * h;
        let mut m = vec![vec![0.; n]; n];
        for j in 0..n {
            let mut e = vec![0.; n];
            e[j] = 1.;
            let a = sdirk(&o, t, k, l, None, h, &e, &mut w)?;
            for i in 0..n {
                m[i][j] = a[i];
            }
        }
        let apply = |v: &[f64]| m.iter().map(|r| dot(r, v)).collect::<Vec<_>>();
        let hid = |v: &[f64]| m[6..].iter().map(|r| dot(&r[6..], v)).collect::<Vec<_>>();
        let drive = |v: &[f64]| m[6..].iter().map(|r| dot(&r[..6], v)).collect::<Vec<_>>();
        let mut z = init_term.clone();
        let mut zz = init_zero.clone();
        for v in &memory_terms {
            for i in 0..nf {
                z[i] += v[i];
            }
        }
        for v in &zero_terms {
            for i in 0..nf {
                zz[i] += v[i];
            }
        }
        let v: Vec<_> = slow.iter().chain(&z).copied().collect();
        let v0: Vec<_> = initial_less.iter().chain(&zz).copied().collect();
        let p = apply(&v);
        let p0 = apply(&v0);
        let dir = drive(&slow);
        let dir0 = drive(&initial_less);
        for v in &mut memory_terms {
            *v = hid(v);
        }
        for v in &mut zero_terms {
            *v = hid(v);
        }
        memory_terms.push(dir);
        zero_terms.push(dir0);
        init_term = hid(&init_term);
        init_zero = hid(&init_zero);
        let lm = lift(&o, t, k, l, &markov, 2);
        markov = apply(&lm)[..6].to_vec();
        full = sdirk(&o, t, k, l, None, h, &full, &mut w)?;
        slow = p[..6].to_vec();
        initial_less = p0[..6].to_vec();
        err = err.max(relative(&slow, &full[..6]));
        miss = miss.max(relative(&initial_less, &full[..6]));
        local = local.max(relative(&markov, &full[..6]));
        prep = prep.max(norm(&init_term));
        let (f, p) = ids(l);
        let g = full[f + 1] + full[p] + full[p + 2];
        let gp = p0[f + 1] + p0[p] + p0[p + 2];
        goal += h * g;
        goalerr += h * (gp - g);
        fast = fast.max(norm(&full[6..]));
    }
    Ok([err, miss, local, prep, fast, goal, goalerr, w.max_res])
}

/// Fixed-window causal memory stress test; exact initial hidden term retained.
/// The only truncation is old driven terms, never resetting the fast state
/// to an instantaneous TCA outside its domain.
pub fn memory_window(k: f64, l: usize, steps: usize, window: usize) -> Result<[f64; 5]> {
    let o = Opacity::new();
    let mut u = clock()[0][0];
    let start = -7.6;
    let end = -6.6;
    let h = (end - start) / steps as f64;
    let mut y = init(&o, u, k, l, true);
    let mut hh = 1e-3;
    let mut w = Work::default();
    integrate(
        &o, k, l, None, &mut u, start, &mut y, &mut hh, 2e-10, &mut w,
    )?;
    let n = y.len();
    let nf = n - 6;
    let mut full = y.clone();
    let mut slow = y[..6].to_vec();
    let mut init = y[6..].to_vec();
    let mut terms: Vec<Vec<f64>> = vec![];
    let mut err: f64 = 0.;
    let mut g0 = 0.;
    let mut dg = 0.;
    let mut omitted: f64 = 0.;
    let mut max: f64 = 0.;
    for step in 0..steps {
        let t = start + step as f64 * h;
        let mut m = vec![vec![0.; n]; n];
        for j in 0..n {
            let mut e = vec![0.; n];
            e[j] = 1.;
            let a = sdirk(&o, t, k, l, None, h, &e, &mut w)?;
            for i in 0..n {
                m[i][j] = a[i];
            }
        }
        let hid = |v: &[f64]| m[6..].iter().map(|r| dot(&r[6..], v)).collect::<Vec<_>>();
        let drive = |v: &[f64]| m[6..].iter().map(|r| dot(&r[..6], v)).collect::<Vec<_>>();
        let mut z = init.clone();
        for v in &terms {
            for i in 0..nf {
                z[i] += v[i];
            }
        }
        let v: Vec<_> = slow.iter().chain(&z).copied().collect();
        let p: Vec<_> = m.iter().map(|r| dot(r, &v)).collect();
        let d = drive(&slow);
        for v in &mut terms {
            *v = hid(v);
        }
        init = hid(&init);
        terms.push(d);
        if terms.len() > window {
            let lost = terms.remove(0);
            omitted += norm(&lost);
            max = max.max(norm(&lost));
        }
        full = sdirk(&o, t, k, l, None, h, &full, &mut w)?;
        slow = p[..6].to_vec();
        err = err.max(relative(&slow, &full[..6]));
        let (f, pidx) = ids(l);
        let a = full[f + 1] + full[pidx] + full[pidx + 2];
        g0 += h * a;
        dg += h * (p[f + 1] + p[pidx] + p[pidx + 2] - a);
    }
    Ok([err, g0, dg, omitted, max])
}
