//! Retarded original ray labels, event split, positive time polynomials.
use super::*;
#[derive(Clone)]
struct Spline {
    x: Vec<f64>,
    c: Vec<f64>,
}
impl Spline {
    fn eval(&self, x: f64) -> Result<f64> {
        if x < self.x[0] - 1e-13 || x > self.x[self.x.len() - 1] + 1e-13 || !x.is_finite() {
            return Err(format!("spline support {x}"));
        }
        let i = self
            .x
            .partition_point(|v| *v <= x)
            .saturating_sub(1)
            .min(self.x.len() - 2);
        let z = x - self.x[i];
        let a = &self.c[4 * i..4 * i + 4];
        Ok(((a[0] * z + a[1]) * z + a[2]) * z + a[3])
    }
}
pub struct Geometry {
    f: Vec<Spline>,
    g: Vec<Spline>,
    u: Vec<f64>,
    a: Vec<f64>,
    w: Vec<f64>,
    h: Spline,
}
impl Geometry {
    pub fn load() -> Self {
        let mut r = Reader::new(include_bytes!("../../../data/rec_autonomous/geometry.bin"));
        let n = r.get() as usize;
        assert_eq!(r.get() as usize, NR);
        let u = r.take(n);
        let mut f = vec![];
        let mut g = vec![];
        for _ in 0..NR {
            f.push(Spline {
                x: u.clone(),
                c: r.take(4 * (n - 1)),
            });
            g.push(Spline {
                x: r.take(n),
                c: r.take(4 * (n - 1)),
            });
        }
        let m = r.get() as usize;
        let u = r.take(m);
        let a = r.take((m - 1) * 4 * NR);
        let w = r.take((m - 1) * 4 * NR);
        let h = Spline {
            x: u.clone(),
            c: r.take(4 * (m - 1)),
        };
        assert!(r.done());
        Self { f, g, u, a, w, h }
    }
    pub fn hubble(&self, u: f64) -> Result<f64> {
        Ok(self.h.eval(u)?.exp())
    }
    pub fn sample(&self, u: f64) -> Result<([f64; NR], [f64; NR])> {
        if u < self.u[0] - 1e-13 || u > self.u[self.u.len() - 1] + 1e-13 {
            return Err("geometry sample support".into());
        }
        let i = self
            .u
            .partition_point(|v| *v <= u)
            .saturating_sub(1)
            .min(self.u.len() - 2);
        let t = u - self.u[i];
        let f = |a: &[f64], r: usize| {
            let j = 4 * NR * i + r;
            ((a[j] * t + a[j + NR]) * t + a[j + 2 * NR]) * t + a[j + 3 * NR]
        };
        let aa = std::array::from_fn(|r| f(&self.a, r));
        let mut w: [f64; NR] = std::array::from_fn(|r| f(&self.w, r));
        let norm = sum(w.iter().copied());
        if aa.iter().any(|x| *x <= 0.) || w.iter().any(|x| *x <= 0.) {
            return Err("nonpositive geometry".into());
        }
        for v in &mut w {
            *v /= norm;
        }
        Ok((aa, w))
    }
    fn ret(&self, r: usize, u: f64, d: f64) -> Result<f64> {
        self.g[r].eval(self.f[r].eval(u)? - d)
    }
    fn arrive(&self, r: usize, u: f64, d: f64) -> Result<f64> {
        self.g[r].eval(self.f[r].eval(u)? + d)
    }
}
fn leg(z: f64) -> [f64; 7] {
    let mut p = [0.; 7];
    p[0] = 1.;
    p[1] = z;
    for k in 2..7 {
        p[k] = ((2 * k - 1) as f64 * z * p[k - 1] - (k - 1) as f64 * p[k - 2]) / k as f64;
    }
    p
}
fn binom(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.;
    }
    let mut p = 1.;
    for j in 0..k {
        p *= ((n - j) as f64) / ((j + 1) as f64);
    }
    p
}
fn moments(c: [f64; 7]) -> [f64; 3] {
    [
        c[0],
        0.5 * c[0] + c[1] / 6.,
        c[0] / 3. + c[1] / 6. + c[2] / 30.,
    ]
}
fn quadratic_min(c: [f64; 7]) -> f64 {
    let (a, b, d) = (c[0], c[1], c[2]);
    let t = if d > 0. {
        (-b / (3. * d)).clamp(-1., 1.)
    } else {
        0.
    };
    let v = if d > 0. {
        a + b * t + d * (3. * t * t - 1.) / 2.
    } else {
        f64::INFINITY
    };
    v.min(a - b + d).min(a + b + d)
}
/// If the quadratic violates positivity, try a constructive positive degree-six
/// Bernstein mixture with the exact first three moments. This is not the prior LP
/// minimizer; refuse if the positive fibre is not attained by this construction.
pub fn positive_history(m: [f64; 3], bath: f64) -> Result<[f64; 7]> {
    let mut c = [0.; 7];
    c[0] = m[0];
    c[1] = 3. * (2. * m[1] - m[0]);
    c[2] = 5. * (6. * m[2] - 6. * m[1] + m[0]);
    let mut full = c;
    full[0] += bath;
    if full[0] <= 0. || !full[0].is_finite() {
        return Err("negative full history mean".into());
    }
    if quadratic_min(full) > 0. {
        return Ok(c);
    }
    let scale = full[0];
    let u = (m[1] + bath / 2.) / scale;
    let v = (m[2] + bath / 3.) / scale;
    let floor = 1e-10;
    let u = (u - floor / 2.) / (1. - floor);
    let v = (v - floor / 3.) / (1. - floor);
    let xy = |i: usize| ((i + 1) as f64 / 8., ((i + 1) * (i + 2)) as f64 / 72.);
    for i in 0..7 {
        for j in i + 1..7 {
            for k in j + 1..7 {
                let (a, b) = xy(i);
                let (c0, d) = xy(j);
                let (e, f) = xy(k);
                let den = (c0 - a) * (f - b) - (e - a) * (d - b);
                let w1 = ((u - a) * (f - b) - (e - a) * (v - b)) / den;
                let w2 = ((c0 - a) * (v - b) - (u - a) * (d - b)) / den;
                let w0 = 1. - w1 - w2;
                if [w0, w1, w2].iter().any(|w| *w < 0.) {
                    continue;
                }
                let mut coeff = [0.; 7];
                for (z, w) in gauss(8) {
                    let t = 0.5 * (1. + z);
                    let bv = |i: usize| {
                        7. * binom(6, i) * t.powi(i as i32) * (1. - t).powi((6 - i) as i32)
                    };
                    let b = floor + (1. - floor) * (w0 * bv(i) + w1 * bv(j) + w2 * bv(k));
                    let p = leg(z);
                    for l in 0..7 {
                        coeff[l] += 0.5 * w * b * p[l] * (2 * l + 1) as f64 * scale;
                    }
                }
                coeff[0] -= bath;
                let z = moments(coeff);
                if (0..3).any(|i| (z[i] - m[i]).abs() > 2e-12 * scale) {
                    return Err("positive fibre moment defect".into());
                }
                return Ok(coeff);
            }
        }
    }
    // Alternate: preserve low coefficients, find a feasible high-degree completion
    // using a four-dimensional halfspace projection; certify positivity via a
    // global derivative bound on a fine grid (not merely sampled positivity).
    let mut h = [0.; 4];
    let grid: Vec<_> = (0..=256).map(|i| leg(-1. + i as f64 / 128.)).collect();
    let low = full.map(|x| x / scale);
    for _ in 0..6000 {
        let mut err: f64 = 0.;
        for p in &grid {
            let q = dot(&low[..3], &p[..3]) + dot(&h, &p[3..]);
            if q < 1e-7 {
                let r = (1e-7 - q) / dot(&p[3..], &p[3..]).max(1e-30);
                for j in 0..4 {
                    h[j] += r * p[j + 3];
                }
                err = err.max(1e-7 - q);
            }
        }
        if err < 1e-12 {
            break;
        }
    }
    let mut v = low;
    v[3..].copy_from_slice(&h);
    // Exact Lipschitz bound max|P_l'| <= l(l+1)/2, sampled spacing 2/n.
    // Refine only near small values using interval midpoint with local Lipschitz.
    let der = sum((1..7).map(|i| v[i].abs() * (i * (i + 1)) as f64 / 2.));
    fn certify(c: &[f64; 7], der: f64, a: f64, b: f64, depth: usize) -> bool {
        let mid = 0.5 * (a + b);
        let x = dot(c, &leg(mid));
        if x > der * (b - a) / 2. + 1e-14 {
            return true;
        }
        if x <= 0. || depth >= 25 {
            return false;
        }
        certify(c, der, a, mid, depth + 1) && certify(c, der, mid, b, depth + 1)
    }
    if !certify(&v, der, -1., 1., 0) {
        return Err(format!(
            "positive fibre unresolved mean={scale:e} m={m:?} bath={bath:e}"
        ));
    }
    for j in 3..7 {
        c[j] = h[j - 3] * scale;
    }
    Ok(c)
}
pub struct History {
    pub edges: Vec<f64>,
    pub cells: Vec<Vec<f64>>,
    pub repairs: usize,
}
impl History {
    pub fn new(u: f64) -> Self {
        Self {
            edges: vec![u],
            cells: vec![],
            repairs: 0,
        }
    }
    fn value(&self, t: f64, r: usize, c: usize) -> Result<f64> {
        if t < self.edges[0] {
            return Ok(0.);
        }
        let k = self.edges.partition_point(|x| *x <= t).saturating_sub(1);
        if k >= self.cells.len() {
            return Err("noncausal history value".into());
        }
        let q =
            (2. * (t - self.edges[k]) / (self.edges[k + 1] - self.edges[k]) - 1.).clamp(-1., 1.);
        Ok(FS
            * dot(
                &self.cells[k][(r * NO + c) * 7..(r * NO + c + 1) * 7],
                &leg(q),
            ))
    }
    pub fn reconstruct(&self, d: &Inputs, u: f64, o: &[f64]) -> Result<(Vec<f64>, usize)> {
        let mut c = vec![0.; NR * NO * 7];
        let mut fixes = 0;
        for r in 0..NR {
            for b in 0..NO {
                let m = std::array::from_fn(|k| o[(k * NR + r) * NO + b]);
                let co = if b < NV {
                    positive_history(m, planck(d.e[b] / (KBN * d.tr(u))) / FS)?
                } else {
                    let mut p = [0.; 7];
                    p[0] = m[0];
                    p[1] = 3. * (2. * m[1] - m[0]);
                    p[2] = 5. * (6. * m[2] - 6. * m[1] + m[0]);
                    p
                };
                if co[3..].iter().any(|v| *v != 0.) {
                    fixes += 1;
                }
                c[(r * NO + b) * 7..(r * NO + b + 1) * 7].copy_from_slice(&co);
            }
        }
        Ok((c, fixes))
    }
    pub fn moments(&self, d: &Inputs, g: &Geometry, r: f64) -> Result<Vec<f64>> {
        let l = *self.edges.last().unwrap();
        let dt = r - l;
        let quad = gauss(5);
        let mut u = vec![0.; 5 * NR * NC];
        for a in 0..NR {
            for b in 0..NC {
                let delay = d.delay[b];
                let tr = g.ret(a, r, delay)?;
                if tr >= l - 1e-14 {
                    return Err(format!(
                        "same-step history ray={a} ch={b} dt={dt} delay={delay}"
                    ));
                }
                let mut t = l;
                let mut guard = 0;
                while t < r - 2e-15 {
                    guard += 1;
                    if guard > 1000 {
                        return Err("event count".into());
                    }
                    let ret = g.ret(a, t, delay)?;
                    let k = self.edges.partition_point(|v| *v <= ret + 2e-14);
                    let next = if k == 0 { self.edges[0] } else { self.edges[k] };
                    let z = g.arrive(a, next, delay).unwrap_or(r).min(r);
                    if z <= t {
                        return Err(format!("event progress {t} {z}"));
                    }
                    if k > 0 {
                        let j = k - 1;
                        let donor =
                            &self.cells[j][(a * NO + d.src[b]) * 7..(a * NO + d.src[b] + 1) * 7];
                        for &(x, w) in &quad {
                            let p = t + 0.5 * (1. + x) * (z - t);
                            let s = (p - l) / dt;
                            let q = (2. * (g.ret(a, p, delay)? - self.edges[j])
                                / (self.edges[j + 1] - self.edges[j])
                                - 1.)
                                .clamp(-1., 1.);
                            let val = FS * dot(donor, &leg(q)) * w * (z - t) / (2. * dt);
                            let mut f = 1.;
                            for k in 0..5 {
                                u[(k * NR + a) * NC + b] += val * f;
                                f *= s;
                            }
                        }
                    }
                    t = z;
                }
                for &(x, w) in &quad {
                    let s = 0.5 * (1. + x);
                    let t = l + dt * s;
                    let ret = g.ret(a, t, delay)?;
                    let v = 0.5 * w * planck_diff(d.ef[b] / (KBN * d.tr(t)), ret - (t - delay));
                    let mut f = 1.;
                    for k in 0..5 {
                        u[(k * NR + a) * NC + b] += v * f;
                        f *= s;
                    }
                }
            }
        }
        let mut j = vec![0.; 9 * NR * NC];
        let n = NR * NC;
        for k in 0..3 {
            for s in 0..3 {
                for i in 0..n {
                    j[(k * 3 + s) * n + i] = sum((0..3).map(|b| L[s][b] * u[(k + b) * n + i]));
                }
            }
        }
        Ok(j)
    }
    pub fn blue(&self, d: &Inputs, g: &Geometry, u: f64, t: f64) -> Result<f64> {
        let face = d.nu0 + 21.25 * d.coef * t.sqrt();
        let c = d.nu.partition_point(|v| *v < face);
        if c >= d.nu.len() {
            return Err("blue index".into());
        }
        let delay = (d.nu[c] / face).ln();
        let (_, w) = g.sample(u)?;
        let x = H * face / (KB_J * d.tr(u));
        let mut s = 0.;
        for r in 0..NR {
            let tt = g.ret(r, u, delay)?;
            if tt >= *self.edges.last().unwrap() {
                return Err("noncausal blue boundary".into());
            }
            let v = self.value(tt, r, c)? + planck_diff(x, tt - (u - delay));
            if v + planck(x) <= 0. {
                return Err("blue positivity".into());
            }
            s += w[r] * v;
        }
        Ok(s)
    }
}
/// Fixed actual ray/receiver operator, signed superposition check. Explicit
/// donor block transpose from GL5 weights. Manufactured coefficient probe.
pub fn memory_audit() -> Result<[f64; 3]> {
    let d = Inputs::load();
    let g = Geometry::load();
    let q = gauss(5);
    let u = d.u[0];
    let l = u - 1e-5;
    let r = u;
    let mut lhs = 0.;
    let mut rhs = 0.;
    let mut gross = 0.;
    for a in 0..NR {
        for b in 0..NC {
            let mut w = [[0.; 7]; 5];
            let mid = g.ret(a, 0.5 * (l + r), d.delay[b])?;
            let f = |j: usize| ((a * NC + b + j * 31) as f64 * 0.031).sin();
            let z = |k: usize| ((a * NC + b + k * 17) as f64 * 0.022).cos();
            for &(x, ww) in &q {
                let s = 0.5 * (x + 1.);
                let t = l + s * (r - l);
                let ret = g.ret(a, t, d.delay[b])?;
                let p = leg((ret - mid) / 1e-5);
                for k in 0..5 {
                    for j in 0..7 {
                        w[k][j] += 0.5 * ww * s.powi(k as i32) * p[j];
                    }
                }
            }
            for k in 0..5 {
                lhs += z(k) * sum((0..7).map(|j| w[k][j] * f(j)));
            }
            for j in 0..7 {
                let v = f(j) * sum((0..5).map(|k| w[k][j] * z(k)));
                rhs += v;
                gross += v.abs();
            }
        }
    }
    Ok([(lhs - rhs).abs() / gross.max(1e-300), lhs, gross])
}

/// Actual committed history, source-qualified event splits at two receiving
/// steps, independently recomputed from the geometry splines and donor knots.
/// The receiver is the angularly averaged left-stage weak polynomial L0;
/// this is not the full nonlinear matter adjoint.
pub fn actual_memory_audit() -> Result<Vec<[f64; 9]>> {
    use std::collections::BTreeMap;
    let d = Inputs::load();
    let g = Geometry::load();
    let quad = gauss(5);
    let mut f = Reader::new(include_bytes!("../../../data/rec_autonomous/memory.bin"));
    let n = f.get() as usize;
    let mut rows = Vec::new();
    for _ in 0..n {
        let i = f.get();
        let ne = f.get() as usize;
        let l = f.get();
        let r = f.get();
        let dt = r - l;
        let mut u = vec![0.; 5 * NR * NC];
        let mut transpose: BTreeMap<(usize, usize, usize), ([f64; 7], [f64; 7])> = BTreeMap::new();
        let mut gross = 0.;
        let mut we = 0_f64;
        let mut parts = vec![vec![0.; NR * NC]; 7];
        for _ in 0..ne {
            let k = f.get() as usize;
            let a = f.get() as usize;
            let b = f.get() as usize;
            let bl = f.get();
            let br = f.get();
            let v: [f64; 7] = f.take(7).try_into().unwrap();
            let refw = f.take(35);
            let lo = g.arrive(a, bl, d.delay[b])?.max(l);
            let hi = g.arrive(a, br, d.delay[b]).unwrap_or(r).min(r);
            if !(hi > lo) {
                return Err(format!("event span {i} {a} {b} {lo} {hi}"));
            }
            let mut w = [[0.; 7]; 5];
            for &(x, q) in &quad {
                let t = lo + 0.5 * (x + 1.) * (hi - lo);
                let s = (t - l) / dt;
                let z = (2. * (g.ret(a, t, d.delay[b])? - bl) / (br - bl) - 1.).clamp(-1., 1.);
                let p = leg(z);
                let wq = q * (hi - lo) / (2. * dt);
                for m in 0..5 {
                    for j in 0..7 {
                        w[m][j] += wq * s.powi(m as i32) * p[j];
                    }
                }
            }
            for m in 0..5 {
                for j in 0..7 {
                    we = we.max((w[m][j] - refw[m * 7 + j]).abs());
                }
            }
            let key = (k, a, d.src[b]);
            let entry = transpose.entry(key).or_insert((v, [0.; 7]));
            if entry.0 != v {
                return Err("inconsistent reused donor".into());
            }
            for m in 0..5 {
                u[(m * NR + a) * NC + b] += dot(&w[m], &v);
            }
            // Use actual temporal test polynomial L0(s)=1-3s+2s².
            // Its signed components must be retained, as in the donor Gram.
            for j in 0..7 {
                let x = w[0][j] - 3. * w[1][j] + 2. * w[2][j];
                let bar = d.weights[a] * x / NC as f64;
                entry.1[j] += bar;
                gross += (bar * v[j]).abs();
                parts[j][a * NC + b] += x * v[j];
            }
        }
        let expect = f.take(5 * NR * NC);
        let er = rel(&u, &expect);
        let lhs = sum((0..NR).flat_map(|a| {
            (0..NC).map({
                let u = &u;
                let d = &d;
                move |b| {
                    d.weights[a]
                        * (u[a * NC + b] - 3. * u[(NR + a) * NC + b]
                            + 2. * u[(2 * NR + a) * NC + b])
                        / NC as f64
                }
            })
        }));
        let rhs = sum(transpose.values().map(|(v, b)| dot(v, b)));
        let mut combined = vec![0.; NR * NC];
        for p in &parts {
            for (v, w) in combined.iter_mut().zip(p) {
                *v += w;
            }
        }
        let exact = dot(&combined, &combined);
        let gram = sum((0..7).flat_map(|a| {
            (0..7).map({
                let p = &parts;
                move |b| dot(&p[a], &p[b])
            })
        }));
        let diag = sum(parts.iter().map(|p| dot(p, p)));
        rows.push([
            i,
            ne as f64,
            we,
            er,
            (lhs - rhs).abs() / gross.max(1e-300),
            lhs,
            gross,
            (exact - gram).abs() / exact.max(1e-300),
            diag / exact.max(1e-300),
        ]);
    }
    if !f.done() {
        return Err("memory fixture trailing data".into());
    }
    Ok(rows)
}
