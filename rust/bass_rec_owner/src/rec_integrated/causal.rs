//! Causal delayed weak receiver and exact discrete hidden-state elimination.
//! QF-QK NP5 run_rom.py supplies the algebraic memory recurrence, not quantum
//! statistics or a phenomenological physical feedback rate. RKTE positive
//! preparation is represented by probability/stock cells, never negative weights.
use super::{
    line::{Graph, Reader},
    math::*,
};
#[derive(Clone)]
pub struct Labels {
    pub n: Vec<[f64; 3]>,
    pub w: Vec<f64>,
    pub delays: Vec<f64>,
    pub src: Vec<usize>,
}
impl Labels {
    pub fn original() -> Self {
        let mut r = Reader::new(include_bytes!("../../data/rec_integrated/delays.bin"));
        let nr = r.get() as usize;
        let nc = r.get() as usize;
        let n = r
            .take(nr * 3)
            .chunks_exact(3)
            .map(|a| [a[0], a[1], a[2]])
            .collect();
        let w = r.take(nr);
        let delays = r.take(nc);
        let src = r.take(nc).iter().map(|x| *x as usize).collect();
        assert!(r.done());
        Self { n, w, delays, src }
    }
}
/// LRS Bianchi I with constant normalized shear s, exact conserved covariant
/// spatial momenta. This is a prescribed geometry, not original general Bianchi.
#[derive(Clone, Copy)]
pub struct Clock {
    pub mu: f64,
    pub s: f64,
}
impl Clock {
    pub fn ell(&self, u: f64) -> f64 {
        let a = (2. * self.s * u).exp() * (1. - self.mu * self.mu);
        let b = (-4. * self.s * u).exp() * self.mu * self.mu;
        u - 0.5 * (a + b).ln()
    }
    pub fn deriv(&self, u: f64) -> f64 {
        let a = (2. * self.s * u).exp() * (1. - self.mu * self.mu);
        let b = (-4. * self.s * u).exp() * self.mu * self.mu;
        1. - self.s * (a - 2. * b) / (a + b)
    }
    pub fn inverse(&self, t: f64) -> f64 {
        assert!(self.s.abs() < 0.25);
        let mut u = t;
        for _ in 0..12 {
            let d = (self.ell(u) - t) / self.deriv(u);
            u -= d;
            if d.abs() < 2e-16 {
                break;
            }
        }
        assert!((self.ell(u) - t).abs() < 1e-13);
        u
    }
    pub fn ret(&self, u: f64, d: f64) -> f64 {
        self.inverse(self.ell(u) - d)
    }
    pub fn arrive(&self, u: f64, d: f64) -> f64 {
        self.inverse(self.ell(u) + d)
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
#[derive(Clone)]
pub struct Event {
    pub idx: usize,
    pub w: [[f64; 7]; 5],
}
/// Receiver integrals over a cell, split exactly at retarded source knots.
/// Each event stores one donor's 5x7 weak-map block. Pre-start samples absent
/// by explicit preparation convention; same/future cells refused.
pub fn events(edges: &[f64], i: usize, c: Clock, delay: f64) -> Result<Vec<Event>, String> {
    if i == 0
        || i >= edges.len()
        || delay <= 0.
        || edges.windows(2).any(|w| w[1] <= w[0])
        || c.s.abs() >= 0.25
    {
        return Err("event domain".into());
    }
    let l = edges[i - 1];
    let r = edges[i];
    let dt = r - l;
    if c.ret(r, delay) > l + 1e-13 {
        return Err("same-step history needs implicit owner".into());
    }
    let mut x = l;
    let mut e = vec![];
    let q = gauss(5);
    while x < r - 2e-15 {
        let t = c.ret(x, delay);
        let k = edges[..i].partition_point(|v| *v <= t + 2e-14);
        if k == 0 {
            let z = c.arrive(edges[0], delay).min(r);
            if z <= x {
                return Err("past progress".into());
            }
            x = z;
            continue;
        }
        if k >= i {
            return Err("future donor".into());
        }
        let j = k - 1;
        let z = c.arrive(edges[k], delay).min(r);
        if z <= x {
            return Err("event progress".into());
        }
        let mut w = [[0.; 7]; 5];
        let span = z - x;
        for &(q, wq) in &q {
            let u = x + 0.5 * (1. + q) * span;
            let s = (u - l) / dt;
            let ret = c.ret(u, delay);
            let v = 2. * (ret - edges[j]) / (edges[j + 1] - edges[j]) - 1.;
            if !(-1. - 1e-9..=1. + 1e-9).contains(&v) {
                return Err("donor interval".into());
            }
            let p = leg(v.clamp(-1., 1.));
            let weight = 0.5 * wq * span / dt;
            for m in 0..5 {
                for a in 0..7 {
                    w[m][a] += weight * s.powi(m as i32) * p[a];
                }
            }
        }
        e.push(Event { idx: j, w });
        x = z;
    }
    Ok(e)
}
pub fn gather(h: &[[f64; 7]], ev: &[Event]) -> [f64; 5] {
    let mut y = [0.; 5];
    for e in ev {
        for m in 0..5 {
            y[m] += sum((0..7).map(|k| e.w[m][k] * h[e.idx][k]));
        }
    }
    y
}
pub fn scatter(bar: &mut [[f64; 7]], ev: &[Event], y: [f64; 5]) {
    for e in ev {
        for k in 0..7 {
            bar[e.idx][k] += sum((0..5).map(|m| y[m] * e.w[m][k]));
        }
    }
}
/// Positive Bernstein representation of three weak moments when feasible.
/// Refuse rather than clip. This is sufficient, not necessary, for realizability.
pub fn bernstein(m: [f64; 3]) -> Result<[f64; 3], String> {
    let b = [
        9. * m[0] - 36. * m[1] + 30. * m[2],
        -9. * m[0] + 60. * m[1] - 60. * m[2],
        3. * m[0] - 24. * m[1] + 30. * m[2],
    ];
    if b.iter().any(|x| !x.is_finite() || *x < 0.) {
        return Err("three moments outside quadratic positive Bernstein cone".into());
    }
    Ok(b)
}
/// Independent receiver test with actual source labels and all 32x313 ray/channel
/// pairs. Cross physical donor knots. Constant receiver state exact test,
/// plus signed arbitrary degree-6 basis dot test.
pub fn receiver_audit() -> Result<[f64; 6], String> {
    let a = Labels::original();
    let h = 4e-5;
    let edges: Vec<_> = (0..=1250).map(|j| j as f64 * h).collect();
    let i = 1250;
    let mut err = 0_f64;
    let mut fd = 0_f64;
    let (mut d0, mut d1) = (0., 0.);
    let mut splits = 0.;
    let mut cover = 0.;
    for (r, n) in a.n.iter().enumerate() {
        let c = Clock { mu: n[2], s: 0.012 };
        for (k, &delay) in a.delays.iter().enumerate() {
            let es = events(&edges, i, c, delay)?;
            if !es.is_empty() {
                cover += 1.
            }
            splits += es.len() as f64;
            for m in 0..5 {
                let q = sum(es.iter().map(|e| e.w[m][0]));
                err = err.max((q - 1. / (m + 1) as f64).abs());
            }
            // Use a nontrivial donor coefficient on each supported event; sparse dot
            // test of the exact gather/scatter with one independent global test vector.
            let z: [f64; 5] = std::array::from_fn(|m| {
                ((m + 1) as f64 * 0.79 + r as f64 * 0.31 + k as f64 * 0.007).sin()
            });
            for e in &es {
                let v: [f64; 7] = std::array::from_fn(|q| {
                    ((q + 1) as f64 * 0.27
                        + e.idx as f64 * 0.002
                        + r as f64 * 0.08
                        + k as f64 * 0.011)
                        .cos()
                });
                let y = gather(&[v], &[Event { idx: 0, w: e.w }]);
                let mut b = [[0.; 7]];
                scatter(&mut b, &[Event { idx: 0, w: e.w }], z);
                let l = sum((0..5).map(|m| y[m] * z[m]));
                let rr = sum((0..7).map(|q| v[q] * b[0][q]));
                d0 += l;
                d1 += rr;
                fd = fd.max((l - rr).abs());
            }
        }
    }
    Ok([
        err,
        (d0 - d1).abs() / d0.abs().max(d1.abs()),
        fd,
        splits,
        cover,
        (a.n.len() * a.delays.len()) as f64,
    ])
}
/// FLRW weak-cell constant outgoing history. Causal scalar response with all
/// original delay labels, integrated over 0.05 ln a. Coefficients deliberately
/// dimensionless manufactured test; no claim to be native 563-state dynamics.
pub fn delay_audit() -> [f64; 5] {
    let a = Labels::original();
    let dt = 4e-5;
    let n = 1250;
    let max = (a.delays.iter().copied().fold(0_f64, f64::max) / dt).ceil() as usize + 2;
    let mut k = vec![0.; max];
    for &d in &a.delays {
        let z = d / dt;
        let j = z.floor() as usize;
        let f = z - j as f64;
        assert!(j >= 1);
        k[j] += (1. - f) / a.delays.len() as f64;
        k[j + 1] += f / a.delays.len() as f64;
    }
    // outgoing interval j is x_j, receiver i reads strictly past intervals.
    let run = |p: f64| {
        let mut x = vec![p];
        for i in 0..n {
            let v = sum((1..=i.min(max - 1)).map(|j| k[j] * x[i - j]));
            x.push(0.999 * x[i] + 0.0006 * v + 0.00015 * x[i] * x[i]);
        }
        x
    };
    let x = run(0.7);
    let mut bar = vec![0.; n + 1];
    bar[n] = 1.;
    for i in (0..n).rev() {
        let b = bar[i + 1];
        bar[i] += (0.999 + 0.0003 * x[i]) * b;
        for j in 1..=i.min(max - 1) {
            bar[i - j] += 0.0006 * k[j] * b
        }
    }
    let mut dx = vec![1.];
    for i in 0..n {
        dx.push(
            (0.999 + 0.0003 * x[i]) * dx[i]
                + 0.0006 * sum((1..=i.min(max - 1)).map(|j| k[j] * dx[i - j])),
        );
    }
    let p = 1e-5;
    let fd = (run(0.7 + p)[n] - run(0.7 - p)[n]) / (2. * p);
    [x[n], bar[0], dx[n], fd, (fd - bar[0]).abs() / bar[0].abs()]
}
/// QF-QK NP5 discrete elimination tested on a real REC frequency-graph
/// transition, with finite positive hidden initial stock. Matrices are positive
/// stochastic explicit substeps at a dimensionless safe step; this is a test
/// of reduction/memory, not a physical time-step choice.
pub fn memory_audit() -> Result<[f64; 7], String> {
    let g = Graph::new(8, 24)?;
    let n = g.x.len();
    let r = 2;
    let h = n - r;
    // Retain central receiver nodes instead of spectrally isolated far-wing nodes.
    let mut ids: Vec<_> = (0..n).collect();
    ids.sort_by(|&i, &j| g.x[i].abs().total_cmp(&g.x[j].abs()));
    let xs: Vec<_> = ids.iter().map(|&i| g.x[i]).collect();
    let mut p = vec![];
    for step in 0..24 {
        let t = 3031. + 169. * step as f64 / 23.;
        let raw = g.conductance(t)?;
        let d = g.coef * t.sqrt();
        let pi: Vec<_> = ids
            .iter()
            .map(|&j| (g.faces[j + 1] - g.faces[j]) * (-H * d * g.x[j] / (KB_J * t)).exp())
            .collect();
        let a: Vec<_> = (0..n * n)
            .map(|k| raw[ids[k / n] * n + ids[k % n]] / pi[k % n])
            .collect();
        let mx = (0..n)
            .map(|j| sum((0..n).map(|i| a[i * n + j])))
            .fold(0_f64, f64::max);
        let dt = 0.25 / mx;
        let mut m = vec![0.; n * n];
        for j in 0..n {
            for i in 0..n {
                if i != j {
                    m[i * n + j] = dt * a[i * n + j];
                }
            }
            m[j * n + j] = 1. - sum((0..n).map(|i| m[i * n + j]));
        }
        assert!(m.iter().all(|v| *v >= 0.));
        p.push(m);
    }
    let initial: Vec<_> = xs.iter().map(|x| (-0.08 * x * x).exp()).collect();
    let norm = sum(initial.iter().copied());
    let initial: Vec<_> = initial.iter().map(|x| x / norm).collect();
    let mut full = initial.clone();
    let mut mem = vec![initial[..r].to_vec()];
    let mut bad = mem.clone();
    let mut hidden = initial[r..].to_vec();
    let mut maxerr = 0_f64;
    let mut maxbad = 0_f64;
    let mut mass = 0_f64;
    let mut kernel: Vec<Vec<f64>> = vec![];
    let mm = |a: &[f64], b: &[f64], i: usize, j: usize, k: usize| -> Vec<f64> {
        (0..i * j)
            .map(|q| sum((0..k).map(|t| a[(q / j) * k + t] * b[t * j + q % j])))
            .collect()
    };
    for m in &p {
        let aa: Vec<_> = (0..r)
            .flat_map(|i| m[i * n..i * n + r].iter().copied())
            .collect();
        let b: Vec<_> = (0..r)
            .flat_map(|i| m[i * n + r..(i + 1) * n].iter().copied())
            .collect();
        let c: Vec<_> = (r..n)
            .flat_map(|i| m[i * n..i * n + r].iter().copied())
            .collect();
        let dd: Vec<_> = (r..n)
            .flat_map(|i| m[i * n + r..(i + 1) * n].iter().copied())
            .collect();
        let mut v = mm(&aa, mem.last().unwrap(), r, 1, r);
        let mut w = mm(&aa, bad.last().unwrap(), r, 1, r);
        let force = mm(&b, &hidden, r, 1, h);
        for i in 0..r {
            v[i] += force[i]
        }
        for (j, k) in kernel.iter().enumerate() {
            let bk = mm(&b, k, r, r, h);
            let dv = mm(&bk, &mem[j], r, 1, r);
            let dw = mm(&bk, &bad[j], r, 1, r);
            for i in 0..r {
                v[i] += dv[i];
                w[i] += dw[i];
            }
        }
        hidden = mm(&dd, &hidden, h, 1, h);
        for k in &mut kernel {
            *k = mm(&dd, k, h, r, h);
        }
        kernel.push(c);
        full = mm(m, &full, n, 1, n);
        maxerr = maxerr.max((0..r).map(|i| (full[i] - v[i]).abs()).fold(0_f64, f64::max));
        maxbad = maxbad.max((0..r).map(|i| (full[i] - w[i]).abs()).fold(0_f64, f64::max));
        mass = mass.max((sum(full.iter().copied()) - 1.).abs());
        mem.push(v);
        bad.push(w);
    }
    Ok([
        maxerr,
        maxbad,
        mass,
        sum(initial[r..].iter().copied()),
        full[0],
        full[1],
        sum(full.iter().zip(&xs).map(|(a, b)| a * b)),
    ])
}
