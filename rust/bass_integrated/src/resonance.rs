//! Source-bound positive graph replacement and frozen native line transport.
//! Input compilation is offline; all graph assembly, solves and duals are Rust.
//! The thermal and causal population owners are frozen, not re-solved here.
use crate::{math::*, Result};
use std::io::Write;
#[derive(Clone)]
pub struct StateGraph {
    pub id: i32,
    pub t: f64,
    pub delta: Vec<f64>,
}
fn load(nmesh: usize, mut out: impl Write) -> Result<(Vec<f64>, Vec<StateGraph>)> {
    let mut r = Reader::new(if nmesh == 8 {
        include_bytes!("../data/parents8.bin")
    } else if nmesh == 16 {
        include_bytes!("../data/parents16.bin")
    } else {
        return Err("mesh".into());
    });
    let s = r.get() as usize;
    let n = r.get() as usize;
    let x = r.take(n);
    let mut states = vec![];
    for _ in 0..s {
        let id = r.get() as i32;
        let t = r.get();
        let mut m2 = r.get();
        let old = r.take(n * n);
        let mut en = r.take(n);
        let w = r.take(n * n);
        let mut c = old.clone();
        for _ in 0..3 {
            let parent = r.get() as usize;
            let mut v = vec![];
            let mut es = vec![];
            let mut ms = vec![];
            for _ in 0..3 {
                let k = r.get() as usize;
                ms.push(r.get());
                let ids = r.take(k);
                let a = r.take(k);
                let e = r.take(n);
                let mut z = vec![0.; n * n];
                for (id, b) in ids.into_iter().zip(a) {
                    let i = id as usize;
                    assert!(i / n < i % n && b >= 0.);
                    z[i] += b;
                }
                v.push(z);
                es.push(e);
            }
            let a: Vec<_> = (0..n * n).map(|i| (v[1][i] - v[0][i]) * w[i]).collect();
            let b: Vec<_> = (0..n * n).map(|i| (v[1][i] - v[2][i]) * w[i]).collect();
            writeln!(
                out,
                "parent,{nmesh},{id},{parent},{:.17e},{:.17e},{:.17e},{:.17e}",
                sum(a.iter().copied()),
                sum(a.iter().map(|x| x.abs())),
                sum(b.iter().copied()),
                sum(b.iter().map(|x| x.abs()))
            )
            .map_err(|e| e.to_string())?;
            for i in 0..n {
                en[i] += es[1][i] - es[0][i];
                for j in i + 1..n {
                    let z = v[1][i * n + j] - v[0][i * n + j];
                    c[i * n + j] += z;
                    c[j * n + i] += z;
                }
            }
            m2 += ms[1] - ms[0];
        }
        let scale = c.iter().copied().fold(0., f64::max);
        let mut clamp = 0.;
        for y in &mut c {
            if *y < 0. {
                if *y < -1e-13 * scale {
                    return Err("negative replaced graph".into());
                }
                clamp -= *y;
                *y = 0.;
            }
        }
        let e: Vec<_> = (0..n)
            .map(|i| sum((0..n).map(|j| c[i * n + j] * (x[i] - x[j]))))
            .collect();
        let m = sum((0..n).flat_map(|i| {
            let c = &c;
            let x = &x;
            (i + 1..n).map(move |j| c[i * n + j] * (x[i] - x[j]).powi(2))
        }));
        let er = relative(&e, &en);
        let mr = (m - m2).abs() / m2.abs().max(1e-300);
        if er > 2e-9 || mr > 2e-9 {
            return Err(format!("graph moment {id} {er:e} {mr:e}"));
        }
        writeln!(
            out,
            "graph,{nmesh},{id},{t:.17e},{er:.17e},{mr:.17e},{clamp:.17e}"
        )
        .map_err(|e| e.to_string())?;
        states.push(StateGraph {
            id,
            t,
            delta: c.iter().zip(&old).map(|(a, b)| a - b).collect(),
        });
    }
    if !r.done() {
        return Err("extra graph data".into());
    }
    Ok((x, states))
}
pub fn graph_audit(out: impl Write, nmesh: usize) -> Result<()> {
    load(nmesh, out).map(|_| ())
}
#[derive(Clone)]
struct Step {
    dt: f64,
    ix: usize,
    scale: f64,
    bl: f64,
    d: f64,
    k: usize,
    t: f64,
    fac: f64,
    pi: Vec<f64>,
    rate: Vec<f64>,
    p: Vec<f64>,
    v: Vec<f64>,
    f0: Vec<f64>,
    f1: Vec<f64>,
    ar: Vec<f64>,
    pref: Vec<f64>,
    prev: Vec<f64>,
    reference: Vec<f64>,
}
struct Replay {
    x: Vec<f64>,
    ids: Vec<f64>,
    g: Vec<Vec<f64>>,
    steps: Vec<Step>,
}
impl Replay {
    fn load(finite: bool) -> Result<Self> {
        let mut r = Reader::new(if finite {
            include_bytes!("../data/live_finite20.bin")
        } else {
            include_bytes!("../data/live_canonical.bin")
        });
        let nt = r.get() as usize;
        let n = r.get() as usize;
        let ng = r.get() as usize;
        let x = r.take(n);
        let _ts = r.take(ng);
        let ids = r.take(ng);
        let g = (0..ng).map(|_| r.take(n * n)).collect();
        let mut steps = vec![];
        for _ in 0..nt {
            steps.push(Step {
                dt: r.get(),
                ix: r.get() as usize,
                scale: r.get(),
                bl: r.get(),
                d: r.get(),
                k: r.get() as usize,
                t: r.get(),
                fac: r.get(),
                pi: r.take(n),
                rate: r.take(n),
                p: r.take(n * 9),
                v: r.take(9 * n),
                f0: r.take(9),
                f1: r.take(81),
                ar: r.take(n),
                pref: r.take(n),
                prev: r.take(n),
                reference: r.take(n),
            });
        }
        if !r.done() {
            return Err("extra replay data".into());
        }
        Ok(Self { x, ids, g, steps })
    }
}
fn mv(a: &[f64], x: &[f64]) -> Vec<f64> {
    a.chunks_exact(x.len()).map(|v| dot(v, x)).collect()
}
fn flux(c: &[f64], ac: &[f64]) -> Vec<f64> {
    let n = ac.len();
    (0..n)
        .map(|i| sum((0..n).map(|j| c[i * n + j] * (ac[j] - ac[i]))))
        .collect()
}
fn action(s: &Step, c: &[f64], y: &[f64]) -> Vec<f64> {
    let n = y.len();
    let f = mv(&s.v, y);
    let a: Vec<_> = mv(&s.f1, &f)
        .iter()
        .zip(&s.f0)
        .map(|(a, b)| a + b)
        .collect();
    let ac: Vec<_> =
        s.ar.iter()
            .zip(y)
            .zip(&s.pi)
            .map(|((a, y), p)| a + y / p)
            .collect();
    let co = flux(c, &ac);
    let at = mv(&s.p, &a);
    (0..n)
        .map(|i| {
            co[i] - s.rate[i] * y[i]
                + if i + 1 < n {
                    s.rate[i + 1] * y[i + 1]
                } else {
                    s.bl
                }
                + at[i] / s.scale
        })
        .collect()
}
/// Rank-ten Woodbury: nine population directions plus exact row replacement.
/// Factor only the unmodified scattering/advection operator and small core.
struct Schur {
    lu: Lu,
    small: Lu,
    u: Vec<Vec<f64>>,
    v: Vec<Vec<f64>>,
    z: Vec<Vec<f64>>,
    zt: Vec<Vec<f64>>,
    mat: Vec<f64>,
}
impl Schur {
    fn new(s: &Step, c: &[f64]) -> Result<Self> {
        let n = s.pi.len();
        let mut a = vec![0.; n * n];
        let mut u = vec![vec![0.; n]; 10];
        let mut v = vec![vec![0.; n]; 10];
        let mut sumrow = vec![1.; n];
        sumrow[0] += s.dt * s.rate[0];
        for j in 0..n {
            for i in 0..n {
                a[i * n + j] = -s.dt * c[i * n + j] / s.pi[j];
            }
            a[j * n + j] += 1. + s.dt * (sum((0..n).map(|i| c[i * n + j])) / s.pi[j] + s.rate[j]);
            if j > 0 {
                a[(j - 1) * n + j] -= s.dt * s.rate[j];
            }
        }
        for k in 0..9 {
            for j in 0..n {
                v[k][j] = s.v[k * n + j];
            }
            let mut col = 0.;
            for i in 0..n {
                let q = -s.dt / s.scale * sum((0..9).map(|j| s.p[i * 9 + j] * s.f1[j * 9 + k]));
                col += q;
                if i != s.ix {
                    u[k][i] = q;
                }
            }
            for j in 0..n {
                sumrow[j] += col * v[k][j];
            }
        }
        u[9][s.ix] = 1.;
        for j in 0..n {
            v[9][j] = sumrow[j] - a[s.ix * n + j];
        }
        let mut mat = a.clone();
        for i in 0..n {
            for j in 0..n {
                mat[i * n + j] += sum((0..10).map(|k| u[k][i] * v[k][j]));
            }
        }
        let lu = Lu::new(a, n)?;
        let z: Vec<_> = u.iter().map(|u| lu.solve(u)).collect();
        let zt: Vec<_> = v.iter().map(|v| lu.transpose(v)).collect();
        let small: Vec<_> = (0..10)
            .flat_map(|i| {
                let v = &v;
                let z = &z;
                (0..10).map(move |j| dot(&v[i], &z[j]) + if i == j { 1. } else { 0. })
            })
            .collect();
        Ok(Self {
            lu,
            small: Lu::new(small, 10)?,
            u,
            v,
            z,
            zt,
            mat,
        })
    }
    fn solve(&self, b: &[f64]) -> Vec<f64> {
        let y = self.lu.solve(b);
        let r: Vec<_> = self.v.iter().map(|v| dot(v, &y)).collect();
        let q = self.small.solve(&r);
        (0..y.len())
            .map(|i| y[i] - sum((0..10).map(|k| self.z[k][i] * q[k])))
            .collect()
    }
    fn transpose(&self, b: &[f64]) -> Vec<f64> {
        let y = self.lu.transpose(b);
        let r: Vec<_> = self.u.iter().map(|u| dot(u, &y)).collect();
        let q = self.small.transpose(&r);
        (0..y.len())
            .map(|i| y[i] - sum((0..10).map(|k| self.zt[k][i] * q[k])))
            .collect()
    }
}
fn update(s: &Step, c: &[f64], p: &[f64], w: &Schur) -> Result<(Vec<f64>, f64, f64)> {
    let n = p.len();
    let a = action(s, c, &vec![0.; n]);
    let mut b: Vec<_> = p.iter().zip(a).map(|(x, y)| x + s.dt * y).collect();
    b[s.ix] = sum(p.iter().copied()) + s.dt * (sum(s.f0.iter().copied()) / s.scale + s.bl);
    let mut y = w.solve(&b);
    // A fresh dense row-replaced solve is used as independent linear comparator.
    let d = Lu::new(w.mat.clone(), n)?;
    let refy = d.solve(&b);
    let parity = relative(&y, &refy);
    for _ in 0..4 {
        let a = action(s, c, &y);
        let mut rr: Vec<_> = (0..n).map(|i| p[i] + s.dt * a[i] - y[i]).collect();
        // conservation row, evaluated using the same population action; no large edge cancellation.
        let pop: Vec<_> = mv(&s.f1, &mv(&s.v, &y))
            .iter()
            .zip(&s.f0)
            .map(|(a, b)| a + b)
            .collect();
        rr[s.ix] = sum(p.iter().zip(&y).map(|(a, b)| a - b))
            + s.dt * (sum(mv(&s.p, &pop).into_iter()) / s.scale + s.bl - s.rate[0] * y[0]);
        let q = w.solve(&rr);
        for i in 0..n {
            y[i] += q[i];
        }
    }
    let er = relative(&mv(&w.mat, &y), &b);
    if !er.is_finite() || er > 1e-7 || y.iter().zip(&s.pref).any(|(a, b)| a + b <= 0.) {
        return Err(format!("step residual/positivity {er:e}"));
    }
    Ok((y, er, parity))
}
fn conductance(r: &Replay, s: &Step, delta: &[Vec<f64>]) -> Vec<f64> {
    (0..r.x.len().pow(2))
        .map(|i| {
            s.fac
                * ((1. - s.t) * (r.g[s.k][i] + delta[s.k][i])
                    + s.t * (r.g[s.k + 1][i] + delta[s.k + 1][i]))
        })
        .collect()
}
const HE: f64 = 6.62607015e-34 / 1.602176634e-19;
fn goal_vec(x: &[f64], c: &[f64], s: &Step) -> Vec<f64> {
    let n = x.len();
    let f = s.dt * s.scale * HE * s.d;
    (0..n)
        .map(|j| f / s.pi[j] * sum((0..n).map(|i| c[i * n + j] * (x[i] - x[j]))))
        .collect()
}
fn goal(x: &[f64], c: &[f64], s: &Step, y: &[f64]) -> f64 {
    let ac: Vec<_> =
        s.ar.iter()
            .zip(y)
            .zip(&s.pi)
            .map(|((a, y), p)| a + y / p)
            .collect();
    s.dt * s.scale * HE * s.d * dot(x, &flux(c, &ac))
}
pub fn replay(finite: bool, mut out: impl Write) -> Result<()> {
    let r = Replay::load(finite)?;
    let (x, sg) = load(16, std::io::sink())?;
    assert_eq!(x, r.x);
    let n = x.len();
    let zero = vec![vec![0.; n * n]; r.g.len()];
    let delta: Vec<_> = r
        .ids
        .iter()
        .map(|id| {
            sg.iter()
                .find(|s| s.id == *id as i32)
                .map(|s| s.delta.clone())
                .unwrap_or_else(|| vec![0.; n * n])
        })
        .collect();
    let mut yo = r.steps[0].prev.clone();
    let mut yn = yo.clone();
    let mut records = vec![];
    let mut go = 0.;
    let mut gn = 0.;
    let mut direct = 0.;
    for (i, s) in r.steps.iter().enumerate() {
        let c = conductance(&r, s, &zero);
        let cc = conductance(&r, s, &delta);
        let dc: Vec<_> = cc.iter().zip(&c).map(|(a, b)| a - b).collect();
        let a = Schur::new(s, &c)?;
        let b = Schur::new(s, &cc)?;
        let (old, e, p) = update(s, &c, &yo, &a)?;
        let (new, ee, pp) = update(s, &cc, &yn, &b)?;
        let g0 = goal(&x, &c, s, &old);
        let g1 = goal(&x, &cc, s, &new);
        go += g0;
        gn += g1;
        let diff: Vec<_> = new.iter().zip(&old).map(|(a, b)| a - b).collect();
        let direct1 = goal(&x, &dc, s, &new) + dot(&goal_vec(&x, &c, s), &diff);
        direct += direct1;
        writeln!(
            out,
            "step,{},{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
            finite,
            i + 1,
            relative(&old, &s.reference),
            relative(&new, &old),
            e.max(ee),
            p.max(pp),
            g0,
            g1,
            direct1
        )
        .map_err(|e| e.to_string())?;
        records.push((s.clone(), a, c, dc, old.clone(), new.clone()));
        yo = old;
        yn = new;
    }
    let mut next = vec![0.; n];
    let mut mixed = 0.;
    let mut tangent = 0.;
    let mut maxdual: f64 = 0.;
    for (s, a, c, dc, old, new) in records.into_iter().rev() {
        let cv = goal_vec(&x, &c, &s);
        let b: Vec<_> = cv.iter().zip(&next).map(|(x, y)| x + y).collect();
        let mut lam = a.transpose(&b);
        // Transpose correction against the actual row-replaced matrix, not the small core.
        for _ in 0..3 {
            let rr: Vec<_> = (0..n)
                .map(|j| b[j] - sum((0..n).map(|i| a.mat[i * n + j] * lam[i])))
                .collect();
            let z = a.transpose(&rr);
            for i in 0..n {
                lam[i] += z[i];
            }
        }
        let rr: Vec<_> = (0..n)
            .map(|j| sum((0..n).map(|i| a.mat[i * n + j] * lam[i])))
            .collect();
        maxdual = maxdual.max(relative(&rr, &b));
        let contraction = |y: &[f64]| {
            let ac: Vec<_> =
                s.ar.iter()
                    .zip(y)
                    .zip(&s.pi)
                    .map(|((a, y), p)| a + y / p)
                    .collect();
            let mut df = flux(&dc, &ac);
            df[s.ix] = 0.;
            goal(&x, &dc, &s, y) + s.dt * dot(&lam, &df)
        };
        mixed += contraction(&new);
        tangent += contraction(&old);
        next = lam.clone();
        let v = lam[s.ix];
        for j in 0..n {
            next[j] = if j == s.ix { v } else { lam[j] + v };
        }
    }
    writeln!(out,"total,{finite},{go:.17e},{gn:.17e},{direct:.17e},{mixed:.17e},{tangent:.17e},{:.17e},{maxdual:.17e}",(mixed-direct).abs()).map_err(|e|e.to_string())?;
    Ok(())
}
