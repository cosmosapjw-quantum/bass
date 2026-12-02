//! Live source-owned 9-interface central graph and full external atom.
use super::{
    atom::Stage,
    history::{Geometry, History},
    *,
};
use std::io::Write;
struct Fields {
    c: Vec<f64>,
    pi: Vec<f64>,
    gg: Vec<f64>,
    ar: Vec<f64>,
    pref: Vec<f64>,
    adv: Vec<f64>,
    phase: f64,
    d: f64,
    blue_factor: f64,
}
fn fields(
    d: &Inputs,
    g: &Graph,
    u: f64,
    x: f64,
    t: f64,
    dtdu: f64,
    hh: f64,
    quad: &[(f64, f64)],
) -> Result<Fields> {
    let n = g.x.len();
    let tr = d.tr(u);
    let width = d.coef * t.sqrt();
    let phase = 8. * PI * d.nu0 * d.nu0 * width / C.powi(3) / d.nh(u) / d.scale;
    let a0 = phase * (-H * d.nu0 / (KB_J * tr)).exp();
    let mut pi = vec![0.; n];
    let mut gg = pi.clone();
    let mut ar = pi.clone();
    let mut pref = pi.clone();
    let mut adv = pi.clone();
    let c = g
        .conductance(t)?
        .into_iter()
        .map(|v| v * d.nh(u) * (1. - x) / hh)
        .collect();
    let speed = |z: f64| d.nu0 / width + z * (1. + 0.5 * dtdu / t);
    for i in 0..n {
        let w = g.faces[i + 1] - g.faces[i];
        let m = 0.5 * (g.faces[i + 1] + g.faces[i]);
        let mut a = 0.;
        for &(q, v) in quad {
            let z = m + 0.5 * w * q;
            let me = 0.5 * w * v * (1. + width * z / d.nu0).powi(2);
            let p = me * (-H * width * z / (KB_J * t)).exp();
            gg[i] += me;
            pi[i] += p;
            let f0 = (-H * (d.nu0 + width * z) / (KB_J * tr)).exp();
            let v = (H * width * z / KB_J * (1. / t - 1. / tr)).exp_m1();
            a += p * (v + f0) / (1. - f0);
        }
        let z = a / pi[i];
        ar[i] = a0 * z;
        pref[i] = a0 * pi[i] * (1. + z);
        adv[i] = speed(g.faces[i]) * (1. + width * g.faces[i] / d.nu0).powi(2) / gg[i];
    }
    let f = g.faces[n];
    let blue_factor = speed(f) * (1. + width * f / d.nu0).powi(2) * phase;
    if adv.iter().any(|v| *v <= 0. || !v.is_finite())
        || pref.iter().any(|v| *v <= 0.)
        || blue_factor <= 0.
    {
        return Err("fields domain".into());
    }
    Ok(Fields {
        c,
        pi,
        gg,
        ar,
        pref,
        adv,
        phase,
        d: width,
        blue_factor,
    })
}
#[derive(Clone)]
struct Gas {
    u: f64,
    x: f64,
    t: f64,
    y: Vec<f64>,
}
struct Step {
    y: Vec<f64>,
    o: Vec<f64>,
    gas: f64,
    thermal: f64,
    energy: f64,
    owned: f64,
    recoil: f64,
    nres: f64,
    eres: f64,
    minimum: f64,
}
fn thermo(
    d: &Inputs,
    old: &Gas,
    x: f64,
    t: f64,
    u: f64,
    hh: f64,
    recoil: f64,
    owned: f64,
) -> (f64, f64) {
    let dt = u - old.u;
    let tr0 = d.tr(old.u);
    let tr1 = d.tr(u);
    let trm = d.tr((old.u + u) / 2.);
    let xm = (x + old.x) / 2.;
    let cg = 1. + d.fhe + xm;
    let kt = 1.5 * KB;
    let b = COMPTON * trm.powi(4) / hh * xm / cg;
    let z = (2. + b) * dt;
    let v1 = dt * phi(z, 1);
    let v2 = dt * dt * phi(z, 2);
    let v3 = dt * dt * dt * phi(z, 3);
    let cap = kt * 0.5 * (t + old.t) * (x - old.x);
    let f = b * tr0 - (recoil + cap - owned) / (kt * cg * dt);
    let slope = b * (tr1 - tr0) / dt;
    let pred = (-z).exp() * old.t + v1 * f + v2 * slope;
    let integ = v1 * old.t + v2 * f + v3 * slope;
    let du = kt * ((1. + d.fhe + x) * t - (1. + d.fhe + old.x) * old.t);
    (
        t - pred,
        du - kt * cg * b * (dt * 0.5 * (tr0 + tr1) - integ) + 2. * kt * cg * integ + recoil - owned,
    )
}
struct Solver {
    d: Inputs,
    g: Graph,
    quad: Vec<(f64, f64)>,
}
impl Solver {
    fn new(mesh: usize, group: usize) -> Result<Self> {
        let d = Inputs::load();
        let g = d.graph(mesh, group)?;
        Ok(Self {
            d,
            g,
            quad: gauss(12),
        })
    }
    fn block(
        &self,
        old: &Gas,
        u: f64,
        x: f64,
        t: f64,
        hs: [f64; 3],
        a: &[[f64; NR]; 3],
        w: &[[f64; NR]; 3],
        j: &[f64],
        blue: f64,
    ) -> Result<Step> {
        let d = &self.d;
        let g = &self.g;
        let dt = u - old.u;
        let mid = 0.5 * (u + old.u);
        let xm = 0.5 * (x + old.x);
        let tm = 0.5 * (t + old.t);
        let tdot = (t - old.t) / dt;
        let n = g.x.len();
        if !(0. < x
            && x < 1.
            && t > 0.
            && t <= d.tr(u)
                * if d.finite.is_some() {
                    1.002
                } else {
                    1. + 1e-15
                })
        {
            return Err(format!("gas candidate domain x={x} T={t} Tr={}", d.tr(u)));
        }
        let mut blocks = Vec::new();
        let mut f0 = [0.; 9];
        let mut f1 = [[0.; 9]; 9];
        let mut jstage = vec![vec![0.; 3 * NR * NC]; 3];
        for s in 0..3 {
            for k in 0..3 {
                jstage[s][k * NR * NC..(k + 1) * NR * NC]
                    .copy_from_slice(&j[(k * 3 + s) * NR * NC..(k * 3 + s + 1) * NR * NC]);
            }
            let f = s as f64 / 2.;
            let b = Stage::new(
                d,
                old.u + f * dt,
                old.x + f * (x - old.x),
                old.t + f * (t - old.t),
                hs[s],
                &a[s],
                &w[s],
                &jstage[s],
                s,
            )?;
            for k in 0..9 {
                f0[k] += b.f0[k];
                for l in 0..9 {
                    f1[k][l] += b.f1[k][l];
                }
            }
            blocks.push(b);
        }
        let z = fields(d, g, mid, xm, tm, tdot, hs[1], &self.quad)?;
        let bl = z.blue_factor * blue;
        // two nonzero weights per interface hat; preserve first frequency moment.
        let mut hats = [[(0usize, 0.); 2]; 9];
        for k in 0..9 {
            let p = (d.freq[k] - d.nu0) / z.d;
            if p < g.x[0] || p > g.x[n - 1] {
                return Err(format!("interface outside central graph {p}"));
            }
            let i =
                g.x.partition_point(|v| *v <= p)
                    .saturating_sub(1)
                    .min(n - 2);
            let t = (p - g.x[i]) / (g.x[i + 1] - g.x[i]);
            hats[k] = [(i, 1. - t), (i + 1, t)];
        }
        let vx = |_k: usize, j: usize, ww: f64| ww / (z.phase * z.gg[j] * FS);
        let mut m = vec![0.; n * n];
        let mut rhs = old.y.clone();
        let mut acol = vec![0.; n];
        for i in 0..n {
            let mut col = 0.;
            for j in 0..n {
                if i != j {
                    m[j * n + i] = -dt * z.c[j * n + i] / z.pi[i];
                    col += z.c[j * n + i] / z.pi[i];
                }
            }
            m[i * n + i] = 1. + dt * (col + z.adv[i]);
            if i > 0 {
                m[(i - 1) * n + i] -= dt * z.adv[i];
            }
            rhs[i] += dt * sum((0..n).map(|j| z.c[i * n + j] * (z.ar[j] - z.ar[i])));
        }
        for k in 0..9 {
            for &(i, wi) in &hats[k] {
                rhs[i] += dt * wi * f0[k] / d.scale;
                for l in 0..9 {
                    for &(j, wj) in &hats[l] {
                        let v = wi * f1[k][l] * vx(l, j, wj) / d.scale;
                        m[i * n + j] -= dt * v;
                        acol[j] += v;
                    }
                }
            }
        }
        rhs[n - 1] += dt * bl;
        let ix =
            z.pi.iter()
                .enumerate()
                .max_by(|a, b| a.1.total_cmp(b.1))
                .unwrap()
                .0;
        for j in 0..n {
            m[ix * n + j] = 1. - dt * acol[j] + if j == 0 { dt * z.adv[0] } else { 0. };
        }
        rhs[ix] = sum(old.y.iter().copied()) + dt * (sum(f0) / d.scale + bl);
        let lu = Lu::new(m, n)?;
        let mut y = lu.solve(&rhs);
        let act = |y: &[f64]| {
            let f: [f64; 9] =
                std::array::from_fn(|k| sum(hats[k].into_iter().map(|(j, w)| vx(k, j, w) * y[j])));
            let ff: [f64; 9] = std::array::from_fn(|k| f0[k] + dot(&f1[k], &f));
            let mut at = vec![0.; n];
            for k in 0..9 {
                for (i, w) in hats[k] {
                    at[i] += w * ff[k] / d.scale;
                }
            }
            let ac: Vec<_> = (0..n).map(|i| z.ar[i] + y[i] / z.pi[i]).collect();
            let mut co = vec![0.; n];
            let mut eco = 0.;
            for i in 0..n {
                for j in i + 1..n {
                    let v = z.c[i * n + j] * (ac[j] - ac[i]);
                    co[i] += v;
                    co[j] -= v;
                    eco += (g.x[i] - g.x[j]) * v;
                }
            }
            let ad: Vec<_> = (0..n)
                .map(|i| {
                    -z.adv[i] * y[i]
                        + if i + 1 < n {
                            z.adv[i + 1] * y[i + 1]
                        } else {
                            bl
                        }
                })
                .collect();
            (f, at, co, ad, eco)
        };
        for _ in 0..3 {
            let (_, at, co, ad, _) = act(&y);
            let mut r: Vec<_> = (0..n)
                .map(|i| old.y[i] - y[i] + dt * (at[i] + co[i] + ad[i]))
                .collect();
            r[ix] = sum(old.y.iter().zip(&y).map(|(a, b)| a - b))
                + dt * (sum(at.iter().copied()) + bl - z.adv[0] * y[0]);
            let dy = lu.solve(&r);
            for i in 0..n {
                y[i] += dy[i];
            }
        }
        let (f, at, _co, ad, eco) = act(&y);
        let end = fields(d, g, u, x, t, tdot, hs[2], &self.quad)?;
        let minimum = y
            .iter()
            .zip(&end.pref)
            .map(|(a, b)| a + b)
            .fold(f64::INFINITY, f64::min);
        if !(minimum > 0.) || y.iter().any(|v| !v.is_finite()) {
            return Err(format!("nonpositive central stock {minimum:e}"));
        }
        let mut out = vec![0.; 3 * NR * NO];
        let (mut gf, mut kin) = (0., 0.);
        for s in 0..3 {
            let v = blocks[s].end(
                f,
                &jstage[s],
                KBN * d.tr(old.u + s as f64 * dt / 2.),
                &mut out,
            );
            gf += v.0;
            kin += v.1;
        }
        let recoil = dt * eco * H * z.d / EV * d.scale;
        let owned = dt * kin;
        let (thermal, energy) = thermo(d, old, x, t, u, hs[1], recoil, owned);
        let dn = sum(y.iter().zip(&old.y).map(|(a, b)| a - b));
        let na = dt * sum(at.iter().copied());
        let nb = dt * (bl - z.adv[0] * y[0]);
        let nres = (dn - na - nb).abs()
            / (na.abs() + nb.abs() + sum(y.iter().zip(&old.y).map(|(a, b)| (a - b).abs())))
                .max(1e-300);
        let ea = dt * dot(&g.x, &at);
        let ed = dt * dot(&g.x, &ad);
        let ec = dt * eco;
        let eres = (sum((0..n).map(|i| g.x[i] * (y[i] - old.y[i]))) - ea - ed - ec).abs()
            / (ea.abs() + ed.abs() + ec.abs()).max(1e-300);
        if nres > 1e-5 || eres > 1e-5 || !thermal.is_finite() {
            return Err(format!("ledger {nres:e} {eres:e}"));
        }
        Ok(Step {
            y,
            o: out,
            gas: x - old.x - dt * gf,
            thermal,
            energy,
            owned,
            recoil,
            nres,
            eres,
            minimum,
        })
    }
}
/// Actual prior accepted 16-step *source* comparison. Gas, geometry, incoming
/// moments and blue input fixed; rates, exterior Schur, graph and heat recomputed.
pub fn reference_audit() -> Result<Vec<[f64; 8]>> {
    let s = Solver::new(16, 561)?;
    let mut r = Reader::new(include_bytes!("../../../data/rec_autonomous/native16.bin"));
    let m = r.get() as usize;
    let n = r.get() as usize;
    assert_eq!(r.get() as usize, NR);
    let clock = r.take(m + 1);
    let mut out = vec![];
    for i in 0..m {
        let h = r.take(12);
        let a = r.take(3 * NR);
        let w = r.take(3 * NR);
        let aa = std::array::from_fn(|j| std::array::from_fn(|k| a[j * NR + k]));
        let ww = std::array::from_fn(|j| std::array::from_fn(|k| w[j * NR + k]));
        let j = r.take(9 * NR * NC);
        let yp = r.take(n);
        let y = r.take(n);
        let o = r.take(3 * NR * NO);
        let old = Gas {
            u: clock[i],
            x: h[0],
            t: h[2],
            y: yp,
        };
        let q = s.block(
            &old,
            clock[i + 1],
            h[1],
            h[3],
            [h[4], h[5], h[6]],
            &aa,
            &ww,
            &j,
            h[7],
        )?;
        out.push([
            rel(&q.y, &y),
            rel(&q.o, &o),
            (q.gas - h[8]).abs(),
            (q.thermal - 3000. * h[9]).abs(),
            (q.owned - h[10]).abs(),
            (q.recoil - h[11]).abs(),
            q.nres,
            q.eres,
        ]);
    }
    assert!(r.done());
    Ok(out)
}
fn run_model(
    span: f64,
    nprep: usize,
    mesh: usize,
    group: usize,
    prescribed: usize,
    post: usize,
    mut out: impl Write,
    finite: Option<usize>,
    graph: Option<&[u8]>,
) -> Result<()> {
    let mut s = Solver::new(mesh, group)?;
    if let Some(raw) = graph { s.g = Graph::from_binary(raw, group)?; }
    let d = &s.d;
    let g = Geometry::load();
    let u0 = d.u[0];
    if !(span > 0. && span <= 0.055 && nprep > 0 && prescribed <= nprep && post <= 16) {
        return Err("run domain".into());
    }
    let mut clock: Vec<_> = (0..nprep)
        .map(|i| u0 - span + span * i as f64 / nprep as f64)
        .collect();
    clock.extend_from_slice(&d.u[..=post]);
    let (x, t) = d.emla_init(clock[0])?;
    if let Some(n) = finite {
        s.d.finite = Some(super::atom::FiniteGrid::new(n)?);
    }
    let d = &s.d;
    let mut old = Gas {
        u: clock[0],
        x,
        t,
        y: vec![0.; group],
    };
    let mut hist = History::new(old.u);
    // For a prescribed-preparation comparator evolve local HMLA only, not a supplied history.
    let mut ex = x;
    let mut et = t;
    let mut work = 0usize;
    writeln!(out,"i,u,x,T,Tr,gas_res,thermal_K,energy_eV_H,recoil,owned,nres,eres,min_stock,stock_sum,history_repairs,work,mode").map_err(|e|e.to_string())?;
    writeln!(
        out,
        "0,{:.17e},{:.17e},{:.17e},{:.17e},0,0,0,0,0,0,0,0,0,0,0,initial",
        old.u,
        old.x,
        old.t,
        d.tr(old.u)
    )
    .map_err(|e| e.to_string())?;
    for (i, &u) in clock.iter().enumerate().skip(1) {
        let dt = u - old.u;
        let mid = (u + old.u) / 2.;
        let ts = [old.u, mid, u];
        let hs = [g.hubble(ts[0])?, g.hubble(ts[1])?, g.hubble(ts[2])?];
        let mut aa = [[0.; NR]; 3];
        let mut ww = aa;
        for k in 0..3 {
            (aa[k], ww[k]) = g.sample(ts[k])?;
        }
        let j = hist.moments(d, &g, u)?;
        let tr = d.tr(u);
        let trp = d.tr(old.u);
        let hh = d.hflrw(mid);
        // independent local HMLA comparator (implicit midpoint, exact damped deficit).
        let dp = 1. - et / trp;
        let mut xn = ex;
        for _ in 0..20 {
            let xm = (ex + xn) / 2.;
            let lam = 1. + COMPTON * d.tr(mid).powi(4) / hh * xm / (1. + d.init[7] + xm);
            let dm = dp * (-lam * dt / 2.).exp() + (-(-lam * dt / 2.).exp_m1()) / lam;
            let f = |v: f64| {
                d.emla_reference(mid, (ex + v) / 2., d.tr(mid) * (1. - dm), hh)
                    .map(|v0| v - ex - dt * v0)
            };
            let e = f(xn)?;
            if e.abs() < 5e-15 {
                break;
            }
            let ep = 1e-7;
            xn -= e / ((f(xn + ep)? - f(xn - ep)?) / (2. * ep));
        }
        let xm = (ex + xn) / 2.;
        let lam = 1. + COMPTON * d.tr(mid).powi(4) / hh * xm / (1. + d.init[7] + xm);
        let dn = dp * (-lam * dt).exp() + (-(-lam * dt).exp_m1()) / lam;
        ex = xn;
        et = tr * (1. - dn);
        let trial = |x: f64, t: f64| {
            let blue = hist.blue(d, &g, mid, 0.5 * (old.t + t))?;
            s.block(&old, u, x, t, hs, &aa, &ww, &j, blue)
        };
        let (x, t, z, mode) = if i <= prescribed {
            work += 1;
            (ex, et, trial(ex, et)?, "prescribed")
        } else {
            let mut x = old.x + dt * d.emla(old.u, old.x, old.t, hs[0])?;
            let mut t = old.t * tr / trp;
            let mut z = trial(x, t)?;
            work += 1;
            let mut ok = false;
            for _ in 0..24 {
                if z.gas.abs() < 1e-13 && z.thermal.abs() < 1.5e-8 && z.energy.abs() < 5e-14 {
                    ok = true;
                    break;
                }
                // transactional line search on the scaled nonlinear residual, with strict
                // canonical domain. No accepted thermal clipping.
                let e0 = (z.gas / 1e-6).abs().max((z.thermal / 0.01_f64).abs());
                let (dx, dtemp) = (-z.gas, -z.thermal);
                let mut accepted = None;
                for k in 0..10 {
                    let f = 0.5_f64.powi(k);
                    let xp = x + f * dx;
                    let tp = t + f * dtemp;
                    if !(0. < xp
                        && xp < 1.
                        && tp <= tr * if finite.is_some() { 1.002 } else { 1. }
                        && tp > 0.)
                    {
                        continue;
                    }
                    work += 1;
                    if let Ok(q) = trial(xp, tp) {
                        let e = (q.gas / 1e-6).abs().max((q.thermal / 0.01).abs());
                        if e < e0.max(1e-12) {
                            accepted = Some((xp, tp, q));
                            break;
                        }
                    }
                }
                match accepted {
                    Some((xp, tp, q)) => {
                        x = xp;
                        t = tp;
                        z = q;
                    }
                    None => break,
                }
            }
            if !ok {
                out.flush().map_err(|e| e.to_string())?;
                return Err(format!(
                    "live refusal i={i} u={u:.17e} x={x:.17e} T={t:.17e} Tr={tr:.17e} gas={:.8e} thermal={:.8e} energy={:.8e}",
                    z.gas, z.thermal, z.energy
                ));
            }
            (x, t, z, "live")
        };
        let (co, fix) = hist.reconstruct(d, u, &z.o)?;
        hist.repairs += fix;
        hist.edges.push(u);
        hist.cells.push(co);
        old = Gas { u, x, t, y: z.y };
        let vals = [
            u,
            x,
            t,
            tr,
            z.gas,
            z.thermal,
            z.energy,
            z.recoil,
            z.owned,
            z.nres,
            z.eres,
            z.minimum,
            sum(old.y.iter().copied()) * d.scale,
        ];
        write!(out, "{i}").map_err(|e| e.to_string())?;
        for v in vals {
            write!(out, ",{v:.17e}").map_err(|e| e.to_string())?;
        }
        writeln!(out, ",{},{work},{mode}", hist.repairs).map_err(|e| e.to_string())?;
        if i % 32 == 0 || i >= nprep {
            out.flush().map_err(|e| e.to_string())?;
            eprintln!(
                "i={i} x={x:.9} T={t:.9} mode={mode} repairs={} work={work}",
                hist.repairs
            );
        }
    }
    Ok(())
}

/// Diagnostic along the gas-root manifold of the first actual zero-departure
/// step. It is a finite scan, not a mathematical no-root proof.
pub fn start_scan(span: f64, nprep: usize, mesh: usize, group: usize) -> Result<Vec<[f64; 7]>> {
    let s = Solver::new(mesh, group)?;
    let d = &s.d;
    let g = Geometry::load();
    let l = d.u[0] - span;
    let r = l + span / nprep as f64;
    let m = (l + r) / 2.;
    let (x, t) = d.emla_init(l)?;
    let old = Gas {
        u: l,
        x,
        t,
        y: vec![0.; group],
    };
    let hist = History::new(l);
    let j = hist.moments(d, &g, r)?;
    let ts = [l, m, r];
    let hs = [g.hubble(l)?, g.hubble(m)?, g.hubble(r)?];
    let mut aa = [[0.; NR]; 3];
    let mut ww = aa;
    for i in 0..3 {
        (aa[i], ww[i]) = g.sample(ts[i])?;
    }
    let mut rows = Vec::new();
    for deficit in [
        1e-9, 1e-6, 1e-4, 0.001, 0.01, 0.03, 0.1, 0.3, 1., 3., 5., 10., 20., 30.,
    ] {
        let temp = d.tr(r) - deficit;
        let mut xn = x + (r - l) * d.emla(l, x, t, hs[0])?;
        let calc = |z: f64| {
            let blue = hist.blue(d, &g, m, (t + temp) / 2.)?;
            s.block(&old, r, z, temp, hs, &aa, &ww, &j, blue)
        };
        let mut q = calc(xn)?;
        for _ in 0..8 {
            if q.gas.abs() < 1e-13 {
                break;
            }
            let h = 1e-7;
            let der = (calc(xn + h)?.gas - calc(xn - h)?.gas) / (2. * h);
            xn -= q.gas / der;
            q = calc(xn)?;
        }
        rows.push([deficit, xn, q.gas, q.thermal, q.energy, q.owned, q.recoil]);
    }
    Ok(rows)
}

pub fn run(
    span: f64,
    nprep: usize,
    mesh: usize,
    group: usize,
    prescribed: usize,
    post: usize,
    out: impl Write,
) -> Result<()> {
    run_model(span, nprep, mesh, group, prescribed, post, out, None, None)
}
pub fn run_finite(
    span: f64,
    nprep: usize,
    mesh: usize,
    group: usize,
    n: usize,
    post: usize,
    out: impl Write,
) -> Result<()> {
    run_model(span, nprep, mesh, group, 0, post, out, Some(n), None)
}

/// Actual coupled local two-variable implicit tangent/transpose with fixed
/// previously prepared history, geometry and old photon stock.
/// Parameter eta multiplies the incident signed departure J and blue.
pub fn local_response_audit() -> Result<Vec<[f64; 10]>> {
    let s = Solver::new(16, 561)?;
    let mut r = Reader::new(include_bytes!("../../../data/rec_autonomous/native16.bin"));
    let m = r.get() as usize;
    let n = r.get() as usize;
    assert_eq!(r.get() as usize, NR);
    let clock = r.take(m + 1);
    let mut out = Vec::new();
    for i in 0..m {
        let h = r.take(12);
        let a = r.take(3 * NR);
        let w = r.take(3 * NR);
        let aa = std::array::from_fn(|j| std::array::from_fn(|k| a[j * NR + k]));
        let ww = std::array::from_fn(|j| std::array::from_fn(|k| w[j * NR + k]));
        let j = r.take(9 * NR * NC);
        let yp = r.take(n);
        let _ = r.take(n);
        let _ = r.take(3 * NR * NO);
        if i != 0 && i != m - 1 {
            continue;
        }
        let old = Gas {
            u: clock[i],
            x: h[0],
            t: h[2],
            y: yp,
        };
        let hs = [h[4], h[5], h[6]];
        let u = clock[i + 1];
        let xs = 1e-6;
        let ts = 1e-2;
        let f = |v: [f64; 2], eta: f64| -> Result<[f64; 2]> {
            let jj: Vec<_> = j.iter().map(|p| p * (1. + eta)).collect();
            let q = s.block(
                &old,
                u,
                h[1] + xs * v[0],
                h[3] + ts * v[1],
                hs,
                &aa,
                &ww,
                &jj,
                h[7] * (1. + eta),
            )?;
            Ok([q.gas / xs, q.thermal / ts])
        };
        let eps = 0.001;
        let col = |k: usize| -> Result<[f64; 2]> {
            let mut a = [0.; 2];
            a[k] = eps;
            let p = f(a, 0.)?;
            a[k] = -eps;
            let m = f(a, 0.)?;
            Ok(std::array::from_fn(|i| (p[i] - m[i]) / (2. * eps)))
        };
        let a = col(0)?;
        let b = col(1)?;
        let lu = Lu::new(vec![a[0], b[0], a[1], b[1]], 2)?;
        let p = f([0.; 2], eps)?;
        let q = f([0.; 2], -eps)?;
        let d: [f64; 2] = std::array::from_fn(|i| (p[i] - q[i]) / (2. * eps));
        let tangent = lu.solve(&[-d[0], -d[1]]);
        // receiver G is scaled linear combination, deliberately signed.
        let c = [1., -1.];
        let dual = lu.transpose(&c);
        let lhs = dot(&c, &tangent);
        let rhs = -dot(&dual, &d);
        let solve = |eta: f64| -> Result<[f64; 2]> {
            let mut v = [0.; 2];
            for _ in 0..8 {
                let z = f(v, eta)?;
                if z[0].abs() < 1e-8 && z[1].abs() < 2e-9 {
                    return Ok(v);
                }
                let dv = lu.solve(&[-z[0], -z[1]]);
                for k in 0..2 {
                    v[k] += dv[k];
                }
            }
            Err("local implicit response root".into())
        };
        for e in [0.01, 0.005] {
            let p = solve(e)?;
            let q = solve(-e)?;
            let fd: Vec<_> = (0..2).map(|i| (p[i] - q[i]) / (2. * e)).collect();
            out.push([
                i as f64 + 1.,
                e,
                tangent[0] * xs,
                tangent[1] * ts,
                fd[0] * xs,
                fd[1] * ts,
                (lhs - rhs).abs(),
                rel(&fd, &tangent),
                lhs,
                dot(&c, &fd),
            ]);
        }
    }
    assert!(r.done());
    Ok(out)
}

/// BASS receiver: the same autonomous equations with a separately qualified
/// positive conductance graph, or the exact original graph when None.
pub fn run_graph(span:f64,nprep:usize,mesh:usize,group:usize,prescribed:usize,post:usize,out:impl Write,finite:Option<usize>,graph:Option<&[u8]>)->Result<()> {
    run_model(span,nprep,mesh,group,prescribed,post,out,finite,graph)
}
/// Convert an accepted source history to optical coefficients using the
/// same geometry and hydrogen density as the native owner, not a different H.
pub fn optical_points(u_x:&[(f64,f64)])->Result<Vec<[f64;3]>> {
    let d=Inputs::load();let g=Geometry::load();
    u_x.iter().map(|&(u,x)|{
        let h=g.hubble(u)?;
        let ne=d.nh(u)*x;
        if !(h>0. && x>=0. && x<=1.) {return Err("optical domain".into())}
        Ok([(-u).exp()-1.,ne*6.6524587321e-29*299792458./h,h])
    }).collect()
}
