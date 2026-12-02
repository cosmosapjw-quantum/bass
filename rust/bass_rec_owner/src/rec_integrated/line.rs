//! Two research routes: source-factor replay of actual C4BC, and a distinct
//! finite-n QSS hydrogen + scalar Lyman-alpha + reciprocal scattering model.
//! The latter does NOT replace the native 313-population exterior/2gamma owner.
use super::{
    atom::{Atom, EH, Rates, a21},
    material,
    math::*,
};
pub struct Reader {
    v: Vec<f64>,
    i: usize,
}
impl Reader {
    pub fn new(b: &[u8]) -> Self {
        Self {
            v: read_f64(b),
            i: 0,
        }
    }
    pub fn take(&mut self, n: usize) -> Vec<f64> {
        let v = self.v[self.i..self.i + n].to_vec();
        self.i += n;
        v
    }
    pub fn get(&mut self) -> f64 {
        self.take(1)[0]
    }
    pub fn done(&self) -> bool {
        self.i == self.v.len()
    }
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    sum(a.iter().zip(b).map(|(a, b)| a * b))
}
fn rel(a: &[f64], b: &[f64]) -> f64 {
    sum(a.iter().zip(b).map(|(a, b)| (a - b).powi(2))).sqrt()
        / sum(b.iter().map(|x| x * x)).sqrt().max(1e-300)
}
fn matvec(a: &[f64], b: &[f64]) -> Vec<f64> {
    a.chunks_exact(b.len()).map(|r| dot(r, b)).collect()
}
/// 13 native accepted steps. Reassemble actual M and rhs from physical factors,
/// independently factor/solve/transpose; gas/history fixed, not nonlinear replay.
pub fn replay() -> Result<Vec<[f64; 5]>, String> {
    let mut f = Reader::new(include_bytes!(
        "../../data/rec_integrated/native_replay.bin"
    ));
    let m = f.get() as usize;
    let n = f.get() as usize;
    let mut out = vec![];
    for _ in 0..m {
        let h = f.take(16);
        let dt = h[0];
        let ix = h[1] as usize;
        let scale = h[2];
        let bl = h[3];
        let c = f.take(n * n);
        let pi = f.take(n);
        let adv = f.take(n);
        let p = f.take(n * 9);
        let v = f.take(9 * n);
        let f0 = f.take(9);
        let f1 = f.take(81);
        let ar = f.take(n);
        let yp = f.take(n);
        let exact = f.take(n);
        let mut l = vec![0.; n * n];
        let mut u = vec![0.; n * 9];
        for i in 0..n {
            for k in 0..9 {
                u[i * 9 + k] = sum((0..9).map(|j| p[i * 9 + j] * f1[j * 9 + k])) / scale;
            }
        }
        let mut acol = vec![0.; n];
        let mut rhs = vec![0.; n];
        for i in 0..n {
            for j in 0..n {
                l[i * n + j] = c[i * n + j] / pi[j];
            }
        }
        for j in 0..n {
            l[j * n + j] = -sum((0..n).map(|i| l[i * n + j]));
        }
        for j in 0..n {
            l[j * n + j] -= adv[j];
            if j > 0 {
                l[(j - 1) * n + j] += adv[j];
            }
        }
        for i in 0..n {
            for j in 0..n {
                let a = sum((0..9).map(|k| u[i * 9 + k] * v[k * n + j]));
                l[i * n + j] += a;
                acol[j] += a;
            }
            rhs[i] = yp[i]
                + dt * (sum((0..n).map(|j| c[i * n + j] * (ar[j] - ar[i])))
                    + dot(&p[i * 9..(i + 1) * 9], &f0) / scale
                    + if i == n - 1 { bl } else { 0. });
        }
        for i in 0..n {
            for j in 0..n {
                l[i * n + j] = -dt * l[i * n + j] + if i == j { 1. } else { 0. }
            }
        }
        for j in 0..n {
            l[ix * n + j] = 1. - dt * acol[j] + if j == 0 { dt * adv[0] } else { 0. }
        }
        rhs[ix] = sum(yp.iter().copied()) + dt * (sum(f0.iter().copied()) / scale + bl);
        let lu = Lu::new(l.clone(), n)?;
        let mut y = lu.solve(&rhs);
        // Flux form residual; avoid ill-conditioned matrix subtraction.
        for _ in 0..3 {
            let ff = matvec(&v, &y);
            let g: Vec<_> = matvec(&f1, &ff)
                .iter()
                .zip(&f0)
                .map(|(a, b)| a + b)
                .collect();
            let a: Vec<_> = p.chunks_exact(9).map(|r| dot(r, &g) / scale).collect();
            let ac: Vec<_> = ar
                .iter()
                .zip(&y)
                .zip(&pi)
                .map(|((a, b), p)| a + b / p)
                .collect();
            let mut rr = vec![0.; n];
            for i in 0..n {
                let co = sum((0..n).map(|j| c[i * n + j] * (ac[j] - ac[i])));
                let ad = -adv[i] * y[i] + if i + 1 < n { adv[i + 1] * y[i + 1] } else { bl };
                rr[i] = yp[i] - y[i] + dt * (co + ad + a[i]);
            }
            rr[ix] = sum(yp.iter().zip(&y).map(|(a, b)| a - b))
                + dt * (sum(a.iter().copied()) + bl - adv[0] * y[0]);
            let z = lu.solve(&rr);
            for i in 0..n {
                y[i] += z[i];
            }
        }
        let err = rel(&y, &exact);
        if err > 1e-7 {
            return Err(format!("native replay relative {err}"));
        }
        let x: Vec<_> = (0..n).map(|j| (j as f64 * 0.713).sin()).collect();
        let b: Vec<_> = (0..n).map(|j| (j as f64 * 0.369).cos()).collect();
        let a = dot(&lu.solve(&x), &b);
        let bb = dot(&x, &lu.transpose(&b));
        let adj = (a - bb).abs() / a.abs().max(bb.abs()).max(1e-300);
        let th = thermal(
            h[4], h[5], h[6], h[7], dt, h[8], h[9], h[10], h[11], h[12], h[13], h[14],
        );
        if adj > 1e-7
            || th.identity_defect.abs() > 1e-12
            || (th.energy_residual - h[15]).abs() > 1e-12
        {
            return Err(format!("replay audit {adj} {:?}", th));
        }
        out.push([
            err,
            adj,
            th.temperature_residual_k,
            th.energy_residual,
            th.identity_defect,
        ]);
    }
    assert!(f.done());
    Ok(out)
}
#[derive(Clone)]
pub struct Graph {
    pub x: Vec<f64>,
    pub ts: Vec<f64>,
    pub nu0: f64,
    pub coef: f64,
    pub faces: Vec<f64>,
    k: Vec<Vec<f64>>,
}
impl Graph {
    pub fn new(mesh: usize, group: usize) -> Result<Self, String> {
        let raw = match mesh {
            8 => include_bytes!("../../data/rec_integrated/graphs8.bin").as_slice(),
            16 => include_bytes!("../../data/rec_integrated/graphs16.bin").as_slice(),
            _ => return Err("mesh".into()),
        };
        Self::from_binary(raw, group)
    }
    pub(crate) fn from_binary(raw: &[u8], group: usize) -> Result<Self, String> {
        let mut f = Reader::new(raw);
        let m = f.get() as usize;
        let n = f.get() as usize;
        let xs = f.take(n);
        if group == 0 || group > n {
            return Err("groups".into());
        }
        let g = group;
        // Positive cell union (no spectral extrapolation). Frequency group centroid
        // is volume-weighted on the original Voronoi cells, edges remain fixed.
        let mut oldface = vec![xs[0]];
        for i in 1..n {
            oldface.push(0.5 * (xs[i - 1] + xs[i]))
        }
        oldface.push(xs[n - 1]);
        let ids: Vec<_> = (0..n).map(|i| i * g / n).collect();
        let mut vol = vec![0.; g];
        let mut x = vec![0.; g];
        for i in 0..n {
            let w = oldface[i + 1] - oldface[i];
            vol[ids[i]] += w;
            x[ids[i]] += w * xs[i];
        }
        for i in 0..g {
            x[i] /= vol[i]
        }
        let mut faces = vec![oldface[0]];
        for i in 1..n {
            if ids[i] != ids[i - 1] {
                faces.push(oldface[i]);
            }
        }
        faces.push(oldface[n]);
        assert_eq!(faces.len(), g + 1);
        let mut ts = vec![];
        let mut k = vec![];
        let (mut nu0, mut coef) = (0., 0.);
        for _ in 0..m {
            let t = f.get();
            let nu = f.get();
            let d = f.get();
            if ts.is_empty() {
                nu0 = nu;
                coef = d / t.sqrt()
            } else {
                assert_eq!(nu, nu0);
                assert!((d / t.sqrt() / coef - 1.).abs() < 1e-12)
            }
            ts.push(t);
            let a = f.take(n * n);
            let mut b = vec![0.; g * g];
            for i in 0..n {
                for j in i + 1..n {
                    assert!(a[i * n + j] >= 0. && a[i * n + j] == a[j * n + i]);
                    let ii = ids[i];
                    let jj = ids[j];
                    if ii != jj {
                        b[ii * g + jj] += a[i * n + j];
                    }
                }
            }
            for i in 0..g {
                for j in i + 1..g {
                    b[j * g + i] = b[i * g + j]
                }
            }
            k.push(b);
        }
        assert!(f.done());
        Ok(Self {
            x,
            ts,
            nu0,
            coef,
            faces,
            k,
        })
    }
    pub fn conductance(&self, t: f64) -> Result<Vec<f64>, String> {
        if !t.is_finite() || t < self.ts[0] || t > *self.ts.last().unwrap() {
            return Err(format!(
                "graph temperature {t} outside [{},{}]",
                self.ts[0],
                self.ts.last().unwrap()
            ));
        }
        let i = self
            .ts
            .partition_point(|v| *v < t)
            .saturating_sub(1)
            .min(self.ts.len() - 2);
        let f = (t - self.ts[i]) / (self.ts[i + 1] - self.ts[i]);
        Ok(self.k[i]
            .iter()
            .zip(&self.k[i + 1])
            .map(|(a, b)| a * (1. - f) + b * f)
            .collect())
    }
}
#[derive(Clone)]
pub struct RateGrid {
    ts: Vec<f64>,
    r: Vec<[Rates; 3]>,
}
impl RateGrid {
    pub fn new(n: usize) -> Result<Self, String> {
        let a = Atom::new(n)?;
        let mut ts: Vec<_> = (0..=23).map(|i| 2980. + 10. * i as f64).collect();
        ts.extend((1..=24).map(|i| 3210. + 50. * i as f64));
        let mut r = vec![];
        for &t in &ts {
            let z = a.rates(t, t, 128)?;
            r.push(if t <= 3210. {
                [a.rates(t * 0.998, t, 128)?, z, a.rates(t * 1.002, t, 128)?]
            } else {
                [z, z, z]
            });
        }
        Ok(Self { ts, r })
    }
    pub fn at(&self, tm: f64, tr: f64) -> Result<Rates, String> {
        let r = tm / tr;
        if (tr > 3210. && tm != tr)
            || !(0.998..=1.002).contains(&r)
            || tr < self.ts[0]
            || tr > *self.ts.last().unwrap()
        {
            return Err(format!("native atom grid {tm} {tr} ratio {r}"));
        }
        let i = self
            .ts
            .partition_point(|t| *t < tr)
            .saturating_sub(1)
            .min(self.ts.len() - 2);
        let a = (tr - self.ts[i]) / (self.ts[i + 1] - self.ts[i]);
        let j = if r < 1. { 0 } else { 1 };
        let b = (r - [0.998, 1., 1.002][j]) / 0.002;
        let interp = |f: &dyn Fn(&Rates) -> f64| {
            let x = (1. - b) * f(&self.r[i][j]) + b * f(&self.r[i][j + 1]);
            let y = (1. - b) * f(&self.r[i + 1][j]) + b * f(&self.r[i + 1][j + 1]);
            (1. - a) * x + a * y
        };
        let mut z = self.r[i][1];
        for k in 0..2 {
            z.alpha[k] = interp(&|x| x.alpha[k]);
            z.alpha_eq[k] = interp(&|x| x.alpha_eq[k]);
            z.k[k] = interp(&|x| x.k[k]);
            z.k_eq[k] = interp(&|x| x.k_eq[k]);
            let sa = (2 * k + 1) as f64
                * (2. * PI * HBAR * HBAR / (super::atom::MU * KB_J * tr)).powf(1.5)
                * (EH / (8. * KB * tr)).exp();
            z.beta[k] = z.alpha_eq[k] / sa;
            z.beta_e[k] = z.k_eq[k] / sa;
        }
        z.ret = interp(&|x| x.ret);
        z.rps = interp(&|x| x.rps);
        Ok(z)
    }
}
pub const U0: f64 = -7.013015789639631;
const TR0: f64 = 2.7255;
const FHE: f64 = 0.245 / (0.755 * 3.97153);
fn bg(u: f64) -> (f64, f64, f64) {
    let tr = TR0 * (-u).exp();
    let a = (U0 - u).exp();
    let nh = 260164902.71003368 * a.powi(3);
    let h0 = 2.1842852410855023e-18;
    // Source physical densities; normalize H at actual splice, do not extend old BASS geometry.
    let h = |z: f64| {
        let a = (-z).exp();
        h0 * (0.31242079216478097 * a.powi(3)
            + 4.1578740068818545e-5 / 0.6735837_f64.powi(2) * a.powi(4)
            + 0.6874)
            .sqrt()
    };
    (tr, nh, h(u) * 5.214431336164313e-14 / h(U0))
}
fn saha(tr: f64, nh: f64) -> f64 {
    let s = (super::atom::MU * KB_J * tr / (2. * PI * HBAR * HBAR)).powf(1.5)
        * (-0.5 * EH / (KB * tr)).exp()
        / nh;
    2. / (1. + (1. + 4. / s).sqrt())
}
fn qss_sobolev(u: f64, x: f64, table: &RateGrid) -> Result<f64, String> {
    let (tr, nh, h) = bg(u);
    let z = table.at(tr, tr)?;
    let s = 1. - x;
    let b = (-3. * EH / (8. * KB * tr)).exp();
    let a = nh * x * x;
    let ly = 8. * PI * h / (nh * s * (C / (3. * EH / 8. * EV / H)).powi(3) * 3.);
    let d0 = z.beta[0] + 8.2206 + 3. * z.rps;
    let d1 = z.beta[1] + ly + z.rps;
    let det = d0 * d1 - 3. * z.rps * z.rps;
    let q0 = a * z.alpha[0] + 8.2206 * s * b;
    let q1 = a * z.alpha[1] + 3. * ly * s * b;
    let ys = (d1 * q0 + z.rps * q1) / det;
    let yp = (3. * z.rps * q0 + d0 * q1) / det;
    Ok((-a * (z.alpha[0] + z.alpha[1]) + z.beta[0] * ys + z.beta[1] * yp) / h)
}
/// Early gas initialization: integrate the independent finite-n Sobolev source
/// from the upper rate grid, with LTE hydrogen only at that earlier point.
fn initial_gas(u: f64, table: &RateGrid) -> Result<f64, String> {
    let start = -1601_f64.ln();
    if u < start {
        return Err("preparation initial epoch".into());
    }
    let (tr, nh, _) = bg(start);
    let mut x = saha(tr, nh);
    let n = ((u - start) / 2e-5).ceil().max(1.) as usize;
    let dt = (u - start) / n as f64;
    for i in 0..n {
        let t = start + (i as f64 + 0.5) * dt;
        let res = |v: f64| -> Result<f64, String> {
            Ok(v - x - dt * qss_sobolev(t, 0.5 * (x + v), table)?)
        };
        let (mut l, mut h) = (1e-14, 1. - 1e-14);
        if res(l)? > 0. || res(h)? < 0. {
            return Err("initial gas midpoint bracket".into());
        }
        for _ in 0..48 {
            let m = 0.5 * (l + h);
            if res(m)? > 0. { h = m } else { l = m }
        }
        x = 0.5 * (l + h);
    }

    Ok(x)
}
fn phase(g: &Graph, tm: f64, nh: f64) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let d = g.coef * tm.sqrt();
    let face = &g.faces;
    let n = g.x.len();
    let mut p = vec![];
    let mut pi = vec![];
    let mut phi = vec![];
    let q = gauss(12);
    for i in 0..n {
        let w = face[i + 1] - face[i];
        let m = 0.5 * (face[i + 1] + face[i]);
        p.push(
            8. * PI * g.nu0 * g.nu0 * d / C.powi(3) / nh
                * 0.5
                * w
                * sum(q.iter().map(|(z, v)| {
                    let x = m + 0.5 * w * z;
                    v * (1. + d * x / g.nu0).powi(2)
                })),
        );
        pi.push(
            0.5 * w
                * sum(q.iter().map(|(z, v)| {
                    let x = m + 0.5 * w * z;
                    v * (1. + d * x / g.nu0).powi(2) * (-H * d * x / (KB_J * tm)).exp()
                })),
        );
        // A positive core-only Doppler line profile, normalized over the owned window.
        phi.push(
            0.5 * w
                * sum(q
                    .iter()
                    .map(|(z, v)| v * (-(m + 0.5 * w * z).powi(2)).exp())),
        );
    }
    let s = sum(phi.iter().copied());
    for a in &mut phi {
        *a /= s
    }
    (p, pi, phi)
}
#[derive(Clone, Debug)]
pub struct State {
    pub u: f64,
    pub x: f64,
    pub t: f64,
    pub y: Vec<f64>,
}
#[derive(Clone, Debug)]
pub struct Step {
    pub state: State,
    pub number_res: f64,
    pub energy_res: f64,
    pub gas_res: f64,
    pub thermal: Thermal,
    pub recoil: f64,
    pub owned: f64,
    pub line_exchange: f64,
    pub atomic_ledger: f64,
    pub blue: f64,
    pub red: f64,
    pub calls: usize,
}
fn trial(g: &Graph, table: &RateGrid, old: &State, u: f64, x: f64, t: f64) -> Result<Step, String> {
    if !(0. < x && x < 1. && t > 0.) {
        return Err("gas candidate domain".into());
    }
    let dt = u - old.u;
    let mid = 0.5 * (u + old.u);
    let (tr, nh, hh) = bg(mid);
    let (tr0, _, _) = bg(old.u);
    let (tr1, _, _) = bg(u);
    let tm = 0.5 * (old.t + t);
    let xm = 0.5 * (old.x + x);
    let a = table.at(tm, tr)?;
    let n = g.x.len();
    let ground = 1. - xm;
    let c0 = g.conductance(tm)?;
    let c: Vec<_> = c0.iter().map(|v| v * nh * ground / hh).collect();
    let (p, pi, phi) = phase(g, tm, nh);
    let dn = g.coef * tm.sqrt();
    let ej = H * dn / EV;
    let face = &g.faces;
    let e21 = 3. * EH / 8.;
    let ar = 8.2206;
    let ly = a21();
    let bb = (-e21 / (KB * tr)).exp();
    let ca = nh * xm * xm;
    let ds = a.beta[0] + ar + 3. * a.rps;
    let sc = (ca * a.alpha[0] + ar * ground * bb) / ds;
    let eps0 = a.beta[1] + a.rps - 3. * a.rps * a.rps / ds;
    let dp = ly + eps0;
    let line_c = ca * a.alpha[1] + 3. * a.rps * sc;
    let abs: Vec<_> = (0..n)
        .map(|j| 3. * ly * ground * phi[j] * (ej * g.x[j] / (KB * tm)).exp() / (hh * p[j]))
        .collect();
    let speed = |z: f64| g.nu0 / dn + z * (1. + 0.5 * (t - old.t) / (dt * tm));
    let adv: Vec<_> = (0..n)
        .map(|j| {
            speed(face[j]) * (1. + dn * face[j] / g.nu0).powi(2) * 8. * PI * g.nu0 * g.nu0 * dn
                / C.powi(3)
                / nh
                / p[j]
        })
        .collect();
    if adv.iter().any(|x| *x <= 0. || !x.is_finite()) {
        return Err("nonmonotone redshift".into());
    }
    let blue = 8. * PI * g.nu0 * g.nu0 * dn / C.powi(3) / nh
        * speed(face[n])
        * (1. + dn * face[n] / g.nu0).powi(2)
        / ((H * (g.nu0 + dn * face[n]) / (KB_J * tr)).exp_m1());
    let mut l = vec![0.; n * n];
    let mut rhs = vec![0.; n];
    let mut source = vec![0.; n];
    let mut loss = vec![0.; n];
    for j in 0..n {
        loss[j] = abs[j] * eps0 / dp + if j == 0 { adv[0] } else { 0. };
        for i in 0..n {
            if i != j {
                l[i * n + j] = c[i * n + j] / pi[j]
                    + ly / dp * phi[i] * abs[j]
                    + if i + 1 == j { adv[j] } else { 0. }
            }
        }
        l[j * n + j] = -sum((0..n).map(|i| l[i * n + j])) - loss[j];
    }
    let ix = pi
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(b.1))
        .unwrap()
        .0;
    for i in 0..n {
        source[i] = ly / dp * line_c / hh * phi[i] + if i == n - 1 { blue } else { 0. };
        rhs[i] = old.y[i] + dt * source[i];
        for j in 0..n {
            l[i * n + j] = -dt * l[i * n + j] + if i == j { 1. } else { 0. }
        }
    }
    for j in 0..n {
        l[ix * n + j] = 1. + dt * loss[j];
    }
    rhs[ix] = sum(old.y.iter().copied()) + dt * sum(source.iter().copied());
    let lu = Lu::new(l, n)?;
    let mut y = lu.solve(&rhs);
    let act = |y: &[f64]| {
        let abs0 = dot(&abs, y);
        let em = ly / dp * (line_c / hh + abs0);
        let av: Vec<_> = y.iter().zip(&pi).map(|(a, b)| a / b).collect();
        let mut sco = vec![0.; n];
        let mut atom = vec![0.; n];
        let mut ad = vec![0.; n];
        for i in 0..n {
            sco[i] = sum((0..n).map(|j| c[i * n + j] * (av[j] - av[i])));
            atom[i] = em * phi[i] - abs[i] * y[i];
            ad[i] = -adv[i] * y[i]
                + if i + 1 < n {
                    adv[i + 1] * y[i + 1]
                } else {
                    blue
                };
        }
        (sco, atom, ad, abs0)
    };
    for _ in 0..3 {
        let (sc, at, ad, _) = act(&y);
        let mut rr: Vec<_> = (0..n)
            .map(|i| old.y[i] - y[i] + dt * (sc[i] + at[i] + ad[i]))
            .collect();
        rr[ix] = sum(old.y.iter().zip(&y).map(|(a, b)| a - b))
            + dt * (sum(source.iter().copied()) - dot(&loss, &y));
        let z = lu.solve(&rr);
        for i in 0..n {
            y[i] += z[i]
        }
    }
    if y.iter().any(|x| *x < 0. || !x.is_finite()) {
        return Err("native line positivity".into());
    }
    let (sc, at, ad, abs0) = act(&y);
    let nres = sum(y.iter().zip(&old.y).map(|(a, b)| a - b))
        - dt * (sum(source.iter().copied()) - dot(&loss, &y));
    let coe = dt * ej * dot(&g.x, &sc);
    let le = dt * ej * dot(&g.x, &at);
    let ee =
        ej * sum((0..n).map(|i| g.x[i] * (y[i] - old.y[i]))) - coe - le - dt * ej * dot(&g.x, &ad);
    let ppop = (line_c + hh * abs0) / dp;
    let spop = (ca * a.alpha[0] + ar * ground * bb + a.rps * ppop) / ds;
    let line = ly / dp * line_c / hh - eps0 / dp * abs0;
    let gasrate = -(line + ar * (spop - ground * bb) / hh);
    let direct = (-ca * (a.alpha[0] + a.alpha[1]) + a.beta[0] * spop + a.beta[1] * ppop) / hh;
    if (direct - gasrate).abs() > 1e-7 * direct.abs().max(1.) {
        return Err("atomic QSS ownership disagreement".into());
    }
    let qkin =
        dt / hh * (-ca * (a.k[0] + a.k[1]) + a.beta_e[0] * spop + a.beta_e[1] * ppop + ca * a.ret);
    let ff = material::free_free(tm, tr, 0., 256)?.0 * nh * xm * xm * dt / hh;
    let line_count = dt * line;
    let two_count = dt * ar * (spop - ground * bb) / hh;
    let capture_count = -dt * direct;
    let line_center = H * g.nu0 / EV;
    let extra = le + (line_center - e21) * line_count;
    let line_energy = line_center * line_count + le;
    // Binding reference is continuum ionization energy; non-line atomic photons
    // and 2gamma are external reservoirs, NOT another source in this line window.
    let reservoir = (0.5 * EH - e21) * capture_count - qkin + e21 * two_count;
    let atomic_ledger = 0.5 * EH * dt * direct + qkin - extra + line_energy + reservoir;
    let owned = qkin + ff - extra;
    let th = thermal(old.x, x, old.t, t, dt, tr0, tr1, tr, hh, coe, owned, FHE);
    let red = dt * adv[0] * y[0];
    Ok(Step {
        state: State { u, x, t, y },
        number_res: nres,
        energy_res: ee,
        gas_res: x - old.x - dt * gasrate,
        thermal: th,
        recoil: coe,
        owned,
        line_exchange: extra,
        atomic_ledger,
        blue: dt * blue,
        red,
        calls: 0,
    })
}
pub fn step(g: &Graph, table: &RateGrid, old: &State, u: f64) -> Result<Step, String> {
    let (tr, _, _) = bg(u);
    let (tr0, _, _) = bg(old.u);
    let (mut x, mut t) = (old.x, old.t * tr / tr0);
    let mut z = trial(g, table, old, u, x, t)?;
    // Damped fixed point with analytic frozen thermal propagator. Accepted residuals checked,
    // not merely iteration count. No forced temperature cap at T_r.
    for i in 0..30 {
        if z.gas_res.abs() < 5e-12 && z.thermal.temperature_residual_k.abs() < 5e-8 {
            // Diagnostic absolute per-H ledger checks, not production admission tolerances.
            if !(z.number_res.abs() < 1e-13
                && z.energy_res.abs() < 1e-10
                && z.atomic_ledger.abs() < 1e-10
                && z.thermal.energy_residual.abs() < 1e-10
                && z.thermal.identity_defect.abs() < 1e-12)
            {
                return Err("reduced line diagnostic ledger refusal".into());
            }
            z.calls = i + 1;
            return Ok(z);
        }
        x -= 0.85 * z.gas_res;
        t -= 0.85 * z.thermal.temperature_residual_k;
        z = trial(g, table, old, u, x, t)?;
    }
    Err(format!(
        "native coupled fixed point: dx={} dT={}",
        z.gas_res, z.thermal.temperature_residual_k
    ))
}
pub fn initial_state(g: &Graph, table: &RateGrid, span: f64) -> Result<State, String> {
    let u = U0 - span;
    let (tr, nh, hh) = bg(u);
    let x = initial_gas(u, table)?;
    let b = 4.914668e-22 * tr.powi(4) / hh * x / (1. + FHE + x);
    let tm = tr * b / (1. + b);
    let (phase, _, _) = phase(g, tm, nh);
    let d = g.coef * tm.sqrt();
    let y = phase
        .iter()
        .zip(&g.x)
        .map(|(v, z)| v / ((H * (g.nu0 + d * z) / (KB_J * tr)).exp_m1()))
        .collect();
    Ok(State { u, x, t: tm, y })
}
pub fn prepare(
    g: &Graph,
    table: &RateGrid,
    span: f64,
    steps: usize,
) -> Result<(State, Vec<Step>), String> {
    let initial = initial_state(g, table, span)?;
    let mut s = initial.clone();
    let mut out = vec![];
    for j in 1..=steps {
        let u = U0 - span * (1. - j as f64 / steps as f64);
        let z = step(g, table, &s, u)?;
        s = z.state.clone();
        out.push(z)
    }
    Ok((initial, out))
}
