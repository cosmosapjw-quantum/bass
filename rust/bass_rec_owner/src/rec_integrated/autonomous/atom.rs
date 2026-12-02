//! Direct port of original HyRec2012 log-table and split-domain affine atom.
//! Adjacent native diffusion only on the tested positive temperature domain.
use super::*;
#[derive(Clone, Copy)]
pub struct Rate {
    pub a: [f64; 2],
    pub eq: [f64; 2],
    pub d: [f64; 2],
    pub deq: [f64; 2],
    pub beta: [f64; 2],
    pub r: f64,
    pub ret: f64,
}
fn stencil(v: f64, lo: f64, hi: f64, n: usize) -> Result<(usize, [f64; 4], [f64; 4])> {
    if !v.is_finite() || v < lo || v > hi {
        return Err(format!("table domain {v} [{lo},{hi}]"));
    }
    let h = (hi - lo) / (n - 1) as f64;
    let t = (v - lo) / h;
    let i = (t.floor() as usize).clamp(1, n - 3);
    let f = t - i as f64;
    Ok((
        i,
        [
            f * (f - 1.) * (2. - f) / 6.,
            (1. + f) * (1. - f) * (2. - f) / 2.,
            (1. + f) * f * (2. - f) / 2.,
            (1. + f) * f * (f - 1.) / 6.,
        ],
        [
            (-3. * f * f + 6. * f - 2.) / (6. * h),
            (3. * f * f - 4. * f - 1.) / (2. * h),
            (-3. * f * f + 2. * f + 2.) / (2. * h),
            (3. * f * f - 1.) / (6. * h),
        ],
    ))
}
fn interp4(v: &[f64], w: [f64; 4]) -> f64 {
    v[0] * w[0] + v[1] * w[1] + v[2] * w[2] + v[3] * w[3]
}
impl Inputs {
    pub fn rate(&self, tr: f64, ratio: f64) -> Result<Rate> {
        if let Some(g) = &self.finite {
            return g.at(tr / KBN, ratio);
        }

        let (i, w, _) = stencil(tr.ln(), 0.004_f64.ln(), 0.4_f64.ln(), 100)?;
        let (j, v, d) = stencil(ratio, 0.1, 1., 40)?;
        let (_, ve, de) = stencil(1., 0.1, 1., 40)?;
        let mut z = Rate {
            a: [0.; 2],
            eq: [0.; 2],
            d: [0.; 2],
            deq: [0.; 2],
            beta: [0.; 2],
            r: interp4(&self.r[i - 1..i + 3], w).exp(),
            ret: 0.,
        };
        for k in 0..2 {
            let a = &self.alpha[k * 4000..(k + 1) * 4000];
            let t: [f64; 4] = std::array::from_fn(|s| {
                interp4(&a[(j - 1 + s) * 100 + i - 1..(j - 1 + s) * 100 + i + 3], w)
            });
            let te: [f64; 4] = std::array::from_fn(|s| {
                interp4(&a[(36 + s) * 100 + i - 1..(36 + s) * 100 + i + 3], w)
            });
            z.a[k] = interp4(&t, v).exp();
            z.eq[k] = interp4(&te, ve).exp();
            z.d[k] = z.a[k] * interp4(&t, d);
            z.deq[k] = z.eq[k] * interp4(&te, de);
            z.beta[k] =
                z.eq[k] * SAHA * tr.powf(1.5) * (-0.25 * EI / tr).exp() / (2 * k + 1) as f64;
        }
        Ok(z)
    }
    pub(super) fn emla(&self, u: f64, x: f64, t: f64, hh: f64) -> Result<f64> {
        self.emla_density(u, x, t, hh, self.nh(u))
    }
    pub(super) fn emla_reference(&self, u: f64, x: f64, t: f64, hh: f64) -> Result<f64> {
        self.emla_density(u, x, t, hh, self.init[6] * (-3. * u).exp())
    }
    fn emla_density(&self, u: f64, x: f64, t: f64, hh: f64, nh: f64) -> Result<f64> {
        let tr = self.tr(u);
        let r = self.rate(KBN * tr, t / tr)?;
        let nh = nh * 1e-6;
        let ly = LY * hh / (nh * (1. - x));
        let s = SAHA * (KBN * tr).powf(1.5) * (-EI / (KBN * tr)).exp() / nh;
        let [bs, bp] = r.beta;
        let rr = r.r;
        let den = (bs + 8.2206) * (bp + ly) + rr * (bs + 8.2206 + 3. * bp + 3. * ly);
        let cs = (8.2206 * (bp + rr + ly) + 3. * rr * ly) / den;
        let cp = (ly * (bs + 3. * rr + 8.2206) + rr * 8.2206) / den;
        Ok(-nh / hh
            * ((r.a[0] * x * x - r.eq[0] * s * (1. - x)) * cs
                + (r.a[1] * x * x - r.eq[1] * s * (1. - x)) * cp))
    }
    pub fn hflrw(&self, u: f64) -> f64 {
        // Canonical hmla Hubble normalization is 100 km/s/Mpc.
        let a = (-u).exp();
        3.2407792896393e-18
            * (self.init[2] * self.init[2] * self.init[3] * a.powi(3)
                + self.init[4] * a.powi(4)
                + self.init[5])
                .sqrt()
    }
    pub fn emla_init(&self, end: f64) -> Result<(f64, f64)> {
        let start = -1601_f64.ln();
        let n = ((end - start) / 2e-5).ceil() as usize;
        let h = (end - start) / n as f64;
        let mut x = self.init[0];
        let mut d = 1. - self.init[1] / self.tr(start);
        for j in 0..n {
            let u = start + h * (j as f64 + 0.5);
            let hh = self.hflrw(u);
            let tr = self.tr(u);
            let mut y = x;
            for _ in 0..40 {
                let xm = 0.5 * (x + y);
                let b = COMPTON * tr.powi(4) / hh * xm / (1. + self.init[7] + xm);
                let lam = 1. + b;
                let dm = d * (-lam * h / 2.).exp() + (-(-lam * h / 2.).exp_m1()) / lam;
                let f = |v: f64| {
                    self.emla_reference(u, 0.5 * (x + v), tr * (1. - dm), hh)
                        .map(|r| v - x - h * r)
                };
                let e = f(y)?;
                if e.abs() < 5e-15 {
                    break;
                }
                let eps = 1e-7_f64.min((1. - y) * 0.1).min(y * 0.1);
                let der = (f(y + eps)? - f(y - eps)?) / (2. * eps);
                y -= e / der;
                if !(0. < y && y < 1.) {
                    return Err("EMLA init domain".into());
                }
            }
            let xm = 0.5 * (x + y);
            let lam = 1. + COMPTON * tr.powi(4) / hh * xm / (1. + self.init[7] + xm);
            d = d * (-lam * h).exp() + (-(-lam * h).exp_m1()) / lam;
            x = y;
        }
        Ok((x, self.tr(end) * (1. - d)))
    }
}
fn esc(t: f64, original: bool) -> (f64, f64) {
    if original {
        if t <= 1e-6 {
            return (0.5 * t - t * t / 6., t - 0.5 * t * t);
        }
        let a = 1. - (-t).exp();
        return (1. - a / t, a);
    }
    let p = if t < 0.03 {
        t * (0.5 + t * (-1. / 6. + t * (1. / 24. + t * (-1. / 120. + t * (1. / 720. - t / 5040.)))))
    } else {
        1. + (-t).exp_m1() / t
    };
    (p, -(-t).exp_m1())
}
fn idx(j: usize) -> usize {
    if j < 40 { j + 100 } else { j + 99 }
}
fn fixed(j: usize) -> Option<usize> {
    if (136..144).contains(&j) {
        Some(j - 136)
    } else {
        None
    }
}
/// Affine in 9 interface occupations in units FS; 3 weak stage moments.
/// Z0 columns 0..3 and Z1 columns 3..12; extra column for eliminated real 2s.
pub struct Stage {
    pub f0: [f64; 9],
    pub f1: [[f64; 9]; 9],
    zv: Vec<[f64; 12]>,
    zs: [f64; 12],
    tvr: Vec<[f64; 2]>,
    lo: Vec<f64>,
    hi: Vec<f64>,
    gamma: Vec<f64>,
    source: f64,
    kin_loss: f64,
    kin_gain: [f64; 2],
    beta: [f64; 2],
    survive: Vec<f64>,
    ms: [f64; 3],
    x1: f64,
    hh: f64,
}
impl Stage {
    pub fn new(
        d: &Inputs,
        u: f64,
        x: f64,
        t: f64,
        hh: f64,
        aa: &[f64],
        ww: &[f64],
        j: &[f64],
        stage: usize,
    ) -> Result<Self> {
        let tr = d.tr(u);
        let rt = KBN * tr;
        let rate = d.rate(rt, t / tr)?;
        let nh = d.nh(u) * 1e-6;
        let x1 = 1. - x;
        let ly = LY * hh / (nh * x1);
        let saha = SAHA * rt.powf(1.5) * (-EI / rt).exp() / nh;
        let ms = std::array::from_fn(|k| MASS[k][stage]);
        let e = std::array::from_fn::<_, 81, _>(|i| if i == 40 { E21 } else { d.e[idx(i)] });
        let pi = std::array::from_fn::<_, 81, _>(|i| {
            (-(e[i] - E21) / (KBN * t)).exp() * if i == 40 { 3. } else { 1. }
        });
        let b = std::array::from_fn::<_, 81, _>(|i| {
            if i == 40 {
                0.
            } else {
                pi[i] * d.rates[idx(i)] * E21 * E21 * 2. * KBN * t / 0.93878299831e9
            }
        });
        let mut g = [0.; 80];
        g[0] = b[0];
        for i in 1..40 {
            g[i] = b[i] - g[i - 1];
        }
        g[79] = b[80];
        for i in (40..79).rev() {
            g[i] = b[i + 1] - g[i + 1];
        }
        if g.iter().any(|v| *v < 0. || !v.is_finite()) {
            return Err("native diffusion width2 required".into());
        }
        let mut qlo = [0.; 81];
        let mut qhi = [0.; 81];
        let mut qout = [0.; 81];
        for i in 0..80 {
            let x0 = (e[i] * EV / H - d.nu0) / (d.coef * t.sqrt());
            let x1 = (e[i + 1] * EV / H - d.nu0) / (d.coef * t.sqrt());
            // original geo_mask computes E*e/h, center included. central COM inside is removed.
            if x0 >= -21.25 && x0 <= 21.25 && x1 >= -21.25 && x1 <= 21.25 {
                continue;
            }
            let z = g[i] / (e[i + 1] - e[i]).powi(2);
            qlo[i + 1] = z / pi[i + 1];
            qhi[i] = z / pi[i];
            qout[i] += qhi[i];
            qout[i + 1] += qlo[i + 1];
        }
        let mut trv = vec![[0.; 2]; NV];
        let mut tvr = trv.clone();
        let mut lo = vec![0.; NV];
        let mut hi = lo.clone();
        let mut offdiag = lo.clone();
        let mut gamma = lo.clone();
        let mut vv = lo.clone();
        let mut a0 = vec![0.; NR * NV];
        let mut survive = a0.clone();
        for b in 0..NV {
            let en = d.e[b];
            let a = d.rates[NV + b] / ((en - E21) / rt).exp_m1().abs();
            let z = d.rates[2 * NV + b] * (-E32 / rt).exp()
                / 3.
                / ((en - E21 - E32) / rt).exp_m1().abs()
                + d.rates[3 * NV + b] * (-E42 / rt).exp()
                    / 3.
                    / ((en - E21 - E42) / rt).exp_m1().abs();
            tvr[b] = [-a, -z];
            let f = ((en - E21) / rt).exp();
            trv[b] = [-a * f, -3. * z * f];
        }
        let mut rr = [
            rate.beta[0]
                + 3. * rate.r
                + 3. * ly * (1.664786871919931 * (-E32 / rt).exp() + 1.953125 * (-E42 / rt).exp()),
            -rate.r,
            -3. * rate.r,
            rate.beta[1] + rate.r,
        ];
        rr[0] -= sum(tvr.iter().map(|v| v[0]));
        rr[3] -= sum(tvr.iter().map(|v| v[1]));
        rr[3] += qout[40];
        for b in 0..NV {
            if (100..180).contains(&b) {
                let i = if b < 140 { b - 100 } else { b - 99 };
                offdiag[b] = qout[i];
                if i > 0 && i != 41 {
                    lo[b] = -qhi[i - 1];
                }
                if i < 80 && i != 39 {
                    hi[b] = -qlo[i + 1];
                }
            }
            gamma[b] = -trv[b][0] - trv[b][1] + offdiag[b];
            let tau = gamma[b] * x1 * (HPC / d.e[b]).powi(3) * nh / (8. * PI * hh);
            let po = esc(tau, true).0;
            let orig = if tau > 0. {
                gamma[b] / po.max(f64::MIN_POSITIVE)
            } else {
                2. / (x1 * (HPC / d.e[b]).powi(3) * nh / (8. * PI * hh))
            };
            let gm = po * orig;
            let mut inv = 0.;
            for r in 0..NR {
                let (p, s) = esc(tau / aa[r], false);
                a0[r * NV + b] = p;
                survive[r * NV + b] = s;
                inv += ww[r] * (if gm > 0. { p / gm } else { 1. / (aa[r] * orig) });
            }
            vv[b] = 1. / inv;
        }
        // center adjacency updates AFTER gamma and original escape factors.
        tvr[139][1] -= qlo[40];
        trv[139][1] -= qhi[39];
        tvr[140][1] -= qhi[40];
        trv[140][1] -= qlo[41];
        let source = nh
            * (0..2)
                .map(|k| rate.a[k] * x * x - rate.eq[k] * saha * x1)
                .sum::<f64>();
        let sr =
            std::array::from_fn::<_, 2, _>(|k| nh * (rate.a[k] * x * x - rate.eq[k] * saha * x1));
        let ik = |k: usize, r: usize, c: usize| j[(k * NR + r) * NC + c];
        let mut rhs = vec![[0.; 13]; NV];
        let mut diag = vv.clone();
        for b in 0..NV {
            if let Some(k) = fixed(b) {
                diag[b] = 1.;
                lo[b] = 0.;
                hi[b] = 0.;
                rhs[b][3 + k] = x1 * FS;
                continue;
            }
            for k in 0..3 {
                rhs[b][k] =
                    vv[b] * x1 * sum((0..NR).map(|r| ww[r] * (1. - a0[r * NV + b]) * ik(k, r, b)));
            }
            rhs[b][11] = -tvr[b][1] * x1 * FS * 3.;
            rhs[b][12] = -tvr[b][0];
        }
        // Tridiagonal solve; fixed rows keep their known values, so adjacent external
        // rows include their contributions without duplicate source.
        for b in 1..NV {
            let f = lo[b] / diag[b - 1];
            diag[b] -= f * hi[b - 1];
            for k in 0..13 {
                rhs[b][k] -= f * rhs[b - 1][k];
            }
        }
        for b in (0..NV).rev() {
            if diag[b] <= 0. || !diag[b].is_finite() {
                return Err("external pivot".into());
            }
            for k in 0..13 {
                rhs[b][k] = (rhs[b][k]
                    - if b + 1 < NV {
                        hi[b] * rhs[b + 1][k]
                    } else {
                        0.
                    })
                    / diag[b];
            }
        }
        let den = rr[0] + sum((0..NV).map(|b| trv[b][0] * rhs[b][12]));
        if den <= 0. || !den.is_finite() {
            return Err("real 2s Schur".into());
        }
        let mut zs = [0.; 12];
        for k in 0..12 {
            let br = if k < 3 {
                ms[k] * sr[0]
                    + 3. * ly
                        * x1
                        * 1.664786871919931
                        * sum((0..NR).map(|r| ww[r] * aa[r] * ik(k, r, 312)))
            } else if k == 11 {
                -rr[1] * x1 * FS * 3.
            } else {
                0.
            };
            zs[k] = (br - sum((0..NV).map(|b| trv[b][0] * rhs[b][k]))) / den;
        }
        let zv: Vec<[f64; 12]> = rhs
            .iter()
            .map(|r| std::array::from_fn(|k| r[k] + r[12] * zs[k]))
            .collect();
        // restore off-diagonal native graph for output/action at fixed rows.
        let mut elo = vec![0.; NV];
        let mut ehi = elo.clone();
        for b in 100..180 {
            let i = if b < 140 { b - 100 } else { b - 99 };
            if i > 0 && i != 41 {
                elo[b] = -qhi[i - 1];
            }
            if i < 80 && i != 39 {
                ehi[b] = -qlo[i + 1];
            }
        }
        let action = |b: usize, k: usize| {
            let p = if k == 11 { x1 * FS * 3. } else { 0. };
            -tvr[b][0] * zs[k]
                - tvr[b][1] * p
                - (if b > 0 { elo[b] * zv[b - 1][k] } else { 0. })
                - (if b + 1 < NV {
                    ehi[b] * zv[b + 1][k]
                } else {
                    0.
                })
                - gamma[b] * zv[b][k]
        };
        let center = |k: usize| {
            (if k == 0 { ms[0] * sr[1] } else { 0. })
                - rr[2] * zs[k]
                - (if k == 11 { rr[3] * x1 * FS * 3. } else { 0. })
                - sum((0..NV).map(|b| trv[b][1] * zv[b][k]))
        };
        let f0 = std::array::from_fn(|i| {
            if i < 8 {
                action(136 + i, 0) / hh
            } else {
                center(0) / hh
            }
        });
        let f1 = std::array::from_fn(|i| {
            std::array::from_fn(|k| {
                ms[0]
                    * (if i < 8 {
                        action(136 + i, k + 3)
                    } else {
                        center(k + 3)
                    })
                    / hh
            })
        });
        let km =
            std::array::from_fn::<_, 2, _>(|k| KBN * t * (1.5 * rate.a[k] + (t / tr) * rate.d[k]));
        let ke = std::array::from_fn::<_, 2, _>(|k| rt * (1.5 * rate.eq[k] + rate.deq[k]));
        let kin_gain = std::array::from_fn(|k| rate.beta[k] * ke[k] / rate.eq[k]);
        let kin_loss = ms[0]
            * nh
            * (sum((0..2).map(|k| km[k] * x * x - ke[k] * saha * x1)) - x * x * rate.ret);
        Ok(Self {
            f0,
            f1,
            zv,
            zs,
            tvr,
            lo: elo,
            hi: ehi,
            gamma,
            source,
            kin_loss,
            kin_gain,
            beta: rate.beta,
            survive,
            ms,
            x1,
            hh,
        })
    }
    pub fn end(&self, f: [f64; 9], j: &[f64], rt: f64, out: &mut [f64]) -> (f64, f64) {
        let p = [
            self.ms[0] * 3. * self.x1 * FS * f[8],
            self.ms[1] * 3. * self.x1 * FS * f[8],
            self.ms[2] * 3. * self.x1 * FS * f[8],
        ];
        let s: [f64; 3] = std::array::from_fn(|k| self.zs[k] + self.ms[k] * dot(&self.zs[3..], &f));
        let vv: Vec<[f64; 3]> = self
            .zv
            .iter()
            .map(|v| std::array::from_fn(|k| v[k] + self.ms[k] * dot(&v[3..], &f)))
            .collect();
        for k in 0..3 {
            for b in 0..NV {
                let eq = if self.gamma[b] > 0. {
                    (-self.tvr[b][0] * s[k]
                        - self.tvr[b][1] * p[k]
                        - (if b > 0 { self.lo[b] * vv[b - 1][k] } else { 0. })
                        - (if b + 1 < NV {
                            self.hi[b] * vv[b + 1][k]
                        } else {
                            0.
                        }))
                        / (self.x1 * self.gamma[b])
                } else {
                    0.
                };
                for r in 0..NR {
                    let j = j[(k * NR + r) * NC + b];
                    let z = if let Some(i) = fixed(b) {
                        self.ms[k] * f[i] * FS
                    } else if self.gamma[b] == 0. {
                        j
                    } else {
                        j + (eq - j) * self.survive[r * NV + b]
                    };
                    out[(k * NR + r) * NO + b] += z / FS;
                }
            }
            for r in 0..NR {
                for (c, v) in [
                    p[k] / (3. * self.x1),
                    s[k] / self.x1 * (-E32 / rt).exp(),
                    s[k] / self.x1 * (-E42 / rt).exp(),
                ]
                .into_iter()
                .enumerate()
                {
                    out[(k * NR + r) * NO + 311 + c] += v / FS;
                }
            }
        }
        (
            (self.beta[0] * s[0] + self.beta[1] * p[0] - self.ms[0] * self.source) / self.hh,
            (self.kin_gain[0] * s[0] + self.kin_gain[1] * p[0] - self.kin_loss) / self.hh,
        )
    }
}

/// Independent finite-n hydrogen atom on a local two-sided temperature grid.
/// Actual microscopic finite-n successful capture and return heat; never
/// rescales alpha to the canonical table. Temperature interpolation and
/// finite-shell truncation remain separate model errors.
#[derive(Clone)]
pub struct FiniteGrid {
    ts: Vec<f64>,
    a: Vec<[crate::rec_integrated::atom::Rates; 3]>,
}
impl FiniteGrid {
    pub fn new(n: usize) -> Result<Self> {
        use crate::rec_integrated::atom::Atom;
        let atom = Atom::new(n)?;
        let ts: Vec<_> = (0..=12).map(|i| 2980. + 20. * i as f64).collect();
        let mut a = Vec::new();
        for &t in &ts {
            a.push([
                atom.rates(0.998 * t, t, 128)?,
                atom.rates(t, t, 128)?,
                atom.rates(1.002 * t, t, 128)?,
            ]);
        }
        Ok(Self { ts, a })
    }
    fn at(&self, t: f64, r: f64) -> Result<Rate> {
        if !(self.ts[0]..=*self.ts.last().unwrap()).contains(&t) || !(0.998..=1.002).contains(&r) {
            return Err(format!("finite shell table domain T={t} ratio={r}"));
        }
        let i = self
            .ts
            .partition_point(|v| *v <= t)
            .saturating_sub(1)
            .min(self.ts.len() - 2);
        let f = (t - self.ts[i]) / (self.ts[i + 1] - self.ts[i]);
        let j = usize::from(r >= 1.);
        let rs = [0.998, 1., 1.002];
        let h = rs[j + 1] - rs[j];
        let q = (r - rs[j]) / h;
        let mut out = Rate {
            a: [0.; 2],
            eq: [0.; 2],
            d: [0.; 2],
            deq: [0.; 2],
            beta: [0.; 2],
            r: 0.,
            ret: 0.,
        };
        for k in 0..2 {
            let endpoint = |p: usize, z: usize| {
                let a = self.a[p][z];
                let slope = (a.k[k] / (KB * self.ts[p] * rs[z] * a.alpha[k]) - 1.5) / rs[z];
                (a.alpha[k].ln(), slope)
            };
            let mix = |z: usize| {
                let a = endpoint(i, z);
                let b = endpoint(i + 1, z);
                ((1. - f) * a.0 + f * b.0, (1. - f) * a.1 + f * b.1)
            };
            let (v0, d0) = mix(j);
            let (v1, d1) = mix(j + 1);
            let (ve, de) = mix(1);
            let v = (2. * q.powi(3) - 3. * q * q + 1.) * v0
                + (q.powi(3) - 2. * q * q + q) * h * d0
                + (-2. * q.powi(3) + 3. * q * q) * v1
                + (q.powi(3) - q * q) * h * d1;
            let dv = (6. * q * q - 6. * q) * (v0 - v1) / h
                + (3. * q * q - 4. * q + 1.) * d0
                + (3. * q * q - 2. * q) * d1;
            out.a[k] = v.exp() * 1e6;
            out.eq[k] = ve.exp() * 1e6;
            out.d[k] = out.a[k] * dv;
            out.deq[k] = out.eq[k] * de;
            let tr = KBN * t;
            out.beta[k] =
                out.eq[k] * SAHA * tr.powf(1.5) * (-0.25 * EI / tr).exp() / (2 * k + 1) as f64;
        }
        out.r = (1. - f) * self.a[i][1].rps + f * self.a[i + 1][1].rps;
        let ret = |i: usize| (1. - q) * self.a[i][j].ret + q * self.a[i][j + 1].ret;
        out.ret = ((1. - f) * ret(i) + f * ret(i + 1)) * 1e6;
        Ok(out)
    }
}
