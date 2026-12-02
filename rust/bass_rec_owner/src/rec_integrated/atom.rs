//! Hydrogenic E1 Coulomb integrals and resolved QSS, including signed return heat.
//! The atomic input is generated in Rust; no canonical effective-alpha extrapolation.
//! n=2 interfaces; no continuum-lowering, l mixing, high-n plasma collisions or HeI excited levels.
use super::math::*;
pub const MU: f64 = 9.10442528891677e-31;
pub const A0: f64 = 5.2946540946024696e-11;
pub const EH: f64 = 27.196574528566515;
const TA: f64 = 2.420201692163619e-17;
const ALPHA: f64 = 0.0072973525643;
fn norm(n: usize, l: usize) -> f64 {
    ((2. / n as f64).ln() * 1.5 + 0.5 * (lnfac(n - l - 1) - (2. * n as f64).ln() - lnfac(n + l)))
        .exp()
}
/// Double-double terminating Pfaff polynomial and Laguerre coefficients.
/// The common phase is applied only after the cancellation-prone sum.
pub fn radial(n: usize, l: usize, ll: usize, e: f64) -> Result<f64, String> {
    if n == 0 || n > 64 || l >= n || l.abs_diff(ll) != 1 || !e.is_finite() || e <= 0. {
        return Err("radial domain".into());
    }
    let p = (2. * e / EH).sqrt();
    let inv = Dd::from(1.) / Dd::from(p);
    let nn = Dd::from(1.) / Dd::from(n as f64);
    let s = Cd(nn, p.into());
    let z = Cd::new(0., 2. * p) / Cd(-nn, p.into());
    let a = Cd(Dd::from((ll + 1) as f64), inv);
    let cc = 2 * ll + 2;
    let b0 = l + ll + 4;
    let mut v = Cd::new(1., 0.);
    let mut out = Cd::new(0., 0.);
    let inv_s = Cd::new(1., 0.) / s;
    let mut count = 0.;
    for j in 0..n - l {
        let b = b0 + j;
        let mmax = b - cc;
        let mut term = Cd::new(1., 0.);
        let mut poly = term;
        for m in 1..=mmax {
            let rat = Dd::from(-((mmax + 1 - m) as f64)) / Dd::from(((cc + m - 1) * m) as f64);
            term = term * (a + Cd::new((m - 1) as f64, 0.)) * z * Cd::real(rat);
            poly = poly + term;
        }
        let w = v * poly;
        out = out + w;
        count += w.0.v().hypot(w.1.v());
        if j + 1 < n - l {
            let rat = Dd::from(-(((n - l - 1 - j) * b) as f64)) * Dd::from(2.)
                / (Dd::from(n as f64) * Dd::from(((2 * l + 2 + j) * (j + 1)) as f64));
            v = v * inv_s * Cd::real(rat);
        }
    }
    let th = (n as f64 * p).atan();
    let ph = 2. * (ll + 1) as f64 * th;
    let out = out * inv_s.pow(b0) * Cd::new(ph.cos(), ph.sin());
    let eta = -1. / p;
    let lc = 0.5 * (2. * PI * eta / (2. * PI * eta).exp_m1()).ln() + ll as f64 * 2_f64.ln()
        - lnfac(2 * ll + 1)
        + (1..=ll).map(|q| (q as f64).hypot(eta).ln()).sum::<f64>();
    let lf = 0.5 * (2. / (PI * p)).ln()
        + lc
        + (ll + 1) as f64 * p.ln()
        + norm(n, l).ln()
        + l as f64 * (2. / n as f64).ln()
        + lnfac(n + l)
        - lnfac(n - l - 1)
        - lnfac(2 * l + 1)
        + lnfac(b0 - 1)
        - 2. * th / p;
    let f = lf.exp();
    let r = f * out.0.v();
    let i = f * out.1.v();
    // Phase witness; also reject catastrophic DD cancellation estimates.
    let bound = count * inv_s.0.v().hypot(inv_s.1.v()).powi(b0 as i32) * f.abs() * 1e-28;
    if !r.is_finite()
        || !i.is_finite()
        || i.abs() > 1e-7 * r.abs().max(1e-30)
        || bound > 1e-6 * r.abs().max(1e-30)
    {
        return Err(format!(
            "radial unresolved n={n} l={l} L={ll} E={e:.6e} phase={:.3e} bound={:.3e}",
            i.abs() / r.abs().max(1e-300),
            bound / r.abs().max(1e-300)
        ));
    }
    Ok(r)
}
pub fn sigma(n: usize, l: usize, e: f64) -> Result<f64, String> {
    let mut s = 0.;
    for ll in [l.checked_sub(1), Some(l + 1)].into_iter().flatten() {
        s += (l.max(ll) as f64) / ((2 * l + 1) as f64) * radial(n, l, ll, e)?.powi(2);
    }
    Ok(4. * PI * PI * ALPHA * A0 * A0 / 3. * (e / EH + 0.5 / (n * n) as f64) * s)
}
pub fn stobbe(e: f64) -> f64 {
    let p = (2. * e / EH).sqrt();
    512. * PI * PI * ALPHA * A0 * A0 / 3. * (-4. * p.atan() / p).exp()
        / ((1. + p * p).powi(4) * (-(-2. * PI / p).exp_m1()))
}
fn radial_b(n: usize, l: usize, r: f64) -> f64 {
    norm(n, l) * (2. * r / n as f64).powi(l as i32) * lag(n - l - 1, 2 * l + 1, 2. * r / n as f64)
}
pub fn a21() -> f64 {
    let d = 1.5;
    let dip = sum(laguerre(64).into_iter().map(|(x, w)| {
        let r = x / d;
        w * r.powi(3) * radial_b(2, 1, r) * radial_b(1, 0, r) / d
    }));
    4. / 3. * ALPHA.powi(3) / TA * (3_f64 / 8.).powi(3) / 3. * dip * dip
}
#[derive(Clone)]
pub struct Atom {
    pub nmax: usize,
    levels: Vec<(usize, usize)>,
    sp: Vec<(usize, usize, f64)>,
}
#[derive(Clone, Copy, Debug)]
pub struct Rates {
    pub alpha: [f64; 2],
    pub alpha_eq: [f64; 2],
    pub k: [f64; 2],
    pub k_eq: [f64; 2],
    pub beta: [f64; 2],
    pub beta_e: [f64; 2],
    pub rps: f64,
    pub ret: f64,
    pub gross: f64,
    pub partition: f64,
    pub db: f64,
}
impl Atom {
    pub fn new(nmax: usize) -> Result<Self, String> {
        if !(3..=48).contains(&nmax) {
            return Err("nmax domain".into());
        }
        let levels: Vec<_> = (2..=nmax)
            .flat_map(|n| (0..n).map(move |l| (n, l)))
            .collect();
        let rule = laguerre(64);
        let mut sp = vec![];
        for (j, &(n, l)) in levels.iter().enumerate() {
            for (i, &(m, ll)) in levels[..j].iter().enumerate() {
                if n <= m || l.abs_diff(ll) != 1 {
                    continue;
                }
                let d = 1. / n as f64 + 1. / m as f64;
                let dip = sum(rule.iter().map(|&(x, w)| {
                    let r = x / d;
                    w * r.powi(3) * radial_b(n, l, r) * radial_b(m, ll, r) / d
                }));
                let om = 0.5 / (m * m) as f64 - 0.5 / (n * n) as f64;
                sp.push((
                    i,
                    j,
                    4. / 3. * ALPHA.powi(3) / TA * om.powi(3) * (l.max(ll) as f64)
                        / (2 * l + 1) as f64
                        * dip
                        * dip,
                ));
            }
        }
        Ok(Self { nmax, levels, sp })
    }
    pub fn rates(&self, tm: f64, tr: f64, nq: usize) -> Result<Rates, String> {
        if !tm.is_finite()
            || !tr.is_finite()
            || tr <= 0.
            || tm <= 0.
            || !(0.9..=1.1).contains(&(tm / tr))
        {
            return Err("near-bath domain".into());
        }
        let t = KB * tr;
        let r = tm / tr;
        let rr = self.levels.len();
        let m = rr - 2;
        let mut rates = vec![0.; rr * rr];
        let mut saha = vec![];
        let mut ab = vec![];
        let rule = laguerre(nq);
        for &(n, l) in &self.levels {
            let chi = EH / (2 * n * n) as f64;
            let cr = (2 * l + 1) as f64 * (2. * PI * HBAR * HBAR / (MU * KB_J * tr)).powf(1.5);
            saha.push(cr * (chi / t).exp());
            let mut v = [0.; 6];
            for &(q, w) in &rule {
                let e = q * t;
                let nu = (chi + e) * EV / H;
                let wf = 8. * PI / (C * C) * nu * nu * sigma(n, l, e)? * EV
                    / H
                    / (-(-(chi + e) / t).exp_m1());
                let b = w * wf * t * (-chi / t).exp();
                let ae = w * wf * t * cr;
                let d = (-1.5 * r.ln() + q * ((r - 1.) / r)).exp_m1();
                v[0] += ae;
                v[1] += ae * e;
                v[2] += b;
                v[3] += b * e;
                v[4] += ae * d;
                v[5] += ae * d * e;
            }
            ab.push(v);
        }
        let mut db = 0_f64;
        for &(i, j, a) in &self.sp {
            let (ni, li) = self.levels[i];
            let (nj, lj) = self.levels[j];
            let de = EH * (0.5 / (ni * ni) as f64 - 0.5 / (nj * nj) as f64);
            let occ = 1. / (de / t).exp_m1();
            let down = a * (1. + occ);
            let up = a * (2 * lj + 1) as f64 / (2 * li + 1) as f64 * occ;
            rates[i * rr + j] = down;
            rates[j * rr + i] = up;
            let u = down * saha[j];
            let v = up * saha[i];
            db = db.max((u - v).abs() / u.abs().max(v.abs()).max(1e-300));
        }
        let mut mat = vec![0.; m * m];
        for j in 0..m {
            let jj = j + 2;
            let loss = ab[jj][2] + sum((0..rr).map(|i| rates[i * rr + jj]));
            for i in 0..m {
                mat[i * m + j] = -rates[(i + 2) * rr + jj];
            }
            mat[j * m + j] += loss;
        }
        let lu = Lu::new(mat, m)?;
        let mut u = vec![];
        for k in [0, 1, 4, 5] {
            u.push(lu.solve(&(2..rr).map(|i| ab[i][k]).collect::<Vec<_>>()));
        }
        for k in 0..2 {
            u.push(lu.solve(&(2..rr).map(|i| rates[i * rr + k]).collect::<Vec<_>>()));
        }
        let mut o = Rates {
            alpha: [0.; 2],
            alpha_eq: [0.; 2],
            k: [0.; 2],
            k_eq: [0.; 2],
            beta: [0.; 2],
            beta_e: [0.; 2],
            rps: 0.,
            ret: 0.,
            gross: 0.,
            partition: 0.,
            db,
        };
        for k in 0..2 {
            let rr0 = &rates[k * rr + 2..(k + 1) * rr];
            o.alpha_eq[k] = ab[k][0] + sum(rr0.iter().zip(&u[0]).map(|(a, b)| a * b));
            o.k_eq[k] = ab[k][1] + sum(rr0.iter().zip(&u[1]).map(|(a, b)| a * b));
            o.alpha[k] = o.alpha_eq[k] + ab[k][4] + sum(rr0.iter().zip(&u[2]).map(|(a, b)| a * b));
            o.k[k] = o.k_eq[k] + ab[k][5] + sum(rr0.iter().zip(&u[3]).map(|(a, b)| a * b));
            o.beta[k] = ab[k][2] + sum(ab[2..].iter().zip(&u[4 + k]).map(|(a, b)| a[2] * b));
            o.beta_e[k] = ab[k][3] + sum(ab[2..].iter().zip(&u[4 + k]).map(|(a, b)| a[3] * b));
            if (o.alpha_eq[k] / (saha[k] * o.beta[k]) - 1.).abs() > 2e-10
                || (o.k_eq[k] / (saha[k] * o.beta_e[k]) - 1.).abs() > 2e-10
            {
                return Err("LTE effective balance".into());
            }
        }
        o.rps = rates[1] + sum(rates[2..rr].iter().zip(&u[5]).map(|(a, b)| a * b));
        o.ret = sum((0..m).map(|j| ab[j + 2][3] * u[2][j] - ab[j + 2][2] * u[3][j]));
        o.gross = sum((0..m).map(|j| ab[j + 2][3] * u[0][j] + ab[j + 2][2] * u[1][j]));
        let p0 = lu.transpose(&rates[2..rr]);
        let p1 = lu.transpose(&rates[rr + 2..2 * rr]);
        let p2 = lu.transpose(&(2..rr).map(|j| ab[j][2]).collect::<Vec<_>>());
        for j in 0..m {
            if p0[j].min(p1[j]).min(p2[j]) < -1e-14 {
                return Err("negative QSS absorption probability".into());
            }
            o.partition = o.partition.max((p0[j] + p1[j] + p2[j] - 1.).abs());
        }
        if o.partition > 1e-10
            || db > 1e-10
            || o.alpha
                .iter()
                .chain(&o.k)
                .any(|x| !x.is_finite() || *x <= 0.)
            || !o.ret.is_finite()
        {
            return Err("atomic invariant".into());
        }
        Ok(o)
    }
}
