//! Read-only, source-qualified actual REI histories. Normal-frame
//! Thomson optical depth on the REI own finite a=[1/21,1/5] interval.
//! Signed differences accumulated before the exponential, not by
//! subtracting two full visibility solutions. No extrapolation/splice.
use crate::{
    math::{read_f64, sum, PI},
    Result,
};
const C: f64 = 299792458.;
const SIG: f64 = 6.6524587321e-29;
const G: f64 = 6.67430e-11;
const MP: f64 = 1.67262192595e-27;
const H0: f64 = 67.4e3 / 3.0856775814913673e22;
const A0: f64 = 1. / 21.;
const A1: f64 = 0.2;
pub fn nh0() -> f64 {
    3. * H0 * H0 / (8. * PI * G) * (0.0224 / 0.674_f64.powi(2)) * (1. - 0.2454) / MP
}
fn h(a: f64, plus: bool) -> f64 {
    let hf = |a: f64| H0 * (0.315 / a.powi(3) + 9.2e-5 / a.powi(4) + 1. - 0.315 - 9.2e-5).sqrt();
    let s = 0.01 * hf(A0) * (A0 / a).powi(3);
    if plus {
        hf(a).hypot(s)
    } else {
        hf(a)
    }
}
#[derive(Clone, Copy, Debug)]
pub struct Ion {
    pub a: f64,
    pub t: f64,
    pub xe: f64,
    pub tb: f64,
    pub tau: f64,
}
pub fn rei(plus: bool) -> Result<Vec<Ion>> {
    let b: &[u8] = if plus {
        include_bytes!("../data/receivers/rei_plus.bin")
    } else {
        include_bytes!("../data/receivers/rei_zero.bin")
    };
    let raw = read_f64(b);
    let out: Vec<_> = raw
        .chunks_exact(5)
        .map(|p| Ion {
            a: p[0],
            t: p[1],
            xe: p[2],
            tb: p[3],
            tau: p[4],
        })
        .collect();
    if out.len() != 8193
        || out.iter().any(|p| {
            !p.a.is_finite()
                || !p.t.is_finite()
                || !p.xe.is_finite()
                || p.xe < 0.
                || !p.tb.is_finite()
                || p.tb <= 0.
                || !p.tau.is_finite()
        })
        || out.windows(2).any(|p| p[0].a >= p[1].a || p[0].t >= p[1].t)
        || out.first().unwrap().a != A0
        || out.last().unwrap().a != A1
    {
        return Err("REI source domain".into());
    }
    Ok(out)
}
fn rate(p: Ion, plus: bool) -> f64 {
    C * SIG * nh0() * p.xe / (p.a.powi(3) * h(p.a, plus))
}
fn signed_rate(a: Ion, b: Ion) -> f64 {
    // H1=hypot(H0,s). Rationalize H0/H1-1; avoid cancellation.
    let h0 = h(a.a, false);
    let h1 = h(a.a, true);
    let s = 0.01 * h(A0, false) * (A0 / a.a).powi(3);
    let dhr = -s * s / (h1 * (h0 + h1));
    C * SIG * nh0() / a.a.powi(3) / h0 * ((b.xe - a.xe) + b.xe * dhr)
}
#[derive(Clone, Copy, Debug)]
pub struct Sample {
    pub a: f64,
    pub k0: f64,
    pub dk: f64,
    pub tau0: f64,
    pub dtau: f64,
    pub g0: f64,
    pub dg: f64,
    pub direct: f64,
}
pub fn signed_visibility(stride: usize) -> Result<(Vec<Sample>, [f64; 6])> {
    let z = rei(false)?;
    let p = rei(true)?;
    if stride == 0 || 8192 % stride != 0 {
        return Err("stride must divide 8192".into());
    }
    if z.iter().zip(&p).any(|(a, b)| a.a != b.a) {
        return Err("pair grid mismatch".into());
    }
    let k0: Vec<_> = z.iter().step_by(stride).map(|&x| rate(x, false)).collect();
    let k1: Vec<_> = p.iter().step_by(stride).map(|&x| rate(x, true)).collect();
    let dk: Vec<_> = z
        .iter()
        .zip(&p)
        .step_by(stride)
        .map(|(&a, &b)| signed_rate(a, b))
        .collect();
    let a: Vec<_> = z.iter().step_by(stride).map(|p| p.a).collect();
    let n = a.len();
    let mut tau0 = vec![0.; n];
    let mut tau1 = vec![0.; n];
    let mut dtau = vec![0.; n];
    for i in (0..n - 1).rev() {
        let du = (a[i + 1] / a[i]).ln();
        tau0[i] = tau0[i + 1] + 0.5 * du * (k0[i] + k0[i + 1]);
        tau1[i] = tau1[i + 1] + 0.5 * du * (k1[i] + k1[i + 1]);
        dtau[i] = dtau[i + 1] + 0.5 * du * (dk[i] + dk[i + 1]);
    }
    let mut rows = vec![];
    let mut err = 0_f64;
    for i in 0..n {
        let g0 = k0[i] * (-tau0[i]).exp();
        let dg = (-tau0[i]).exp() * (dk[i] + k1[i] * (-dtau[i]).exp_m1());
        let direct = k1[i] * (-tau1[i]).exp() - g0;
        err = err.max((dg - direct).abs());
        rows.push(Sample {
            a: a[i],
            k0: k0[i],
            dk: dk[i],
            tau0: tau0[i],
            dtau: dtau[i],
            g0,
            dg,
            direct,
        });
    }
    let time_check = |x: &[Ion]| {
        sum(x.windows(2).map(|p| {
            0.5 * (p[1].t - p[0].t)
                * C
                * SIG
                * nh0()
                * (p[0].xe / p[0].a.powi(3) + p[1].xe / p[1].a.powi(3))
        }))
    };
    let r0 = time_check(&z);
    let r1 = time_check(&p);
    let integrated = sum(rows
        .windows(2)
        .map(|p| 0.5 * (p[1].a / p[0].a).ln() * (p[0].dg + p[1].dg)));
    let target = (-tau0[0]).exp() * -(-dtau[0]).exp_m1();
    Ok((
        rows,
        [
            r0 - z.last().unwrap().tau,
            r1 - p.last().unwrap().tau,
            err,
            integrated - target,
            tau0[0],
            dtau[0],
        ],
    ))
}
