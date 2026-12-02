//! REI donor: Verner fit, H/He event ownership and van Hoof free-free spectral shape.
//! All public quantities use SI, with eV for energy. No imported REI runtime.
use super::atom::MU;
use super::math::*;
use std::sync::OnceLock;
pub const FIT: [f64; 3] = [13.60, 24.59, 54.42];
pub const BIND: [f64; 3] = [13.598434599702, 24.587389011, 54.41776];
pub fn verner(a: usize, e: f64) -> Result<f64, String> {
    if a >= 3 || !e.is_finite() || !(0.0..=50000.).contains(&e) {
        return Err("Verner domain".into());
    }
    let (e0, s, ya, p, yw, y0, y1): (f64, f64, f64, f64, f64, f64, f64) = match a {
        0 => (0.4298, 5.475e4, 32.88, 2.963, 0., 0., 0.),
        1 => (13.61, 949.2, 1.469, 3.188, 2.039, 0.4434, 2.136),
        _ => (1.720, 1.369e4, 32.88, 2.963, 0., 0., 0.),
    };
    if e < FIT[a] {
        return Ok(0.);
    }
    let x = e / e0 - y0;
    let y = x.hypot(y1);
    Ok(s * ((x - 1.).powi(2) + yw * yw)
        * y.powf(p / 2. - 5.5)
        * (1. + (y / ya).sqrt()).powf(-p)
        * 1e-22)
}
#[derive(Clone, Copy, Debug)]
pub struct Ground {
    pub alpha: f64,
    pub alpha_eq: f64,
    pub beta: f64,
    pub k: f64,
    pub k_eq: f64,
    pub beta_e: f64,
    pub saha: f64,
}
/// Milne ground channel with fit threshold as model energy zero. Binding
/// offset retained explicitly at event consumption. Not added to Case-B EMLA.
pub fn ground(a: usize, tm: f64, tr: f64, nq: usize) -> Result<Ground, String> {
    if a >= 3
        || !tm.is_finite()
        || !tr.is_finite()
        || tm <= 0.
        || tr <= 0.
        || !(0.9..=1.1).contains(&(tm / tr))
    {
        return Err("ground domain".into());
    }
    let chi = FIT[a];
    let t = KB * tr;
    let r = tm / tr;
    let mu = if a == 0 {
        MU
    } else {
        9.1093837139e-31 * 6.64647699e-27 / (9.1093837139e-31 + 6.64647699e-27)
    };
    let cr = [1., 0.25, 1.][a] * (2. * PI * HBAR * HBAR / (mu * KB_J * tr)).powf(1.5);
    let mut z = [0.; 6];
    for (q, w) in laguerre(nq) {
        let e = q * t;
        let nu = (chi + e) * EV / H;
        let v = w * t * 8. * PI / (C * C) * nu * nu * verner(a, chi + e)? * EV
            / H
            / (-(-(chi + e) / t).exp_m1());
        let ae = v * cr;
        let b = v * (-chi / t).exp();
        let da = ae * (-1.5 * r.ln() + q * (r - 1.) / r).exp_m1();
        z[0] += ae;
        z[1] += ae * e;
        z[2] += b;
        z[3] += b * e;
        z[4] += da;
        z[5] += da * e;
    }
    Ok(Ground {
        alpha: z[0] + z[4],
        alpha_eq: z[0],
        beta: z[2],
        k: z[1] + z[5],
        k_eq: z[1],
        beta_e: z[3],
        saha: cr * (chi / t).exp(),
    })
}
#[derive(Clone, Copy, Debug)]
pub struct Event {
    pub dhii: f64,
    pub dheii: f64,
    pub dheiii: f64,
    pub de: f64,
    pub heat: f64,
    pub binding: f64,
    pub radiation: f64,
}
/// Amount per H. For each consumed photon conserve its entire energy, including
/// the small offset between fit threshold and selected binding convention.
pub fn photo(a: usize, n: f64, e: f64) -> Result<Event, String> {
    if a >= 3 || !n.is_finite() || n < 0. || !e.is_finite() || e < FIT[a] {
        return Err("photo domain".into());
    }
    let d = match a {
        0 => [n, 0., 0.],
        1 => [0., n, 0.],
        _ => [0., -n, n],
    };
    Ok(Event {
        dhii: d[0],
        dheii: d[1],
        dheiii: d[2],
        de: n,
        heat: n * (e - BIND[a]),
        binding: n * BIND[a],
        radiation: -n * e,
    })
}
/// Source conflict in REI he_rct.rs deliberately preserved. No photon-energy
/// closure is inferred. Return event count and available binding release ONLY.
pub fn rct_nominal(
    k: usize,
    t: f64,
    nh: f64,
    x: f64,
    heiii_per_h: f64,
) -> Result<(f64, f64), String> {
    let (lo, hi, rate) = match k {
        0 => (1000., 1e7, 1e-20),
        1 => (200., 10000., 1.7e-19),
        _ => return Err("RCT source".into()),
    };
    if !(lo..=hi).contains(&t)
        || !nh.is_finite()
        || nh <= 0.
        || !(0.0..=1.).contains(&x)
        || !(0.0..=0.1).contains(&heiii_per_h)
    {
        return Err("RCT domain".into());
    }
    let j = nh * (1. - x) * heiii_per_h * rate;
    Ok((j, j * (BIND[2] - BIND[0])))
}
const GAUNT: &str = include_str!("../../data/rec_integrated/gauntff.dat");
static G: OnceLock<Vec<f64>> = OnceLock::new();
pub fn gaunt(g2: f64, u: f64) -> Result<f64, String> {
    if !g2.is_finite() || !u.is_finite() || g2 <= 0. || u <= 0. {
        return Err("gaunt domain".into());
    }
    let x = (g2.log10() + 6.) / 0.2;
    let y = (u.log10() + 16.) / 0.2;
    if !(0.0..=80.).contains(&x) || !(0.0..=145.).contains(&y) {
        return Err("gaunt support".into());
    }
    let t = G.get_or_init(|| {
        GAUNT
            .lines()
            .filter_map(|l| {
                let v = l.split('#').next()?.split_whitespace().collect::<Vec<_>>();
                if v.len() == 81 {
                    Some(
                        v.iter()
                            .map(|x| x.parse::<f64>().unwrap())
                            .collect::<Vec<_>>(),
                    )
                } else {
                    None
                }
            })
            .take(146)
            .flatten()
            .collect()
    });
    assert_eq!(t.len(), 81 * 146);
    let i = (x.floor() as usize).min(79);
    let j = (y.floor() as usize).min(144);
    let a = x - i as f64;
    let b = y - j as f64;
    Ok(
        (1. - b) * ((1. - a) * t[j * 81 + i] + a * t[j * 81 + i + 1])
            + b * ((1. - a) * t[(j + 1) * 81 + i] + a * t[(j + 1) * 81 + i + 1]),
    )
}
/// Integrated REI-normalized thermal free-free. Stable net integrand from
/// Kirchhoff, rather than subtracting two nearly equal gross rates.
pub fn free_free(tm: f64, tr: f64, z2frac: f64, n: usize) -> Result<(f64, f64), String> {
    if !(tm > 0. && tr > 0.)
        || !(0.9..=1.1).contains(&(tm / tr))
        || !(0.0..=1.).contains(&z2frac)
        || n < 16
        || n % 2 != 0
    {
        return Err("free-free domain".into());
    }
    let r = tm / tr;
    let g2 = 13.605693122994 / (KB * tm);
    let l0 = 1e-10_f64.ln();
    let dl = (60_f64.ln() - l0) / n as f64;
    let (mut a, mut e) = (0., 0.);
    for i in 0..=n {
        let u = (l0 + dl * i as f64).exp();
        let w = if i == 0 || i == n {
            1.
        } else if i % 2 == 0 {
            2.
        } else {
            4.
        };
        let g = (1. - z2frac) * gaunt(g2, u)? + z2frac * gaunt(4. * g2, u)?;
        let v = w * u * (-u).exp() * g;
        let net = (u * (1. - r)).exp_m1() / (-(-u * r).exp_m1());
        a += v * net;
        e += v;
    }
    let gross =
        1.43e-27 * (1.1 + 0.34 * (-(5.5 - tm.log10()).powi(2) / 3.).exp()) * tm.sqrt() * 1e-6
            / (EV * 1e7);
    Ok((gross * a / e, gross))
}
