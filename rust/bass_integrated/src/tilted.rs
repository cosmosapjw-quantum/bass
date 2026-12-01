//! Rust transcription of RKTE RKT_REFOUNDATION_03 moving_thomson.cpp.
//! Minkowski homogeneous cell, c=1, lab electron density time. Full Hermitian
//! 2x2 screens incl circular polarization; independently computed four-force.
use crate::{math::*, tensor::*, Result};
use std::io::Write;
type H = [f64; 4]; // (11,22,Re12,Im12)
type Four = [f64; 4];
#[derive(Clone)]
struct Cell {
    b: Vec<H>,
    n: Vec<H>,
    m: V,
}
#[derive(Clone, Copy)]
struct Geom {
    d: f64,
    e: V,
    f: V,
}
const MASS: f64 = 20.;
fn boost(r: &Ray, b: V, g: f64) -> Geom {
    let d = g * (1. - dot(&b, &r.n));
    let k = g * g / (g + 1.);
    let n = mul(add(r.n, mul(b, k * dot(&b, &r.n) - g)), 1. / d);
    let v = add(mul(b, k), mul(n, g));
    Geom {
        d,
        e: add(r.e, mul(v, dot(&b, &r.e))),
        f: add(r.f, mul(v, dot(&b, &r.f))),
    }
}
fn imag(e: V, f: V, v: f64) -> M {
    mscale(ma(outer(e, f), mscale(outer(f, e), -1.)), v)
}
fn moment(a: &[Ray], s: &Cell) -> [[f64; 4]; 4] {
    let mut t = [[0.; 4]; 4];
    for (r, b) in a.iter().zip(&s.b) {
        let p = [1., r.n[0], r.n[1], r.n[2]];
        let w = 0.5 * r.w * (b[0] + b[1]);
        for i in 0..4 {
            for j in 0..4 {
                t[i][j] += w * p[i] * p[j];
            }
        }
    }
    t
}
fn velocity(s: &Cell) -> (V, f64) {
    let g = (1. + dot(&s.m, &s.m) / MASS.powi(2)).sqrt();
    (mul(s.m, 1. / (MASS * g)), g)
}
fn initial(r: &[Ray], sign: f64) -> Cell {
    let mut b = vec![];
    let a = [[0., 0., 1.], [0., 0., 0.], [1., 0., 0.]];
    for r in r {
        let z = dot(&r.n, &mv(a, r.n)) / 2.;
        let q = pull(a, r.e, r.f);
        b.push([
            1. + sign * 0.2 * (q[0] + z),
            1. + sign * 0.2 * (q[1] + z),
            sign * 0.2 * q[2],
            -0.05,
        ]);
    }
    Cell {
        n: b.clone(),
        b,
        m: mul([0.4, 0., 0.3], MASS / 0.75f64.sqrt()),
    }
}
fn eval(r: &[Ray], s: &Cell) -> (Cell, [f64; 5]) {
    let (b, g) = velocity(s);
    let u = [g, g * b[0], g * b[1], g * b[2]];
    let uc = [-u[0], u[1], u[2], u[3]];
    let t = moment(r, s);
    let tu: Four = t.map(|row| dot(&row, &uc));
    let v = dot(&tu, &uc);
    let force: Four = std::array::from_fn(|i| -(tu[i] + v * u[i]) / g);
    let geom: Vec<_> = r.iter().map(|r| boost(r, b, g)).collect();
    let mut mb = [[0.; 3]; 3];
    let mut ib = mb;
    let mut mn = mb;
    let mut inn = mb;
    let mut screen: f64 = 0.;
    for (i, gg) in geom.iter().enumerate() {
        let w = r[i].w;
        let b = s.b[i];
        let n = s.n[i];
        let f = w * gg.d.powi(2);
        let z = w * gg.d;
        mb = ma(mb, mscale(embed(gg.e, gg.f, [b[0], b[1], b[2]]), f));
        ib = ma(ib, mscale(imag(gg.e, gg.f, b[3]), f));
        mn = ma(mn, mscale(embed(gg.e, gg.f, [n[0], n[1], n[2]]), z));
        inn = ma(inn, mscale(imag(gg.e, gg.f, n[3]), z));
        screen = screen
            .max((norm(&gg.e) - 1.).abs())
            .max((norm(&gg.f) - 1.).abs())
            .max(dot(&gg.e, &gg.f).abs());
    }
    let mut d = Cell {
        b: vec![],
        n: vec![],
        m: [force[1], force[2], force[3]],
    };
    let mut direct = [0.; 4];
    let mut num = 0.;
    let mut min: f64 = f64::INFINITY;
    for (i, z) in geom.iter().enumerate() {
        let calc = |m: M, im: M, x: H, p: i32| {
            let q = pull(m, z.e, z.f);
            let y = [q[0], q[1], q[2], dot(&z.e, &mv(im, z.f))];
            std::array::from_fn::<_, 4, _>(|i| (1.5 * z.d.powi(p) * y[i] - z.d * x[i]) / g)
        };
        let a = calc(mb, ib, s.b[i], -3);
        let b = calc(mn, inn, s.n[i], -2);
        d.b.push(a);
        d.n.push(b);
        let p = [1., r[i].n[0], r[i].n[1], r[i].n[2]];
        for j in 0..4 {
            direct[j] += 0.5 * r[i].w * (a[0] + a[1]) * p[j];
        }
        num += 0.5 * r[i].w * (b[0] + b[1]);
        for x in [s.b[i], s.n[i]] {
            min = min.min(0.5 * (x[0] + x[1] - (x[0] - x[1]).hypot(2. * x[2].hypot(x[3]))));
        }
    }
    let f = norm(&(0..4).map(|i| force[i] + direct[i]).collect::<Vec<_>>());
    let n = sum(r.iter().zip(&s.n).map(|(r, b)| 0.5 * r.w * (b[0] + b[1])));
    (d, [f, num, screen, min, n])
}
fn plus(s: &Cell, d: &Cell, h: f64) -> Cell {
    Cell {
        b: s.b
            .iter()
            .zip(&d.b)
            .map(|(a, b)| std::array::from_fn(|i| a[i] + h * b[i]))
            .collect(),
        n: s.n
            .iter()
            .zip(&d.n)
            .map(|(a, b)| std::array::from_fn(|i| a[i] + h * b[i]))
            .collect(),
        m: add(s.m, mul(d.m, h)),
    }
}
fn rk(r: &[Ray], s: &Cell, h: f64) -> Cell {
    let (a, _) = eval(r, s);
    let (b, _) = eval(r, &plus(s, &a, h / 2.));
    let (c, _) = eval(r, &plus(s, &b, h / 2.));
    let (d, _) = eval(r, &plus(s, &c, h));
    plus(
        &plus(&plus(&plus(s, &a, h / 6.), &b, h / 3.), &c, h / 3.),
        &d,
        h / 6.,
    )
}
fn total(r: &[Ray], s: &Cell) -> Four {
    let t = moment(r, s);
    [
        (MASS * MASS + dot(&s.m, &s.m)).sqrt() + t[0][0],
        s.m[0] + t[0][1],
        s.m[1] + t[0][2],
        s.m[2] + t[0][3],
    ]
}
pub fn run(n: usize, steps: usize, mut out: impl Write) -> Result<()> {
    let r = rays(n, 2 * n);
    let mut end = vec![];
    for sign in [-1., 1.] {
        let mut s = initial(&r, sign);
        let v0 = total(&r, &s);
        let mut worst = [0_f64; 4];
        let mut min = f64::INFINITY;
        for j in 0..=steps {
            let (_, m) = eval(&r, &s);
            let v = total(&r, &s);
            worst[0] = worst[0].max(m[0]);
            worst[1] = worst[1].max((m[4] - 1.).abs());
            worst[2] = worst[2].max(m[2]);
            worst[3] = worst[3].max(norm(&(0..4).map(|i| v[i] - v0[i]).collect::<Vec<_>>()));
            min = min.min(m[3]);
            if j < steps {
                s = rk(&r, &s, 4. / steps as f64);
            }
        }
        let (v, _) = velocity(&s);
        end.push(v);
        writeln!(
            out,
            "{n},{steps},{sign},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
            worst[0], worst[1], worst[2], worst[3], min, v[0], v[1], v[2]
        )
        .map_err(|e| e.to_string())?;
        if min <= 0. || !worst.iter().all(|v| v.is_finite()) {
            return Err("tilt positivity".into());
        }
    }
    Ok(())
}
