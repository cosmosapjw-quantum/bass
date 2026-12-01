//! Non-diagonal Bianchi I in a Fermi triad, full directional pressure.
//! Units 8piG/3=1, c=1, initial H=1; time u=ln a.
//! RKTE kinetic stress witness, generalized to real polarization and collision.
use crate::{math::*, sky, tensor::*, Result};
use std::io::Write;
#[derive(Clone)]
pub struct State {
    pub u: f64,
    pub h: f64,
    pub s: M,
    pub d: M,
    pub rays: Vec<Ray>,
    pub rho_m0: f64,
}
impl State {
    pub fn matter(&self) -> (f64, M, f64) {
        let a = (-4. * self.u).exp();
        let rho = a * brightness(&self.rays);
        let p = mscale(stress(&self.rays), a);
        (rho, stf(p), self.rho_m0 * (-3. * self.u).exp())
    }
    pub fn constraint(&self) -> f64 {
        let (r, _, m) = self.matter();
        (self.h * self.h - m - r - inner(self.s, self.s) / 6.) / (self.h * self.h)
    }
    fn derivative(&self) -> (f64, M) {
        let (r, p, m) = self.matter();
        (
            -(1.5 * m + 2. * r + inner(self.s, self.s) / 2.) / self.h,
            ma(mscale(self.s, -3.), mscale(p, 3. / self.h)),
        )
    }
}
pub fn initial(nt: usize, np: usize, lrs: bool) -> State {
    let s = if lrs {
        [[-0.18, 0., 0.], [0., -0.18, 0.], [0., 0., 0.36]]
    } else {
        [
            [-0.16, 0.06, 0.035],
            [0.06, 0.04, -0.055],
            [0.035, -0.055, 0.12],
        ]
    };
    let mut rays = rays(nt, np);
    let rho_m0 = 0.48;
    let rho = 1. - rho_m0 - inner(s, s) / 6.;
    for r in &mut rays {
        let n = r.n;
        let x = if lrs {
            1.
        } else {
            1. + 0.1 * (3. * n[2] * n[2] - 1.) / 2. + 0.08 * n[0] * n[1]
        };
        let p = if lrs {
            [0., 0., 0.]
        } else {
            pull(
                [[0.03, 0.04, 0.02], [0.04, -0.01, 0.01], [0.02, 0.01, -0.02]],
                r.e,
                r.f,
            )
        };
        r.b = [0.5 * x + p[0], 0.5 * x + p[1], p[2]];
    }
    let z = rho / brightness(&rays);
    for r in &mut rays {
        r.b = r.b.map(|v| v * z);
    }
    State {
        u: 0.,
        h: 1.,
        s,
        d: I,
        rays,
        rho_m0,
    }
}
fn transport(y: &State, d: M, mid: Option<&State>, h: f64, s: M, du: f64) -> State {
    let mut z = y.clone();
    z.u += du;
    z.h = h;
    z.s = stf(s);
    z.d = d;
    let jac = det(d);
    for (i, r) in z.rays.iter_mut().enumerate() {
        let x = mv(d, r.n0);
        let rr = norm(&x);
        let n = mul(x, 1. / rr);
        let e = if let Some(m) = mid {
            let a = &m.rays[i];
            carry(a.e, a.n, n)
        } else {
            carry(r.e, r.n, n)
        };
        r.e = e;
        r.f = cross(n, e);
        r.n = n;
        r.b = r.b.map(|v| v * (rr / r.r).powi(4));
        r.r = rr;
        r.w = r.w0 * jac / rr.powi(3);
    }
    z
}
fn free(y: &State, h: f64) -> State {
    let (dh, ds) = y.derivative();
    let mid = transport(
        y,
        mm(expm(mscale(y.s, -0.5 * h / y.h)), y.d),
        None,
        y.h + 0.5 * h * dh,
        ma(y.s, mscale(ds, 0.5 * h)),
        0.5 * h,
    );
    let (dh, ds) = mid.derivative();
    transport(
        y,
        mm(expm(mscale(mid.s, -h / mid.h)), y.d),
        Some(&mid),
        y.h + h * dh,
        ma(y.s, mscale(ds, h)),
        h,
    )
}
pub fn evolve(
    nt: usize,
    np: usize,
    steps: usize,
    depth: f64,
    lrs: bool,
    out: impl Write,
) -> Result<State> {
    evolve_with(nt, np, steps, depth, lrs, false, out)
}
pub fn evolve_with(
    nt: usize,
    np: usize,
    steps: usize,
    depth: f64,
    lrs: bool,
    exponential: bool,
    mut out: impl Write,
) -> Result<State> {
    let mut actions = 0usize;
    let mut y = initial(nt, np, lrs);
    let du = 1.3 / steps as f64;
    let mut maxc: f64 = 0.;
    let mut maxarea: f64 = 0.;
    let mut maxcoll: f64 = 0.;
    let mut maxdet: f64 = 0.;
    let mut minp: f64 = f64::INFINITY;
    writeln!(out,"u,H,rho_r,pi00,pi11,pi22,pi01,pi02,pi12,s00,s11,s22,s01,s02,s12,gauss,area,det,min_screen,coll_err").map_err(|e|e.to_string())?;
    for i in 0..=steps {
        let (r, p, _) = y.matter();
        let area = sum(y.rays.iter().map(|x| x.w));
        let d = det(y.d);
        let mn = y
            .rays
            .iter()
            .map(|x| eigmin(x.b))
            .fold(f64::INFINITY, f64::min);
        let c = y.constraint().abs();
        maxc = maxc.max(c);
        maxarea = maxarea.max((area - 1.).abs());
        maxdet = maxdet.max((d - 1.).abs());
        minp = minp.min(mn);
        if i == steps || i % (steps / 16).max(1) == 0 {
            let q = pack(p);
            let s = pack(y.s);
            let row = [
                y.u, y.h, r, q[0], q[1], q[2], q[3], q[4], q[5], s[0], s[1], s[2], s[3], s[4],
                s[5], c, area, d, mn, maxcoll,
            ];
            writeln!(
                out,
                "{}",
                row.iter()
                    .map(|x| format!("{x:.17e}"))
                    .collect::<Vec<_>>()
                    .join(",")
            )
            .map_err(|e| e.to_string())?;
        }
        if i == steps {
            break;
        }
        y = free(&y, du / 2.);
        let tau = depth * (-2. * y.u).exp() * du / y.h;
        let er = if exponential {
            let (er, k, _) = scatter_exp(&mut y.rays, tau)?;
            actions += k;
            er
        } else {
            scatter(&mut y.rays, tau)?.0
        };
        maxcoll = maxcoll.max(er);
        y = free(&y, du / 2.);
        if !y.h.is_finite() || y.h <= 0. {
            return Err("expansion".into());
        }
    }
    eprintln!("COLLISION exponential={exponential} actions={actions}");
    eprintln!("GEOMETRY nt={nt} np={np} steps={steps} depth={depth} lrs={lrs} gauss={maxc:e} area={maxarea:e} det={maxdet:e} min_screen={minp:e} coll={maxcoll:e}");
    Ok(y)
}
/// Projection of a deterministic bolometric brightness field (NOT stochastic C_l
/// or thermodynamic temperature of a mixed blackbody). Arrival-sky basis.
pub fn sky_modes(y: &State, lmax: usize) -> Result<Vec<sky::Mode>> {
    let z = brightness(&y.rays) / sum(y.rays.iter().map(|r| r.w));
    let a: Vec<_> = y
        .rays
        .iter()
        .map(|r| {
            let n = mul(r.n, -1.);
            let p = n[1].atan2(n[0]);
            let t = n[2].acos();
            let et = [t.cos() * p.cos(), t.cos() * p.sin(), -t.sin()];
            let ep = [-p.sin(), p.cos(), 0.];
            let b = pull(embed(r.e, r.f, r.b), et, ep);
            sky::SkySample {
                direction: n,
                weight: 4. * PI * r.w,
                t: (b[0] + b[1]) / z - 1.,
                q: (b[0] - b[1]) / z,
                u: 2. * b[2] / z,
            }
        })
        .collect();
    sky::analyze(&a, lmax)
}
// General prescribed Lie background, same conventions as previous BASS oracle.
pub fn lie_rhs(n: V, s: M, nn: M, a: V, r: V) -> (V, f64, f64) {
    let sn = mv(s, n);
    let b = dot(&n, &sn);
    let an = dot(&a, &n);
    (
        add(
            add(add(mul(sn, -1.), mul(n, b)), cross(r, n)),
            add(cross(mv(nn, n), n), add(mul(a, -1.), mul(n, an))),
        ),
        -b,
        3. * b + 2. * an,
    )
}
fn lie_flow(n: V, s: M, nn: M, a: V, r: V, t: f64, steps: usize) -> (V, f64, f64) {
    let mut x = [n[0], n[1], n[2], 0., 0.];
    let h = t / steps as f64;
    let f = |x: [f64; 5]| {
        let (n, g, j) = lie_rhs([x[0], x[1], x[2]], s, nn, a, r);
        [n[0], n[1], n[2], g, j]
    };
    for _ in 0..steps {
        let k = f(x);
        let l = f(std::array::from_fn(|i| x[i] + 0.5 * h * k[i]));
        let m = f(std::array::from_fn(|i| x[i] + 0.5 * h * l[i]));
        let p = f(std::array::from_fn(|i| x[i] + h * m[i]));
        for i in 0..5 {
            x[i] += h * (k[i] + 2. * l[i] + 2. * m[i] + p[i]) / 6.;
        }
    }
    ([x[0], x[1], x[2]], x[3], x[4])
}
pub fn lie_audit(mut out: impl Write) -> Result<()> {
    let s = [
        [-0.17, 0.055, 0.02],
        [0.055, 0.065, -0.04],
        [0.02, -0.04, 0.105],
    ];
    let r = [0.04, -0.025, 0.075];
    let cases = [
        ("I", [0., 0., 0.], 0.),
        ("II", [0.3, 0., 0.], 0.),
        ("VI0", [0., 0.3, -0.3], 0.),
        ("VII0", [0., 0.3, 0.3], 0.),
        ("VIII", [0.3, 0.3, -0.3], 0.),
        ("IX", [0.3, 0.3, 0.3], 0.),
        ("V", [0., 0., 0.], 0.2),
        ("IV", [0., 0.3, 0.], 0.2),
        ("VIh", [0., 0.3, -0.3], 0.2),
        ("VIIh", [0., 0.3, 0.3], 0.2),
        ("III", [0., 0.3, -0.3], 0.3),
        ("VIexceptional", [0., 0.3, -0.3], 0.1),
    ];
    let g = rays(12, 24);
    let t = 1.;
    let h = 1e-5;
    for (name, d, aa) in cases {
        let a = [aa, 0., 0.];
        let nn = [[d[0], 0., 0.], [0., d[1], 0.], [0., 0., d[2]]];
        let calc = |t: f64| {
            let mut area = 0.;
            let mut rho = 0.;
            let mut p = [[0.; 3]; 3];
            let mut q = [0.; 3];
            let mut normerr: f64 = 0.;
            for x in &g {
                let (n, b, j) = lie_flow(x.n, s, nn, a, r, t, 128);
                let w = x.w * j.exp();
                let e = 1. + 0.2 * x.n[0] + 0.1 * (3. * x.n[2] * x.n[2] - 1.);
                let z = w * e * (4. * b).exp();
                area += w;
                rho += z;
                p = ma(p, mscale(outer(n, n), z));
                q = add(q, mul(n, z));
                normerr = normerr.max((norm(&n) - 1.).abs());
            }
            (rho, area, p, q, normerr)
        };
        let (rho, area, p, q, ne) = calc(t);
        let der = (calc(t + h).0 - calc(t - h).0) / (2. * h);
        let want = -inner(s, p) + 2. * dot(&a, &q);
        let wrong = der + inner(s, p);
        writeln!(
            out,
            "{name},{rho:.17e},{:.17e},{ne:.17e},{:.17e},{wrong:.17e}",
            (area - 1.).abs(),
            (der - want).abs()
        )
        .map_err(|e| e.to_string())?;
    }
    Ok(())
}
