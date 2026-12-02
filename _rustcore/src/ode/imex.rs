//! Additive implicit-explicit Runge-Kutta integration for stiff relaxation (R161).
//!
//! The system y' = f_E(t, y) + f_I(t, y) splits into a non-stiff explicit part
//! (transport, geometry, gravity) and a stiff implicit part (Thomson collisions).
//! Stage i solves
//!   Y_i = y_n + h sum_{j<i} (aE_ij fE_j + aI_ij fI_j) + h aI_ii f_I(t_i, Y_i)
//! through the problem's closed-form `solve_implicit`; no Newton iteration and no
//! tight-coupling or free-streaming switch is involved. The step follows an error
//! estimate (embedded weights or step doubling).
//!
//! R161 Proposition 3: a pair with equal abscissae (c^E = c^I) keeps the
//! collisional slow manifold as a fixed point of every stage, so its
//! Chapman-Enskog transfer is exact for every nu h, whereas exact-collision
//! Strang has the transfer (z/2) coth(z/2) (Proposition 2).

/// Right-hand side of an IMEX problem on a flat state vector.
pub trait ImexRhs {
    fn dim(&self) -> usize;
    /// Non-stiff part f_E(t, y).
    fn explicit(&mut self, t: f64, y: &[f64], out: &mut [f64]) -> Result<(), String>;
    /// Stiff part f_I(t, y); it must vanish on the components it does not evolve.
    fn implicit(&mut self, t: f64, y: &[f64], out: &mut [f64]) -> Result<(), String>;
    /// Replace `y` by the solution Y of Y - c f_I(t, Y) = y (c = h a_ii > 0).
    fn solve_implicit(&mut self, t: f64, c: f64, y: &mut [f64]) -> Result<(), String>;
    /// Error scale of component `i` (default: mixed absolute/relative).
    fn scale(&self, _i: usize, y0: f64, y1: f64, atol: f64, rtol: f64) -> f64 {
        atol + rtol * y0.abs().max(y1.abs())
    }
    /// Optional constraint projection after an accepted step.
    fn project(&mut self, _t: f64, _y: &mut [f64]) {}
}

/// Double Butcher tableau of an IMEX pair (row-major s x s matrices).
#[derive(Clone, Debug)]
pub struct Tableau {
    pub name: &'static str,
    pub s: usize,
    pub ae: Vec<f64>,
    pub ai: Vec<f64>,
    pub be: Vec<f64>,
    pub bi: Vec<f64>,
    /// Embedded weights (shared by both parts) when available.
    pub bhat: Option<Vec<f64>>,
    pub c: Vec<f64>,
    pub order: usize,
}

impl Tableau {
    fn finish(name: &'static str, s: usize, ae: Vec<f64>, ai: Vec<f64>, be: Vec<f64>, bi: Vec<f64>,
              bhat: Option<Vec<f64>>, order: usize) -> Self {
        let c = (0..s).map(|i| (0..s).map(|j| ai[i * s + j]).sum()).collect();
        Tableau { name, s, ae, ai, be, bi, bhat, c, order }
    }

    /// Kennedy and Carpenter ARK3(2)4L[2]SA (Appl. Numer. Math. 44, 2003),
    /// coefficients as in the SUNDIALS/ARKODE table ARK324L2SA.
    pub fn ark324() -> Self {
        let g = 1767732205903.0 / 4055673282236.0;
        let s = 4;
        let mut ae = vec![0.0; 16];
        ae[4] = 1767732205903.0 / 2027836641118.0;
        ae[8] = 5535828885825.0 / 10492691773637.0;
        ae[9] = 788022342437.0 / 10882634858940.0;
        ae[12] = 6485989280629.0 / 16251701735622.0;
        ae[13] = -4246266847089.0 / 9704473918619.0;
        ae[14] = 10755448449292.0 / 10357097424841.0;
        let b = vec![1471266399579.0 / 7840856788654.0, -4482444167858.0 / 7529755066697.0,
                     11266239266428.0 / 11593286722821.0, g];
        let mut ai = vec![0.0; 16];
        ai[4] = g;
        ai[5] = g;
        ai[8] = 2746238789719.0 / 10658868560708.0;
        ai[9] = -640167445237.0 / 6845629431997.0;
        ai[10] = g;
        ai[12..16].copy_from_slice(&b);
        let bhat = vec![2756255671327.0 / 12835298489170.0, -10771552573575.0 / 22201958757719.0,
                        9247589265047.0 / 10645013368117.0, 2193209047091.0 / 5459859503100.0];
        Self::finish("ARK3(2)4L[2]SA", s, ae, ai, b.clone(), b, Some(bhat), 3)
    }

    /// Ascher-Ruuth-Spiteri ARS(2,2,2), globally stiffly accurate.
    pub fn ars222() -> Self {
        let g = 1.0 - 0.5 * 2f64.sqrt();
        let d = 1.0 - 0.5 / g;
        let ae = vec![0.0, 0.0, 0.0, g, 0.0, 0.0, d, 1.0 - d, 0.0];
        let ai = vec![0.0, 0.0, 0.0, 0.0, g, 0.0, 0.0, 1.0 - g, g];
        Self::finish("ARS(2,2,2)", 3, ae, ai, vec![d, 1.0 - d, 0.0], vec![0.0, 1.0 - g, g], None, 2)
    }

    /// Ascher-Ruuth-Spiteri ARS(4,4,3) as recalled in R161 T2 (A4); the C2
    /// convergence test is its verification.
    pub fn ars443() -> Self {
        let ai = vec![
            0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.5, 0.0, 0.0, 0.0,
            0.0, 1.0 / 6.0, 0.5, 0.0, 0.0,
            0.0, -0.5, 0.5, 0.5, 0.0,
            0.0, 1.5, -1.5, 0.5, 0.5,
        ];
        let ae = vec![
            0.0, 0.0, 0.0, 0.0, 0.0,
            0.5, 0.0, 0.0, 0.0, 0.0,
            11.0 / 18.0, 1.0 / 18.0, 0.0, 0.0, 0.0,
            5.0 / 6.0, -5.0 / 6.0, 0.5, 0.0, 0.0,
            0.25, 1.75, 0.75, -1.75, 0.0,
        ];
        let be = vec![0.25, 1.75, 0.75, -1.75, 0.0];
        let bi = vec![0.0, 1.5, -1.5, 0.5, 0.5];
        Self::finish("ARS(4,4,3)", 5, ae, ai, be, bi, None, 3)
    }

    /// Explicit abscissae (row sums of the explicit matrix).
    pub fn c_explicit(&self) -> Vec<f64> {
        (0..self.s).map(|i| (0..self.s).map(|j| self.ae[i * self.s + j]).sum()).collect()
    }
}

/// One IMEX step of size h from (t, y). Returns the new state and, for an
/// embedded tableau, the error estimate h sum_j (b_j - bhat_j)(fE_j + fI_j).
pub fn step<P: ImexRhs>(p: &mut P, tab: &Tableau, t: f64, y: &[f64], h: f64)
    -> Result<(Vec<f64>, Option<Vec<f64>>), String> {
    let n = y.len();
    let s = tab.s;
    let ce = tab.c_explicit();
    let mut fe = vec![vec![0.0; n]; s];
    let mut fi = vec![vec![0.0; n]; s];
    let mut stage = vec![0.0; n];
    for i in 0..s {
        stage.copy_from_slice(y);
        for j in 0..i {
            let (a, b) = (h * tab.ae[i * s + j], h * tab.ai[i * s + j]);
            if a != 0.0 {
                for k in 0..n {
                    stage[k] += a * fe[j][k];
                }
            }
            if b != 0.0 {
                for k in 0..n {
                    stage[k] += b * fi[j][k];
                }
            }
        }
        let aii = tab.ai[i * s + i];
        let ti = t + tab.c[i] * h;
        if aii != 0.0 {
            p.solve_implicit(ti, h * aii, &mut stage)?;
        }
        if stage.iter().any(|v| !v.is_finite()) {
            return Err(format!("non-finite stage {i} at t = {t}"));
        }
        p.explicit(t + ce[i] * h, &stage, &mut fe[i])?;
        p.implicit(ti, &stage, &mut fi[i])?;
    }
    let mut out = y.to_vec();
    for j in 0..s {
        let (a, b) = (h * tab.be[j], h * tab.bi[j]);
        for k in 0..n {
            out[k] += a * fe[j][k] + b * fi[j][k];
        }
    }
    let err = tab.bhat.as_ref().map(|bh| {
        let mut e = vec![0.0; n];
        for j in 0..s {
            // shared weights: be == bi for the embedded pairs used here
            let w = h * (tab.be[j] - bh[j]);
            if w != 0.0 {
                for k in 0..n {
                    e[k] += w * (fe[j][k] + fi[j][k]);
                }
            }
        }
        e
    });
    Ok((out, err))
}

/// Step-size control settings.
#[derive(Clone, Debug)]
pub struct Control {
    pub rtol: f64,
    pub atol: f64,
    pub h_init: f64,
    pub h_min: f64,
    pub h_max: f64,
    pub max_steps: usize,
    pub safety: f64,
}

impl Default for Control {
    fn default() -> Self {
        Control { rtol: 1e-7, atol: 1e-10, h_init: 1e-3, h_min: 1e-12, h_max: 0.1, max_steps: 2_000_000, safety: 0.9 }
    }
}

/// Counters of one integration.
#[derive(Clone, Debug, Default)]
pub struct Stats {
    pub accepted: usize,
    pub rejected: usize,
    pub last_h: f64,
}

fn rms<P: ImexRhs>(p: &P, e: &[f64], y0: &[f64], y1: &[f64], c: &Control) -> f64 {
    let n = e.len().max(1);
    let mut s = 0.0;
    for k in 0..e.len() {
        let sc = p.scale(k, y0[k], y1[k], c.atol, c.rtol);
        let r = e[k] / sc;
        s += r * r;
    }
    (s / n as f64).sqrt()
}

/// One attempted step with an error norm: embedded estimate when the tableau
/// has one, otherwise step doubling (two half steps are returned as the
/// solution and the difference is scaled by 1/(2^p - 1)).
fn attempt<P: ImexRhs>(p: &mut P, tab: &Tableau, ctrl: &Control, t: f64, y: &[f64], h: f64)
    -> Result<(Vec<f64>, f64), String> {
    if tab.bhat.is_some() {
        let (y1, e) = step(p, tab, t, y, h)?;
        let norm = rms(p, e.as_ref().unwrap(), y, &y1, ctrl);
        return Ok((y1, norm));
    }
    let (full, _) = step(p, tab, t, y, h)?;
    let (half, _) = step(p, tab, t, y, 0.5 * h)?;
    let (two, _) = step(p, tab, t + 0.5 * h, &half, 0.5 * h)?;
    let fac = 1.0 / ((1u64 << tab.order) as f64 - 1.0);
    let e: Vec<f64> = two.iter().zip(&full).map(|(a, b)| (a - b) * fac).collect();
    let norm = rms(p, &e, y, &two, ctrl);
    Ok((two, norm))
}

/// Integrate from t0 to t1 (t1 > t0) with error control, landing exactly on t1.
/// `y` is replaced only on success. `h` carries the step size in and out so that
/// consecutive segments keep their step history.
pub fn integrate<P: ImexRhs>(p: &mut P, tab: &Tableau, ctrl: &Control, t0: f64, t1: f64,
                             y: &mut Vec<f64>, h: &mut f64) -> Result<Stats, String> {
    if !(t1 > t0) {
        return if t1 == t0 { Ok(Stats { last_h: *h, ..Default::default() }) } else { Err("t1 < t0".into()) };
    }
    let q = match tab.bhat {
        Some(_) => tab.order - 1,
        None => tab.order,
    } as f64;
    let mut st = Stats::default();
    let mut t = t0;
    let mut cur = y.clone();
    let mut hh = if *h > 0.0 { h.min(ctrl.h_max) } else { ctrl.h_init };
    while t < t1 {
        if st.accepted + st.rejected >= ctrl.max_steps {
            return Err(format!("step budget exhausted at t = {t}"));
        }
        let last = t + hh >= t1 - 1e-14 * t1.abs().max(1.0);
        let hstep = if last { t1 - t } else { hh };
        if hstep < ctrl.h_min {
            return Err(format!("step size underflow ({hstep:.3e}) at t = {t}"));
        }
        let (ynew, err) = match attempt(p, tab, ctrl, t, &cur, hstep) {
            Ok(v) => v,
            Err(_) => {
                st.rejected += 1;
                hh = 0.25 * hstep;
                continue;
            }
        };
        if !err.is_finite() {
            st.rejected += 1;
            hh = 0.25 * hstep;
            continue;
        }
        let fac = if err > 0.0 { ctrl.safety * err.powf(-1.0 / (q + 1.0)) } else { 5.0 };
        if err <= 1.0 {
            t = if last { t1 } else { t + hstep };
            cur = ynew;
            p.project(t, &mut cur);
            st.accepted += 1;
            if !last {
                hh = (hstep * fac.clamp(0.2, 5.0)).min(ctrl.h_max);
            } else {
                hh = hh.max((hstep * fac.clamp(0.2, 5.0)).min(ctrl.h_max));
            }
        } else {
            st.rejected += 1;
            hh = hstep * fac.clamp(0.1, 0.9);
        }
    }
    *y = cur;
    *h = hh;
    st.last_h = hh;
    Ok(st)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Non-stiff nonlinear test: u' = -v + 0.1 u (1 - u^2) (explicit),
    /// v' = u (explicit) - 0.5 (v - u^2) (implicit, linear in v).
    struct Nonlinear;
    impl ImexRhs for Nonlinear {
        fn dim(&self) -> usize { 2 }
        fn explicit(&mut self, _t: f64, y: &[f64], o: &mut [f64]) -> Result<(), String> {
            o[0] = -y[1] + 0.1 * y[0] * (1.0 - y[0] * y[0]);
            o[1] = y[0];
            Ok(())
        }
        fn implicit(&mut self, _t: f64, y: &[f64], o: &mut [f64]) -> Result<(), String> {
            o[0] = 0.0;
            o[1] = -0.5 * (y[1] - y[0] * y[0]);
            Ok(())
        }
        fn solve_implicit(&mut self, _t: f64, c: f64, y: &mut [f64]) -> Result<(), String> {
            y[1] = (y[1] + 0.5 * c * y[0] * y[0]) / (1.0 + 0.5 * c);
            Ok(())
        }
    }

    fn fixed<P: ImexRhs>(p: &mut P, tab: &Tableau, y0: &[f64], t1: f64, n: usize) -> Vec<f64> {
        let h = t1 / n as f64;
        let mut y = y0.to_vec();
        for k in 0..n {
            y = step(p, tab, k as f64 * h, &y, h).unwrap().0;
        }
        y
    }

    /// VT1: observed classical order of the IMEX pairs (self-convergence).
    #[test]
    fn imex_pairs_reach_their_classical_order() {
        for (tab, want) in [(Tableau::ark324(), 3.0), (Tableau::ars222(), 2.0), (Tableau::ars443(), 3.0)] {
            let y0 = [0.7, -0.2];
            let sol: Vec<Vec<f64>> = [20, 40, 80, 160].iter().map(|&n| fixed(&mut Nonlinear, &tab, &y0, 2.0, n)).collect();
            let d = |a: &Vec<f64>, b: &Vec<f64>| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt();
            let p1 = (d(&sol[0], &sol[1]) / d(&sol[1], &sol[2])).log2();
            let p2 = (d(&sol[1], &sol[2]) / d(&sol[2], &sol[3])).log2();
            assert!((p2 - want).abs() < 0.2, "{}: observed orders {p1:.3}, {p2:.3}", tab.name);
        }
        // embedded weights of ARK3(2)4L[2]SA are second order
        let tab = Tableau::ark324();
        let mut emb = tab.clone();
        emb.be = emb.bhat.clone().unwrap();
        emb.bi = emb.be.clone();
        let y0 = [0.7, -0.2];
        let sol: Vec<Vec<f64>> = [40, 80, 160].iter().map(|&n| fixed(&mut Nonlinear, &emb, &y0, 2.0, n)).collect();
        let d = |a: &Vec<f64>, b: &Vec<f64>| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt();
        let p = (d(&sol[0], &sol[1]) / d(&sol[1], &sol[2])).log2();
        assert!((p - 2.0).abs() < 0.25, "embedded order {p:.3}");
    }

    /// Relaxation pair v' = -sigma u (explicit), u' = sigma v (explicit) - lambda u (implicit).
    struct Relax {
        sigma: f64,
        lambda: f64,
    }
    impl ImexRhs for Relax {
        fn dim(&self) -> usize { 2 }
        fn explicit(&mut self, _t: f64, y: &[f64], o: &mut [f64]) -> Result<(), String> {
            o[0] = -self.sigma * y[1];
            o[1] = self.sigma * y[0];
            Ok(())
        }
        fn implicit(&mut self, _t: f64, y: &[f64], o: &mut [f64]) -> Result<(), String> {
            o[0] = 0.0;
            o[1] = -self.lambda * y[1];
            Ok(())
        }
        fn solve_implicit(&mut self, _t: f64, c: f64, y: &mut [f64]) -> Result<(), String> {
            y[1] /= 1.0 + c * self.lambda;
            Ok(())
        }
    }

    /// VT2: asymptotic preservation with the exact Chapman-Enskog transfer
    /// (R161 Proposition 3): the slow eigenvalue of the one-step map matches
    /// exp(mu h), mu = (-lambda + sqrt(lambda^2 - 4 sigma^2))/2, for every z.
    #[test]
    fn imex_slow_rate_is_exact_for_every_stiffness() {
        for tab in [Tableau::ark324(), Tableau::ars222(), Tableau::ars443()] {
            for z in [1e-2, 1.0, 1e2, 1e4, 1e6, 1e8] {
                let h = 1.0;
                // a larger coupling at large z keeps the slow rate sigma^2 h/lambda
                // above the double-precision floor of ln(slow)
                let sigma = if z >= 1e4 { 0.1 } else { 1e-3 };
                let mut p = Relax { sigma, lambda: z / h };
                let c0 = step(&mut p, &tab, 0.0, &[1.0, 0.0], h).unwrap().0;
                let c1 = step(&mut p, &tab, 0.0, &[0.0, 1.0], h).unwrap().0;
                let (a, b, c, d) = (c0[0], c1[0], c0[1], c1[1]);
                let tr = a + d;
                let det = a * d - b * c;
                let disc = (tr * tr - 4.0 * det).max(0.0).sqrt();
                let (m1, m2) = (0.5 * (tr + disc), 0.5 * (tr - disc));
                let slow = if (m1 - 1.0).abs() < (m2 - 1.0).abs() { m1 } else { m2 };
                let fast = if slow == m1 { m2 } else { m1 };
                let lam = z / h;
                // cancellation-free form of (-lam + sqrt(lam^2 - 4 sigma^2))/2
                let mu = -2.0 * sigma * sigma / (lam + (lam * lam - 4.0 * sigma * sigma).sqrt());
                assert!(fast.abs() < 1.0 + 1e-12, "{} z={z}: fast mode amplifies ({fast})", tab.name);
                let r = slow.ln() / (mu * h);
                assert!((r - 1.0).abs() < 1e-5, "{} z={z}: transfer {r}", tab.name);
            }
        }
    }

    /// Prothero-Robinson: y' = lambda (y - sin t) + cos t, solution sin t.
    struct Prothero {
        lambda: f64,
    }
    impl ImexRhs for Prothero {
        fn dim(&self) -> usize { 1 }
        fn explicit(&mut self, t: f64, _y: &[f64], o: &mut [f64]) -> Result<(), String> {
            o[0] = t.cos();
            Ok(())
        }
        fn implicit(&mut self, t: f64, y: &[f64], o: &mut [f64]) -> Result<(), String> {
            o[0] = self.lambda * (y[0] - t.sin());
            Ok(())
        }
        fn solve_implicit(&mut self, t: f64, c: f64, y: &mut [f64]) -> Result<(), String> {
            y[0] = (y[0] - c * self.lambda * t.sin()) / (1.0 - c * self.lambda);
            Ok(())
        }
    }

    /// VT4: the controller follows the tolerance in a stiff problem without any
    /// regime switch, and the true error tracks the requested accuracy.
    #[test]
    fn error_control_tracks_tolerance_in_a_stiff_problem() {
        let mut errs = Vec::new();
        for rtol in [1e-4, 1e-6, 1e-8] {
            for tab in [Tableau::ark324(), Tableau::ars222()] {
                let mut p = Prothero { lambda: -1e6 };
                let ctrl = Control { rtol, atol: rtol * 1e-2, h_init: 1e-3, h_max: 0.5, ..Default::default() };
                let mut y = vec![0.0];
                let mut h = 0.0;
                let st = integrate(&mut p, &tab, &ctrl, 0.0, 10.0, &mut y, &mut h).unwrap();
                let err = (y[0] - 10f64.sin()).abs();
                assert!(err < 100.0 * rtol, "{} rtol={rtol}: error {err:.2e}, steps {}", tab.name, st.accepted);
                errs.push((tab.name, rtol, err, st.accepted));
            }
        }
        // tighter tolerances need more steps
        let ark: Vec<_> = errs.iter().filter(|e| e.0 == "ARK3(2)4L[2]SA").collect();
        assert!(ark[0].3 < ark[1].3 && ark[1].3 < ark[2].3, "{ark:?}");
    }
}
