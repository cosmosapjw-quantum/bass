//! Line of sight on exact background rays for the mode responses of
//! `perturb::mode` (R160 THEORY D8, D10).
//!
//! For every pixel n' of the observer's sky (after the local boost of D10) a
//! background null ray is traced backward with its transported screen basis
//! (s, t = e x s), its left-invariant position x(n', eta) and the attenuation
//! int (4 Sigma_ee + A.e). One mode k contributes
//!
//!   F(n') = int d eta  exp(i k.x(n', eta)) h(n', eta),
//!
//! h being the attenuated, visibility-weighted source on the ray. The phase is split
//! as k.x = q(eta) qhat.n' + k.dx with a fixed direction qhat and q(eta) the
//! projection on it of the l = 1 part of x: the Rayleigh expansion treats the
//! first factor exactly with spherical Bessel functions and the slowly varying
//! remainder exp(i k.dx) h is expanded to l <= remainder_lmax on the ray grid.
//! In FLRW dx = 0 and this is the standard Bessel line of sight; the band
//! (remainder_lmax, ray_lmax] reports the sampled high-band power fraction.
//! It is a finite-grid diagnostic; it does not bound unresolved power above
//! ray_lmax or the continuum state, source, phase, and time-integration errors.
use super::algebra::{self as alg, C64, T3};
use super::background::Background;
use super::mode::ModeRecord;
use crate::kinetic::sky_spectrum::normalized_wigner_d_table;
use crate::kinetic::spin_sht::{evaluate_at, index, modes, RkteScreenCoefficients, SpinSht};
use crate::kinetic::wigner::{gaunt, LogFactorial};
use std::f64::consts::PI;

const Z0: C64 = C64 { re: 0.0, im: 0.0 };
const IU: C64 = C64 { re: 0.0, im: 1.0 };
/// Per (node, pixel): e(3), we(6), w1(6), w2(6), x(3), u0(1), a_e = 4 Sigma_ee + A.e (1),
/// its derivative along the ray (1) and rho = e' - Sigma e (3).
const STRIDE: usize = 32;

#[derive(Clone, Debug)]
pub struct SkySettings {
    /// Output band limit l_out.
    pub lmax: usize,
    /// Band limit of the slowly varying remainder (>= 2).
    pub remainder_lmax: usize,
    /// Band limit of the ray grid (> remainder_lmax); the resolved band above
    /// remainder_lmax supplies a sampled high-band power diagnostic, not an
    /// upper bound on the unrepresented angular tail.
    pub ray_lmax: usize,
    /// The line of sight starts where the optical depth to the observer drops below this.
    pub tau_cut: f64,
    /// Largest increment of the Bessel argument between quadrature nodes.
    pub dq_max: f64,
    /// Observer velocity relative to the normal frame (THEORY D10), units of c.
    pub boost: [f64; 3],
    /// The integration by parts of the synchronous-gauge metric term (erratum E3)
    /// switches on smoothly after recombination: from redshift `ibp_z_on` over
    /// `ibp_width` in ln a (the steep visibility edge stays in direct form).
    pub ibp_z_on: f64,
    pub ibp_width: f64,
}

impl Default for SkySettings {
    fn default() -> Self {
        Self { lmax: 32, remainder_lmax: 4, ray_lmax: 8, tau_cut: 40.0, dq_max: 0.2, boost: [0.0; 3], ibp_z_on: 900.0, ibp_width: 0.7 }
    }
}

/// Harmonic response of the observed sky to one mode of unit comoving curvature.
#[derive(Clone, Debug)]
pub struct SkyResponse {
    pub t: Vec<C64>,
    pub e: Vec<C64>,
    pub b: Vec<C64>,
    /// Largest sampled fraction of resolved remainder power in
    /// `(remainder_lmax, ray_lmax]`. Historical field name retained for API
    /// compatibility. This is not a certified continuum truncation/state error;
    /// it omits power above `ray_lmax` and quadrature/source/phase errors.
    pub tail: f64,
}

impl SkyResponse {
    /// Explicit name for the finite-grid diagnostic stored in the legacy
    /// `tail` field. Angular-grid refinement is still required.
    pub fn sampled_high_band_power_fraction(&self) -> f64 {
        self.tail
    }

    /// Response of the mode -k: a_lm(-k) = (-1)^m conj(a_{l,-m}(k)) (THEORY D9).
    pub fn conjugate(&self, lmax: usize) -> SkyResponse {
        let f = |a: &Vec<C64>| -> Vec<C64> {
            let mut out = vec![Z0; a.len()];
            for l in 0..=lmax {
                for m in -(l as i64)..=(l as i64) {
                    let sign = if m.rem_euclid(2) == 0 { 1.0 } else { -1.0 };
                    out[index(l, m)] = a[index(l, -m)].conj() * sign;
                }
            }
            out
        };
        SkyResponse { t: f(&self.t), e: f(&self.e), b: f(&self.b), tail: self.tail }
    }
}

/// Complex symmetric traceless tensor T (xx, yy, zz, xy, xz, yz) whose quadratic form
/// T:nn has the Y_2m coefficients `c` (m = -2..2): inverse of `quadratic_coefficients`.
pub fn tensor_from_y2(c: &[C64]) -> [C64; 6] {
    let c1 = (8.0 * PI / 15.0).sqrt();
    let c2 = (2.0 * PI / 15.0).sqrt();
    let c0 = 2.0 * (PI / 5.0).sqrt();
    let (cm2, cm1, cz, cp1, cp2) = (c[0], c[1], c[2], c[3], c[4]);
    let zz = cz / c0;
    let xz = (cm1 - cp1) / (2.0 * c1);
    let yz = -IU * (cm1 + cp1) / (2.0 * c1);
    let d = (cp2 + cm2) / (2.0 * c2);
    let xy = IU * (cp2 - cm2) / (4.0 * c2);
    [(d - zz) * 0.5, (-d - zz) * 0.5, zz, xy, xz, yz]
}

/// Vector v with v.n having the Y_1m coefficients `c` (m = -1, 0, 1).
pub fn vector_from_y1(c: &[C64]) -> [C64; 3] {
    let cl = (2.0 * PI / 3.0).sqrt();
    let cz = (4.0 * PI / 3.0).sqrt();
    [(c[0] - c[2]) / (2.0 * cl), -IU * (c[0] + c[2]) / (2.0 * cl), c[1] / cz]
}

/// Spherical Bessel functions j_0..j_lmax at x >= 0.
pub fn spherical_bessel(lmax: usize, x: f64, out: &mut [f64]) {
    let out = &mut out[..=lmax];
    if x < 1e-3 {
        let mut t = 1.0;
        for (l, o) in out.iter_mut().enumerate() {
            if l > 0 {
                t *= x / (2 * l + 1) as f64;
            }
            *o = t * (1.0 - x * x / (2.0 * (2 * l + 3) as f64));
        }
        return;
    }
    let (s, c) = x.sin_cos();
    let j0 = s / x;
    let j1 = s / (x * x) - c / x;
    if x > lmax as f64 {
        out[0] = j0;
        if lmax >= 1 {
            out[1] = j1;
        }
        for l in 1..lmax {
            out[l + 1] = (2 * l + 1) as f64 / x * out[l] - out[l - 1];
        }
        return;
    }
    let start = lmax + 40 + (x as usize) / 2 + (10.0 * (lmax as f64).sqrt()) as usize;
    let mut f_next = 0.0;
    let mut f = 1e-300;
    let mut tmp = vec![0.0; lmax + 1];
    for l in (1..=start).rev() {
        let f_prev = (2 * l + 1) as f64 / x * f - f_next;
        f_next = f;
        f = f_prev;
        if l - 1 <= lmax {
            tmp[l - 1] = f;
        }
        if f.abs() > 1e250 {
            f *= 1e-250;
            f_next *= 1e-250;
            for v in tmp.iter_mut() {
                *v *= 1e-250;
            }
        }
    }
    let scale = if j0.abs() >= j1.abs() { j0 / tmp[0] } else { j1 / tmp[1] };
    for (o, v) in out.iter_mut().zip(&tmp) {
        *o = v * scale;
    }
}

#[inline]
fn tri(l: usize, m: usize) -> usize {
    l * (l + 1) / 2 + m
}

/// Y_lm(e) for l <= lmax in the flat index l(l+1)+m.
pub fn ylm_all(lmax: usize, e: &[f64; 3]) -> Vec<C64> {
    let norm = (e[0] * e[0] + e[1] * e[1] + e[2] * e[2]).sqrt();
    let z = (e[2] / norm).clamp(-1.0, 1.0);
    let phi = if e[0] == 0.0 && e[1] == 0.0 { 0.0 } else { e[1].atan2(e[0]) };
    let lam = normalized_wigner_d_table(z, 0, lmax);
    let mut out = vec![Z0; modes(lmax)];
    for l in 0..=lmax {
        for m in 0..=l {
            let y = C64::from_polar(lam[tri(l, m)], m as f64 * phi);
            out[index(l, m as i64)] = y;
            if m > 0 {
                let sign = if m % 2 == 0 { 1.0 } else { -1.0 };
                out[index(l, -(m as i64))] = y.conj() * sign;
            }
        }
    }
    out
}

#[derive(Clone, Copy)]
struct Geo {
    sigma: T3,
    a: [f64; 3],
    m: T3,
    inv_h: f64,
    g: [[[f64; 3]; 3]; 3],
}

impl Geo {
    fn lerp(&self, o: &Geo) -> Geo {
        let t = |x: &T3, y: &T3| -> T3 { std::array::from_fn(|i| std::array::from_fn(|j| 0.5 * (x[i][j] + y[i][j]))) };
        Geo {
            sigma: t(&self.sigma, &o.sigma),
            a: std::array::from_fn(|i| 0.5 * (self.a[i] + o.a[i])),
            m: t(&self.m, &o.m),
            inv_h: 0.5 * (self.inv_h + o.inv_h),
            g: std::array::from_fn(|a| std::array::from_fn(|b| std::array::from_fn(|c| 0.5 * (self.g[a][b][c] + o.g[a][b][c])))),
        }
    }
    /// d/d eta of (e, s, x, att) along the background ray (THEORY (D8.1)).
    fn rhs(&self, y: &[f64; 10]) -> [f64; 10] {
        let e = [y[0], y[1], y[2]];
        let s = [y[3], y[4], y[5]];
        let se: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| self.sigma[i][j] * e[j]).sum());
        let see: f64 = (0..3).map(|i| e[i] * se[i]).sum();
        let ss: f64 = (0..3).map(|i| s[i] * se[i]).sum();
        let gee: [f64; 3] = std::array::from_fn(|mu| (0..3).map(|a| (0..3).map(|b| self.g[mu][a][b] * e[a] * e[b]).sum::<f64>()).sum());
        let ges: [f64; 3] = std::array::from_fn(|mu| (0..3).map(|a| (0..3).map(|b| self.g[mu][a][b] * e[a] * s[b]).sum::<f64>()).sum());
        let ae: f64 = (0..3).map(|i| self.a[i] * e[i]).sum();
        let mut d = [0.0; 10];
        for i in 0..3 {
            d[i] = -(se[i] - see * e[i]) - gee[i];
            d[3 + i] = -ges[i] + ss * e[i];
            d[6 + i] = (0..3).map(|al| self.m[al][i] * e[al]).sum::<f64>() * self.inv_h;
        }
        d[9] = -(4.0 * see + ae);
        d
    }
}

fn cross(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn normalize(v: [f64; 3]) -> [f64; 3] {
    let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    [v[0] / n, v[1] / n, v[2] / n]
}

/// Aberrated normal-frame direction n, Doppler factor D and the image of the
/// observer's e_theta(n') in the screen of n (THEORY (D10.1)).
pub fn aberrate(np: &[f64; 3], beta: &[f64; 3]) -> ([f64; 3], f64, [f64; 3]) {
    let b2: f64 = beta.iter().map(|v| v * v).sum();
    let ct = np[2].clamp(-1.0, 1.0);
    let st = (1.0 - ct * ct).max(0.0).sqrt();
    let phi = if np[0] == 0.0 && np[1] == 0.0 { 0.0 } else { np[1].atan2(np[0]) };
    let eth = [ct * phi.cos(), ct * phi.sin(), -st];
    if b2 == 0.0 {
        return (*np, 1.0, eth);
    }
    let g = 1.0 / (1.0 - b2).sqrt();
    let bn: f64 = (0..3).map(|i| beta[i] * np[i]).sum();
    let bhat: [f64; 3] = std::array::from_fn(|i| beta[i] / b2.sqrt());
    let bhn: f64 = (0..3).map(|i| bhat[i] * np[i]).sum();
    let den = g * (1.0 - bn);
    let n: [f64; 3] = std::array::from_fn(|i| (np[i] + (g - 1.0) * bhn * bhat[i] - g * beta[i]) / den);
    let n = normalize(n);
    let bth: f64 = (0..3).map(|i| bhat[i] * eth[i]).sum();
    let sp: [f64; 3] = std::array::from_fn(|i| eth[i] + (g - 1.0) * bth * bhat[i]);
    let sn: f64 = (0..3).map(|i| sp[i] * n[i]).sum();
    let s = normalize(std::array::from_fn(|i| sp[i] - sn * n[i]));
    (n, 1.0 / den, s)
}

/// Cubic spline through (x, y) (x increasing) with end second derivatives from the
/// parabolas through the three end points; value, first and second derivative at xq.
#[allow(clippy::type_complexity)]
pub fn spline3(x: &[f64], y: &[C64], xq: &[f64]) -> Result<(Vec<C64>, Vec<C64>, Vec<C64>), String> {
    let n = x.len();
    if n < 3 || y.len() != n {
        return Err("spline needs at least three points".into());
    }
    let h: Vec<f64> = x.windows(2).map(|w| w[1] - w[0]).collect();
    if h.iter().any(|v| !(*v > 0.0)) {
        return Err("spline abscissae must increase".into());
    }
    let curv = |i: usize| -> C64 {
        // second derivative of the parabola through points i, i+1, i+2
        let d1 = (y[i + 1] - y[i]) / h[i];
        let d2 = (y[i + 2] - y[i + 1]) / h[i + 1];
        (d2 - d1) * (2.0 / (h[i] + h[i + 1]))
    };
    let mut m = vec![C64::new(0.0, 0.0); n];
    m[0] = curv(0);
    m[n - 1] = curv(n - 3);
    if n > 3 {
        // Tridiagonal system for interior second derivatives.
        let k = n - 2;
        let mut a = vec![0.0; k];
        let mut b = vec![0.0; k];
        let mut c = vec![0.0; k];
        let mut d = vec![C64::new(0.0, 0.0); k];
        for r in 0..k {
            let i = r + 1;
            a[r] = h[i - 1];
            b[r] = 2.0 * (h[i - 1] + h[i]);
            c[r] = h[i];
            d[r] = ((y[i + 1] - y[i]) / h[i] - (y[i] - y[i - 1]) / h[i - 1]) * 6.0;
        }
        d[0] -= m[0] * a[0];
        d[k - 1] -= m[n - 1] * c[k - 1];
        for r in 1..k {
            let w = a[r] / b[r - 1];
            b[r] -= w * c[r - 1];
            let prev = d[r - 1];
            d[r] -= prev * w;
        }
        m[k] = d[k - 1] / b[k - 1];
        for r in (0..k - 1).rev() {
            m[r + 1] = (d[r] - m[r + 2] * c[r]) / b[r];
        }
    } else {
        m[1] = (m[0] + m[2]) * 0.5;
    }
    let mut v = Vec::with_capacity(xq.len());
    let mut d1 = Vec::with_capacity(xq.len());
    let mut d2 = Vec::with_capacity(xq.len());
    let mut i = 0usize;
    for &t in xq {
        while i + 2 < n && x[i + 1] < t {
            i += 1;
        }
        let hh = h[i];
        let aa = (x[i + 1] - t) / hh;
        let bb = 1.0 - aa;
        v.push(y[i] * aa + y[i + 1] * bb + (m[i] * (aa * aa * aa - aa) + m[i + 1] * (bb * bb * bb - bb)) * (hh * hh / 6.0));
        d1.push((y[i + 1] - y[i]) / hh - m[i] * ((3.0 * aa * aa - 1.0) * hh / 6.0) + m[i + 1] * ((3.0 * bb * bb - 1.0) * hh / 6.0));
        d2.push(m[i] * aa + m[i + 1] * bb);
    }
    Ok((v, d1, d2))
}

struct GauntEntry {
    target: u32,
    source: u16,
    l: u16,
    m: i16,
    g: f64,
}

pub struct LineOfSight<'a> {
    pub bg: &'a Background,
    pub set: SkySettings,
    pub i_start: usize,
    pub i_obs: usize,
    pub tau_obs: f64,
    n_pix: usize,
    n_rem: usize,
    n_ray: usize,
    rays: Vec<f64>,
    bmat: Vec<T3>,
    npr: Vec<[f64; 3]>,
    /// w_p conj(_sY_lm(n'_p)) for l <= ray_lmax, slots (0, +2, -2), [pix * n_ray + idx].
    tab: [Vec<C64>; 3],
    gaunt: [Vec<GauntEntry>; 3],
    j_vis: usize,
    /// Doppler factor of each pixel (mean template).
    pub doppler: Vec<f64>,
    /// Per node: tau', tau'', q, q', exp(-(tau_obs - tau)).
    bgn: Vec<[f64; 5]>,
    /// Per node: M/H (kappa = (M/H) k).
    mh: Vec<T3>,
    /// Per node: window S and its first two eta derivatives.
    window: Vec<[f64; 3]>,
    /// Per pixel: 1/(4 J_bg(e0)) and e0.
    obs: Vec<(f64, [f64; 3])>,
}

impl<'a> LineOfSight<'a> {
    pub fn new(bg: &'a Background, set: SkySettings) -> Result<Self, String> {
        if set.remainder_lmax < 2 || set.ray_lmax <= set.remainder_lmax || set.lmax < 2 {
            return Err("sky settings need lmax >= 2 and 2 <= remainder_lmax < ray_lmax".into());
        }
        let b2: f64 = set.boost.iter().map(|v| v * v).sum();
        if !(b2 < 0.01) {
            return Err("observer boost must satisfy |beta| < 0.1".into());
        }
        if !bg.eta0.is_finite() {
            return Err("background stops before today (no observer)".into());
        }
        let step = bg.settings.step;
        let i_obs = ((bg.eta0 / step).round() as usize).min(bg.points.len() - 1);
        let tau_obs = bg.points[i_obs].tau;
        let i_start = bg.points[..=i_obs].iter().position(|p| tau_obs - p.tau < set.tau_cut).unwrap_or(0);
        if i_obs < i_start + 2 {
            return Err("line of sight shorter than two storage steps".into());
        }
        let sht = SpinSht::new(set.ray_lmax, set.ray_lmax + 1, 2 * set.ray_lmax + 2)?;
        let n_pix = sht.len();
        let n_ray = modes(set.ray_lmax);
        let n_rem = modes(set.remainder_lmax);
        // Harmonic tables on the ray grid (exact analysis to ray_lmax).
        let mut tab = [vec![Z0; n_pix * n_ray], vec![Z0; n_pix * n_ray], vec![Z0; n_pix * n_ray]];
        for (slot, s) in [0i64, 2, -2].into_iter().enumerate() {
            for l in (s.unsigned_abs() as usize)..=set.ray_lmax {
                for m in -(l as i64)..=(l as i64) {
                    let mut unit = vec![Z0; n_ray];
                    unit[index(l, m)] = C64::new(1.0, 0.0);
                    let vals = sht.synthesize(s, &unit);
                    for p in 0..n_pix {
                        tab[slot][p * n_ray + index(l, m)] = vals[p].conj() * sht.grid.w[p];
                    }
                }
            }
        }
        // Background geometry on the line-of-sight grid and at midpoints.
        let geo: Vec<Geo> = bg.points[i_start..=i_obs]
            .iter()
            .map(|p| {
                let c = alg::commutation_functions(&p.n, &p.a);
                let g = alg::connection(&c);
                Geo {
                    sigma: p.sigma,
                    a: p.a,
                    m: p.m,
                    inv_h: (-p.ln_h).exp(),
                    g: std::array::from_fn(|a| std::array::from_fn(|b| std::array::from_fn(|c| g[a][b][c].re))),
                }
            })
            .collect();
        let n_nodes = geo.len();
        let jbg_obs = &bg.points[i_obs].jg[0];
        let mut rays = vec![0.0; n_nodes * n_pix * STRIDE];
        let mut npr = Vec::with_capacity(n_pix);
        let mut doppler = Vec::with_capacity(n_pix);
        let mut obs = Vec::with_capacity(n_pix);
        for p in 0..n_pix {
            let np = [sht.grid.ehat[3 * p], sht.grid.ehat[3 * p + 1], sht.grid.ehat[3 * p + 2]];
            npr.push(np);
            let (n, dop, s0) = aberrate(&np, &set.boost);
            doppler.push(dop);
            let e0 = [-n[0], -n[1], -n[2]];
            let jb = evaluate_at(0, jbg_obs, bg.settings.lmax, e0).re;
            let u_norm = 1.0 / (4.0 * jb);
            obs.push((u_norm, e0));
            let mut y = [e0[0], e0[1], e0[2], s0[0], s0[1], s0[2], 0.0, 0.0, 0.0, 0.0];
            let mut store = |j: usize, y: &[f64; 10]| {
                let e = [y[0], y[1], y[2]];
                let dy = geo[j].rhs(y);
                let se: [f64; 3] = std::array::from_fn(|i| (0..3).map(|c| geo[j].sigma[i][c] * e[c]).sum());
                let s = [y[3], y[4], y[5]];
                let t = cross(&e, &s);
                let o = (j * n_pix + p) * STRIDE;
                let r = &mut rays[o..o + STRIDE];
                r[..3].copy_from_slice(&e);
                r[3..9].copy_from_slice(&[e[0] * e[0], e[1] * e[1], e[2] * e[2], 2.0 * e[0] * e[1], 2.0 * e[0] * e[2], 2.0 * e[1] * e[2]]);
                r[9..15].copy_from_slice(&[
                    s[0] * s[0] - t[0] * t[0],
                    s[1] * s[1] - t[1] * t[1],
                    s[2] * s[2] - t[2] * t[2],
                    2.0 * (s[0] * s[1] - t[0] * t[1]),
                    2.0 * (s[0] * s[2] - t[0] * t[2]),
                    2.0 * (s[1] * s[2] - t[1] * t[2]),
                ]);
                r[15..21].copy_from_slice(&[s[0] * t[0], s[1] * t[1], s[2] * t[2], s[0] * t[1] + s[1] * t[0], s[0] * t[2] + s[2] * t[0], s[1] * t[2] + s[2] * t[1]]);
                r[21..24].copy_from_slice(&[y[6], y[7], y[8]]);
                r[24] = (-y[9]).exp() * u_norm;
                r[25] = -dy[9];
                r[27..30].copy_from_slice(&[dy[0] - se[0], dy[1] - se[1], dy[2] - se[2]]);
                // Spin-two transport relative to the spherical tangent dyad.
                let phi = e[1].atan2(e[0]);
                let (sp, cp) = phi.sin_cos();
                let ct = e[2].clamp(-1., 1.);
                let st = (1.-ct*ct).max(0.).sqrt();
                let re = s[0]*ct*cp + s[1]*ct*sp - s[2]*st;
                let im = -s[0]*sp + s[1]*cp;
                let norm = re*re+im*im;
                r[30] = (re*re-im*im)/norm;
                r[31] = 2.*re*im/norm;
            };
            store(n_nodes - 1, &y);
            for j in (1..n_nodes).rev() {
                let h = -step;
                let gm = geo[j].lerp(&geo[j - 1]);
                let k1 = geo[j].rhs(&y);
                let y2: [f64; 10] = std::array::from_fn(|i| y[i] + 0.5 * h * k1[i]);
                let k2 = gm.rhs(&y2);
                let y3: [f64; 10] = std::array::from_fn(|i| y[i] + 0.5 * h * k2[i]);
                let k3 = gm.rhs(&y3);
                let y4: [f64; 10] = std::array::from_fn(|i| y[i] + h * k3[i]);
                let k4 = geo[j - 1].rhs(&y4);
                for i in 0..10 {
                    y[i] += h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
                }
                let e = normalize([y[0], y[1], y[2]]);
                let sd: f64 = (0..3).map(|i| y[3 + i] * e[i]).sum();
                let s = normalize(std::array::from_fn(|i| y[3 + i] - sd * e[i]));
                y[..3].copy_from_slice(&e);
                y[3..6].copy_from_slice(&s);
                store(j - 1, &y);
            }
            // d a_e / d eta along the ray by centred differences.
            for j in 0..n_nodes {
                let (a, b) = (j.saturating_sub(1), (j + 1).min(n_nodes - 1));
                let d = (rays[(b * n_pix + p) * STRIDE + 25] - rays[(a * n_pix + p) * STRIDE + 25]) / ((b - a) as f64 * step);
                rays[(j * n_pix + p) * STRIDE + 26] = d;
            }
        }
        // l = 1 part of x(n') per node: B_ij = (3/4pi) int x_i n'_j.
        let bmat = (0..n_nodes)
            .map(|j| {
                let mut b = [[0.0; 3]; 3];
                for p in 0..n_pix {
                    let o = (j * n_pix + p) * STRIDE + 21;
                    for i in 0..3 {
                        for k in 0..3 {
                            b[i][k] += 3.0 / (4.0 * PI) * sht.grid.w[p] * rays[o + i] * npr[p][k];
                        }
                    }
                }
                b
            })
            .collect();
        // Spin-weighted Gaunt coefficients <_sY_lm | Y_LM | _sY_l'm'>.
        let lmax_big = set.lmax + set.remainder_lmax;
        let lf = LogFactorial::new(4 * lmax_big + 32);
        let gaunt_tab = [0i64, 2, -2].map(|s| {
            let mut v = Vec::new();
            for l in (s.unsigned_abs() as usize)..=set.lmax {
                for m in -(l as i64)..=(l as i64) {
                    for lp in (s.unsigned_abs() as usize)..=set.remainder_lmax {
                        for mp in -(lp as i64)..=(lp as i64) {
                            let big_m = m - mp;
                            let lo = (l as i64 - lp as i64).unsigned_abs() as usize;
                            for big_l in lo.max(big_m.unsigned_abs() as usize)..=(l + lp) {
                                let g = gaunt(&lf, s, l as i64, m, big_l as i64, big_m, lp as i64).g;
                                if g.abs() > 1e-15 {
                                    v.push(GauntEntry { target: index(l, m) as u32, source: index(lp, mp) as u16, l: big_l as u16, m: big_m as i16, g });
                                }
                            }
                        }
                    }
                }
            }
            v
        });
        // Node of the visibility maximum fixes the Rayleigh direction.
        let j_vis = (0..n_nodes)
            .max_by(|&a, &b| {
                let v = |j: usize| {
                    let p = &bg.points[i_start + j];
                    p.tau_rate * (-(tau_obs - p.tau)).exp()
                };
                v(a).partial_cmp(&v(b)).unwrap_or(std::cmp::Ordering::Equal)
            })
            .unwrap_or(0);
        let pts = &bg.points[i_start..=i_obs];
        let diff = |f: &dyn Fn(usize) -> f64, j: usize| {
            let (a, b) = (j.saturating_sub(1), (j + 1).min(n_nodes - 1));
            (f(b) - f(a)) / ((b - a) as f64 * step)
        };
        let bgn = (0..n_nodes)
            .map(|j| {
                let p = &pts[j];
                [p.tau_rate, diff(&|i| pts[i].tau_rate, j), p.q, diff(&|i| pts[i].q, j), (-(tau_obs - p.tau)).exp()]
            })
            .collect();
        let mh = pts.iter().map(|p| std::array::from_fn(|a| std::array::from_fn(|b| p.m[a][b] * (-p.ln_h).exp()))).collect();
        // Quintic smoothstep in eta from ln((1+z_ini)/(1+z_on)).
        let eta_a = ((1.0 + bg.settings.cosmology.z_ini) / (1.0 + set.ibp_z_on)).ln();
        let width = set.ibp_width.max(1e-3);
        let window = pts
            .iter()
            .map(|p| {
                let t = ((p.eta - eta_a) / width).clamp(0.0, 1.0);
                if t <= 0.0 || t >= 1.0 {
                    return [if t >= 1.0 { 1.0 } else { 0.0 }, 0.0, 0.0];
                }
                let v = t * t * t * (10.0 - 15.0 * t + 6.0 * t * t);
                let d = 30.0 * t * t * (1.0 - t) * (1.0 - t) / width;
                let dd = 60.0 * t * (1.0 - t) * (1.0 - 2.0 * t) / (width * width);
                [v, d, dd]
            })
            .collect();
        Ok(Self { bg, set, i_start, i_obs, tau_obs, n_pix, n_rem, n_ray, rays, bmat, npr, tab, gaunt: gaunt_tab, j_vis, doppler, bgn, mh, window, obs })
    }

    pub fn nodes(&self) -> usize {
        self.i_obs - self.i_start + 1
    }

    /// Source tensors at node j from the mode record: spin 0 (a0, v, T) and the
    /// spin +-2 tensors divided by sqrt 6, all multiplied by the visibility and
    /// the optical-depth attenuation to the observer.
    fn sources(&self, rec: &ModeRecord, cursor: &mut usize, j: usize) -> Result<[C64; 22], String> {
        let i = self.i_start + j;
        while *cursor + 1 < rec.index.len() && rec.index[*cursor + 1] <= i {
            *cursor += 1;
        }
        let r = *cursor;
        if rec.index[r] > i || (rec.index[r] < i && r + 1 >= rec.index.len()) {
            return Err(format!("mode record does not cover grid point {i}"));
        }
        let (f, r1) = if rec.index[r] == i { (0.0, r) } else { ((i - rec.index[r]) as f64 / (rec.index[r + 1] - rec.index[r]) as f64, r + 1) };
        let p = &self.bg.points[i];
        let att = (-(self.tau_obs - p.tau)).exp();
        let vis = p.tau_rate * att;
        let nl = rec.scatter[r].len() / 3;
        if nl != 9 {
            return Err("line of sight needs source_lmax = 2".into());
        }
        let c: Vec<C64> = (0..27)
            .map(|q| {
                let sc = rec.scatter[r][q] + (rec.scatter[r1][q] - rec.scatter[r][q]) * f;
                let me = rec.metric[r][q] + (rec.metric[r1][q] - rec.metric[r][q]) * f;
                sc * vis + me * att
            })
            .collect();
        let mut out = [Z0; 22];
        out[0] = c[0] / (4.0 * PI).sqrt();
        out[1..4].copy_from_slice(&vector_from_y1(&c[1..4]));
        out[4..10].copy_from_slice(&tensor_from_y2(&c[4..9]));
        let s6 = 6.0f64.sqrt();
        let tp = tensor_from_y2(&c[13..18]);
        let tm = tensor_from_y2(&c[22..27]);
        for q in 0..6 {
            out[10 + q] = tp[q] / s6;
            out[16 + q] = tm[q] / s6;
        }
        Ok(out)
    }

    /// Harmonic response a^{T,E,B}_lm(k) for l <= lmax of one mode (unit R).
    pub fn respond(&self, k: &[f64; 3], rec: &ModeRecord) -> Result<SkyResponse, String> {
        let n_nodes = self.nodes();
        let (n_pix, n_rem, n_ray) = (self.n_pix, self.n_rem, self.n_ray);
        let lh = self.set.remainder_lmax;
        let big = self.set.lmax + lh;
        let bk = |j: usize| -> [f64; 3] { std::array::from_fn(|c| (0..3).map(|i| self.bmat[j][i][c] * k[i]).sum()) };
        let b0 = bk(self.j_vis);
        let bn = (b0[0] * b0[0] + b0[1] * b0[1] + b0[2] * b0[2]).sqrt();
        let qhat = if bn > 0.0 { [b0[0] / bn, b0[1] / bn, b0[2] / bn] } else { [0.0, 0.0, 1.0] };
        let qmag: Vec<f64> = (0..n_nodes)
            .map(|j| {
                let b = bk(j);
                b[0] * qhat[0] + b[1] * qhat[1] + b[2] * qhat[2]
            })
            .collect();
        let qn: Vec<f64> = self.npr.iter().map(|n| n[0] * qhat[0] + n[1] * qhat[1] + n[2] * qhat[2]).collect();
        // Remainder harmonics per node: h[slot][j * n_rem + idx].
        let mut h = [vec![Z0; n_nodes * n_rem], vec![Z0; n_nodes * n_rem], vec![Z0; n_nodes * n_rem]];
        let mut cursor = 0usize;
        let mut tail: f64 = 0.0;
        let mut field = [vec![Z0; n_pix], vec![Z0; n_pix], vec![Z0; n_pix]];
        let check_every = (n_nodes / 24).max(1);
        // Integration by parts of -4 J0 Z_kk (khat.e)^2 (erratum E3): g, g', g''.
        if rec.ibp.len() != rec.eta.len() {
            return Err("mode record lacks the integration-by-parts scalar".into());
        }
        let etas: Vec<f64> = (0..n_nodes).map(|j| self.bg.points[self.i_start + j].eta).collect();
        let (g0, g1, g2) = spline3(&rec.eta, &rec.ibp, &etas)?;
        let kap: Vec<[f64; 3]> = self.mh.iter().map(|m| std::array::from_fn(|a| (0..3).map(|b| m[a][b] * k[b]).sum())).collect();
        for j in 0..n_nodes {
            let src = self.sources(rec, &mut cursor, j)?;
            let a0 = src[0];
            let [taup, taupp, q, qp, att_tau] = self.bgn[j];
            let (gv, gd, gdd) = (g0[j], g1[j], g2[j]);
            let kj = kap[j];
            let [sw, sw1, sw2] = self.window[j];
            for p in 0..n_pix {
                let r = &self.rays[(j * n_pix + p) * STRIDE..(j * n_pix + p + 1) * STRIDE];
                let phase = k[0] * r[21] + k[1] * r[22] + k[2] * r[23] - qmag[j] * qn[p];
                let u = C64::from_polar(r[24], phase);
                let mut t = a0 + src[1] * r[0] + src[2] * r[1] + src[3] * r[2];
                let (mut p1, mut p2, mut m1, mut m2) = (Z0, Z0, Z0, Z0);
                for q in 0..6 {
                    t += src[4 + q] * r[3 + q];
                    p1 += src[10 + q] * r[9 + q];
                    p2 += src[10 + q] * r[15 + q];
                    m1 += src[16 + q] * r[9 + q];
                    m2 += src[16 + q] * r[15 + q];
                }
                // Windowed integration by parts of f (kappa.e)^2, f = -4 W g (erratum E3):
                // 4 W [S bracket + (S'' + q S' + 2 S' w1) g + 2 S' g'] + (1 - S) f (kappa.e)^2.
                let w1 = taup + r[25];
                let w2 = w1 * w1 + taupp + r[26];
                if sw > 0.0 {
                    let kr = kj[0] * r[27] + kj[1] * r[28] + kj[2] * r[29];
                    let bracket = gv * (w2 + qp + q * w1) + gd * (2.0 * w1 + q) + gdd - IU * gv * kr;
                    let ibp = bracket * sw + gv * (sw2 + q * sw1 + 2.0 * sw1 * w1) + gd * (2.0 * sw1);
                    t += ibp * (4.0 * att_tau);
                }
                if sw < 1.0 {
                    let ke = kj[0] * r[0] + kj[1] * r[1] + kj[2] * r[2];
                    t += gv * (-4.0 * att_tau * (1.0 - sw) * ke * ke);
                }
                field[0][p] = u * t;
                // (Q + iU)_obs from the spin -2 source, (Q - iU)_obs from spin +2.
                field[1][p] = u * (m1 - IU * m2 * 2.0);
                field[2][p] = u * (p1 + IU * p2 * 2.0);
            }
            let full = j % check_every == 0 || j == self.j_vis;
            let width = if full { n_ray } else { n_rem };
            for slot in 0..3 {
                let mut acc = vec![Z0; width];
                for (p, v) in field[slot].iter().enumerate() {
                    if *v == Z0 {
                        continue;
                    }
                    let row = &self.tab[slot][p * n_ray..p * n_ray + width];
                    for (a, t) in acc.iter_mut().zip(row) {
                        *a += t * v;
                    }
                }
                h[slot][j * n_rem..(j + 1) * n_rem].copy_from_slice(&acc[..n_rem]);
                if full {
                    let total: f64 = acc.iter().map(|v| v.norm_sqr()).sum();
                    let high: f64 = acc[n_rem..].iter().map(|v| v.norm_sqr()).sum();
                    if total > 0.0 {
                        tail = tail.max(high / total);
                    }
                }
            }
        }
        // Radial (time) integral with the Bessel factor on refined nodes.
        let step = self.bg.settings.step;
        let mut sacc = [vec![Z0; (big + 1) * n_rem], vec![Z0; (big + 1) * n_rem], vec![Z0; (big + 1) * n_rem]];
        let mut jl = vec![0.0; big + 1];
        let mut hh = vec![Z0; n_rem];
        for j in 0..n_nodes - 1 {
            let (q0, q1) = (qmag[j], qmag[j + 1]);
            let r = (((q1 - q0).abs() / self.set.dq_max).ceil() as usize).max(1);
            let w = step / r as f64;
            for t in 0..=r {
                let f = t as f64 / r as f64;
                let wt = if t == 0 || t == r { 0.5 * w } else { w };
                spherical_bessel(big, (q0 + (q1 - q0) * f).abs(), &mut jl);
                let sign_q = if q0 + (q1 - q0) * f < 0.0 { -1.0 } else { 1.0 };
                for slot in 0..3 {
                    let (ha, hb) = (&h[slot][j * n_rem..(j + 1) * n_rem], &h[slot][(j + 1) * n_rem..(j + 2) * n_rem]);
                    for (o, (x, y)) in hh.iter_mut().zip(ha.iter().zip(hb)) {
                        *o = (x + (y - x) * f) * wt;
                    }
                    let acc = &mut sacc[slot];
                    for (l, &jv) in jl.iter().enumerate() {
                        let jv = if sign_q < 0.0 && l % 2 == 1 { -jv } else { jv };
                        if jv == 0.0 {
                            continue;
                        }
                        for (a, v) in acc[l * n_rem..(l + 1) * n_rem].iter_mut().zip(&hh) {
                            *a += v * jv;
                        }
                    }
                }
            }
        }
        // Rayleigh contraction: a_lm = sum 4 pi i^L Y*_LM(qhat) G S_{L, l'm'}.
        let yq = ylm_all(big, &qhat);
        let ipow = [C64::new(1.0, 0.0), IU, C64::new(-1.0, 0.0), -IU];
        let n_out = modes(self.set.lmax);
        let mut a = [vec![Z0; n_out], vec![Z0; n_out], vec![Z0; n_out]];
        for slot in 0..3 {
            for e in &self.gaunt[slot] {
                let (bl, bm) = (e.l as usize, e.m as i64);
                let f = ipow[bl % 4] * yq[index(bl, bm)].conj() * (4.0 * PI * e.g);
                a[slot][e.target as usize] += f * sacc[slot][bl * n_rem + e.source as usize];
            }
        }
        let [mut t, ap, am] = a;
        // Observer boundary term of the integration by parts (only l <= 1 without boost).
        {
            let jn = n_nodes - 1;
            let [taup, _, q, _, _] = self.bgn[jn];
            let kj = kap[jn];
            let (gv, gd) = (g0[jn], g1[jn]);
            let mut acc = vec![Z0; n_ray];
            for (p, &(u_norm, e0)) in self.obs.iter().enumerate() {
                let a_e = self.rays[(jn * n_pix + p) * STRIDE + 25];
                let ke = kj[0] * e0[0] + kj[1] * e0[1] + kj[2] * e0[2];
                let b = (IU * gv * ke - gv * (taup + a_e + q) - gd) * (4.0 * u_norm);
                for (o, tv) in acc.iter_mut().zip(&self.tab[0][p * n_ray..(p + 1) * n_ray]) {
                    *o += tv * b;
                }
            }
            for l in 0..=self.set.lmax.min(self.set.ray_lmax) {
                for m in -(l as i64)..=(l as i64) {
                    t[index(l, m)] += acc[index(l, m)];
                }
            }
        }
        let e: Vec<C64> = ap.iter().zip(&am).map(|(x, y)| -(x + y) * 0.5).collect();
        let b: Vec<C64> = ap.iter().zip(&am).map(|(x, y)| (x - y) * IU * 0.5).collect();
        Ok(SkyResponse { t, e, b, tail })
    }
}

/// Mean (background) sky of a boosted observer in micro-kelvin (R113 template
/// read off the transported photon harmonics at the observer): T, E, B a_lm for
/// l <= lmax, with Delta T = T_CMB ((D^4 J(n)/Jbar)^(1/4) - 1) and the linear
/// polarization T_CMB D^4 (Q +- iU)(n) / (4 D^4 J(n)) rotated into the observer dyad.
pub fn mean_sky(bg: &Background, i_obs: usize, lmax: usize, boost: &[f64; 3], t_cmb_uk: f64) -> Result<[Vec<C64>; 3], String> {
    let lbg = bg.settings.lmax;
    let nt = lmax + lbg + 8;
    let sht = SpinSht::new(lmax, nt, 2 * nt + 2)?;
    let p = &bg.points[i_obs];
    let jbar = p.jg[0][0].re / (4.0 * PI).sqrt();
    let n = sht.len();
    let (mut t, mut qp, mut qm) = (vec![Z0; n], vec![Z0; n], vec![Z0; n]);
    for i in 0..n {
        let np = [sht.grid.ehat[3 * i], sht.grid.ehat[3 * i + 1], sht.grid.ehat[3 * i + 2]];
        let (dir, dop, s0) = aberrate(&np, boost);
        let e0 = [-dir[0], -dir[1], -dir[2]];
        let j = evaluate_at(0, &p.jg[0], lbg, e0).re * dop.powi(4);
        t[i] = C64::new(t_cmb_uk * ((j / jbar).powf(0.25) - 1.0), 0.0);
        let ct = e0[2].clamp(-1.0, 1.0);
        let st = (1.0 - ct * ct).max(0.0).sqrt();
        let phi = if e0[0] == 0.0 && e0[1] == 0.0 { 0.0 } else { e0[1].atan2(e0[0]) };
        let eth = [ct * phi.cos(), ct * phi.sin(), -st];
        let eph = [-phi.sin(), phi.cos(), 0.0];
        let chi = (s0[0] * eph[0] + s0[1] * eph[1] + s0[2] * eph[2]).atan2(s0[0] * eth[0] + s0[1] * eth[1] + s0[2] * eth[2]);
        let f = t_cmb_uk * dop.powi(4) / (4.0 * j);
        qp[i] = C64::from_polar(f, 2.0 * chi) * evaluate_at(-2, &p.jg[2], lbg, e0);
        qm[i] = C64::from_polar(f, -2.0 * chi) * evaluate_at(2, &p.jg[1], lbg, e0);
    }
    let at = sht.analyze(0, &t);
    let ap = sht.analyze(2, &qp);
    let am = sht.analyze(-2, &qm);
    let e = ap.iter().zip(&am).map(|(x, y)| -(x + y) * 0.5).collect();
    let b = ap.iter().zip(&am).map(|(x, y)| (x - y) * IU * 0.5).collect();
    Ok([at, e, b])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::lie::{linear_coefficients, quadratic_coefficients};

    #[test]
    fn rkte_view_preserves_antipodal_exchange_once_for_complex_stokes() {
        let mut native: [Vec<C64>; 3] = std::array::from_fn(|_| vec![Z0; modes(3)]);
        native[0][index(1, 1)] = C64::new(0.2, -0.4);
        native[1][index(2, 1)] = C64::new(0.3, 0.7);
        native[2][index(2, -2)] = C64::new(-0.6, 0.1);
        native[2][index(3, 2)] = C64::new(0.2, -0.8);
        let canonical = RkteScreenCoefficients::from_native(&native).unwrap();
        let direction = normalize([0.48, -0.6, 0.64]);
        let intensity = evaluate_at(0, &native[0], 3, direction);
        let native_plus = evaluate_at(2, &native[1], 3, direction);
        let native_minus = evaluate_at(-2, &native[2], 3, direction);
        // The two source Fourier helicities are independent: this screen has
        // complex Q and U and cannot be converted by taking a conjugate.
        assert!((native_plus.conj() - native_minus).norm() > 0.01);
        let q = (native_plus + native_minus) * 0.5;
        let u = (native_plus - native_minus) / (2. * IU);
        assert!(u.norm() > 0.01);
        for psi in [0., 0.37, -0.91] {
            let rot = C64::from_polar(1., 2. * psi);
            let mut ray = [0.; STRIDE];
            ray[..3].copy_from_slice(&direction);
            ray[30] = rot.re;
            ray[31] = rot.im;
            // Photon-direction reversal changes the sign of U once; the
            // transported screen then supplies the existing opposite phases.
            let expected = [intensity, rot * (q - IU * u), rot.conj() * (q + IU * u)];
            let actual = ray_stokes(canonical, &ray);
            for (a, b) in actual.iter().zip(expected) {
                assert!((*a - b).norm() < 2e-14);
            }
        }
    }

    #[test]
    fn tensor_and_vector_inverses_and_spin_two_contraction() {
        let x = [[0.3, -0.2, 0.7], [-0.2, -0.5, 0.1], [0.7, 0.1, 0.2]];
        let q = quadratic_coefficients(&x);
        let t = tensor_from_y2(&q[4..9]);
        let tr = (x[0][0] + x[1][1] + x[2][2]) / 3.0;
        let expect = [x[0][0] - tr, x[1][1] - tr, x[2][2] - tr, x[0][1], x[0][2], x[1][2]];
        for (a, b) in t.iter().zip(&expect) {
            assert!((a - C64::new(*b, 0.0)).norm() < 1e-14);
        }
        let v = vector_from_y1(&linear_coefficients(&[0.4, -1.1, 0.25])[1..4]);
        for (a, b) in v.iter().zip(&[0.4, -1.1, 0.25]) {
            assert!((a - C64::new(*b, 0.0)).norm() < 1e-14);
        }
        // sum c_m _{+-2}Y_2m(e) = T:mm / sqrt6 with m = e_theta +- i e_phi, complex c.
        let c: Vec<C64> = (0..5).map(|i| C64::new(0.3 * i as f64 - 0.5, 0.17 * (i * i) as f64 - 0.2)).collect();
        let tc = tensor_from_y2(&c);
        let full = |t: &[C64; 6]| -> [[C64; 3]; 3] { [[t[0], t[3], t[4]], [t[3], t[1], t[5]], [t[4], t[5], t[2]]] };
        let tm = full(&tc);
        for e in [[0.48, -0.6, 0.64], [0.0, 0.6, -0.8], [-0.36, 0.0, 0.933_380_951_166_241_3]] {
            let e = normalize(e);
            let ct = e[2];
            let st = (1.0 - ct * ct).sqrt();
            let phi = e[1].atan2(e[0]);
            let eth = [ct * phi.cos(), ct * phi.sin(), -st];
            let eph = [-phi.sin(), phi.cos(), 0.0];
            let mut a = vec![Z0; modes(2)];
            a[4..9].copy_from_slice(&c);
            for (s, sign) in [(2i64, 1.0), (-2, -1.0)] {
                let m: [C64; 3] = std::array::from_fn(|i| C64::new(eth[i], sign * eph[i]));
                let mut tmm = Z0;
                for i in 0..3 {
                    for j in 0..3 {
                        tmm += tm[i][j] * m[i] * m[j];
                    }
                }
                let direct = evaluate_at(s, &a, 2, e);
                assert!((direct - tmm / 6.0f64.sqrt()).norm() < 1e-13, "s {s}: {direct} vs {}", tmm / 6.0f64.sqrt());
            }
            // Spin 0: a0 + v.e + T:ee reproduces the l <= 2 synthesis.
            let mut b = vec![Z0; modes(2)];
            for (i, v) in b.iter_mut().enumerate() {
                *v = C64::new(0.1 * i as f64 - 0.3, 0.05 * i as f64);
            }
            let v = vector_from_y1(&b[1..4]);
            let t2 = full(&tensor_from_y2(&b[4..9]));
            let mut val = b[0] / (4.0 * PI).sqrt();
            for i in 0..3 {
                val += v[i] * e[i];
                for j in 0..3 {
                    val += t2[i][j] * e[i] * e[j];
                }
            }
            assert!((val - evaluate_at(0, &b, 2, e)).norm() < 1e-13);
        }
    }

    #[test]
    fn spherical_bessel_matches_reference_values() {
        // scipy.special.spherical_jn reference values.
        let cases: [(usize, f64, f64); 8] = [
            (0, 2.5, 0.23938885764158263),
            (1, 0.7, 0.2220982778337739),
            (5, 3.7, 0.038613656933813544),
            (12, 30.0, 0.03284742792427147),
            (30, 10.0, 2.512057384998957e-13),
            (30, 50.0, -0.0014946734536051033),
            (40, 41.0, 0.028791000711595308),
            (3, 2e-4, 7.619047602116428e-14),
        ];
        let mut out = vec![0.0; 41];
        for (l, x, v) in cases {
            spherical_bessel(40, x, &mut out);
            assert!((out[l] - v).abs() <= 1e-11 * v.abs().max(1e-300) + 1e-16, "j_{l}({x}) = {} vs {v}", out[l]);
        }
    }

    #[test]
    #[ignore]
    fn debug_flrw_cl() {
        use crate::perturb::background::tests::flat_cosmology;
        use crate::perturb::background::{BackgroundSettings, InitialLie, IonizationTable};
        use crate::perturb::mode::{Engine, ModeSettings};
        use rayon::prelude::*;
        let Ok(path) = std::env::var("R160_XE") else { return };
        let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
        let ion = IonizationTable::load(std::path::Path::new(&path)).unwrap();
        let step = env("R160_STEP", 0.005);
        let mut cos = flat_cosmology();
        cos.omega_lambda = 0.6861356918615494;
        // Put today on the storage grid.
        cos.z_ini = ((((1.0 + cos.z_ini) as f64).ln() / step).round() * step).exp() - 1.0;
        let lmax_bg = env("R160_LMAX", 8.0) as usize;
        let bg = Background::build(BackgroundSettings { cosmology: cos, lie: InitialLie::default(), lmax: lmax_bg, step, z_end: -0.02, substeps: 4, collisions: Default::default() }, &ion).unwrap();
        let eng = Engine::new(&bg, ModeSettings { cfl: env("R160_CFL", 0.25), ibp: env("R160_IBP", 1.0) > 0.5, ..Default::default() }).unwrap();
        let lout = env("R160_LOUT", 30.0) as usize;
        let los = LineOfSight::new(&bg, SkySettings { lmax: lout, remainder_lmax: env("R160_LH", 2.0) as usize, ray_lmax: env("R160_LG", 4.0) as usize, dq_max: env("R160_DQ", 0.2), ..Default::default() }).unwrap();
        println!("eta0 {} i_obs {} eta_obs {} i_start {} nodes {} tau_obs {}", bg.eta0, los.i_obs, bg.points[los.i_obs].eta, los.i_start, los.nodes(), los.tau_obs);
        let kmax = env("R160_KMAX", 0.02);
        let nlog = env("R160_NLOG", 120.0) as usize;
        let k_lin0 = env("R160_KLIN", 2e-3);
        let dk = env("R160_DK", 3.6e-5);
        // Log grid to k_lin0, then linear: weights in ln k by the trapezoid on the union.
        let mut ks: Vec<f64> = (0..nlog).map(|i| (1e-5f64.ln() + (k_lin0.ln() - 1e-5f64.ln()) * i as f64 / nlog as f64).exp()).collect();
        let mut kk = k_lin0;
        while kk <= kmax {
            ks.push(kk);
            kk += dk;
        }
        let n = ks.len();
        let lk: Vec<f64> = ks.iter().map(|k| k.ln()).collect();
        let w: Vec<f64> = (0..n).map(|i| 0.5 * (if i + 1 < n { lk[i + 1] - lk[i] } else { 0.0 } + if i > 0 { lk[i] - lk[i - 1] } else { 0.0 })).collect();
        let t0 = std::time::Instant::now();
        let resp: Vec<(f64, SkyResponse)> = ks
            .par_iter()
            .map(|&kmpc| {
                let k = [0.0, 0.0, kmpc * bg.kappa_per_mpc];
                let (rec, _) = eng.run_to(&k, los.i_obs).unwrap();
                (kmpc, los.respond(&k, &rec).unwrap())
            })
            .collect();
        println!("modes {} in {:.1}s, max tail {:.2e}", n, t0.elapsed().as_secs_f64(), resp.iter().map(|r| r.1.tail).fold(0.0, f64::max));
        let as_ = 2.1e-9;
        let t_uk = 2.7255e6;
        if std::env::var("R160_DUMP").is_ok() {
            for (i, (kk, r)) in resp.iter().enumerate() {
                let f = |l: usize| r.t[index(l, 0)].norm_sqr() * w[i] * as_ * t_uk * t_uk / (2 * l + 1) as f64;
                println!("DUMP {kk:.8e} {:.6e} {:.6e} {:.6e} {:.6e}", f(2), f(3), f(4), f(5));
            }
        }
        for l in 2..=lout {
            let (mut tt, mut ee, mut te, mut bb) = (0.0, 0.0, 0.0, 0.0);
            for (i, (_, r)) in resp.iter().enumerate() {
                let (at, ae, ab) = (r.t[index(l, 0)], r.e[index(l, 0)], r.b[index(l, 0)]);
                let ww = w[i] * as_ * t_uk * t_uk / (2 * l + 1) as f64;
                tt += ww * at.norm_sqr();
                ee += ww * ae.norm_sqr();
                bb += ww * ab.norm_sqr();
                te += ww * (at * ae.conj()).re;
            }
            println!("CL {l} {tt:.8e} {ee:.8e} {bb:.8e} {te:.8e}");
        }
    }

    fn toy_background(lie: crate::perturb::background::InitialLie, lmax: usize) -> Background {
        use crate::perturb::background::tests::{flat_cosmology, toy_ionization};
        use crate::perturb::background::BackgroundSettings;
        Background::build(BackgroundSettings { cosmology: flat_cosmology(), lie, lmax, step: 0.005, z_end: -0.02, substeps: 4, collisions: Default::default() }, &toy_ionization()).unwrap()
    }

    /// V11: an active rotation of the whole configuration about z by one ray-grid
    /// pixel multiplies every response coefficient by exp(-i m alpha).
    #[test]
    fn rotation_by_one_ray_pixel_rotates_every_response() {
        use crate::geom::lie::canonical_algebra;
        use crate::perturb::background::InitialLie;
        use crate::perturb::mode::{Engine, ModeSettings};
        use nalgebra::{Matrix3, Rotation3};
        let set = SkySettings { lmax: 6, remainder_lmax: 4, ray_lmax: 6, ..Default::default() };
        let alpha = 2.0 * PI / (2 * set.ray_lmax + 2) as f64;
        let r0 = Rotation3::from_euler_angles(0.3, -0.7, 1.1).into_inner();
        let rz = Rotation3::from_euler_angles(0.0, 0.0, alpha).into_inner();
        let make = |r: &Matrix3<f64>| {
            let (n, a) = canonical_algebra("II", 1e-6, r).unwrap();
            let s = r * Matrix3::from_diagonal(&nalgebra::Vector3::new(0.03, -0.01, -0.02)) * r.transpose();
            InitialLie { shear: std::array::from_fn(|i| std::array::from_fn(|j| s[(i, j)])), n, a }
        };
        let bg1 = toy_background(make(&r0), 6);
        let bg2 = toy_background(make(&(rz * r0)), 6);
        // Rotation covariance of the code, not of the integrator: adaptive steps chosen
        // from roundoff-different error estimates would differ at the tolerance level,
        // so this check runs the fixed-step legacy path (R161 C9).
        let fixed = ModeSettings { imex: None, ..Default::default() };
        let (e1, e2) = (Engine::new(&bg1, fixed.clone()).unwrap(), Engine::new(&bg2, fixed).unwrap());
        let (l1, l2) = (LineOfSight::new(&bg1, set.clone()).unwrap(), LineOfSight::new(&bg2, set.clone()).unwrap());
        let k1 = nalgebra::Vector3::new(0.31, -0.52, 0.795) * (0.004 * bg1.kappa_per_mpc);
        let k2 = rz * k1;
        let (k1, k2) = ([k1[0], k1[1], k1[2]], [k2[0], k2[1], k2[2]]);
        let a1 = l1.respond(&k1, &e1.run_to(&k1, l1.i_obs).unwrap().0).unwrap();
        let a2 = l2.respond(&k2, &e2.run_to(&k2, l2.i_obs).unwrap().0).unwrap();
        for (x, y) in [(&a1.t, &a2.t), (&a1.e, &a2.e), (&a1.b, &a2.b)] {
            let scale = x.iter().map(|v| v.norm()).fold(0.0, f64::max);
            for l in 0..=set.lmax {
                for m in -(l as i64)..=(l as i64) {
                    let want = x[index(l, m)] * C64::from_polar(1.0, -(m as f64) * alpha);
                    assert!((y[index(l, m)] - want).norm() < 1e-8 * scale, "l {l} m {m}: {} vs {want}", y[index(l, m)]);
                }
            }
        }
    }

    /// V12: a small observer boost along z shifts the temperature response by the
    /// first-order aberration operator a'_lm = a_lm + beta [(l-1) c_lm a_{l-1,m}
    /// - (l+2) c_{l+1,m} a_{l+1,m}], c_lm = sqrt((l^2 - m^2)/((2l+1)(2l-1))).
    #[test]
    fn small_boost_matches_first_order_aberration() {
        use crate::perturb::background::InitialLie;
        use crate::perturb::mode::{Engine, ModeSettings};
        let bg = toy_background(InitialLie::default(), 8);
        let eng = Engine::new(&bg, ModeSettings::default()).unwrap();
        let beta = 1e-3;
        let l0 = LineOfSight::new(&bg, SkySettings { lmax: 13, remainder_lmax: 4, ray_lmax: 8, ..Default::default() }).unwrap();
        let l1 = LineOfSight::new(&bg, SkySettings { lmax: 12, remainder_lmax: 4, ray_lmax: 8, boost: [0.0, 0.0, beta], ..Default::default() }).unwrap();
        let s = 0.004 * bg.kappa_per_mpc;
        let k = [0.36 * s, 0.48 * s, 0.8 * s];
        let rec = eng.run_to(&k, l0.i_obs).unwrap().0;
        let a0 = l0.respond(&k, &rec).unwrap();
        let a1 = l1.respond(&k, &rec).unwrap();
        let c = |l: i64, m: i64| if m.abs() >= l { 0.0 } else { (((l * l - m * m) as f64) / ((2 * l + 1) * (2 * l - 1)) as f64).sqrt() };
        let mut worst: f64 = 0.0;
        let mut shift: f64 = 0.0;
        for l in 2..=12i64 {
            for m in -l..=l {
                let at = |ll: i64| if m.abs() > ll { Z0 } else { a0.t[index(ll as usize, m)] };
                let pred = at(l) + (at(l - 1) * ((l - 1) as f64 * c(l, m)) - at(l + 1) * ((l + 2) as f64 * c(l + 1, m))) * beta;
                worst = worst.max((a1.t[index(l as usize, m)] - pred).norm());
                shift = shift.max((pred - at(l)).norm());
            }
        }
        assert!(shift > 0.0 && worst < 3e-2 * shift, "first-order shift {shift:.3e}, residual {worst:.3e}");
    }

    #[test]
    fn spline_reproduces_smooth_functions_and_derivatives() {
        let x: Vec<f64> = (0..60).map(|i| (i as f64 * 0.11).powf(1.3)).collect();
        let y: Vec<C64> = x.iter().map(|t| C64::new(t.sin(), (0.5 * t).cos())).collect();
        let q: Vec<f64> = (0..200).map(|i| x[0] + (x[59] - x[0]) * i as f64 / 199.0).collect();
        let (v, d1, d2) = spline3(&x, &y, &q).unwrap();
        for (i, t) in q.iter().enumerate() {
            let edge = i < 10 || i > 189;
            assert!((v[i] - C64::new(t.sin(), (0.5 * t).cos())).norm() < if edge { 2e-3 } else { 2e-5 }, "value at {t}");
            if edge {
                // first-order end conditions for the curvature
                assert!((d2[i] - C64::new(-t.sin(), -0.25 * (0.5 * t).cos())).norm() < 0.2);
                continue;
            }
            assert!((d1[i] - C64::new(t.cos(), -0.5 * (0.5 * t).sin())).norm() < 2e-3, "first derivative at {t}: {}", d1[i]);
            assert!((d2[i] - C64::new(-t.sin(), -0.25 * (0.5 * t).cos())).norm() < 3e-2, "second derivative at {t}: {}", d2[i]);
        }
    }
}

impl LineOfSight<'_>{
    /// Independent spin-zero direct-ray diagnostic with full source
    /// harmonics and explicit initial boundary. Requires ibp=false.
    /// Within each storage interval amplitude and phase are interpolated
    /// linearly and their oscillatory integral evaluated analytically.
    pub fn direct_intensity(&self,k:&[f64;3],rec:&ModeRecord,initial:&[C64])->Result<Vec<C64>,String>{
        if rec.ibp.iter().any(|x|x.norm()>1e-300){return Err("direct intensity requires raw, not IBP-removed source".into());}
        if self.set.boost.iter().any(|v|*v!=0.){return Err("direct oracle restricts observer to normal frame".into());}
        let n=self.nodes();let mut v=vec![Z0;self.n_pix];let mut old=vec![Z0;self.n_pix];let mut phase0=vec![0.;self.n_pix];
        let mut cursor=0usize;
        for j in 0..n{
            let i=self.i_start+j;
            while cursor+1<rec.index.len()&&rec.index[cursor+1]<=i{cursor+=1;}
            if rec.index[cursor]!=i{return Err("direct oracle requires source at every storage node".into());}
            let c=&rec.scatter[cursor];let m=&rec.metric[cursor];let nl=c.len()/3;
            let l=((nl as f64).sqrt() as usize)-1;
            let bg=&self.bg.points[i];let att=(-(self.tau_obs-bg.tau)).exp();
            let src:Vec<_>=(0..nl).map(|q|(bg.tau_rate*c[q]+m[q])*att).collect();
            for p in 0..self.n_pix{
                let ray=&self.rays[(j*self.n_pix+p)*STRIDE..(j*self.n_pix+p+1)*STRIDE];
                let dir=[ray[0],ray[1],ray[2]];
                let a=evaluate_at(0,&src,l,dir)*ray[24];
                let ph=k[0]*ray[21]+k[1]*ray[22]+k[2]*ray[23];
                if j==0{
                    let il=(initial.len() as f64).sqrt() as usize-1;
                    v[p]=evaluate_at(0,initial,il,dir)*C64::from_polar(ray[24]*att,ph);
                }else{
                    let (f0,f1)=affine_phase_moments(ph-phase0[p]);
                    v[p]+=C64::from_polar(self.bg.settings.step,phase0[p])*(old[p]*f0+(a-old[p])*f1);
                }
                old[p]=a;phase0[p]=ph;
            }
        }
        let nout=modes(self.set.lmax);let mut o=vec![Z0;nout];
        if nout>self.n_ray{return Err("direct angular oracle needs ray_lmax>=lmax".into());}
        for (p,x) in v.iter().enumerate(){for j in 0..nout{o[j]+=*x*self.tab[0][p*self.n_ray+j];}}
        Ok(o)
    }
    /// Exact observer-frame intensity projection of a known local harmonic
    /// field. For pure spatial gauge it is the removable observer rotation.
    pub fn local_intensity(&self,coeff:&[C64])->Result<Vec<C64>,String>{
        let n=modes(self.set.lmax);if n>self.n_ray{return Err("ray resolution".into());}
        let l=(coeff.len()as f64).sqrt()as usize-1;
        let mut o=vec![Z0;n];
        for (p,(w,dir))in self.obs.iter().enumerate(){
            let a=evaluate_at(0,coeff,l,*dir)* *w;
            for j in 0..n{o[j]+=a*self.tab[0][p*self.n_ray+j];}
        }Ok(o)
    }
}

/// Oscillatory moments of 1 and t on the unit interval.
fn affine_phase_moments(delta: f64) -> (C64, C64) {
    let z = IU * delta;
    if delta.abs() < 0.05 {
        let mut term = C64::new(1.0, 0.0);
        let (mut m0, mut m1) = (term, term * 0.5);
        for j in 1..=12 {
            term *= z / j as f64;
            m0 += term / (j + 1) as f64;
            m1 += term / (j + 2) as f64;
        }
        return (m0, m1);
    }
    let endpoint = C64::from_polar(1.0, delta);
    let m0 = (endpoint - C64::new(1.0, 0.0)) / z;
    (m0, (endpoint - m0) / z)
}
fn finite_coefficients(c: &[C64]) -> bool {
    c.iter().all(|v| v.re.is_finite() && v.im.is_finite())
}

fn harmonic_degree(n: usize) -> Result<usize, String> {
    let q = (n as f64).sqrt() as usize;
    if q == 0 || q * q != n {
        return Err("invalid harmonic block length".into());
    }
    Ok(q - 1)
}
// Antipodal sky direction exchanges source helicities (as in mean_sky).
// The checked view names source P_+ = Q-iU and P_- = Q+iU. The existing
// antipodal map sends them to observer-native +2 and -2 respectively. Thus
// this preserves the physical exchange once, with no extra slot swap or
// conjugation of independent complex Fourier coefficients.
fn ray_stokes(c: RkteScreenCoefficients<'_>, r: &[f64]) -> [C64; 3] {
    let [intensity, plus, minus] = c.evaluate_at([r[0], r[1], r[2]]);
    let rot = C64::new(r[30], r[31]);
    [intensity, rot * plus, rot.conj() * minus]
}
impl LineOfSight<'_> {
    fn project_stokes(&self, pixels: &[[C64; 3]]) -> Result<[Vec<C64>; 3], String> {
        let n = modes(self.set.lmax);
        if n > self.n_ray {
            return Err("direct spin receiver needs ray_lmax >= output lmax".into());
        }
        let mut a: [Vec<C64>; 3] = std::array::from_fn(|_| vec![Z0; n]);
        for (p, v) in pixels.iter().enumerate() {
            for slot in 0..3 {
                for (m, y) in a[slot]
                    .iter_mut()
                    .zip(&self.tab[slot][p * self.n_ray..p * self.n_ray + n])
                {
                    *m += *y * v[slot];
                }
            }
        }
        let [t, plus, minus] = a;
        let e = plus
            .iter()
            .zip(&minus)
            .map(|(a, b)| -(*a + *b) * 0.5)
            .collect();
        let b = plus
            .iter()
            .zip(&minus)
            .map(|(a, b)| (*a - *b) * IU * 0.5)
            .collect();
        Ok([t, e, b])
    }
    /// Project all three local brightness slots into the observer screen.
    pub fn local_stokes(&self, fields: &[Vec<C64>]) -> Result<[Vec<C64>; 3], String> {
        let canonical = RkteScreenCoefficients::from_native(fields)?;
        let j = self.nodes() - 1;
        let v = (0..self.n_pix)
            .map(|p| {
                let r = &self.rays[(j * self.n_pix + p) * STRIDE..][..STRIDE];
                ray_stokes(canonical, r).map(|z| z * r[24])
            })
            .collect::<Vec<_>>();
        self.project_stokes(&v)
    }
    /// Finite-background raw-source LOS. Initial brightness is specified at
    /// i_start; both helicities are independent complex Fourier amplitudes.
    /// Refine the direct angular grid to resolve the physical spatial phase.
    pub fn direct_stokes(
        &self,
        k: &[f64; 3],
        rec: &ModeRecord,
        initial: &[Vec<C64>],
    ) -> Result<[Vec<C64>; 3], String> {
        let nr = rec.index.len();
        if k.iter().any(|v| !v.is_finite())
            || nr < 2
            || rec.scatter.len() != nr
            || rec.metric.len() != nr
            || rec.ibp.len() != nr
            || rec.eta.len() != nr
            || rec.ibp.iter().any(|z| *z != Z0)
            || rec.index.windows(2).any(|a| a[0] >= a[1])
            || rec.index[0] > self.i_start
            || rec.index[nr - 1] < self.i_obs
        {
            return Err(
                "need ordered covering raw source records and a finite wave covector".into(),
            );
        }
        if rec
            .index
            .iter()
            .zip(&rec.eta)
            .any(|(&idx, &u)| self.bg.points.get(idx).is_none_or(|p| u != p.eta))
        {
            return Err("source time grid does not match the background".into());
        }
        let canonical_initial = RkteScreenCoefficients::from_native(initial)?;
        let len = rec.scatter[0].len();
        let m = len / 3;
        let l = harmonic_degree(m)?;
        if l < 2
            || 3 * m != len
            || rec
                .scatter
                .iter()
                .chain(&rec.metric)
                .any(|v| v.len() != len || !finite_coefficients(v))
        {
            return Err("inconsistent raw spin source blocks".into());
        }
        let mut pixels = vec![[Z0; 3]; self.n_pix];
        let mut prev = vec![[Z0; 3]; self.n_pix];
        let mut phases = vec![0.; self.n_pix];
        let mut from = 0;
        for j in 0..self.nodes() {
            let i = self.i_start + j;
            while from + 1 < nr && rec.index[from + 1] <= i {
                from += 1;
            }
            let to = if rec.index[from] == i { from } else { from + 1 };
            let f = if from == to {
                0.
            } else {
                (i - rec.index[from]) as f64 / (rec.index[to] - rec.index[from]) as f64
            };
            let bg = &self.bg.points[i];
            let att = (-(self.tau_obs - bg.tau)).exp();
            let source: Vec<Vec<C64>> = (0..3)
                .map(|s| {
                    (s * m..(s + 1) * m)
                        .map(|q| {
                            let mix = |v: &[Vec<C64>]| v[from][q] + (v[to][q] - v[from][q]) * f;
                            (mix(&rec.scatter) * bg.tau_rate + mix(&rec.metric)) * att
                        })
                        .collect()
                })
                .collect();
            let canonical_source = RkteScreenCoefficients::from_native(&source)?;
            for p in 0..self.n_pix {
                let r = &self.rays[(j * self.n_pix + p) * STRIDE..][..STRIDE];
                let a = ray_stokes(canonical_source, r).map(|z| z * r[24]);
                let phase = k[0] * r[21] + k[1] * r[22] + k[2] * r[23];
                if j == 0 {
                    let fac = C64::from_polar(att * r[24], phase);
                    pixels[p] = ray_stokes(canonical_initial, r).map(|z| z * fac);
                } else {
                    let (m0, m1) = affine_phase_moments(phase - phases[p]);
                    let w = C64::from_polar(self.bg.settings.step, phases[p]);
                    for s in 0..3 {
                        pixels[p][s] += w * (prev[p][s] * m0 + (a[s] - prev[p][s]) * m1);
                    }
                }
                prev[p] = a;
                phases[p] = phase;
            }
        }
        self.project_stokes(&pixels)
    }
}
