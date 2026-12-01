//! Covariance of the observed harmonics (R160 THEORY D9):
//!
//!   C^{XY}_{lm,l'm'} = int d^3k/(2 pi)^3 (2 pi^2/k_c^3) P_R(k_c) a^X_lm(k) a^Y*_l'm'(k)
//!                    = int d ln k P_R(k_c) int dOmega_k/(4 pi) a a^dagger ,
//!
//! k_c = |k|/kappa_per_mpc the comoving wavenumber on the initial slice (where the
//! frame is orthonormal, M = 1; THEORY D7). Directions: upper-hemisphere
//! Gauss-Legendre x uniform-phi nodes; the lower partner of each node is the mode
//! -k, whose response is the conjugate (`SkyResponse::conjugate`). An FLRW
//! reference background gives a control variate,
//! C = C_FLRW (dense 1D) + sum w [a a^dagger - a_F a_F^dagger],
//! which removes most of the quadrature error of the isotropic part.
use super::algebra::C64;
use super::los::{LineOfSight, SkyResponse};
use super::mode::Engine;
use crate::kinetic::sphere::gauss_legendre;
use crate::kinetic::spin_sht::index;
use crate::kinetic::wigner::{wigner3j, LogFactorial};
use rayon::prelude::*;

const Z0: C64 = C64 { re: 0.0, im: 0.0 };

/// Field pairs (X, Y) with X <= Y in (T, E, B).
pub const PAIRS: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];
pub const PAIR_NAMES: [&str; 6] = ["TT", "TE", "TB", "EE", "EB", "BB"];

#[derive(Clone, Copy, Debug)]
pub struct Primordial {
    pub a_s: f64,
    pub n_s: f64,
    /// Pivot scale [Mpc^-1].
    pub k_pivot: f64,
}

impl Default for Primordial {
    fn default() -> Self {
        Self { a_s: 2.1e-9, n_s: 0.9649, k_pivot: 0.05 }
    }
}

impl Primordial {
    pub fn power(&self, k_mpc: f64) -> f64 {
        self.a_s * (k_mpc / self.k_pivot).powf(self.n_s - 1.0)
    }
}

/// Logarithmic nodes from k_min to k_lin, then linear steps dk to k_max [Mpc^-1].
#[derive(Clone, Debug)]
pub struct RadialGrid {
    pub k_min: f64,
    pub k_lin: f64,
    pub k_max: f64,
    pub n_log: usize,
    pub dk: f64,
}

impl RadialGrid {
    /// Nodes and trapezoid weights in ln k.
    pub fn nodes(&self) -> Result<(Vec<f64>, Vec<f64>), String> {
        if !(self.k_min > 0.0 && self.k_lin > self.k_min && self.k_max >= self.k_lin && self.n_log >= 2 && self.dk > 0.0) {
            return Err("radial grid needs 0 < k_min < k_lin <= k_max, n_log >= 2, dk > 0".into());
        }
        let (a, b) = (self.k_min.ln(), self.k_lin.ln());
        let mut k: Vec<f64> = (0..self.n_log).map(|i| (a + (b - a) * i as f64 / self.n_log as f64).exp()).collect();
        let mut x = self.k_lin;
        while x <= self.k_max * (1.0 + 1e-12) {
            k.push(x);
            x += self.dk;
        }
        let lk: Vec<f64> = k.iter().map(|v| v.ln()).collect();
        let n = k.len();
        let w = (0..n)
            .map(|i| 0.5 * (if i + 1 < n { lk[i + 1] - lk[i] } else { 0.0 } + if i > 0 { lk[i] - lk[i - 1] } else { 0.0 }))
            .collect();
        Ok((k, w))
    }
}

/// Upper-hemisphere nodes of an n_mu x n_phi Gauss-Legendre x uniform-phi rule with
/// weights dOmega/(4 pi); the antipode of every node is a node of the full rule.
pub fn hemisphere(n_mu: usize, n_phi: usize) -> Result<Vec<([f64; 3], f64)>, String> {
    if n_mu < 2 || n_mu % 2 != 0 || n_phi < 2 || n_phi % 2 != 0 {
        return Err("direction rule needs even n_mu >= 2 and even n_phi >= 2".into());
    }
    let (x, w) = gauss_legendre(n_mu);
    let mut out = Vec::new();
    for (mu, wm) in x.iter().zip(&w) {
        if *mu <= 0.0 {
            continue;
        }
        let s = (1.0 - mu * mu).sqrt();
        for j in 0..n_phi {
            let phi = 2.0 * std::f64::consts::PI * j as f64 / n_phi as f64;
            out.push(([s * phi.cos(), s * phi.sin(), *mu], wm / (2.0 * n_phi as f64)));
        }
    }
    Ok(out)
}

/// Banded Hermitian covariance blocks C^{XY}_{lm,l'm'} for |l - l'| <= band.
#[derive(Clone, Debug)]
pub struct Band {
    pub lmax: usize,
    pub band: usize,
    /// Offset of block (l, l') inside one pair, indexed [l][l' - l + band].
    offsets: Vec<Vec<Option<usize>>>,
    per_pair: usize,
    pub data: Vec<C64>,
}

impl Band {
    pub fn new(lmax: usize, band: usize) -> Self {
        let mut offsets = vec![vec![None; 2 * band + 1]; lmax + 1];
        let mut off = 0;
        for (l, row) in offsets.iter_mut().enumerate() {
            for (d, slot) in row.iter_mut().enumerate() {
                let lp = l as i64 + d as i64 - band as i64;
                if lp < 0 || lp > lmax as i64 {
                    continue;
                }
                *slot = Some(off);
                off += (2 * l + 1) * (2 * lp as usize + 1);
            }
        }
        Self { lmax, band, offsets, per_pair: off, data: vec![Z0; 6 * off] }
    }

    fn offset(&self, l: usize, lp: usize) -> Option<usize> {
        let d = lp as i64 - l as i64 + self.band as i64;
        if d < 0 || d > 2 * self.band as i64 {
            return None;
        }
        self.offsets[l][d as usize]
    }

    /// C^{XY}_{lm,l'm'} for pair index `pair` (None outside the band).
    pub fn get(&self, pair: usize, l: usize, m: i64, lp: usize, mp: i64) -> Option<C64> {
        let o = self.offset(l, lp)?;
        Some(self.data[pair * self.per_pair + o + (m + l as i64) as usize * (2 * lp + 1) + (mp + lp as i64) as usize])
    }

    /// Rank-one update w a a^dagger.
    pub fn add(&mut self, r: &SkyResponse, w: f64) {
        let fields = [&r.t, &r.e, &r.b];
        for (p, &(x, y)) in PAIRS.iter().enumerate() {
            let (ax, ay) = (fields[x], fields[y]);
            for l in 0..=self.lmax {
                for lp in l.saturating_sub(self.band)..=(l + self.band).min(self.lmax) {
                    let o = p * self.per_pair + self.offset(l, lp).unwrap();
                    let ncol = 2 * lp + 1;
                    let row_y: Vec<C64> = (-(lp as i64)..=(lp as i64)).map(|mp| ay[index(lp, mp)].conj() * w).collect();
                    for (im, m) in (-(l as i64)..=(l as i64)).enumerate() {
                        let a = ax[index(l, m)];
                        if a == Z0 {
                            continue;
                        }
                        let dst = &mut self.data[o + im * ncol..o + (im + 1) * ncol];
                        for (d, v) in dst.iter_mut().zip(&row_y) {
                            *d += a * v;
                        }
                    }
                }
            }
        }
    }

    pub fn merge(&mut self, o: &Band) {
        for (a, b) in self.data.iter_mut().zip(&o.data) {
            *a += b;
        }
    }

    /// Add an isotropic spectrum (TT, EE, TE, BB per l) on the diagonal.
    pub fn add_isotropic(&mut self, cl: &[[f64; 4]]) {
        let map = [(0usize, 0usize), (3, 1), (1, 2), (5, 3)];
        for (l, c) in cl.iter().enumerate().take(self.lmax + 1) {
            let o = self.offset(l, l).unwrap();
            for &(pair, col) in &map {
                for i in 0..2 * l + 1 {
                    self.data[pair * self.per_pair + o + i * (2 * l + 1) + i] += C64::new(c[col], 0.0);
                }
            }
        }
    }

    /// Isotropic spectra (TT, TE, TB, EE, EB, BB): trace of each diagonal block / (2l + 1).
    pub fn cl(&self) -> Vec<[f64; 6]> {
        (0..=self.lmax)
            .map(|l| {
                std::array::from_fn(|p| {
                    let o = p * self.per_pair + self.offset(l, l).unwrap();
                    (0..2 * l + 1).map(|i| self.data[o + i * (2 * l + 1) + i].re).sum::<f64>() / (2 * l + 1) as f64
                })
            })
            .collect()
    }

    /// Bipolar coefficients A^{LM}_{l l'} = sum C_{lm,l'm'} (-1)^{m'} <l m l' -m'|L M>
    /// for |l - l'| <= L <= band; returns (l, l', M, A).
    pub fn biposh(&self, pair: usize, big_l: usize) -> Vec<(usize, usize, i64, C64)> {
        let lf = LogFactorial::new(4 * self.lmax + 16);
        let mut out = Vec::new();
        for l in 0..=self.lmax {
            for lp in l.saturating_sub(big_l)..=(l + big_l).min(self.lmax) {
                if self.offset(l, lp).is_none() || l + lp < big_l {
                    continue;
                }
                for bm in -(big_l as i64)..=(big_l as i64) {
                    let mut s = Z0;
                    for m in -(l as i64)..=(l as i64) {
                        let mp = m - bm;
                        if mp.abs() > lp as i64 {
                            continue;
                        }
                        // <l m l' -m'|L M> = (-1)^{l - l' + M} sqrt(2L+1) (l l' L; m -m' -M).
                        let cg_sign = if (l as i64 - lp as i64 + bm).rem_euclid(2) == 0 { 1.0 } else { -1.0 };
                        let cg = cg_sign * ((2 * big_l + 1) as f64).sqrt() * wigner3j(&lf, [l as i64, lp as i64, big_l as i64], [m, -mp, -bm]);
                        if cg == 0.0 {
                            continue;
                        }
                        let sign = if mp.rem_euclid(2) == 0 { 1.0 } else { -1.0 };
                        s += self.get(pair, l, m, lp, mp).unwrap() * (sign * cg);
                    }
                    out.push((l, lp, bm, s));
                }
            }
        }
        out
    }
}

#[derive(Clone, Debug)]
pub struct CovarianceSettings {
    pub radial: RadialGrid,
    pub n_mu: usize,
    pub n_phi: usize,
    pub band: usize,
    pub primordial: Primordial,
}

#[derive(Clone, Debug, Default)]
pub struct Diagnostics {
    pub modes: usize,
    pub max_tail: f64,
    pub max_hamiltonian: f64,
    pub max_momentum: f64,
    pub max_antisymmetric_ricci: f64,
    pub seconds: f64,
}

impl Diagnostics {
    fn merge(&mut self, o: &Diagnostics) {
        self.modes += o.modes;
        self.max_tail = self.max_tail.max(o.max_tail);
        self.max_hamiltonian = self.max_hamiltonian.max(o.max_hamiltonian);
        self.max_momentum = self.max_momentum.max(o.max_momentum);
        self.max_antisymmetric_ricci = self.max_antisymmetric_ricci.max(o.max_antisymmetric_ricci);
    }
}

/// Response of one mode with physical comoving wavevector k_mpc * dir [Mpc^-1].
pub fn response(eng: &Engine, los: &LineOfSight, k_mpc: f64, dir: &[f64; 3], diag: &mut Diagnostics) -> Result<SkyResponse, String> {
    let scale = k_mpc * eng.bg.kappa_per_mpc;
    let k = [dir[0] * scale, dir[1] * scale, dir[2] * scale];
    let (rec, d) = eng.run_to(&k, los.i_obs)?;
    let r = los.respond(&k, &rec)?;
    diag.modes += 1;
    diag.max_tail = diag.max_tail.max(r.tail);
    diag.max_hamiltonian = diag.max_hamiltonian.max(d.hamiltonian);
    diag.max_momentum = diag.max_momentum.max(d.momentum);
    diag.max_antisymmetric_ricci = diag.max_antisymmetric_ricci.max(d.antisymmetric_ricci);
    Ok(r)
}

/// Dense FLRW spectra (TT, EE, TE, BB) per l from modes along z (THEORY D9):
/// C_l = int d ln k P |a_l0(k z)|^2 / (2l + 1).
pub fn flrw_spectra(eng: &Engine, los: &LineOfSight, radial: &RadialGrid, prim: &Primordial) -> Result<(Vec<[f64; 4]>, Diagnostics), String> {
    let (k, w) = radial.nodes()?;
    let lmax = los.set.lmax;
    let t0 = std::time::Instant::now();
    let parts: Result<Vec<(Vec<[f64; 4]>, Diagnostics)>, String> = k
        .par_iter()
        .zip(&w)
        .map(|(&kk, &ww)| {
            let mut d = Diagnostics::default();
            let r = response(eng, los, kk, &[0.0, 0.0, 1.0], &mut d)?;
            let p = prim.power(kk) * ww;
            let cl = (0..=lmax)
                .map(|l| {
                    let (t, e, b) = (r.t[index(l, 0)], r.e[index(l, 0)], r.b[index(l, 0)]);
                    let f = p / (2 * l + 1) as f64;
                    [f * t.norm_sqr(), f * e.norm_sqr(), f * (t * e.conj()).re, f * b.norm_sqr()]
                })
                .collect();
            Ok((cl, d))
        })
        .collect();
    let mut cl = vec![[0.0; 4]; lmax + 1];
    let mut diag = Diagnostics::default();
    for (c, d) in parts? {
        for (a, b) in cl.iter_mut().zip(&c) {
            for i in 0..4 {
                a[i] += b[i];
            }
        }
        diag.merge(&d);
    }
    diag.seconds = t0.elapsed().as_secs_f64();
    Ok((cl, diag))
}

/// Quadrature of the covariance on the target background, optionally with the
/// FLRW control variate (`reference` = FLRW engine/line of sight and its dense
/// spectra).
pub fn assemble(
    target: (&Engine, &LineOfSight),
    reference: Option<(&Engine, &LineOfSight, &[[f64; 4]])>,
    set: &CovarianceSettings,
) -> Result<(Band, Diagnostics), String> {
    let lmax = target.1.set.lmax;
    if let Some((_, l, cl)) = reference {
        if l.set.lmax != lmax || cl.len() < lmax + 1 {
            return Err("reference line of sight and spectra must share lmax".into());
        }
    }
    let (k, w) = set.radial.nodes()?;
    let dirs = hemisphere(set.n_mu, set.n_phi)?;
    let nodes: Vec<(f64, [f64; 3], f64)> = k
        .iter()
        .zip(&w)
        .flat_map(|(&kk, &wk)| dirs.iter().map(move |(d, wd)| (kk, *d, wk * wd * set.primordial.power(kk))))
        .collect();
    let t0 = std::time::Instant::now();
    let chunks = (rayon::current_num_threads() * 4).max(1);
    let size = nodes.len().div_ceil(chunks).max(1);
    let parts: Result<Vec<(Band, Diagnostics)>, String> = nodes
        .par_chunks(size)
        .map(|chunk| {
            let mut band = Band::new(lmax, set.band);
            let mut diag = Diagnostics::default();
            for (kk, dir, weight) in chunk {
                let r = response(target.0, target.1, *kk, dir, &mut diag)?;
                band.add(&r, *weight);
                band.add(&r.conjugate(lmax), *weight);
                if let Some((e, l, _)) = reference {
                    let mut dref = Diagnostics::default();
                    let f = response(e, l, *kk, dir, &mut dref)?;
                    band.add(&f, -*weight);
                    band.add(&f.conjugate(lmax), -*weight);
                }
            }
            Ok((band, diag))
        })
        .collect();
    let mut band = Band::new(lmax, set.band);
    let mut diag = Diagnostics::default();
    for (b, d) in parts? {
        band.merge(&b);
        diag.merge(&d);
    }
    if let Some((_, _, cl)) = reference {
        band.add_isotropic(cl);
    }
    diag.seconds = t0.elapsed().as_secs_f64();
    Ok((band, diag))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kinetic::spin_sht::modes;

    #[test]
    fn hemisphere_rule_integrates_low_harmonics_with_antipodes() {
        let dirs = hemisphere(8, 16).unwrap();
        let total: f64 = dirs.iter().map(|d| 2.0 * d.1).sum();
        assert!((total - 1.0).abs() < 1e-14);
        // <n_i n_j> over the full sphere = delta_ij / 3 (antipodes contribute equally).
        for i in 0..3 {
            for j in 0..3 {
                let v: f64 = dirs.iter().map(|(d, w)| 2.0 * w * d[i] * d[j]).sum();
                assert!((v - if i == j { 1.0 / 3.0 } else { 0.0 }).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn band_isotropic_biposh_and_conjugate_symmetry() {
        let lmax = 6;
        let mut b = Band::new(lmax, 2);
        let cl: Vec<[f64; 4]> = (0..=lmax).map(|l| [1.0 / (l as f64 + 1.0), 0.1, 0.05, 0.0]).collect();
        b.add_isotropic(&cl);
        for (l, c) in b.cl().iter().enumerate() {
            assert!((c[0] - 1.0 / (l as f64 + 1.0)).abs() < 1e-15 && (c[3] - 0.1).abs() < 1e-15 && (c[1] - 0.05).abs() < 1e-15);
        }
        // A^{00}_{ll} = (-1)^l sqrt(2l+1) C_l; no L = 2 power.
        for (l, lp, _, a) in b.biposh(0, 0) {
            assert_eq!(l, lp);
            let expect = if l % 2 == 0 { 1.0 } else { -1.0 } * ((2 * l + 1) as f64).sqrt() / (l as f64 + 1.0);
            assert!((a.re - expect).abs() < 1e-13 && a.im.abs() < 1e-14);
        }
        assert!(b.biposh(0, 2).iter().all(|x| x.3.norm() < 1e-13));
        // A response plus its conjugate partner gives a real-field covariance:
        // C_{lm,l'm'} = (-1)^{m+m'} conj C_{l-m,l'-m'}.
        let n = modes(lmax);
        let r = SkyResponse {
            t: (0..n).map(|i| C64::new((i as f64 * 0.37).sin(), (i as f64 * 0.11).cos())).collect(),
            e: (0..n).map(|i| C64::new((i as f64 * 0.5).cos(), 0.3)).collect(),
            b: (0..n).map(|i| C64::new(0.1 * i as f64, -0.2)).collect(),
            tail: 0.0,
        };
        let mut c = Band::new(lmax, 2);
        c.add(&r, 1.0);
        c.add(&r.conjugate(lmax), 1.0);
        for p in 0..6 {
            for (l, lp, m, mp) in [(2usize, 4usize, 1i64, -3i64), (3, 3, 2, 2), (5, 4, -4, 1)] {
                let x = c.get(p, l, m, lp, mp).unwrap();
                let y = c.get(p, l, -m, lp, -mp).unwrap();
                let sign = if (m + mp).rem_euclid(2) == 0 { 1.0 } else { -1.0 };
                assert!((x - y.conj() * sign).norm() < 1e-12, "pair {p}");
            }
        }
    }
}
