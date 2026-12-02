//! One Fourier label k of the flat symbol (R160 THEORY D1-D7): the linear
//! Einstein-Boltzmann system in synchronous normal gauge on a stored background,
//! integrated by Strang splitting (exact Thomson block, RK4 for the rest), with the
//! line-of-sight source recorded at every step.
//!
//! State: metric perturbation gamma and perturbed extrinsic curvature Z = zeta/H
//! (orthonormal background-frame components), CDM density contrast (CDM at rest
//! fixes the residual gauge), baryon density contrast and velocity, photon
//! brightness harmonics (s = 0, +2, -2) and neutrino harmonics (s = 0), all
//! complex amplitudes per unit comoving curvature R.
use super::algebra::{self as alg, C64, CT3};
use super::background::{Background, BgPoint, MomentTables, POL_SIGN};
use crate::geom::lie::{
    linear_coefficients, photon_potentials, quadratic_coefficients, LieData, PhotonPotentials,
    POTENTIAL_MODES,
};
use crate::kinetic::spin_sht::{index, modes};
use std::f64::consts::PI;

const Z0: C64 = C64 { re: 0.0, im: 0.0 };
const IU: C64 = C64 { re: 0.0, im: 1.0 };

#[derive(Clone, Debug)]
pub struct ModeSettings {
    /// Largest step in eta.
    pub dmax: f64,
    /// Step limit dmax_k = cfl / |kappa|.
    pub cfl: f64,
    /// Harmonic truncation of the recorded line-of-sight source.
    pub source_lmax: usize,
    /// Project the initial data on the constraints (THEORY D7).
    pub project_constraints: bool,
    /// Free-streaming damping of the top multipole (MB95 closure, absorbing form).
    pub closure: bool,
    /// Largest step where the visibility tau' exp(-(tau_obs - tau)) exceeds
    /// `vis_threshold` times its maximum (recombination, reionization).
    pub vis_dmax: f64,
    pub vis_threshold: f64,
    /// Integrate -4 J0 Z_kk (khat.e)^2 by parts in the line of sight (erratum E3).
    pub ibp: bool,
    /// R161: `Some((rtol, atol))` integrates with adaptive IMEX (explicit transport,
    /// gravity and anisotropic-background terms, implicit rest-electron Thomson with
    /// baryon drag); `dmax` caps the step, `cfl` is not used. `None`: legacy Strang.
    pub imex: Option<(f64, f64)>,
    /// Error floor of an IMEX component as a fraction of its group maximum.
    pub imex_floor: f64,
    /// IMEX pair: ARK3(2)4L[2]SA (default, embedded estimate) or the globally
    /// stiffly accurate ARS(2,2,2) (step doubling). ARS keeps stiffly slaved
    /// components of order kappa (photon dipole and baryon velocity of
    /// super-horizon modes) accurate in relative terms at large steps; ARK is about
    /// ten times more accurate per unit cost for sub-horizon modes (R161 C9).
    pub imex_tableau: ModeTableau,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ModeTableau {
    Ark324,
    Ars222,
}

impl Default for ModeSettings {
    fn default() -> Self {
        Self { dmax: 0.04, cfl: 0.25, source_lmax: 2, project_constraints: true, closure: true, vis_dmax: 0.01, vis_threshold: 1e-3, ibp: true, imex: Some((1e-5, 1e-10)), imex_floor: 0.0, imex_tableau: ModeTableau::Ark324 }
    }
}

#[derive(Clone, Debug)]
pub struct PState {
    pub gamma: CT3,
    pub z: CT3,
    pub dc: C64,
    pub db: C64,
    pub vb: [C64; 3],
    pub jg: Vec<Vec<C64>>,
    pub jn: Vec<Vec<C64>>,
}

impl PState {
    pub fn zeros(n: usize) -> Self {
        Self {
            gamma: [[Z0; 3]; 3],
            z: [[Z0; 3]; 3],
            dc: Z0,
            db: Z0,
            vb: [Z0; 3],
            jg: vec![vec![Z0; n]; 3],
            jn: vec![vec![Z0; n]; 1],
        }
    }
    /// out = self + h d.
    fn axpy_into(&self, h: f64, d: &PState, out: &mut PState) {
        for i in 0..3 {
            for j in 0..3 {
                out.gamma[i][j] = self.gamma[i][j] + d.gamma[i][j] * h;
                out.z[i][j] = self.z[i][j] + d.z[i][j] * h;
            }
            out.vb[i] = self.vb[i] + d.vb[i] * h;
        }
        out.dc = self.dc + d.dc * h;
        out.db = self.db + d.db * h;
        for (o, (x, y)) in out.jg.iter_mut().zip(self.jg.iter().zip(&d.jg)) {
            for (a, (b, c)) in o.iter_mut().zip(x.iter().zip(y)) {
                *a = b + c * h;
            }
        }
        for (o, (x, y)) in out.jn.iter_mut().zip(self.jn.iter().zip(&d.jn)) {
            for (a, (b, c)) in o.iter_mut().zip(x.iter().zip(y)) {
                *a = b + c * h;
            }
        }
    }
    fn pack(&self) -> Vec<f64> {
        let mut v = Vec::new();
        let mut push = |c: &C64| {
            v.push(c.re);
            v.push(c.im);
        };
        self.gamma.iter().flatten().for_each(&mut push);
        self.z.iter().flatten().for_each(&mut push);
        push(&self.dc);
        push(&self.db);
        self.vb.iter().for_each(&mut push);
        self.jg.iter().flatten().for_each(&mut push);
        self.jn.iter().flatten().for_each(&mut push);
        v
    }
    fn pack_into(&self, v: &mut [f64]) {
        let mut k = 0;
        let mut push = |c: &C64| {
            v[k] = c.re;
            v[k + 1] = c.im;
            k += 2;
        };
        self.gamma.iter().flatten().for_each(&mut push);
        self.z.iter().flatten().for_each(&mut push);
        push(&self.dc);
        push(&self.db);
        self.vb.iter().for_each(&mut push);
        self.jg.iter().flatten().for_each(&mut push);
        self.jn.iter().flatten().for_each(&mut push);
    }
    fn unpack_into(&mut self, v: &[f64]) {
        let mut k = 0;
        let mut c = || {
            let x = C64::new(v[k], v[k + 1]);
            k += 2;
            x
        };
        for row in self.gamma.iter_mut() {
            row.iter_mut().for_each(|x| *x = c());
        }
        for row in self.z.iter_mut() {
            row.iter_mut().for_each(|x| *x = c());
        }
        self.dc = c();
        self.db = c();
        self.vb.iter_mut().for_each(|x| *x = c());
        self.jg.iter_mut().flatten().for_each(|x| *x = c());
        self.jn.iter_mut().flatten().for_each(|x| *x = c());
    }
    fn unpack(&self, v: &[f64]) -> PState {
        let mut k = 0;
        let mut c = || {
            let x = C64::new(v[k], v[k + 1]);
            k += 2;
            x
        };
        let gamma = std::array::from_fn(|_| std::array::from_fn(|_| c()));
        let z = std::array::from_fn(|_| std::array::from_fn(|_| c()));
        let dc = c();
        let db = c();
        let vb = std::array::from_fn(|_| c());
        let jg = self.jg.iter().map(|s| s.iter().map(|_| c()).collect()).collect();
        let jn = self.jn.iter().map(|s| s.iter().map(|_| c()).collect()).collect();
        PState { gamma, z, dc, db, vb, jg, jn }
    }
    fn add_scaled(&mut self, h: f64, d: &PState) {
        for i in 0..3 {
            for j in 0..3 {
                self.gamma[i][j] += d.gamma[i][j] * h;
                self.z[i][j] += d.z[i][j] * h;
            }
            self.vb[i] += d.vb[i] * h;
        }
        self.dc += d.dc * h;
        self.db += d.db * h;
        for (x, y) in self.jg.iter_mut().zip(&d.jg) {
            for (a, b) in x.iter_mut().zip(y) {
                *a += b * h;
            }
        }
        for (x, y) in self.jn.iter_mut().zip(&d.jn) {
            for (a, b) in x.iter_mut().zip(y) {
                *a += b * h;
            }
        }
    }
}

/// Line-of-sight source history of one mode (THEORY D8): at each record (always a
/// storage-grid point, `index`) the spin-harmonic coefficients (slots s = 0, +2, -2,
/// l <= source_lmax) of the part multiplied by tau' (`scatter`) and of the part
/// that is not (`metric`).
#[derive(Clone, Debug, Default)]
pub struct ModeRecord {
    pub index: Vec<usize>,
    pub eta: Vec<f64>,
    pub scatter: Vec<Vec<C64>>,
    pub metric: Vec<Vec<C64>>,
    /// g = J0 Z_kk / |kappa|^2: the part -4 J0 Z_kk (khat.e)^2 of the metric source is
    /// removed from `metric` and integrated by parts along the ray (THEORY D8, R160
    /// Phase 7 erratum E3), because in synchronous gauge it grows like kappa^2.
    pub ibp: Vec<C64>,
}

#[derive(Clone, Debug, Default)]
pub struct ModeDiagnostics {
    pub steps: usize,
    pub initial_hamiltonian: f64,
    pub initial_momentum: f64,
    /// Largest relative constraint residuals after projection.
    pub hamiltonian: f64,
    pub momentum: f64,
    /// Largest antisymmetric part of the linear Ricci tensor (flat-symbol commutator error).
    pub antisymmetric_ricci: f64,
    /// Accepted and rejected IMEX steps (R161; zero on the Strang path).
    pub imex_steps: usize,
    pub imex_rejected: usize,
}

/// Shared tables for all modes of one background.
pub struct Engine<'a> {
    pub bg: &'a Background,
    pub set: ModeSettings,
    mt: MomentTables,
    n: usize,
    /// Whether the stored background brightness is isotropic (per point).
    isotropic: Vec<bool>,
    /// Points where the visibility limits the step.
    visible: Vec<bool>,
}

fn complex_potentials(shear: &CT3, n: &CT3, a: &[C64; 3], rot: &[C64; 3]) -> PhotonPotentials {
    let part = |im: bool| -> PhotonPotentials {
        let f = |v: C64| if im { v.im } else { v.re };
        photon_potentials(&LieData {
            shear: std::array::from_fn(|i| std::array::from_fn(|j| f(shear[i][j]))),
            n: std::array::from_fn(|i| std::array::from_fn(|j| f(n[i][j]))),
            a: std::array::from_fn(|i| f(a[i])),
            rotation: std::array::from_fn(|i| f(rot[i])),
        })
    };
    let (re, im) = (part(false), part(true));
    let c = |x: &[C64; POTENTIAL_MODES], y: &[C64; POTENTIAL_MODES]| -> [C64; POTENTIAL_MODES] {
        std::array::from_fn(|k| x[k] + IU * y[k])
    };
    PhotonPotentials { r: c(&re.r, &im.r), u: c(&re.u, &im.u), z: c(&re.z, &im.z), omega: c(&re.omega, &im.omega) }
}

fn lin_c(v: &[C64; 3]) -> [C64; POTENTIAL_MODES] {
    let re = linear_coefficients(&[v[0].re, v[1].re, v[2].re]);
    let im = linear_coefficients(&[v[0].im, v[1].im, v[2].im]);
    std::array::from_fn(|k| re[k] + IU * im[k])
}

fn quad_c(t: &CT3) -> [C64; POTENTIAL_MODES] {
    let re = quadratic_coefficients(&std::array::from_fn(|i| std::array::from_fn(|j| t[i][j].re)));
    let im = quadratic_coefficients(&std::array::from_fn(|i| std::array::from_fn(|j| t[i][j].im)));
    std::array::from_fn(|k| re[k] + IU * im[k])
}

/// Rayleigh redistribution of the l = 2 intensity/E pair: Pi_m = (T_2m - s sqrt6 E_2m)/10.
#[inline]
fn pi_m(j: &[Vec<C64>], m: i64) -> C64 {
    let i = index(2, m);
    let e = -(j[1][i] + j[2][i]) * 0.5;
    (j[0][i] - e * (POL_SIGN * 6.0f64.sqrt())) * 0.1
}

impl<'a> Engine<'a> {
    pub fn new(bg: &'a Background, set: ModeSettings) -> Result<Self, String> {
        if set.source_lmax < 2 || set.source_lmax > bg.settings.lmax {
            return Err("source lmax must lie in [2, background lmax]".into());
        }
        let n = modes(bg.settings.lmax);
        let isotropic = bg
            .points
            .iter()
            .map(|p| {
                let j00 = p.jg[0][0].norm();
                let ok_g = p.jg.iter().enumerate().all(|(s, v)| v.iter().enumerate().all(|(i, x)| (s == 0 && i == 0) || x.norm() <= 1e-14 * j00));
                let n00 = p.jn[0].norm();
                let ok_n = p.jn.iter().skip(1).all(|x| x.norm() <= 1e-14 * n00.max(1e-300));
                ok_g && ok_n
            })
            .collect();
        let tau_obs = bg.at(bg.eta0).tau;
        let vis: Vec<f64> = bg.points.iter().map(|p| p.tau_rate * (-(tau_obs - p.tau).max(0.0)).exp()).collect();
        let vmax = vis.iter().cloned().fold(0.0, f64::max);
        let visible = vis.iter().map(|&v| v > set.vis_threshold * vmax).collect();
        Ok(Self { bg, set, mt: MomentTables::new(), n, isotropic, visible })
    }

    /// Hubble-normalized physical wave vector kappa = M k / H.
    pub fn kappa(p: &BgPoint, k: &[f64; 3]) -> [f64; 3] {
        let h = p.ln_h.exp();
        std::array::from_fn(|a| (0..3).map(|b| p.m[a][b] * k[b]).sum::<f64>() / h)
    }

    fn d_op(p: &BgPoint, kap: &[f64; 3]) -> [C64; 3] {
        std::array::from_fn(|a| C64::new(p.a[a], kap[a]))
    }

    /// Perturbed Lie data (THEORY (D4.2)): (Z, dN~, dA~, w), and the linear Ricci.
    #[allow(clippy::type_complexity)]
    fn geometry(p: &BgPoint, s: &PState, d: &[C64; 3]) -> (PhotonPotentials, CT3, f64, CT3, [C64; 3]) {
        let c = alg::commutation_functions(&p.n, &p.a);
        let g = alg::connection(&c);
        let dc = alg::perturbed_commutators(&c, &s.gamma, d);
        let (dn, da) = alg::lie_split(&dc);
        let (dr, anti) = alg::linear_ricci(&c, &g, &dc, d);
        let sig = alg::complex_tensor(&p.sigma);
        let w = alg::frame_rotation_vector(&sig, &s.gamma);
        (complex_potentials(&s.z, &dn, &da, &w), dr, anti, dn, da)
    }

    fn add_coeffs(target: &mut [C64], coef: &[C64; POTENTIAL_MODES], scale: C64) {
        for (k, c) in coef.iter().enumerate() {
            target[k] += *c * scale;
        }
    }

    /// (E - 1)[J] for all slots (THEORY (D5.1) at rest), added with weight `scale`.
    fn redistribution_minus_one(j: &[Vec<C64>], scale: C64, out: &mut [Vec<C64>], lmax: usize) {
        let s6 = POL_SIGN * 6.0f64.sqrt();
        for l in 1..=lmax {
            for m in -(l as i64)..=(l as i64) {
                let i = index(l, m);
                if l == 2 {
                    let p = pi_m(j, m);
                    out[0][i] += (p - j[0][i]) * scale;
                    out[1][i] += (p * s6 - j[1][i]) * scale;
                    out[2][i] += (p * s6 - j[2][i]) * scale;
                } else {
                    for (o, x) in out.iter_mut().zip(j) {
                        o[i] += -x[i] * scale;
                    }
                }
            }
        }
    }

    /// First-order moving-electron term D[J_a; beta] for the anisotropic part J_a of
    /// the background intensity (THEORY (D5.2)), spin-0 output added to `out`.
    fn moving_anisotropic(&self, jbg: &[Vec<C64>], beta: &[C64; 3], scale: C64, out: &mut [C64]) {
        let mut ja = jbg[0].clone();
        ja[0] = Z0;
        let (_, f, s) = self.mt.moments(&ja);
        // G = 3 E[J_a] + J_a - (3/8pi) n.F + (3/8pi) S:nn
        let mut g = vec![vec![Z0; self.n]; 3];
        for (k, v) in ja.iter().enumerate() {
            g[0][k] = *v;
        }
        for m in -2..=2i64 {
            g[0][index(2, m)] += pi_m(jbg, m) * 3.0;
        }
        let c = 3.0 / (8.0 * PI);
        Self::add_coeffs(&mut g[0], &lin_c(&f), C64::new(-c, 0.0));
        Self::add_coeffs(&mut g[0], &quad_c(&s), C64::new(c, 0.0));
        let beta_pot = lin_c(beta);
        let zero = [Z0; POTENTIAL_MODES];
        let pot = PhotonPotentials { r: std::array::from_fn(|k| beta_pot[k] * 0.25), u: zero, z: zero, omega: zero };
        let mut prod = vec![vec![Z0; self.n]; 3];
        self.bg.hierarchy.rhs(&pot, &g, &mut prod);
        for (o, v) in out.iter_mut().zip(&prod[0]) {
            *o += v * scale;
        }
        // - (3/8pi) (beta.F + n.(S beta))
        let bf: C64 = (0..3).map(|i| beta[i] * f[i]).sum();
        let sb: [C64; 3] = std::array::from_fn(|i| (0..3).map(|j| s[i][j] * beta[j]).sum());
        out[0] += -bf * c * (4.0 * PI).sqrt() * scale;
        Self::add_coeffs(out, &lin_c(&sb), -scale * c);
    }

    /// Explicit right-hand side (everything except the rest-electron Thomson block).
    fn rhs(&self, p: &BgPoint, iso: bool, s: &PState, out: &mut PState, k: &[f64; 3], tmp: &mut [Vec<C64>]) -> f64 {
        let lmax = self.bg.settings.lmax;
        let h = p.ln_h.exp();
        let h2 = h * h;
        let a4 = (-4.0 * p.eta).exp();
        let kap = Self::kappa(p, k);
        let d = Self::d_op(p, &kap);
        let (pot_d, dr, anti, _, _) = Self::geometry(p, s, &d);
        let (eg, _fg, sg) = self.mt.moments(&s.jg[0]);
        let (en, _fn, sn) = self.mt.moments(&s.jn[0]);
        let drho = (eg + en) * (a4 / h2) + s.db * p.omega_b + s.dc * p.omega_c;
        let ds: CT3 = std::array::from_fn(|i| {
            std::array::from_fn(|j| (sg[i][j] + sn[i][j]) * (a4 / h2) + if i == j { s.db * (p.cs2 * p.omega_b) } else { Z0 })
        });
        let tr_s = alg::trace(&ds);
        let tr_z = alg::trace(&s.z);
        let sig = alg::complex_tensor(&p.sigma);
        let inner = alg::commutator(&s.gamma, &sig);
        let outer = alg::commutator(&sig, &inner);
        for i in 0..3 {
            for j in 0..3 {
                let delta = if i == j { 1.0 } else { 0.0 };
                out.gamma[i][j] = s.z[i][j] * 2.0;
                out.z[i][j] = -dr[i][j] - tr_z * (sig[i][j] + delta) - s.z[i][j] * (2.0 - p.q) - outer[i][j] * 0.5
                    + (ds[i][j] - (tr_s - drho) * (0.5 * delta)) * 3.0;
            }
        }
        out.dc = -tr_z;
        let kv: C64 = (0..3).map(|i| s.vb[i] * kap[i]).sum();
        let av: C64 = (0..3).map(|i| s.vb[i] * p.a[i]).sum();
        out.db = -tr_z - IU * kv + av;
        for i in 0..3 {
            let sv: C64 = (0..3).map(|j| s.vb[j] * p.sigma[i][j]).sum();
            out.vb[i] = -s.vb[i] - sv - d[i] * s.db * p.cs2;
        }
        // Photons: background generator + streaming, perturbed generator on J_bg.
        let mut pot = p.pot;
        let st = lin_c(&d);
        for kk in 0..POTENTIAL_MODES {
            pot.r[kk] += -st[kk] * 0.25;
        }
        self.bg.hierarchy.rhs(&pot, &s.jg, &mut out.jg);
        self.bg.hierarchy_nu.rhs(&pot, &s.jn, &mut out.jn);
        let jbar = p.jg[0][0] / (4.0 * PI).sqrt();
        let nbar = p.jn[0] / (4.0 * PI).sqrt();
        if iso {
            Self::add_coeffs(&mut out.jg[0], &quad_c(&s.z), jbar * -4.0);
            Self::add_coeffs(&mut out.jn[0], &quad_c(&s.z), nbar * -4.0);
        } else {
            self.bg.hierarchy.rhs(&pot_d, &p.jg, tmp);
            for (o, t) in out.jg.iter_mut().zip(tmp.iter()) {
                for (a, b) in o.iter_mut().zip(t) {
                    *a += b;
                }
            }
            let mut tn = vec![vec![Z0; self.n]];
            self.bg.hierarchy_nu.rhs(&pot_d, std::slice::from_ref(&p.jn), &mut tn);
            for (a, b) in out.jn[0].iter_mut().zip(&tn[0]) {
                *a += b;
            }
            // Collision terms carried by the anisotropic background (explicit).
            let mut extra = vec![vec![Z0; self.n]; 3];
            Self::redistribution_minus_one(&p.jg, s.db * p.tau_rate, &mut extra, lmax);
            self.moving_anisotropic(&p.jg, &s.vb, C64::new(p.tau_rate, 0.0), &mut extra[0]);
            let (_, fx, _) = self.mt.moments(&extra[0]);
            let rho_b = p.omega_b * h2;
            for i in 0..3 {
                out.vb[i] += -fx[i] * (a4 / rho_b);
            }
            for (o, e) in out.jg.iter_mut().zip(&extra) {
                for (a, b) in o.iter_mut().zip(e) {
                    *a += b;
                }
            }
        }
        if self.set.closure {
            let damp = (lmax as f64 + 1.0) / (p.conformal * p.eta.exp() * h);
            for m in -(lmax as i64)..=(lmax as i64) {
                let i = index(lmax, m);
                for (o, x) in out.jg.iter_mut().zip(&s.jg) {
                    o[i] -= x[i] * damp;
                }
                out.jn[0][i] -= s.jn[0][i] * damp;
            }
        }
        anti
    }

    /// Exact rest-electron Thomson block over the optical depth tau1 - tau0 with the
    /// drag parameters of the midpoint `pm` (dipole-baryon drag and the (T, E)
    /// quadrupole relaxation), THEORY (D5.1).
    fn collide(&self, tau0: f64, tau1: f64, pm: &BgPoint, s: &mut PState) {
        let dtau = tau1 - tau0;
        if dtau <= 0.0 {
            return;
        }
        let h2 = (2.0 * pm.ln_h).exp();
        let a4 = (-4.0 * pm.eta).exp();
        let jbar = pm.jg[0][0].re / (4.0 * PI).sqrt();
        let a1 = 16.0 * PI / 3.0 * jbar;
        let b1 = a4 / (pm.omega_b * h2);
        let r = a1 * b1;
        let (_, pvec, _) = self.mt.moments(&s.jg[0]);
        let decay = (-(1.0 + r) * dtau).exp();
        let mut pnew = [Z0; 3];
        for i in 0..3 {
            let u = s.vb[i] * a1 - pvec[i];
            let big = pvec[i] * b1 + s.vb[i];
            let u = u * decay;
            let v = (big + u * b1) / (1.0 + r);
            s.vb[i] = v;
            pnew[i] = v * a1 - u;
        }
        let dip = lin_c(&std::array::from_fn(|i| pnew[i] * (3.0 / (4.0 * PI))));
        for m in -1..=1i64 {
            s.jg[0][index(1, m)] = dip[index(1, m)];
        }
        Background::thomson(self.bg.settings.lmax, &mut s.jg, dtau, true);
    }

    /// Relative Hamiltonian and momentum constraint residuals at a stored point.
    pub fn constraints(&self, idx: usize, s: &PState, k: &[f64; 3]) -> (f64, f64) {
        self.constraints_at(&self.bg.points[idx], s, k)
    }

    /// Relative Hamiltonian and momentum constraint residuals.
    pub fn constraints_at(&self, p: &BgPoint, s: &PState, k: &[f64; 3]) -> (f64, f64) {
        let h2 = (2.0 * p.ln_h).exp();
        let a4 = (-4.0 * p.eta).exp();
        let kap = Self::kappa(p, k);
        let d = Self::d_op(p, &kap);
        let c = alg::commutation_functions(&p.n, &p.a);
        let g = alg::connection(&c);
        let dc = alg::perturbed_commutators(&c, &s.gamma, &d);
        let (dr, _) = alg::linear_ricci(&c, &g, &dc, &d);
        let (eg, fg, _) = self.mt.moments(&s.jg[0]);
        let (en, fnu, _) = self.mt.moments(&s.jn[0]);
        let drho = (eg + en) * (a4 / h2) + s.db * p.omega_b + s.dc * p.omega_c;
        let dq: [C64; 3] = std::array::from_fn(|i| (fg[i] + fnu[i]) * (a4 / h2) + s.vb[i] * p.omega_b);
        let kt: CT3 = std::array::from_fn(|i| std::array::from_fn(|j| C64::new(p.sigma[i][j] + if i == j { 1.0 } else { 0.0 }, 0.0)));
        let ham = alg::hamiltonian_constraint(&dr, &kt, &s.z, drho);
        let ham_scale = alg::trace(&dr).norm() + 6.0 * alg::trace(&s.z).norm() + 6.0 * drho.norm();
        let mom = alg::momentum_constraint(&c, &g, &dc, &d, &kt, &s.z, &dq);
        let mom_n: f64 = mom.iter().map(|v| v.norm_sqr()).sum::<f64>().sqrt();
        let dz: f64 = (0..3).map(|a| (0..3).map(|b| d[b] * s.z[b][a]).sum::<C64>().norm_sqr()).sum::<f64>().sqrt();
        let mom_scale = dz + 3.0 * dq.iter().map(|v| v.norm_sqr()).sum::<f64>().sqrt();
        (ham.norm() / ham_scale.max(1e-300), mom_n / mom_scale.max(1e-300))
    }

    /// Adiabatic growing mode of MB95 in the local frame (THEORY (D7.1)), unit R.
    pub fn initial_state(&self, k: &[f64; 3]) -> PState {
        let p = &self.bg.points[0];
        let kap = Self::kappa(p, k);
        let x = kap.iter().map(|v| v * v).sum::<f64>().sqrt();
        let kh: [f64; 3] = std::array::from_fn(|i| kap[i] / x);
        let rn = p.omega_nu / (p.omega_gamma + p.omega_nu);
        let c = -0.5;
        let x2 = x * x;
        let h = c * x2;
        let eta_mb = 2.0 * c - (5.0 + 4.0 * rn) * c * x2 / (6.0 * (15.0 + 4.0 * rn));
        let dh = 2.0 * h;
        let deta = -2.0 * (5.0 + 4.0 * rn) * c * x2 / (6.0 * (15.0 + 4.0 * rn));
        let mut s = PState::zeros(self.n);
        for i in 0..3 {
            for j in 0..3 {
                let kk = kh[i] * kh[j];
                let tf = kk - if i == j { 1.0 / 3.0 } else { 0.0 };
                s.gamma[i][j] = C64::new(kk * h + tf * 6.0 * eta_mb, 0.0);
                s.z[i][j] = C64::new(0.5 * (kk * dh + tf * 6.0 * deta), 0.0);
            }
        }
        let dg = -2.0 / 3.0 * c * x2;
        s.dc = C64::new(0.75 * dg, 0.0);
        s.db = C64::new(0.75 * dg, 0.0);
        let v = c / 18.0 * x2 * x;
        s.vb = std::array::from_fn(|i| C64::new(0.0, v * kh[i]));
        let lin = linear_coefficients(&kh);
        let p2: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| 1.5 * (kh[i] * kh[j] - if i == j { 1.0 / 3.0 } else { 0.0 })));
        let quad = quadratic_coefficients(&p2);
        let jg = p.jg[0][0] / (4.0 * PI).sqrt();
        let jn = p.jn[0] / (4.0 * PI).sqrt();
        // photons: delta + (2i/9) C x^3 mu
        s.jg[0][0] = jg * dg * (4.0 * PI).sqrt();
        Self::add_coeffs(&mut s.jg[0], &lin, jg * IU * (2.0 / 9.0 * c * x2 * x));
        // neutrinos: delta + i 2(23 + 4 R)/(9(15 + 4R)) C x^3 mu - 10 sigma P2
        let thn = 2.0 * (23.0 + 4.0 * rn) / (9.0 * (15.0 + 4.0 * rn)) * c * x2 * x;
        let sgn = 4.0 * c * x2 / (3.0 * (15.0 + 4.0 * rn));
        s.jn[0][0] = jn * dg * (4.0 * PI).sqrt();
        Self::add_coeffs(&mut s.jn[0], &lin, jn * IU * thn);
        Self::add_coeffs(&mut s.jn[0], &quad, jn * (-10.0 * sgn));
        // quad includes an l = 0 trace part only through P2's trace, which is zero.
        if self.set.project_constraints {
            self.project(0, &mut s, k);
        }
        s
    }

    /// Reset tr Z by the Hamiltonian constraint and give photons, neutrinos and
    /// baryons a common velocity that removes the momentum-constraint residual.
    fn project(&self, idx: usize, s: &mut PState, k: &[f64; 3]) {
        let p = &self.bg.points[idx];
        let h2 = (2.0 * p.ln_h).exp();
        let a4 = (-4.0 * p.eta).exp();
        let kap = Self::kappa(p, k);
        let d = Self::d_op(p, &kap);
        let c = alg::commutation_functions(&p.n, &p.a);
        let g = alg::connection(&c);
        let kt: CT3 = std::array::from_fn(|i| std::array::from_fn(|j| C64::new(p.sigma[i][j] + if i == j { 1.0 } else { 0.0 }, 0.0)));
        for _ in 0..3 {
            let dc = alg::perturbed_commutators(&c, &s.gamma, &d);
            let (dr, _) = alg::linear_ricci(&c, &g, &dc, &d);
            let (eg, fg, _) = self.mt.moments(&s.jg[0]);
            let (en, fnu, _) = self.mt.moments(&s.jn[0]);
            let drho = (eg + en) * (a4 / h2) + s.db * p.omega_b + s.dc * p.omega_c;
            let ham = alg::hamiltonian_constraint(&dr, &kt, &s.z, drho);
            // d(ham)/d(tr Z) = 6 - 2 tr(K)/3 = 4 when Z gets t 1/3.
            for i in 0..3 {
                s.z[i][i] -= ham / 4.0 / 3.0;
            }
            let dq: [C64; 3] = std::array::from_fn(|i| (fg[i] + fnu[i]) * (a4 / h2) + s.vb[i] * p.omega_b);
            let mom = alg::momentum_constraint(&c, &g, &dc, &d, &kt, &s.z, &dq);
            // A common velocity u adds 3 (4/3 (Omega_g + Omega_n) + Omega_b) u to the
            // residual div Z - D tr Z + 3 dq.
            let weight = 4.0 / 3.0 * (p.omega_gamma + p.omega_nu) + p.omega_b;
            let u: [C64; 3] = std::array::from_fn(|i| -mom[i] / (3.0 * weight));
            let jg = p.jg[0][0] / (4.0 * PI).sqrt();
            let jn = p.jn[0] / (4.0 * PI).sqrt();
            let lin = lin_c(&u);
            Self::add_coeffs(&mut s.jg[0], &lin, jg * 4.0);
            Self::add_coeffs(&mut s.jn[0], &lin, jn * 4.0);
            for i in 0..3 {
                s.vb[i] += u[i];
            }
        }
    }

    /// Line-of-sight source coefficients at one stored point (THEORY D8).
    fn source(&self, p: &BgPoint, iso: bool, s: &PState, k: &[f64; 3]) -> (Vec<C64>, Vec<C64>, C64) {
        let ls = self.set.source_lmax;
        let nl = modes(ls);
        let mut sc = vec![Z0; 3 * nl];
        let mut me = vec![Z0; 3 * nl];
        let jbar = p.jg[0][0] / (4.0 * PI).sqrt();
        sc[0] = s.jg[0][0];
        let dop = lin_c(&s.vb);
        for m in -1..=1i64 {
            sc[index(1, m)] = dop[index(1, m)] * jbar * 4.0;
        }
        let s6 = POL_SIGN * 6.0f64.sqrt();
        for m in -2..=2i64 {
            let pm = pi_m(&s.jg, m);
            sc[index(2, m)] = pm;
            sc[nl + index(2, m)] = pm * s6;
            sc[2 * nl + index(2, m)] = pm * s6;
        }
        let kap = Self::kappa(p, k);
        let d = Self::d_op(p, &kap);
        // Z_kk khat khat, removed here and integrated by parts in the line of sight.
        let k2: f64 = kap.iter().map(|v| v * v).sum();
        let (zkk, ibp) = if k2 > 1e-24 && self.set.ibp {
            let mut z = Z0;
            for i in 0..3 {
                for j in 0..3 {
                    z += s.z[i][j] * (kap[i] * kap[j] / k2);
                }
            }
            (z, z * jbar / k2)
        } else {
            (Z0, Z0)
        };
        let zpart: CT3 = std::array::from_fn(|i| std::array::from_fn(|j| zkk * (kap[i] * kap[j] / k2.max(1e-300))));
        let qpart = quad_c(&zpart);
        if iso {
            let q = quad_c(&s.z);
            for (kk, v) in q.iter().enumerate() {
                me[kk] = (*v - qpart[kk]) * jbar * -4.0;
            }
        } else {
            let (pot_d, ..) = Self::geometry(p, s, &d);
            let mut tmp = vec![vec![Z0; self.n]; 3];
            self.bg.hierarchy.rhs(&pot_d, &p.jg, &mut tmp);
            Self::add_coeffs(&mut tmp[0], &qpart, jbar * 4.0);
            let mut extra = vec![vec![Z0; self.n]; 3];
            Self::redistribution_minus_one(&p.jg, s.db, &mut extra, self.bg.settings.lmax);
            self.moving_anisotropic(&p.jg, &s.vb, C64::new(1.0, 0.0), &mut extra[0]);
            for slot in 0..3 {
                for kk in 0..nl {
                    me[slot * nl + kk] = tmp[slot][kk];
                    sc[slot * nl + kk] += extra[slot][kk];
                }
            }
        }
        (sc, me, ibp)
    }

    /// Integrate one mode from eta = 0 to `eta_end` (rounded up to the step grid).
    pub fn run(&self, k: &[f64; 3], eta_end: f64) -> Result<(ModeRecord, ModeDiagnostics), String> {
        self.evolve(k, eta_end).map(|(_, rec, diag)| (rec, diag))
    }

    /// State of one mode at the last grid point reached before `eta_end`.
    pub fn final_state(&self, k: &[f64; 3], eta_end: f64) -> Result<PState, String> {
        self.evolve(k, eta_end).map(|(s, ..)| s)
    }

    /// Return endpoint, raw history and diagnostics on the same accepted steps.
    pub fn run_to_with_state(&self, k: &[f64; 3], end: usize) -> Result<(PState, ModeRecord, ModeDiagnostics), String> {
        self.evolve_to(k, end)
    }

    /// Integrate one mode up to the storage-grid point `end`.
    pub fn run_to(&self, k: &[f64; 3], end: usize) -> Result<(ModeRecord, ModeDiagnostics), String> {
        self.evolve_to(k, end).map(|(_, rec, diag)| (rec, diag))
    }

    fn evolve(&self, k: &[f64; 3], eta_end: f64) -> Result<(PState, ModeRecord, ModeDiagnostics), String> {
        self.evolve_to(k, (eta_end / self.bg.settings.step).ceil() as usize)
    }

    fn evolve_to(&self, k: &[f64; 3], end: usize) -> Result<(PState, ModeRecord, ModeDiagnostics), String> {
        self.evolve_from(k, self.initial_state(k), end)
    }

    /// Integrate one mode from the supplied initial state at the first storage
    /// point up to the storage-grid point `end` (R161 C7: custom data, e.g. the
    /// homogeneous kappa = 0 deformations of the separate-universe test).
    pub fn evolve_from(&self, k: &[f64; 3], s0: PState, end: usize) -> Result<(PState, ModeRecord, ModeDiagnostics), String> {
        let step = self.bg.settings.step;
        let pts = &self.bg.points;
        let last = pts.len() - 1;
        let mut s = s0;
        let mut diag = ModeDiagnostics::default();
        let (h0, m0) = self.constraints(0, &s, k);
        diag.initial_hamiltonian = h0;
        diag.initial_momentum = m0;
        let mut rec = ModeRecord::default();
        let (sc, me, g) = self.source(&pts[0], self.isotropic[0], &s, k);
        rec.index.push(0);
        rec.eta.push(0.0);
        rec.scatter.push(sc);
        rec.metric.push(me);
        rec.ibp.push(g);
        let mut w = Work::new(self.n);
        let end = end.min(last);
        let mut i = 0usize;
        if let Some((rtol, atol)) = self.set.imex {
            let tab = match self.set.imex_tableau {
                ModeTableau::Ars222 => crate::ode::imex::Tableau::ars222(),
                ModeTableau::Ark324 => crate::ode::imex::Tableau::ark324(),
            };
            let ctrl = crate::ode::imex::Control { rtol, atol, h_init: 1e-3 * step, h_max: self.set.dmax, ..Default::default() };
            let mut h: f64 = 0.0;
            while i < end {
                let mut n = ((h.max(step) / step).floor() as usize).clamp(1, end - i);
                while n > 1 && self.visible[i..=i + n].iter().any(|&v| v) && n as f64 * step > self.set.vis_dmax {
                    n -= 1;
                }
                let iso = self.isotropic[i..=i + n].iter().all(|&v| v);
                let floor = ModeImex::group_floors(&s, self.set.imex_floor);
                let mut prob = ModeImex {
                    eng: self, k: *k, iso, template: s.clone(), tmp: vec![vec![Z0; self.n]; 3], anti: 0.0, floor,
                    sb: s.clone(), ob: s.clone(), pcache: None,
                };
                let mut y = s.pack();
                let st = crate::ode::imex::integrate(&mut prob, &tab, &ctrl, pts[i].eta, pts[i + n].eta, &mut y, &mut h)
                    .map_err(|e| format!("mode IMEX failed near eta = {}: {e}", pts[i].eta))?;
                diag.antisymmetric_ricci = diag.antisymmetric_ricci.max(prob.anti);
                diag.imex_steps += st.accepted;
                diag.imex_rejected += st.rejected;
                s = s.unpack(&y);
                i += n;
                self.after_step(&s, &pts[i], self.isotropic[i], k, Some(i), &mut rec, &mut diag)?;
            }
            return Ok((s, rec, diag));
        }
        while i < end {
            let kap = Self::kappa(&pts[i], k);
            let kn = kap.iter().map(|v| v * v).sum::<f64>().sqrt();
            let mut target = self.set.dmax.min(self.set.cfl / kn.max(1e-12));
            if self.visible[i] {
                target = target.min(self.set.vis_dmax);
            }
            if target >= 2.0 * step && i + 2 <= end {
                // Even multiple of the storage step: stages on stored points.
                let mut n2 = ((target / (2.0 * step)).floor() as usize).min((end - i) / 2).max(1);
                while n2 > 1 && self.visible[i..=i + 2 * n2].iter().any(|&v| v) && 2.0 * n2 as f64 * step > self.set.vis_dmax {
                    n2 -= 1;
                }
                let (ia, ib, ic) = (i, i + n2, i + 2 * n2);
                let iso = self.isotropic[ia..=ic].iter().all(|&v| v);
                let mid = |lo: usize, n: usize| -> BgPoint {
                    if n % 2 == 0 {
                        pts[lo + n / 2].clone()
                    } else {
                        pts[lo + n / 2].lerp(&pts[lo + n / 2 + 1], 0.5)
                    }
                };
                let anti = self.strang(&mut s, [&pts[ia], &pts[ib], &pts[ic]], [&mid(ia, n2), &mid(ib, n2)], iso, 2.0 * n2 as f64 * step, k, &mut w);
                diag.antisymmetric_ricci = diag.antisymmetric_ricci.max(anti);
                i = ic;
                self.after_step(&s, &pts[i], self.isotropic[i], k, Some(i), &mut rec, &mut diag)?;
            } else {
                // Sub-steps inside one storage interval on interpolated points.
                let nsub = ((step / target).ceil() as usize).max(1);
                let hs = step / nsub as f64;
                let (pa, pb) = (&pts[i], &pts[i + 1]);
                let iso = self.isotropic[i] && self.isotropic[i + 1];
                let at = |f: f64| pa.lerp(pb, f);
                let mut q0 = pa.clone();
                for j in 0..nsub {
                    let f = |x: f64| (j as f64 + x) / nsub as f64;
                    let qh = at(f(0.5));
                    let q1 = if j + 1 == nsub { pb.clone() } else { at(f(1.0)) };
                    let anti = self.strang(&mut s, [&q0, &qh, &q1], [&at(f(0.25)), &at(f(0.75))], iso, hs, k, &mut w);
                    diag.antisymmetric_ricci = diag.antisymmetric_ricci.max(anti);
                    let rec_at = (j + 1 == nsub).then_some(i + 1);
                    self.after_step(&s, &q1, iso, k, rec_at, &mut rec, &mut diag)?;
                    q0 = q1;
                }
                i += 1;
            }
        }
        Ok((s, rec, diag))
    }

    /// One Strang step: Thomson over [p0, ph], RK4 over [p0, p1], Thomson over [ph, p1].
    #[allow(clippy::too_many_arguments)]
    fn strang(&self, s: &mut PState, p: [&BgPoint; 3], mids: [&BgPoint; 2], iso: bool, h: f64, k: &[f64; 3], w: &mut Work) -> f64 {
        self.collide(p[0].tau, p[1].tau, mids[0], s);
        let a1 = self.rhs(p[0], iso, s, &mut w.k1, k, &mut w.tmp);
        s.axpy_into(0.5 * h, &w.k1, &mut w.y);
        let a2 = self.rhs(p[1], iso, &w.y, &mut w.k2, k, &mut w.tmp);
        s.axpy_into(0.5 * h, &w.k2, &mut w.y);
        let a3 = self.rhs(p[1], iso, &w.y, &mut w.k3, k, &mut w.tmp);
        s.axpy_into(h, &w.k3, &mut w.y);
        let a4 = self.rhs(p[2], iso, &w.y, &mut w.k4, k, &mut w.tmp);
        s.add_scaled(h / 6.0, &w.k1);
        s.add_scaled(h / 3.0, &w.k2);
        s.add_scaled(h / 3.0, &w.k3);
        s.add_scaled(h / 6.0, &w.k4);
        self.collide(p[1].tau, p[2].tau, mids[1], s);
        a1.max(a2).max(a3).max(a4)
    }

    #[allow(clippy::too_many_arguments)]
    fn after_step(&self, s: &PState, p: &BgPoint, iso: bool, k: &[f64; 3], grid: Option<usize>, rec: &mut ModeRecord, diag: &mut ModeDiagnostics) -> Result<(), String> {
        diag.steps += 1;
        if diag.steps % 16 == 0 {
            let (hc, mc) = self.constraints_at(p, s, k);
            diag.hamiltonian = diag.hamiltonian.max(hc);
            diag.momentum = diag.momentum.max(mc);
        }
        if !s.z[0][0].re.is_finite() || !s.jg[0][0].re.is_finite() {
            return Err(format!("mode became nonfinite at eta = {}", p.eta));
        }
        if let Some(idx) = grid {
            let (sc, me, g) = self.source(p, iso, s, k);
            rec.index.push(idx);
            rec.eta.push(p.eta);
            rec.scatter.push(sc);
            rec.metric.push(me);
            rec.ibp.push(g);
        }
        Ok(())
    }
}

/// One Fourier mode as an IMEX problem (R161 C6). Explicit: `Engine::rhs` with the
/// background interpolated at the stage time. Implicit: rest-electron Thomson at
/// rate tau' with the dipole-baryon drag (momentum conserving) and the polarized
/// (T2, E2) block, solved in closed form.
struct ModeImex<'e, 'a> {
    eng: &'e Engine<'a>,
    k: [f64; 3],
    iso: bool,
    template: PState,
    tmp: Vec<Vec<C64>>,
    anti: f64,
    /// Per-component error floors: a fraction of the largest magnitude of the
    /// component's group (metric, matter, each photon slot, neutrinos) at the start
    /// of the segment, so tiny high-l tight-coupling multipoles are controlled
    /// relative to their group instead of the absolute tolerance.
    floor: Vec<f64>,
    /// Reused buffers: state, output, and the background at the last stage time.
    sb: PState,
    ob: PState,
    pcache: Option<(f64, BgPoint)>,
}

impl ModeImex<'_, '_> {
    fn group_floors(s: &PState, frac: f64) -> Vec<f64> {
        let v = s.pack();
        let n_slot = 2 * s.jg[0].len();
        let mut bounds = vec![0usize, 36, 46];
        for _ in 0..s.jg.len() {
            bounds.push(bounds.last().unwrap() + n_slot);
        }
        bounds.push(v.len());
        let mut f = vec![0.0; v.len()];
        for w in bounds.windows(2) {
            let m = v[w[0]..w[1]].iter().fold(0.0f64, |a, x| a.max(x.abs()));
            for x in f[w[0]..w[1]].iter_mut() {
                *x = frac * m;
            }
        }
        f
    }
}

impl ModeImex<'_, '_> {
    fn bg_at(&mut self, eta: f64) -> BgPoint {
        if let Some((t, p)) = &self.pcache {
            if *t == eta {
                return p.clone();
            }
        }
        let pts = &self.eng.bg.points;
        let step = self.eng.bg.settings.step;
        let x = (eta / step).max(0.0);
        let i = (x.floor() as usize).min(pts.len() - 2);
        let p = pts[i].lerp(&pts[i + 1], (x - i as f64).clamp(0.0, 1.0));
        self.pcache = Some((eta, p.clone()));
        p
    }

    /// (a1, b1): photon flux p relaxes to a1 v_b; v_b receives b1 times the transfer.
    fn drag(p: &BgPoint) -> (f64, f64) {
        let h2 = (2.0 * p.ln_h).exp();
        let a4 = (-4.0 * p.eta).exp();
        let jbar = p.jg[0][0].re / (4.0 * PI).sqrt();
        (16.0 * PI / 3.0 * jbar, a4 / (p.omega_b * h2))
    }
}

impl crate::ode::imex::ImexRhs for ModeImex<'_, '_> {
    fn dim(&self) -> usize {
        self.template.pack().len()
    }
    fn scale(&self, i: usize, y0: f64, y1: f64, atol: f64, rtol: f64) -> f64 {
        atol + rtol * y0.abs().max(y1.abs()).max(self.floor[i])
    }
    fn explicit(&mut self, t: f64, y: &[f64], out: &mut [f64]) -> Result<(), String> {
        let p = self.bg_at(t);
        self.sb.unpack_into(y);
        let a = self.eng.rhs(&p, self.iso, &self.sb, &mut self.ob, &self.k, &mut self.tmp);
        self.anti = self.anti.max(a);
        self.ob.pack_into(out);
        Ok(())
    }
    fn implicit(&mut self, t: f64, y: &[f64], out: &mut [f64]) -> Result<(), String> {
        let p = self.bg_at(t);
        let s = self.template.unpack(y);
        let lmax = self.eng.bg.settings.lmax;
        let mut d = PState::zeros(self.eng.n);
        Background::thomson_generator(lmax, &s.jg, true, &mut d.jg);
        let (a1, b1) = Self::drag(&p);
        let (_, pvec, _) = self.eng.mt.moments(&s.jg[0]);
        let dp: [C64; 3] = std::array::from_fn(|i| s.vb[i] * a1 - pvec[i]);
        let dip = lin_c(&std::array::from_fn(|i| dp[i] * (3.0 / (4.0 * PI))));
        for m in -1..=1i64 {
            d.jg[0][index(1, m)] = dip[index(1, m)];
        }
        for i in 0..3 {
            d.vb[i] = -dp[i] * b1;
        }
        let r = p.tau_rate;
        for slot in d.jg.iter_mut() {
            slot.iter_mut().for_each(|c| *c *= r);
        }
        d.vb.iter_mut().for_each(|c| *c *= r);
        out.copy_from_slice(&d.pack());
        Ok(())
    }
    fn solve_implicit(&mut self, t: f64, c: f64, y: &mut [f64]) -> Result<(), String> {
        let p = self.bg_at(t);
        let mut s = self.template.unpack(y);
        let lmax = self.eng.bg.settings.lmax;
        let ct = c * p.tau_rate;
        let (a1, b1) = Self::drag(&p);
        let (_, pr, _) = self.eng.mt.moments(&s.jg[0]);
        let vr = s.vb;
        Background::thomson_resolvent(lmax, &mut s.jg, ct, true);
        // [1 + ct, -ct a1; -ct b1, 1 + ct a1 b1] (p, v) = (p_r, v_r)
        let det = 1.0 + ct * (1.0 + a1 * b1);
        let mut pnew = [Z0; 3];
        for i in 0..3 {
            pnew[i] = (pr[i] * (1.0 + ct * a1 * b1) + vr[i] * (ct * a1)) / det;
            s.vb[i] = (pr[i] * (ct * b1) + vr[i] * (1.0 + ct)) / det;
        }
        let dip = lin_c(&std::array::from_fn(|i| pnew[i] * (3.0 / (4.0 * PI))));
        for m in -1..=1i64 {
            s.jg[0][index(1, m)] = dip[index(1, m)];
        }
        y.copy_from_slice(&s.pack());
        Ok(())
    }
}

struct Work {
    k1: PState,
    k2: PState,
    k3: PState,
    k4: PState,
    y: PState,
    tmp: Vec<Vec<C64>>,
}

impl Work {
    fn new(n: usize) -> Self {
        Self { k1: PState::zeros(n), k2: PState::zeros(n), k3: PState::zeros(n), k4: PState::zeros(n), y: PState::zeros(n), tmp: vec![vec![Z0; n]; 3] }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::perturb::background::tests::{flat_cosmology, toy_ionization};
    use crate::perturb::background::{BackgroundSettings, InitialLie};

    fn flrw(lmax: usize) -> Background {
        Background::build(
            BackgroundSettings { cosmology: flat_cosmology(), lie: InitialLie::default(), lmax, step: 0.005, z_end: -0.02, substeps: 4, collisions: Default::default() },
            &toy_ionization(),
        )
        .unwrap()
    }

    /// MB95 synchronous-gauge curvature eta = (khat gamma khat - tr gamma)/4.
    fn eta_mb(s: &PState, kh: &[f64; 3]) -> C64 {
        let mut kgk = Z0;
        for i in 0..3 {
            for j in 0..3 {
                kgk += s.gamma[i][j] * (kh[i] * kh[j]);
            }
        }
        (kgk - alg::trace(&s.gamma)) * 0.25
    }

    #[test]
    fn flrw_mb95_initial_data_meets_both_constraints() {
        let bg = flrw(6);
        let kh = [0.36, -0.48, 0.8];
        let k: [f64; 3] = std::array::from_fn(|i| kh[i] * 0.05 * bg.kappa_per_mpc);
        let raw = Engine::new(&bg, ModeSettings { project_constraints: false, ..Default::default() }).unwrap();
        let s = raw.initial_state(&k);
        let (h, m) = raw.constraints(0, &s, &k);
        // Leading-order series in a radiation era with a 0.3% matter admixture.
        assert!(h < 2e-2 && m < 2e-2, "raw residuals {h} {m}");
        let eng = Engine::new(&bg, ModeSettings::default()).unwrap();
        let s = eng.initial_state(&k);
        let (h, m) = eng.constraints(0, &s, &k);
        assert!(h < 1e-12 && m < 1e-12, "projected residuals {h} {m}");
        // The projection keeps the comoving curvature normalization (eta_MB = -R = -1).
        assert!((eta_mb(&s, &kh) + 1.0).norm() < 1e-3, "eta_MB {}", eta_mb(&s, &kh));
    }

    #[test]
    #[ignore]
    fn debug_superhorizon_components() {
        let bg = flrw(6);
        let kh = [0.0, 0.6, 0.8];
        let k: [f64; 3] = std::array::from_fn(|i| kh[i] * 1e-6 * bg.kappa_per_mpc);
        let end = (0.64f64 / 0.005).round() as usize;
        let refe = Engine::new(&bg, ModeSettings { imex: None, dmax: 1e-4, cfl: 1e-4, vis_dmax: 1e-4, ..Default::default() }).unwrap();
        let (sr, _, _) = refe.evolve_to(&k, end).unwrap();
        let p = &bg.points[end];
        let a4 = (-4.0 * p.eta).exp();
        let h2 = (2.0 * p.ln_h).exp();
        for (tab, atol) in [(ModeTableau::Ark324, 1e-12), (ModeTableau::Ark324, 1e-30), (ModeTableau::Ars222, 1e-12)] {
            let eng = Engine::new(&bg, ModeSettings { imex: Some((1e-7, atol)), imex_tableau: tab, ..Default::default() }).unwrap();
            let (s, _, d) = eng.evolve_to(&k, end).unwrap();
            let rel = |a: C64, b: C64| (a - b).norm() / b.norm().max(1e-300);
            let (_, pf, _) = eng.mt.moments(&s.jg[0]);
            let (_, pr, _) = eng.mt.moments(&sr.jg[0]);
            let (_, nf, _) = eng.mt.moments(&s.jn[0]);
            let (_, nr, _) = eng.mt.moments(&sr.jn[0]);
            eprintln!("{tab:?} atol {atol:.0e}: steps {} mom {:.2e} | Z22 {:.2e} trZ {:.2e} g22 {:.2e} dc {:.2e} db {:.2e} vb2 {:.2e} pflux2 {:.2e} nflux2 {:.2e} J00 {:.2e}",
                d.imex_steps, eng.constraints(end, &s, &k).1,
                rel(s.z[2][2], sr.z[2][2]), rel(s.z[0][0] + s.z[1][1] + s.z[2][2], sr.z[0][0] + sr.z[1][1] + sr.z[2][2]),
                rel(s.gamma[2][2], sr.gamma[2][2]), rel(s.dc, sr.dc), rel(s.db, sr.db), rel(s.vb[2], sr.vb[2]),
                rel(pf[2], pr[2]), rel(nf[2], nr[2]), rel(s.jg[0][0], sr.jg[0][0]));
            eprintln!("   sizes: vb2 {:.3e} pflux2*a4/h2 {:.3e} nflux2*a4/h2 {:.3e} omega_b*vb {:.3e}", sr.vb[2].norm(), pr[2].norm() * a4 / h2, nr[2].norm() * a4 / h2, sr.vb[2].norm() * p.omega_b);
        }
    }

    #[test]
    #[ignore]
    fn debug_drag_conservation() {
        use crate::ode::imex::ImexRhs;
        let bg = flrw(6);
        let eng = Engine::new(&bg, ModeSettings::default()).unwrap();
        let k = [0.0, 0.6e-3, 0.8e-3];
        let mut s = eng.initial_state(&k);
        for m in -1..=1i64 {
            s.jg[0][index(1, m)] += C64::new(0.3 * m as f64 + 0.1, -0.2);
        }
        s.vb = [C64::new(0.01, 0.02), C64::new(-0.03, 0.0), C64::new(0.0, 0.05)];
        let (_, p0, _) = eng.mt.moments(&s.jg[0]);
        let dip = lin_c(&std::array::from_fn(|i| p0[i] * (3.0 / (4.0 * PI))));
        let mut s2 = s.clone();
        for m in -1..=1i64 {
            s2.jg[0][index(1, m)] = dip[index(1, m)];
        }
        let (_, p1, _) = eng.mt.moments(&s2.jg[0]);
        eprintln!("flux roundtrip: {:?} vs {:?}", p0, p1);
        let mut prob = ModeImex { eng: &eng, k, iso: true, template: s.clone(), tmp: vec![vec![Z0; eng.n]; 3], anti: 0.0,
            floor: vec![0.0; s.pack().len()], sb: s.clone(), ob: s.clone(), pcache: None };
        let t = 0.3;
        let p = prob.bg_at(t);
        let y = s.pack();
        let mut fi = vec![0.0; y.len()];
        prob.implicit(t, &y, &mut fi).unwrap();
        let d = s.unpack(&fi);
        let h2 = (2.0 * p.ln_h).exp();
        let a4 = (-4.0 * p.eta).exp();
        let (_, fl, _) = eng.mt.moments(&d.jg[0]);
        let dq: Vec<C64> = (0..3).map(|i| fl[i] * (a4 / h2) + d.vb[i] * p.omega_b).collect();
        let (_, pf, _) = eng.mt.moments(&s.jg[0]);
        eprintln!("implicit dq rate: {dq:?}; photon flux scale {:?}", pf.iter().map(|v| v.norm() * a4 / h2 * p.tau_rate).collect::<Vec<_>>());
        let mut ys = y.clone();
        prob.solve_implicit(t, 1e-3, &mut ys).unwrap();
        let s3 = s.unpack(&ys);
        let (_, f3, _) = eng.mt.moments(&s3.jg[0]);
        let q0: Vec<C64> = (0..3).map(|i| pf[i] * (a4 / h2) + s.vb[i] * p.omega_b).collect();
        let q3: Vec<C64> = (0..3).map(|i| f3[i] * (a4 / h2) + s3.vb[i] * p.omega_b).collect();
        eprintln!("solve: dq before {q0:?} after {q3:?}");
    }

    #[test]
    #[ignore]
    fn debug_superhorizon_momentum() {
        let st: f64 = std::env::var("R161_SH_STEP").ok().and_then(|v| v.parse().ok()).unwrap_or(0.005);
        let bg = Background::build(
            BackgroundSettings { cosmology: flat_cosmology(), lie: InitialLie::default(), lmax: 6, step: st, z_end: -0.02, substeps: 4, collisions: Default::default() },
            &toy_ionization(),
        )
        .unwrap();
        let kh = [0.0, 0.6, 0.8];
        let k: [f64; 3] = std::array::from_fn(|i| kh[i] * 1e-6 * bg.kappa_per_mpc);
        for (imex, dmax) in [(None, 1e-4), (Some((1e-5, 1e-10)), 0.04), (Some((1e-5, 1e-10)), 1e-4), (Some((1e-9, 1e-14)), 1e-5)] {
            let eng = Engine::new(&bg, ModeSettings { imex, dmax, cfl: 1e-6_f64.max(dmax), vis_dmax: dmax.min(0.01), ..Default::default() }).unwrap();
            for eta_t in [0.01, 0.04, 0.08, 0.16, 0.64] {
                let end = (eta_t / st).round() as usize;
                let (s, _, _) = eng.evolve_to(&k, end).unwrap();
                let (h, m) = eng.constraints(end, &s, &k);
                eprintln!("{imex:?} dmax {dmax} eta {:.3}: ham {h:.3e} mom {m:.3e}", bg.points[end].eta);
            }
        }
    }

    #[test]
    fn flrw_superhorizon_curvature_is_conserved_and_constraints_hold() {
        let bg = flrw(6);
        // R161 C9: the relative momentum residual of a super-horizon mode measures its
        // photon dipole and baryon velocity, which are of order kappa and lie far
        // below any absolute tolerance; the globally stiffly accurate pair keeps
        // them accurate in relative terms at large steps (ARK3(2)4L[2]SA leaves a
        // 2.5e-2 residual there, invisible to its error norm).
        let eng = Engine::new(&bg, ModeSettings { imex_tableau: ModeTableau::Ars222, ..Default::default() }).unwrap();
        let kh = [0.0, 0.6, 0.8];
        for (kmpc, tol_eta) in [(1e-6, 1e-4), (2e-2, f64::INFINITY)] {
            let k: [f64; 3] = std::array::from_fn(|i| kh[i] * kmpc * bg.kappa_per_mpc);
            let (s, rec, diag) = eng.evolve(&k, bg.eta0).unwrap();
            assert!(rec.eta.len() > 10);
            assert!(diag.antisymmetric_ricci < 1e-12, "antisymmetric Ricci {}", diag.antisymmetric_ricci);
            assert!(diag.hamiltonian < 1e-3 && diag.momentum < 1e-3, "k {kmpc}: constraints {} {}", diag.hamiltonian, diag.momentum);
            if tol_eta.is_finite() {
                let e = eta_mb(&s, &kh);
                assert!((e + 1.0).norm() < tol_eta, "k {kmpc}: eta_MB today {e}");
            }
        }
    }

    #[test]
    #[ignore]
    fn debug_print_flrw_modes() {
        let bg = flrw(8);
        let eng = Engine::new(&bg, ModeSettings::default()).unwrap();
        let kh = [0.0, 0.0, 1.0];
        println!("eta0 {} last {} points {} kappa_per_mpc {}", bg.eta0, bg.last_eta(), bg.points.len(), bg.kappa_per_mpc);
        for kmpc in [1e-6, 1e-3, 1e-2, 5e-2, 2e-1] {
            let k: [f64; 3] = std::array::from_fn(|i| kh[i] * kmpc * bg.kappa_per_mpc);
            let t = std::time::Instant::now();
            let (s, rec, diag) = eng.evolve(&k, bg.eta0).unwrap();
            println!("k {kmpc:e}: steps {} last eta {:.4} time {:.3}s ham {:.2e} mom {:.2e} ini ({:.2e},{:.2e}) eta_MB {:.5} dc {:.4e} db {:.4e}",
                diag.steps, rec.eta.last().unwrap(), t.elapsed().as_secs_f64(), diag.hamiltonian, diag.momentum,
                diag.initial_hamiltonian, diag.initial_momentum, eta_mb(&s, &kh), s.dc, s.db);
            // photon monopole/4 J0 at a few times
            let pts = [0usize, rec.eta.len() / 4, rec.eta.len() / 2, 3 * rec.eta.len() / 4, rec.eta.len() - 1];
            for &i in &pts {
                let idx = (rec.eta[i] / bg.settings.step).round() as usize;
                let j0 = bg.points[idx].jg[0][0];
                println!("   eta {:.3} theta0 {:.4e} metric0 {:.4e} metric20 {:.4e}", rec.eta[i], rec.scatter[i][0] / (4.0 * j0), rec.metric[i][0] / (4.0 * j0), rec.metric[i][6] / (4.0*j0));
            }
        }
    }

    fn vt7_step() -> f64 {
        std::env::var("R161_VT7_STEP").ok().and_then(|v| v.parse().ok()).unwrap_or(0.005)
    }

    /// R161 VT7 (Proposition 4, P2): the kappa = 0 synchronous-gauge mode with a
    /// traceless shear perturbation is the homogeneous response of the background:
    /// it equals the symmetric finite difference of two Bianchi I backgrounds with
    /// initial shear +-eps diag(1, 1, -2), for the shear and for the photon and
    /// neutrino quadrupoles, through tight coupling, recombination and free
    /// streaming. A traceless perturbation leaves H, Omega and the clock unchanged
    /// at first order, so the comparison is at equal e-fold time.
    #[test]
    fn kappa_zero_mode_is_the_homogeneous_shear_response() {
        let eps = 1e-3;
        let build = |e: f64| {
            let lie = InitialLie { shear: [[e, 0.0, 0.0], [0.0, e, 0.0], [0.0, 0.0, -2.0 * e]], ..Default::default() };
            let set = BackgroundSettings { cosmology: flat_cosmology(), lie, lmax: 8, step: vt7_step(), z_end: 30.0, substeps: 4,
                collisions: crate::perturb::background::Collisions { imex: Some((1e-10, 1e-14)), ..Default::default() } };
            Background::build(set, &toy_ionization()).unwrap()
        };
        let (bp, bm, b0) = (build(eps), build(-eps), build(0.0));
        // the background hierarchy is truncated without a closure: match it
        let eng = Engine::new(&b0, ModeSettings { imex: Some((1e-9, 1e-14)), project_constraints: false, closure: false, ..Default::default() }).unwrap();
        let mut s0 = PState::zeros(eng.n);
        for (i, v) in [1.0, 1.0, -2.0].iter().enumerate() {
            s0.z[i][i] = C64::new(*v, 0.0);
        }
        let i20 = index(2, 0);
        let mut worst: f64 = 0.0;
        for eta_end in [4.0, 7.5, 10.0] {
            let end = (eta_end / vt7_step()).round() as usize;
            let (s, _, _) = eng.evolve_from(&[0.0; 3], s0.clone(), end).unwrap();
            let fd = |a: f64, b: f64| (a - b) / (2.0 * eps);
            let tr = (s.z[0][0] + s.z[1][1] + s.z[2][2]).re / 3.0;
            let pairs = [
                (s.z[2][2].re - tr, fd(bp.points[end].sigma[2][2], bm.points[end].sigma[2][2])),
                (s.jg[0][i20].re, fd(bp.points[end].jg[0][i20].re, bm.points[end].jg[0][i20].re)),
                (s.jn[0][i20].re, fd(bp.points[end].jn[i20].re, bm.points[end].jn[i20].re)),
            ];
            for (k, (e, f)) in pairs.iter().enumerate() {
                let rel = (e - f).abs() / f.abs();
                worst = worst.max(rel);
                if std::env::var("R161_VT7_PRINT").is_ok() {
                    eprintln!("eta {eta_end} q{k}: mode {e:.10e} fd {f:.10e} rel {rel:.2e} tau' {:.3e} j0 {:.6e}", b0.points[end].tau_rate, b0.points[end].jg[0][0].re);
                    continue;
                }
                // the photon quadrupole after recombination is limited by the
                // linear interpolation of the stored background (tau' falls by orders of
                // magnitude per e-fold); halving the storage step cuts it fourfold
                let tol = if k == 1 { 1e-3 } else { 2e-5 };
                assert!(rel < tol, "eta {eta_end} quantity {k}: mode {e:.10e} vs finite difference {f:.10e} (rel {rel:.2e})");
            }
        }
        eprintln!("VT7 worst relative difference {worst:.3e}");
    }

    /// R161 VT6: at k = 0.05/Mpc the adaptive IMEX mode is converged in its
    /// tolerance (photon source at recombination and CDM today), while the legacy
    /// Strang path with its default caps misses the recombination source by order
    /// one: the numerical viscosity h/2 of R161 Proposition 2 acts on the acoustic
    /// oscillation in tight coupling.
    #[test]
    fn imex_mode_converges_where_strang_misses_the_acoustic_source() {
        let bg = flrw(8);
        let k = [0.0, 0.0, 0.05 * bg.kappa_per_mpc];
        let irec = ((1e6f64 / 1090.0).ln() / bg.settings.step).round() as i64;
        let run = |imex| Engine::new(&bg, ModeSettings { imex, ..Default::default() }).unwrap().evolve(&k, bg.eta0).unwrap();
        let (s5, r5, d5) = run(Some((1e-5, 1e-10)));
        let (s7, r7, _) = run(Some((1e-7, 1e-12)));
        let (_, rs, _) = run(None);
        let common: Vec<usize> = r7.index.iter().copied()
            .filter(|i| r5.index.contains(i) && rs.index.contains(i)).collect();
        let at = common.iter().copied().min_by_key(|&i| (i as i64 - irec).abs()).unwrap();
        let pick = |r: &ModeRecord| r.scatter[r.index.iter().position(|&i| i == at).unwrap()][0];
        let (a5, a7, as_) = (pick(&r5), pick(&r7), pick(&rs));
        assert!((a5 - a7).norm() / a7.norm() < 1e-3, "IMEX source {a5} vs {a7}");
        assert!((s5.dc - s7.dc).norm() / s7.dc.norm() < 1e-5, "IMEX dc {} vs {}", s5.dc, s7.dc);
        assert!((as_ - a7).norm() / a7.norm() > 0.1, "Strang source {as_} unexpectedly close to {a7}");
        assert!(d5.imex_steps > 0 && d5.imex_rejected < d5.imex_steps);
    }

    /// R161 VT6 diagnostic: one mode through recombination with the legacy Strang
    /// path and the adaptive IMEX path at three tolerances.
    #[test]
    #[ignore]
    fn debug_imex_modes() {
        let bg = flrw(8);
        let kh = [0.0, 0.0, 1.0];
        let eta_rec = (1e6f64 / 1090.0).ln();
        let irec = (eta_rec / bg.settings.step).round() as usize;
        let kmax: f64 = std::env::var("R161_KMAX").ok().and_then(|v| v.parse().ok()).unwrap_or(0.2);
        for kmpc in [1e-3, 5e-2, 2e-1, 5e-1] {
            if kmpc > kmax {
                continue;
            }
            let k: [f64; 3] = std::array::from_fn(|i| kh[i] * kmpc * bg.kappa_per_mpc);
            let mut rows = Vec::new();
            for imex in [None, Some((1e-5, 1e-10)), Some((1e-7, 1e-12)), Some((1e-9, 1e-14))] {
                let eng = Engine::new(&bg, ModeSettings { imex, ..Default::default() }).unwrap();
                let t = std::time::Instant::now();
                let (s, rec, diag) = eng.evolve(&k, bg.eta0).unwrap();
                let el = t.elapsed().as_secs_f64();
                // source monopole at the record nearest recombination
                let r = rec.index.iter().enumerate().min_by_key(|(_, &ix)| (ix as i64 - irec as i64).abs()).map(|(j, _)| j).unwrap();
                rows.push((imex, s.dc, rec.scatter[r][0], rec.eta[r], diag.imex_steps.max(diag.steps), el));
            }
            let best = rows.last().unwrap().clone();
            for (imex, dc, sc, er, n, el) in &rows {
                eprintln!("k={kmpc:.0e} {:?}: dc_today rel {:.2e}  S0(eta {:.3}) rel {:.2e}  steps {n}  {el:.2}s",
                    imex, ((dc - best.1).norm() / best.1.norm()), er, ((sc - best.2).norm() / best.2.norm().max(1e-300)));
            }
        }
    }

    #[test]
    #[ignore]
    fn debug_transfer_vs_camb() {
        let Ok(path) = std::env::var("R160_XE") else { return };
        let ion = crate::perturb::background::IonizationTable::load(std::path::Path::new(&path)).unwrap();
        let mut cos = flat_cosmology();
        cos.omega_lambda = std::env::var("R160_OL").ok().and_then(|v| v.parse().ok()).unwrap_or(0.6861356918615494);
        let lmax: usize = std::env::var("R160_LMAX").ok().and_then(|v| v.parse().ok()).unwrap_or(8);
        let step: f64 = std::env::var("R160_STEP").ok().and_then(|v| v.parse().ok()).unwrap_or(0.005);
        let bg = Background::build(BackgroundSettings { cosmology: cos, lie: InitialLie::default(), lmax, step, z_end: -0.02, substeps: 4, collisions: Default::default() }, &ion).unwrap();
        let set = ModeSettings {
            cfl: std::env::var("R160_CFL").ok().and_then(|v| v.parse().ok()).unwrap_or(0.25),
            dmax: std::env::var("R160_DMAX").ok().and_then(|v| v.parse().ok()).unwrap_or(0.04),
            ..Default::default()
        };
        let eng = Engine::new(&bg, set).unwrap();
        let kh = [0.0, 0.0, 1.0];
        let i0 = (bg.eta0 / step).floor() as usize;
        let f = bg.eta0 / step - i0 as f64;
        println!("eta0 {} h0 {}", bg.eta0, bg.h_ini_s * bg.at(bg.eta0).ln_h.exp() / crate::perturb::background::H100_S);
        for kmpc in [1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 2e-2, 5e-2, 1e-1, 2e-1, 5e-1] {
            let k: [f64; 3] = std::array::from_fn(|i| kh[i] * kmpc * bg.kappa_per_mpc);
            let a = eng.final_state(&k, i0 as f64 * step - 1e-9).unwrap();
            let b = eng.final_state(&k, (i0 + 1) as f64 * step - 1e-9).unwrap();
            let dc = a.dc + (b.dc - a.dc) * f;
            let db = a.db + (b.db - a.db) * f;
            println!("{kmpc:e} {:.8e} {:.8e}", dc.re, db.re);
        }
    }

    /// V5: first-order moving-electron Thomson term D[J; beta] (THEORY (D5.2)) against
    /// the exact boosted kernel, C/(n_e sigma_T) = (D(n)^3/gamma)(3/16 pi) int (1 +
    /// (n_r.m_r)^2) D(m)^-2 J(m) dOmega_m - (1 - beta.n) J(n), by central differences.
    #[test]
    fn moving_thomson_matches_exact_boosted_kernel() {
        use crate::geom::lie::{linear_coefficients, quadratic_coefficients};
        use crate::kinetic::sphere::SphereGrid;
        use crate::kinetic::spin_sht::evaluate_at;
        let bg = flrw(6);
        let eng = Engine::new(&bg, ModeSettings::default()).unwrap();
        let n = eng.n;
        let mut j = vec![vec![Z0; n]; 3];
        let lin = linear_coefficients(&[0.05, -0.1, 0.2]);
        let quad = quadratic_coefficients(&[[0.3, 0.05, 0.1], [0.05, -0.25, -0.07], [0.1, -0.07, 0.4]]);
        j[0][0] = C64::new((4.0 * PI).sqrt(), 0.0);
        for k in 0..POTENTIAL_MODES {
            j[0][k] += lin[k] + quad[k];
        }
        let jval = |e: &[f64; 3]| evaluate_at(0, &j[0], 6, *e).re;
        let bhat = [0.48, 0.6, 0.64];
        let grid = SphereGrid::new(48, 96);
        let exact = |eps: f64, nv: &[f64; 3]| -> f64 {
            let beta: [f64; 3] = std::array::from_fn(|i| eps * bhat[i]);
            let g = 1.0 / (1.0 - eps * eps).sqrt();
            let rest = |x: &[f64; 3]| -> [f64; 3] {
                let bx: f64 = (0..3).map(|i| beta[i] * x[i]).sum();
                let bh: f64 = (0..3).map(|i| bhat[i] * x[i]).sum();
                let v: [f64; 3] = std::array::from_fn(|i| (x[i] + (g - 1.0) * bh * bhat[i] - g * beta[i]) / (g * (1.0 - bx)));
                let r = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                [v[0] / r, v[1] / r, v[2] / r]
            };
            let dop = |x: &[f64; 3]| 1.0 / (g * (1.0 - (0..3).map(|i| beta[i] * x[i]).sum::<f64>()));
            let nr = rest(nv);
            let mut acc = 0.0;
            for p in 0..grid.len() {
                let m = [grid.ehat[3 * p], grid.ehat[3 * p + 1], grid.ehat[3 * p + 2]];
                let mr = rest(&m);
                let c: f64 = (0..3).map(|i| nr[i] * mr[i]).sum();
                acc += grid.w[p] * (1.0 + c * c) * jval(&m) / dop(&m).powi(2);
            }
            let bn: f64 = (0..3).map(|i| beta[i] * nv[i]).sum();
            dop(nv).powi(3) / g * 3.0 / (16.0 * PI) * acc - (1.0 - bn) * jval(nv)
        };
        let beta_c = [C64::new(bhat[0], 0.0), C64::new(bhat[1], 0.0), C64::new(bhat[2], 0.0)];
        let mut ours = vec![Z0; n];
        eng.moving_anisotropic(&j, &beta_c, C64::new(1.0, 0.0), &mut ours);
        let j0 = j[0][0].re / (4.0 * PI).sqrt();
        let eps = 1e-3;
        for nv in [[0.0, 0.0, 1.0], [0.6, -0.8, 0.0], [-0.36, 0.48, 0.8], [0.267_261_241_912_424_4, 0.534_522_483_824_848_8, -0.801_783_725_737_273_2]] {
            let fd = (exact(eps, &nv) - exact(-eps, &nv)) / (2.0 * eps);
            let bn: f64 = (0..3).map(|i| bhat[i] * nv[i]).sum();
            let d = evaluate_at(0, &ours, 6, nv).re + 4.0 * bn * j0;
            assert!((fd - d).abs() < 2e-6, "n {nv:?}: exact {fd} vs D {d}");
        }
    }
}

impl Engine<'_> {
    /// Exact residual spatial diffeomorphism of a Bianchi I background.
    /// xi is a real comoving coordinate amplitude with the common i of
    /// d_j xi_i absorbed into xi. No time displacement or material velocity.
    /// Frame rotation is the pullback antisymmetric part, not an independent
    /// physical perturbation. Used only as a gauge-consistency witness.
    pub fn spatial_gauge_state(&self, i: usize, k: &[f64;3], xi: &[f64;3]) -> Result<PState,String> {
        let p=&self.bg.points[i];
        if p.n.iter().flatten().chain(&p.a).any(|v|v.abs()>1e-14){return Err("spatial gauge witness restricted to BI".into());}
        let m=nalgebra::Matrix3::from_fn(|a,b|p.m[a][b]);
        let kap=m*nalgebra::Vector3::from_column_slice(k);
        let v=m.try_inverse().ok_or("frame inverse")?.transpose()*nalgebra::Vector3::from_column_slice(xi);
        let a=v*kap.transpose();
        let sig=nalgebra::Matrix3::from_fn(|a,b|p.sigma[a][b]);
        let ap=sig*a-a*sig;
        let g=a+a.transpose();let z=(ap+ap.transpose())*0.5;
        let om=kap.cross(&v)*(-0.5);
        let pot=photon_potentials(&LieData{shear:[[0.;3];3],n:[[0.;3];3],a:[0.;3],rotation:[om[0],om[1],om[2]]});
        let mut s=PState::zeros(self.n);
        for a in 0..3{for b in 0..3{s.gamma[a][b]=C64::new(g[(a,b)],0.);s.z[a][b]=C64::new(z[(a,b)],0.);}}
        self.bg.hierarchy.rhs(&pot,&p.jg,&mut s.jg);
        self.bg.hierarchy_nu.rhs(&pot,std::slice::from_ref(&p.jn),&mut s.jn);
        Ok(s)
    }

    /// Local cancellation and actual native metric source high-multipole
    /// content, with two different k at the same physical gauge amplitude.
    /// First test k-dependence of the RHS (no temporal differencing);
    /// then compare against differentiated stored background gauge state.
    pub fn spatial_gauge_audit(&self,k:&[f64;3],xi:&[f64;3],i:usize)->Result<[f64;8],String>{
        if self.set.closure||i==0||i+1>=self.bg.points.len(){return Err("gauge audit needs closure off and interior".into());}
        let p=&self.bg.points[i];
        if p.tau_rate!=0.{return Err("local gauge witness uses collisionless background".into());}
        let s=self.spatial_gauge_state(i,k,xi)?;
        let mut r=PState::zeros(self.n);let mut a=PState::zeros(self.n);let mut tmp=vec![vec![Z0;self.n];3];
        self.rhs(p,self.isotropic[i],&s,&mut r,k,&mut tmp);
        let kk=k.map(|x|x*0.01);
        self.rhs(p,self.isotropic[i],&s,&mut a,&kk,&mut tmp);
        let norm=|v:&[C64]|v.iter().map(|x|x.norm_sqr()).sum::<f64>().sqrt();
        let diff=|a:&[C64],b:&[C64]|a.iter().zip(b).map(|(x,y)|(*x-*y).norm_sqr()).sum::<f64>().sqrt();
        let sl=self.spatial_gauge_state(i-1,k,xi)?;let sr=self.spatial_gauge_state(i+1,k,xi)?;
        let dt=self.bg.points[i+1].eta-self.bg.points[i-1].eta;
        let fd=|a:&[C64],b:&[C64]|a.iter().zip(b).map(|(x,y)|(*x-*y)/dt).collect::<Vec<_>>();
        let n0=norm(&p.jn).max(1e-300);let g0=norm(&p.jg[0]).max(1e-300);
        let ng=diff(&r.jn[0],&a.jn[0])/n0;let gg=diff(&r.jg[0],&a.jg[0])/g0;
        let nf=diff(&r.jn[0],&fd(&sr.jn[0],&sl.jn[0]))/n0;
        let gf=diff(&r.jg[0],&fd(&sr.jg[0],&sl.jg[0]))/g0;
        let zf=(0..3).flat_map(|a|(0..3).map(move|b|(a,b))).map(|(a,b)|(r.z[a][b]-(sr.z[a][b]-sl.z[a][b])/dt).norm()).fold(0.,f64::max);
        // Compare the actual spin-zero rotation action to pointwise central
        // differences on an independent direction (not harmonic differentiation).
        let m=nalgebra::Matrix3::from_fn(|a,b|p.m[a][b]);
        let kap=m*nalgebra::Vector3::from_column_slice(k);
        let v=m.try_inverse().ok_or("frame inverse")?.transpose()*nalgebra::Vector3::from_column_slice(xi);
        let om=kap.cross(&v)*0.5;
        let d=nalgebra::Vector3::new(0.36,-0.48,0.8);let dv=om.cross(&d);
        let eps=1e-5;
        let ep=(d+eps*dv).normalize();let em=(d-eps*dv).normalize();
        let val=|d:nalgebra::Vector3<f64>|crate::kinetic::spin_sht::evaluate_at(0,&p.jn,self.bg.settings.lmax,[d[0],d[1],d[2]]);
        let rot=crate::kinetic::spin_sht::evaluate_at(0,&s.jn[0],self.bg.settings.lmax,[d[0],d[1],d[2]]);
        let ro=(rot-(val(ep)-val(em))/(2.*eps)).norm()/n0;
        let (_,metric,_)=self.source(p,self.isotropic[i],&s,k);let nl=metric.len()/3;
        let total=norm(&metric[..nl]);let high=norm(&metric[9.min(nl)..nl]);
        Ok([ng,gg,nf,gf,zf,ro,high/total.max(1e-300),total/g0])
    }

    pub fn spatial_gauge_record(&self,k:&[f64;3],xi:&[f64;3],end:usize)->Result<ModeRecord,String>{
        if self.set.ibp{return Err("direct gauge record requires ibp=false".into());}
        let mut r=ModeRecord::default();
        for i in 0..=end{
            let p=&self.bg.points[i];let s=self.spatial_gauge_state(i,k,xi)?;
            let (sc,me,g)=self.source(p,self.isotropic[i],&s,k);
            r.index.push(i);r.eta.push(p.eta);r.scatter.push(sc);r.metric.push(me);r.ibp.push(g);
        }
        Ok(r)
    }
    /// Diagnostic validity guard. Frobenius norm of the full commutator
    /// is a conservative scale proxy, not a proven error enclosure.
    /// Returns minimum across all stored time nodes, no silent truncation.
    pub fn flat_symbol_ratio(&self,k:&[f64;3],end:usize)->Result<f64,String>{
        if k.iter().any(|x|!x.is_finite())||k.iter().map(|x|x*x).sum::<f64>()<=0. {return Err("wave covector domain".into());}
        let mut r=f64::INFINITY;
        for p in &self.bg.points[..=end.min(self.bg.points.len()-1)]{
            let c=alg::commutation_functions(&p.n,&p.a);
            let cn=c.iter().flatten().flatten().map(|v|v.norm_sqr()).sum::<f64>().sqrt();
            let kn=Self::kappa(p,k).iter().map(|x|x*x).sum::<f64>().sqrt();
            if !cn.is_finite()||!kn.is_finite(){return Err("nonfinite curvature guard".into());}
            if cn>0.{r=r.min(kn/cn);}
        }
        Ok(r)
    }
    pub fn guard_flat_symbol(&self,k:&[f64;3],end:usize,factor:f64)->Result<f64,String>{
        if !factor.is_finite()||factor<=0.{return Err("guard factor domain".into());}
        let r=self.flat_symbol_ratio(k,end)?;
        if r<factor{return Err(format!("flat-symbol mode rejected: min |kappa|/||c||={r:.6e} < {factor:.6e}"));}
        Ok(r)
    }
}

#[cfg(test)]
mod axial_followup_tests {
    use super::*;
    use crate::perturb::background::{BackgroundSettings, InitialLie, IonizationTable};
    use crate::perturb::background::tests::flat_cosmology;
    #[test]
    fn finite_bi_pure_spatial_gauge_kinetic_cancellation() {
        let mut cos=flat_cosmology();cos.z_ini=2000.;
        let ion=IonizationTable::new(vec![[0.,0.,0.],[2000.,0.,0.]],false).unwrap();
        let bg=Background::build(BackgroundSettings{cosmology:cos,lie:InitialLie{shear:[[-0.15,0.,0.],[0.,-0.15,0.],[0.,0.,0.30]],..Default::default()},lmax:8,step:0.005,z_end:100.,substeps:4,collisions:Default::default()},&ion).unwrap();
        let eng=Engine::new(&bg,ModeSettings{source_lmax:8,ibp:false,closure:false,..Default::default()}).unwrap();
        let q=0.001*bg.kappa_per_mpc;let k=[0.36*q,-0.48*q,0.8*q];let xi=[0.4/q,0.7/q,-0.2/q];
        let r=eng.spatial_gauge_audit(&k,&xi,bg.points.len()/2).unwrap();
        assert!(r[0]<1e-12 && r[1]<1e-12 && r[2]<1e-5 && r[3]<1e-5 && r[5]<1e-9,"{r:?}");
        assert!(r[6]>0.1,"nontrivial high-l source {r:?}");
        assert!(eng.guard_flat_symbol(&k,bg.points.len()-1,10.).unwrap().is_infinite());
    }
    #[test]
    fn curved_symbol_guard_rejects_domain_without_dropping_modes() {
        let mut cos=flat_cosmology();cos.z_ini=2000.;
        let ion=IonizationTable::new(vec![[0.,0.,0.],[2000.,0.,0.]],false).unwrap();
        let bg=Background::build(BackgroundSettings{cosmology:cos,lie:InitialLie{n:[[1e-4,0.,0.],[0.,1e-4,0.],[0.,0.,1e-4]],..Default::default()},lmax:4,step:0.005,z_end:100.,substeps:4,collisions:Default::default()},&ion).unwrap();
        let eng=Engine::new(&bg,ModeSettings::default()).unwrap();
        let k=[1e-6,2e-6,3e-6];let last=bg.points.len()-1;
        let r=eng.flat_symbol_ratio(&k,last).unwrap();
        assert!(r>0. && r<10.);
        assert!(eng.guard_flat_symbol(&k,last,10.).is_err());
        let k=k.map(|x|x*100./r);
        assert!((eng.guard_flat_symbol(&k,last,10.).unwrap()-100.).abs()<1e-10);
    }
}
