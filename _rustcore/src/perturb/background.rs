//! Homogeneous background for the perturbation engine (R160 THEORY Phase 2 E2,
//! D5, D6): Hubble-normalized Lie data (Sigma, N, A), ln H, the frame matrix M of
//! a Fermi-propagated orthonormal frame, photon (I, Q +- iU) and neutrino
//! brightness harmonics evolved with the Lie-generated operator of
//! `kinetic::lie_hierarchy`, rest-electron Thomson scattering, baryons, CDM,
//! Lambda and the baryon temperature.
//!
//! Units: c = 1, 8 pi G = 3, time eta = ln(a/a_ini), H(eta_ini) = 1. Densities are
//! rho/H_ini^2 (so Omega_i = rho_i / H^2). Brightness J = a^4 I is comoving:
//! rho_gamma = e^{-4 eta} int J dOmega. The table is stored every `step` in eta;
//! perturbation modes take steps that are even multiples of it, so every Runge-
//! Kutta stage sits on a stored point and no interpolation is needed.
use super::algebra::{self as alg, C64, CT3, T3};
use crate::geom::group::BianchiGroup;
use crate::geom::lie::{
    linear_coefficients, photon_potentials, quadratic_coefficients, LieData, PhotonPotentials,
    POTENTIAL_MODES,
};
use crate::kinetic::lie_hierarchy::LieHierarchy;
use crate::kinetic::spin_sht::{index, modes};
use std::f64::consts::PI;
use std::path::Path;

pub const SIGMA_T: f64 = 6.6524587321e-29;
pub const C_LIGHT: f64 = 2.99792458e8;
pub const M_H: f64 = 1.673575e-27;
pub const M_E: f64 = 9.1093837015e-31;
pub const K_B: f64 = 1.380649e-23;
pub const A_RAD: f64 = 7.565723e-16;
pub const MPC_M: f64 = 3.0856775814913673e22;
pub const G_NEWTON: f64 = 6.67430e-11;
/// 100 km/s/Mpc in s^-1.
pub const H100_S: f64 = 1e5 / MPC_M;
/// m_He / m_H used for the helium number fraction.
pub const HE_MASS_RATIO: f64 = 3.9715;
/// Sign s of sqrt(6) in the Thomson polarization coupling P = (T - s sqrt6 E)/10,
/// E source -s sqrt6 P (THEORY (D5.1)), with E = -(a_+2 + a_-2)/2 and the Goldberg
/// _sY_lm of `spin_sht`. Derivation (R160 Phase 7): an unpolarized intensity
/// quadrupole G:nn scattered by Thomson gives Q + iU = -(3/16 pi) m.S.m with
/// m = e_theta + i e_phi and S = (8 pi/15) G, and edth^2 (G:nn) = 2 G:mm, so
/// a_+-2 = -(sqrt6/10) T_2m and E = +sqrt6 P: s = -1.
pub const POL_SIGN: f64 = -1.0;

/// Flat-FLRW reference parameters that fix the physical densities.
#[derive(Clone, Debug)]
pub struct Cosmology {
    pub h: f64,
    pub omega_b: f64,
    pub omega_c: f64,
    pub omega_lambda: f64,
    pub t_cmb: f64,
    pub n_eff: f64,
    pub y_he: f64,
    pub z_ini: f64,
}

impl Cosmology {
    pub fn rho_crit_100() -> f64 {
        3.0 * H100_S * H100_S / (8.0 * PI * G_NEWTON)
    }
    pub fn omega_gamma_h2(&self) -> f64 {
        A_RAD * self.t_cmb.powi(4) / (C_LIGHT * C_LIGHT) / Self::rho_crit_100()
    }
    pub fn omega_nu_h2(&self) -> f64 {
        7.0 / 8.0 * (4.0f64 / 11.0).powf(4.0 / 3.0) * self.n_eff * self.omega_gamma_h2()
    }
    /// Hydrogen number density today [m^-3].
    pub fn n_h0(&self) -> f64 {
        self.omega_b * Self::rho_crit_100() * (1.0 - self.y_he) / M_H
    }
    pub fn f_he(&self) -> f64 {
        self.y_he / (HE_MASS_RATIO * (1.0 - self.y_he))
    }
    fn validate(&self) -> Result<(), String> {
        let ok = [self.h, self.omega_b, self.omega_c, self.t_cmb, self.z_ini]
            .iter()
            .all(|v| v.is_finite() && *v > 0.0)
            && self.omega_lambda.is_finite()
            && self.n_eff.is_finite()
            && self.n_eff >= 0.0
            && (0.0..1.0).contains(&self.y_he)
            && self.z_ini > 1e3;
        if ok {
            Ok(())
        } else {
            Err("cosmology needs positive h, omega_b, omega_c, t_cmb, z_ini > 1e3, 0 <= Y < 1".into())
        }
    }
}

/// x_e(z) per hydrogen (helium electrons included), optional T_b(z) [K].
#[derive(Clone, Debug)]
pub struct IonizationTable {
    z: Vec<f64>,
    xe: Vec<f64>,
    tb: Option<Vec<f64>>,
}

impl IonizationTable {
    pub fn new(mut rows: Vec<[f64; 3]>, with_tb: bool) -> Result<Self, String> {
        if rows.len() < 2 {
            return Err("ionization table needs at least two rows".into());
        }
        rows.sort_by(|a, b| a[0].partial_cmp(&b[0]).unwrap_or(std::cmp::Ordering::Equal));
        for w in rows.windows(2) {
            if !(w[1][0] > w[0][0]) {
                return Err("ionization table redshifts must be distinct".into());
            }
        }
        if rows.iter().any(|r| !r[0].is_finite() || r[0] < 0.0 || !r[1].is_finite() || r[1] < 0.0) {
            return Err("ionization table needs finite z >= 0 and x_e >= 0".into());
        }
        Ok(Self {
            z: rows.iter().map(|r| r[0]).collect(),
            xe: rows.iter().map(|r| r[1]).collect(),
            tb: with_tb.then(|| rows.iter().map(|r| r[2]).collect()),
        })
    }
    /// Columns z, x_e [, T_b]; separators whitespace or commas; '#' comments and a
    /// non-numeric header line are skipped.
    pub fn load(path: &Path) -> Result<Self, String> {
        let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let mut rows = Vec::new();
        let mut columns = 0;
        for line in text.lines() {
            let body = line.split('#').next().unwrap_or("").trim();
            if body.is_empty() {
                continue;
            }
            let fields: Vec<&str> = body.split(|c: char| c == ',' || c.is_whitespace()).filter(|s| !s.is_empty()).collect();
            let values: Result<Vec<f64>, _> = fields.iter().map(|s| s.parse::<f64>()).collect();
            match values {
                Ok(v) if v.len() >= 2 => {
                    if columns == 0 {
                        columns = v.len().min(3);
                    }
                    rows.push([v[0], v[1], if columns >= 3 && v.len() >= 3 { v[2] } else { 0.0 }]);
                }
                _ if rows.is_empty() => continue,
                _ => return Err(format!("{}: unreadable row '{line}'", path.display())),
            }
        }
        Self::new(rows, columns >= 3)
    }
    fn locate(&self, z: f64) -> (usize, f64) {
        let n = self.z.len();
        if z <= self.z[0] {
            return (0, 0.0);
        }
        if z >= self.z[n - 1] {
            return (n - 2, 1.0);
        }
        let j = self.z.partition_point(|&v| v <= z) - 1;
        (j, (z - self.z[j]) / (self.z[j + 1] - self.z[j]))
    }
    pub fn xe_at(&self, z: f64) -> f64 {
        let (j, f) = self.locate(z);
        self.xe[j] + f * (self.xe[j + 1] - self.xe[j])
    }
    pub fn tb_at(&self, z: f64) -> Option<f64> {
        self.tb.as_ref().map(|t| {
            let (j, f) = self.locate(z);
            t[j] + f * (t[j + 1] - t[j])
        })
    }
    pub fn z_max(&self) -> f64 {
        self.z[self.z.len() - 1]
    }
}

/// Initial Hubble-normalized Lie data at eta_ini (Fermi frame, untilted).
#[derive(Clone, Debug, Default)]
pub struct InitialLie {
    pub shear: T3,
    pub n: T3,
    pub a: [f64; 3],
}

#[derive(Clone, Debug)]
pub struct BackgroundSettings {
    pub cosmology: Cosmology,
    pub lie: InitialLie,
    /// Harmonic truncation of the background radiation (photons and neutrinos).
    pub lmax: usize,
    /// Storage step in eta (modes use even multiples).
    pub step: f64,
    /// Integrate until this redshift (default slightly past today).
    pub z_end: f64,
    /// Strang substeps per storage step (legacy path, `collisions.imex = None`).
    /// The split leaves a photon quadrupole of order Sigma h during tight coupling
    /// (an artificial viscosity h/2, R161 Proposition 2), so the substep sets the
    /// shear-damping error (test V4').
    pub substeps: usize,
    /// Collision integrator and Thomson model (R161).
    pub collisions: Collisions,
}

/// Collision treatment of the background radiation (R161 C4).
#[derive(Clone, Debug)]
pub struct Collisions {
    /// `Some((rtol, atol))`: adaptive IMEX (ARK3(2)4L[2]SA, implicit Thomson,
    /// explicit geometry and streaming) between storage points; `None`: legacy
    /// exact-collision Strang with `substeps`.
    pub imex: Option<(f64, f64)>,
    /// Polarized Thomson (T2, E2 block) or unpolarized (T2 at 0.9 nu, E and B damped).
    pub polarized: bool,
    /// Test hook: replace the Thomson rate per e-fold by nu0 exp(slope eta).
    pub rate_law: Option<(f64, f64)>,
}

impl Default for Collisions {
    fn default() -> Self {
        Collisions { imex: Some((1e-8, 1e-12)), polarized: true, rate_law: None }
    }
}

/// One stored background point.
#[derive(Clone, Debug)]
pub struct BgPoint {
    pub eta: f64,
    pub sigma: T3,
    pub n: T3,
    pub a: [f64; 3],
    pub m: T3,
    pub q: f64,
    pub ln_h: f64,
    pub omega_gamma: f64,
    pub omega_nu: f64,
    pub omega_b: f64,
    pub omega_c: f64,
    pub omega_lambda: f64,
    /// tau' = n_e sigma_T / H (per unit eta).
    pub tau_rate: f64,
    /// int_0^eta tau' d eta.
    pub tau: f64,
    /// Conformal time int d eta /(a H) in code units (radiation era: 1/(a H)).
    pub conformal: f64,
    pub cs2: f64,
    /// R = 4 rho_gamma / (3 rho_b).
    pub r_drag: f64,
    pub xe: f64,
    pub tb_over_tg: f64,
    pub pot: PhotonPotentials,
    /// Photon brightness harmonics, slots (s = 0, +2, -2).
    pub jg: Vec<Vec<C64>>,
    /// Neutrino brightness harmonics (s = 0).
    pub jn: Vec<C64>,
    pub gauss: f64,
}

impl BgPoint {
    /// Linear interpolation between two stored points (sub-steps of the mode solver).
    pub fn lerp(&self, o: &BgPoint, f: f64) -> BgPoint {
        let b = |x: f64, y: f64| x + (y - x) * f;
        let t = |x: &T3, y: &T3| -> T3 { std::array::from_fn(|i| std::array::from_fn(|j| b(x[i][j], y[i][j]))) };
        let v = |x: &[C64], y: &[C64]| -> Vec<C64> { x.iter().zip(y).map(|(p, q)| p + (q - p) * f).collect() };
        BgPoint {
            eta: b(self.eta, o.eta),
            sigma: t(&self.sigma, &o.sigma),
            n: t(&self.n, &o.n),
            a: std::array::from_fn(|i| b(self.a[i], o.a[i])),
            m: t(&self.m, &o.m),
            q: b(self.q, o.q),
            ln_h: b(self.ln_h, o.ln_h),
            omega_gamma: b(self.omega_gamma, o.omega_gamma),
            omega_nu: b(self.omega_nu, o.omega_nu),
            omega_b: b(self.omega_b, o.omega_b),
            omega_c: b(self.omega_c, o.omega_c),
            omega_lambda: b(self.omega_lambda, o.omega_lambda),
            tau_rate: b(self.tau_rate, o.tau_rate),
            tau: b(self.tau, o.tau),
            conformal: b(self.conformal, o.conformal),
            cs2: b(self.cs2, o.cs2),
            r_drag: b(self.r_drag, o.r_drag),
            xe: b(self.xe, o.xe),
            tb_over_tg: b(self.tb_over_tg, o.tb_over_tg),
            pot: self.pot.lerp(&o.pot, f),
            jg: self.jg.iter().zip(&o.jg).map(|(x, y)| v(x, y)).collect(),
            jn: v(&self.jn, &o.jn),
            gauss: b(self.gauss, o.gauss),
        }
    }
}

pub struct Background {
    pub settings: BackgroundSettings,
    pub points: Vec<BgPoint>,
    /// eta at which the photon monopole temperature equals T_CMB.
    pub eta0: f64,
    /// Physical H at eta_ini [s^-1].
    pub h_ini_s: f64,
    /// Code wavenumber per comoving Mpc^-1 (today's normalization).
    pub kappa_per_mpc: f64,
    /// Largest |photon dipole| / monopole seen (zero for untilted backgrounds).
    pub max_dipole: f64,
    pub max_gauss: f64,
    pub hierarchy: LieHierarchy,
    /// Unpolarized copy for the neutrinos.
    pub hierarchy_nu: LieHierarchy,
    pub omega_b_ini: f64,
    pub omega_c_ini: f64,
    pub omega_l: f64,
}

/// Symmetric moments of complex spin-0 harmonics (L <= 2 coefficient arrays).
pub struct MomentTables {
    one: [C64; POTENTIAL_MODES],
    lin: [[C64; POTENTIAL_MODES]; 3],
    quad: [[[C64; POTENTIAL_MODES]; 3]; 3],
}

impl Default for MomentTables {
    fn default() -> Self {
        Self::new()
    }
}

impl MomentTables {
    pub fn new() -> Self {
        let mut one = [C64::new(0.0, 0.0); POTENTIAL_MODES];
        one[0] = C64::new((4.0 * PI).sqrt(), 0.0);
        let lin = std::array::from_fn(|i| {
            let mut v = [0.0; 3];
            v[i] = 1.0;
            linear_coefficients(&v)
        });
        let quad = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let mut t = [[0.0; 3]; 3];
                t[i][j] += 0.5;
                t[j][i] += 0.5;
                quadratic_coefficients(&t)
            })
        });
        Self { one, lin, quad }
    }
    /// int g f dOmega for g real with coefficients `coef` (L <= 2) and any f.
    #[inline]
    fn pair(coef: &[C64; POTENTIAL_MODES], f: &[C64]) -> C64 {
        let mut s = C64::new(0.0, 0.0);
        for l in 0..=2usize {
            for m in -(l as i64)..=(l as i64) {
                let c = coef[index(l, m)];
                if c != C64::new(0.0, 0.0) {
                    let sign = if m.rem_euclid(2) == 0 { 1.0 } else { -1.0 };
                    s += c * sign * f[index(l, -m)];
                }
            }
        }
        s
    }
    /// (int f, int n f, int n n f) over the sphere.
    pub fn moments(&self, f: &[C64]) -> (C64, [C64; 3], CT3) {
        (
            Self::pair(&self.one, f),
            std::array::from_fn(|i| Self::pair(&self.lin[i], f)),
            std::array::from_fn(|i| std::array::from_fn(|j| Self::pair(&self.quad[i][j], f))),
        )
    }
}

fn mm(a: &T3, b: &T3) -> T3 {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
}

fn packed(n: &T3) -> [f64; 6] {
    [n[0][0], n[1][1], n[2][2], n[0][1], n[0][2], n[1][2]]
}

#[derive(Clone)]
struct State {
    sigma: T3,
    n: T3,
    a: [f64; 3],
    ln_h: f64,
    m: T3,
    jg: Vec<Vec<C64>>,
    jn: Vec<C64>,
}

impl State {
    fn pack(&self) -> Vec<f64> {
        let mut v = Vec::with_capacity(31 + 2 * (self.jg.len() + 1) * self.jn.len());
        for t in [&self.sigma, &self.n] {
            v.extend(t.iter().flatten());
        }
        v.extend_from_slice(&self.a);
        v.push(self.ln_h);
        v.extend(self.m.iter().flatten());
        for c in self.jg.iter().flatten().chain(self.jn.iter()) {
            v.push(c.re);
            v.push(c.im);
        }
        v
    }

    fn unpack(&self, v: &[f64]) -> State {
        let t3 = |o: usize| -> T3 { std::array::from_fn(|i| std::array::from_fn(|j| v[o + 3 * i + j])) };
        let mut k = 31;
        let mut cplx = || {
            let c = C64::new(v[k], v[k + 1]);
            k += 2;
            c
        };
        let jg = self.jg.iter().map(|s| s.iter().map(|_| cplx()).collect()).collect();
        let jn = self.jn.iter().map(|_| cplx()).collect();
        State { sigma: t3(0), n: t3(9), a: [v[18], v[19], v[20]], ln_h: v[21], m: t3(22), jg, jn }
    }

    fn axpy(&self, h: f64, d: &State) -> State {
        let t = |x: &T3, y: &T3| -> T3 { std::array::from_fn(|i| std::array::from_fn(|j| x[i][j] + h * y[i][j])) };
        State {
            sigma: t(&self.sigma, &d.sigma),
            n: t(&self.n, &d.n),
            a: std::array::from_fn(|i| self.a[i] + h * d.a[i]),
            ln_h: self.ln_h + h * d.ln_h,
            m: t(&self.m, &d.m),
            jg: self.jg.iter().zip(&d.jg).map(|(x, y)| x.iter().zip(y).map(|(p, q)| p + q * h).collect()).collect(),
            jn: self.jn.iter().zip(&d.jn).map(|(p, q)| p + q * h).collect(),
        }
    }
}

struct Sources {
    omega_b: f64,
    omega_c: f64,
    omega_l: f64,
}

/// Background radiation and geometry as an IMEX problem (R161 C4): explicit
/// geometry, streaming and neutrinos; implicit rest-electron Thomson on the
/// photon slots with the rate taken at the stage time and stage H.
struct BgImex<'a, F: Fn(f64, f64) -> f64> {
    bg: &'a Background,
    src: &'a Sources,
    mt: &'a MomentTables,
    template: State,
    rate: F,
    polarized: bool,
}

impl<F: Fn(f64, f64) -> f64> crate::ode::imex::ImexRhs for BgImex<'_, F> {
    fn dim(&self) -> usize {
        self.template.pack().len()
    }
    fn explicit(&mut self, t: f64, y: &[f64], out: &mut [f64]) -> Result<(), String> {
        let st = self.template.unpack(y);
        out.copy_from_slice(&self.bg.rhs(&st, t, self.src, self.mt).pack());
        Ok(())
    }
    fn implicit(&mut self, t: f64, y: &[f64], out: &mut [f64]) -> Result<(), String> {
        let st = self.template.unpack(y);
        let nu = (self.rate)(t, st.ln_h);
        let mut g = st.jg.clone();
        Background::thomson_generator(self.bg.settings.lmax, &st.jg, self.polarized, &mut g);
        let mut d = st.clone();
        d.sigma = [[0.0; 3]; 3];
        d.n = [[0.0; 3]; 3];
        d.a = [0.0; 3];
        d.ln_h = 0.0;
        d.m = [[0.0; 3]; 3];
        d.jg = g.into_iter().map(|s| s.into_iter().map(|c| c * nu).collect()).collect();
        d.jn.iter_mut().for_each(|c| *c = C64::new(0.0, 0.0));
        out.copy_from_slice(&d.pack());
        Ok(())
    }
    fn solve_implicit(&mut self, t: f64, c: f64, y: &mut [f64]) -> Result<(), String> {
        let mut st = self.template.unpack(y);
        let nu = (self.rate)(t, st.ln_h);
        Background::thomson_resolvent(self.bg.settings.lmax, &mut st.jg, c * nu, self.polarized);
        y.copy_from_slice(&st.pack());
        Ok(())
    }
    fn project(&mut self, t: f64, y: &mut [f64]) {
        let mut st = self.template.unpack(y);
        self.bg.project_gauss(&mut st, t, self.src, self.mt);
        y.copy_from_slice(&st.pack());
    }
}

impl Background {
    fn lie_data(s: &State) -> LieData {
        LieData { shear: s.sigma, n: s.n, a: s.a, rotation: [0.0; 3] }
    }

    /// q and (Omega_gamma, Omega_nu, Omega_m, Omega_L, trace-free stress Pi in H units).
    fn kinematics(&self, s: &State, eta: f64, src: &Sources, mt: &MomentTables) -> (f64, [f64; 4], T3) {
        let h2 = (2.0 * s.ln_h).exp();
        let a4 = (-4.0 * eta).exp();
        let (eg, _, sg) = mt.moments(&s.jg[0]);
        let (en, _, sn) = mt.moments(&s.jn);
        let og = a4 * eg.re / h2;
        let on = a4 * en.re / h2;
        let om = (src.omega_b + src.omega_c) * (-3.0 * eta).exp() / h2;
        let ol = src.omega_l / h2;
        let s2: f64 = s.sigma.iter().flatten().map(|v| v * v).sum::<f64>() / 6.0;
        let q = 2.0 * s2 + og + on + 0.5 * om - ol;
        let tr = (sg[0][0] + sg[1][1] + sg[2][2] + sn[0][0] + sn[1][1] + sn[2][2]).re / 3.0;
        let pi = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let v = (sg[i][j] + sn[i][j]).re - if i == j { tr } else { 0.0 };
                3.0 * a4 * v / h2
            })
        });
        (q, [og, on, om, ol], pi)
    }

    fn rhs(&self, s: &State, eta: f64, src: &Sources, mt: &MomentTables) -> State {
        let (q, _, pi) = self.kinematics(s, eta, src, mt);
        let grp = BianchiGroup::new(packed(&s.n), s.a);
        let (_, s3) = grp.curvature();
        let sig = &s.sigma;
        let mut ds: T3 = std::array::from_fn(|i| std::array::from_fn(|j| (q - 2.0) * sig[i][j] - s3[(i, j)] + pi[i][j]));
        let tr = (ds[0][0] + ds[1][1] + ds[2][2]) / 3.0;
        for (i, row) in ds.iter_mut().enumerate() {
            row[i] -= tr;
        }
        let sn = mm(sig, &s.n);
        let ns = mm(&s.n, sig);
        let dn = std::array::from_fn(|i| std::array::from_fn(|j| q * s.n[i][j] + sn[i][j] + ns[i][j]));
        let da = std::array::from_fn(|i| q * s.a[i] - (0..3).map(|j| sig[i][j] * s.a[j]).sum::<f64>());
        let ism: T3 = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { 1.0 } else { 0.0 } + sig[i][j]));
        let dm0 = mm(&ism, &s.m);
        let dm = std::array::from_fn(|i| std::array::from_fn(|j| -dm0[i][j]));
        let pot = photon_potentials(&Self::lie_data(s));
        let mut jg = self.hierarchy.zero_state();
        self.hierarchy.rhs(&pot, &s.jg, &mut jg);
        let mut jn = self.hierarchy_nu.zero_state();
        self.hierarchy_nu.rhs(&pot, std::slice::from_ref(&s.jn), &mut jn);
        State { sigma: ds, n: dn, a: da, ln_h: -(1.0 + q), m: dm, jg, jn: jn.remove(0) }
    }

    /// Restore the Hamiltonian (Gauss) constraint, whose violation G obeys
    /// G' = 2 q G and grows in decelerating eras: keep the physical shear, structure
    /// constants and densities and solve H^2 = rho + (Sigma^2 + K) H_old^2 for H.
    fn project_gauss(&self, s: &mut State, eta: f64, src: &Sources, mt: &MomentTables) {
        let h2 = (2.0 * s.ln_h).exp();
        let (_, om, _) = self.kinematics(s, eta, src, mt);
        let rho = (om[0] + om[1] + om[2] + om[3]) * h2;
        let (k_curv, _) = BianchiGroup::new(packed(&s.n), s.a).curvature();
        let s2: f64 = s.sigma.iter().flatten().map(|v| v * v).sum::<f64>() / 6.0;
        let h2_new = rho + (s2 + k_curv) * h2;
        if !(h2_new > 0.0) {
            return;
        }
        let ratio = (h2 / h2_new).sqrt();
        s.ln_h = 0.5 * h2_new.ln();
        for i in 0..3 {
            s.a[i] *= ratio;
            for j in 0..3 {
                s.sigma[i][j] *= ratio;
                s.n[i][j] *= ratio;
            }
        }
    }

    /// Exact rest-electron Thomson relaxation over optical depth `dt` (THEORY (D5.1)).
    pub fn thomson(lmax: usize, j: &mut [Vec<C64>], dt: f64, keep_dipole: bool) {
        Self::thomson_model(lmax, j, dt, keep_dipole, true);
    }

    /// Unpolarized Thomson: T2 relaxes at 0.9, E and B (no source) at 1, per optical depth.
    fn thomson_unpolarized(lmax: usize, j: &mut [Vec<C64>], dt: f64) {
        let decay = (-dt).exp();
        for l in 1..=lmax {
            for m in -(l as i64)..=(l as i64) {
                let i = index(l, m);
                j[0][i] *= if l == 2 { (-0.9 * dt).exp() } else { decay };
                for slot in j.iter_mut().skip(1) {
                    slot[i] *= decay;
                }
            }
        }
    }

    /// Thomson generator per unit rate (R161 C4), the implicit part of the IMEX step.
    pub(crate) fn thomson_generator(lmax: usize, j: &[Vec<C64>], polarized: bool, out: &mut [Vec<C64>]) {
        let s6 = 6.0f64.sqrt();
        let sg = POL_SIGN;
        for slot in out.iter_mut() {
            slot.iter_mut().for_each(|c| *c = C64::new(0.0, 0.0));
        }
        for l in 1..=lmax {
            for m in -(l as i64)..=(l as i64) {
                let i = index(l, m);
                if l == 2 && polarized {
                    let (t, p, n_) = (j[0][i], j[1][i], j[2][i]);
                    let e = -(p + n_) * 0.5;
                    let b = (p - n_) * C64::new(0.0, 0.5);
                    let dt_ = t * (-0.9) + e * (-0.1 * sg * s6);
                    let de = t * (-0.1 * sg * s6) + e * (-0.4);
                    let db = -b;
                    out[0][i] = dt_;
                    out[1][i] = -de - C64::new(0.0, 1.0) * db;
                    out[2][i] = -de + C64::new(0.0, 1.0) * db;
                    continue;
                }
                let rate0 = if l == 2 { 0.9 } else { 1.0 };
                out[0][i] = -j[0][i] * rate0;
                for (o, s_) in out.iter_mut().zip(j).skip(1) {
                    o[i] = -s_[i];
                }
            }
        }
    }

    /// Solve x - c G x = r for the Thomson generator G (closed form per block).
    pub(crate) fn thomson_resolvent(lmax: usize, j: &mut [Vec<C64>], c: f64, polarized: bool) {
        let s6 = 6.0f64.sqrt();
        let sg = POL_SIGN;
        let inv = 1.0 / (1.0 + c);
        for l in 1..=lmax {
            for m in -(l as i64)..=(l as i64) {
                let i = index(l, m);
                if l == 2 && polarized {
                    let (t, p, n_) = (j[0][i], j[1][i], j[2][i]);
                    let e = -(p + n_) * 0.5;
                    let b = (p - n_) * C64::new(0.0, 0.5);
                    // [[1 + 0.9c, 0.1 sg sqrt6 c], [0.1 sg sqrt6 c, 1 + 0.4c]] (T, E) = (t, e)
                    let (a11, a12, a22) = (1.0 + 0.9 * c, 0.1 * sg * s6 * c, 1.0 + 0.4 * c);
                    let det = a11 * a22 - a12 * a12;
                    let tn = (t * a22 - e * a12) / det;
                    let en = (e * a11 - t * a12) / det;
                    let bn = b * inv;
                    j[0][i] = tn;
                    j[1][i] = -en - C64::new(0.0, 1.0) * bn;
                    j[2][i] = -en + C64::new(0.0, 1.0) * bn;
                    continue;
                }
                let r0 = if l == 2 { 1.0 / (1.0 + 0.9 * c) } else { inv };
                j[0][i] *= r0;
                for slot in j.iter_mut().skip(1) {
                    slot[i] *= inv;
                }
            }
        }
    }

    fn thomson_model(lmax: usize, j: &mut [Vec<C64>], dt: f64, keep_dipole: bool, polarized: bool) {
        if dt <= 0.0 {
            return;
        }
        if !polarized {
            Self::thomson_unpolarized(lmax, j, dt);
            return;
        }
        let decay = (-dt).exp();
        let slow = (-0.3 * dt).exp();
        let s6 = 6.0f64.sqrt();
        for l in 1..=lmax {
            for m in -(l as i64)..=(l as i64) {
                let i = index(l, m);
                if l == 1 {
                    if !keep_dipole {
                        j[0][i] *= decay;
                    }
                    continue;
                }
                if l == 2 {
                    // (T, E) block: exp(dt M) = e^-dt v1 v1^T + e^-0.3dt v2 v2^T.
                    let t = j[0][i];
                    let (p, n_) = (j[1][i], j[2][i]);
                    let e = -(p + n_) * 0.5;
                    let b = (p - n_) * C64::new(0.0, 0.5);
                    let sg = POL_SIGN;
                    let t_new = (t * (6.0 * decay + slow) + e * (sg * s6 * (decay - slow))) / 7.0;
                    let e_new = (t * (sg * s6 * (decay - slow)) + e * (decay + 6.0 * slow)) / 7.0;
                    let b_new = b * decay;
                    j[0][i] = t_new;
                    j[1][i] = -e_new - C64::new(0.0, 1.0) * b_new;
                    j[2][i] = -e_new + C64::new(0.0, 1.0) * b_new;
                    continue;
                }
                for slot in j.iter_mut() {
                    slot[i] *= decay;
                }
            }
        }
    }

    pub fn build(settings: BackgroundSettings, ionization: &IonizationTable) -> Result<Self, String> {
        let cos = settings.cosmology.clone();
        cos.validate()?;
        let lie = LieData { shear: settings.lie.shear, n: settings.lie.n, a: settings.lie.a, rotation: [0.0; 3] };
        lie.validate()?;
        // Untilted background: the initial shear must carry no Codazzi flux
        // (THEORY Phase 6, R7); tilted backgrounds are not supported and fail closed.
        let codazzi = {
            let c = alg::commutation_functions(&lie.n, &lie.a);
            let g = alg::connection(&c);
            let k: CT3 = std::array::from_fn(|i| std::array::from_fn(|j| C64::new(lie.shear[i][j] + if i == j { 1.0 } else { 0.0 }, 0.0)));
            alg::background_codazzi(&g, &k).iter().map(|v| v.norm_sqr()).sum::<f64>().sqrt()
        };
        let norm = |t: &T3| t.iter().flatten().map(|v| v * v).sum::<f64>().sqrt();
        let scale = norm(&lie.shear) * (norm(&lie.n) + lie.a.iter().map(|v| v * v).sum::<f64>().sqrt());
        if codazzi > 1e-14 + 1e-10 * scale {
            return Err(format!("initial shear carries a Codazzi flux {codazzi:.3e}; tilted backgrounds are not supported"));
        }
        if !(settings.step > 0.0 && settings.step <= 0.05) || settings.lmax < 2 {
            return Err("background step must lie in (0, 0.05] and lmax >= 2".into());
        }
        let hierarchy = LieHierarchy::new(settings.lmax, true, 4.0)?;
        let hierarchy_nu = LieHierarchy::new(settings.lmax, false, 4.0)?;
        // Physical densities at z_ini and H_ini from Gauss with the initial shear and curvature.
        let one_z = 1.0 + cos.z_ini;
        let rc = Cosmology::rho_crit_100();
        let rho_g = cos.omega_gamma_h2() * rc * one_z.powi(4);
        let rho_n = cos.omega_nu_h2() * rc * one_z.powi(4);
        let rho_b = cos.omega_b * rc * one_z.powi(3);
        let rho_c = cos.omega_c * rc * one_z.powi(3);
        let rho_l = cos.omega_lambda * cos.h * cos.h * rc;
        let rho_t = rho_g + rho_n + rho_b + rho_c + rho_l;
        let grp = BianchiGroup::new(packed(&lie.n), lie.a);
        let (k_curv, _) = grp.curvature();
        let s2: f64 = lie.shear.iter().flatten().map(|v| v * v).sum::<f64>() / 6.0;
        let budget = 1.0 - s2 - k_curv;
        if !(budget > 0.0) {
            return Err("initial shear and curvature leave no room for matter (Gauss)".into());
        }
        let h_ini_s = (8.0 * PI * G_NEWTON / 3.0 * rho_t / budget).sqrt();
        let scale = budget / rho_t;
        let (og, on, ob, oc, ol) = (rho_g * scale, rho_n * scale, rho_b * scale, rho_c * scale, rho_l * scale);
        let n_modes = modes(settings.lmax);
        let mut jg = vec![vec![C64::new(0.0, 0.0); n_modes]; 3];
        jg[0][0] = C64::new(og / (4.0 * PI).sqrt(), 0.0);
        let mut jn = vec![C64::new(0.0, 0.0); n_modes];
        jn[0] = C64::new(on / (4.0 * PI).sqrt(), 0.0);
        let ident: T3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let mut state = State { sigma: lie.shear, n: lie.n, a: lie.a, ln_h: 0.0, m: ident, jg, jn };
        let src = Sources { omega_b: ob, omega_c: oc, omega_l: ol };
        let kappa_per_mpc = one_z * C_LIGHT / (MPC_M * h_ini_s);
        let mut bg = Background {
            settings,
            points: Vec::new(),
            eta0: f64::NAN,
            h_ini_s,
            kappa_per_mpc,
            max_dipole: 0.0,
            max_gauss: 0.0,
            hierarchy,
            hierarchy_nu,
            omega_b_ini: ob,
            omega_c_ini: oc,
            omega_l: ol,
        };
        let mt = MomentTables::new();
        let h = bg.settings.step;
        let eta_end = (one_z / (1.0 + bg.settings.z_end)).ln();
        let steps = (eta_end / h).ceil() as usize;
        let n_h0 = cos.n_h0();
        let f_he = cos.f_he();
        let t_ini = cos.t_cmb * one_z;
        let og_ini = og;
        // Baryon temperature ratio y = T_b / T_gamma and the running integrals.
        let mut y = 1.0;
        let mut tau = 0.0;
        let mut conformal = 1.0;
        let thomson_rate = |eta: f64, ln_h: f64| -> (f64, f64) {
            let z = one_z * (-eta).exp() - 1.0;
            let xe = ionization.xe_at(z.max(0.0));
            let n_e = xe * n_h0 * (one_z * (-eta).exp()).powi(3);
            (n_e * SIGMA_T * C_LIGHT / (h_ini_s * ln_h.exp()), xe)
        };
        let rate_law = bg.settings.collisions.rate_law;
        let thomson_rate = move |eta: f64, ln_h: f64| -> (f64, f64) {
            let (r, xe) = thomson_rate(eta, ln_h);
            match rate_law {
                Some((nu0, slope)) => (nu0 * (slope * eta).exp(), xe),
                None => (r, xe),
            }
        };
        let polarized = bg.settings.collisions.polarized;
        let imex_tol = bg.settings.collisions.imex;
        let tableau = crate::ode::imex::Tableau::ark324();
        let mut h_imex = 0.0;
        let mut prev_rate = thomson_rate(0.0, 0.0).0;
        for step in 0..=steps {
            let eta = step as f64 * h;
            let (q, om, _) = bg.kinematics(&state, eta, &src, &mt);
            let (rate, xe) = thomson_rate(eta, state.ln_h);
            let z = one_z * (-eta).exp() - 1.0;
            let t_g = t_ini * (-eta).exp() * ((4.0 * PI).sqrt() * state.jg[0][0].re / og_ini).powf(0.25);
            let tb_tab = ionization.tb_at(z.max(0.0));
            let yv = tb_tab.map(|t| t / t_g).unwrap_or(y);
            // c_s^2 = k T_b / (mu m_H) (1 - dlnT_b/dlna / 3), dlnT_b/dlna ~ -1 while coupled.
            let mu = 1.0 / ((1.0 - cos.y_he) * (1.0 + xe.min(1.0)) + cos.y_he / 4.0);
            let compton = 8.0 * SIGMA_T * A_RAD * t_g.powi(4) / (3.0 * M_E * C_LIGHT * h_ini_s * state.ln_h.exp())
                * xe / (1.0 + f_he + xe);
            let dlntb = if compton > 1e3 { -1.0 } else { compton * (1.0 / yv.max(1e-30) - 1.0) - 2.0 };
            let cs2 = K_B * yv * t_g / (mu * M_H * C_LIGHT * C_LIGHT) * (1.0 - dlntb / 3.0);
            let grp = BianchiGroup::new(packed(&state.n), state.a);
            let (k_curv, _) = grp.curvature();
            let s2: f64 = state.sigma.iter().flatten().map(|v| v * v).sum::<f64>() / 6.0;
            let gauss = 1.0 - s2 - k_curv - om.iter().take(3).sum::<f64>() - om[3];
            let dip: f64 = (-1..=1).map(|m| state.jg[0][index(1, m)].norm_sqr()).sum::<f64>().sqrt();
            bg.max_dipole = bg.max_dipole.max(dip / state.jg[0][0].norm());
            bg.max_gauss = bg.max_gauss.max(gauss.abs());
            if step > 0 {
                tau += 0.5 * h * (prev_rate + rate);
            }
            prev_rate = rate;
            bg.points.push(BgPoint {
                eta,
                sigma: state.sigma,
                n: state.n,
                a: state.a,
                m: state.m,
                q,
                ln_h: state.ln_h,
                omega_gamma: om[0],
                omega_nu: om[1],
                omega_b: ob * (-3.0 * eta).exp() / (2.0 * state.ln_h).exp(),
                omega_c: oc * (-3.0 * eta).exp() / (2.0 * state.ln_h).exp(),
                omega_lambda: om[3],
                tau_rate: rate,
                tau,
                conformal,
                cs2,
                r_drag: 4.0 * om[0] / (3.0 * ob * (-3.0 * eta).exp() / (2.0 * state.ln_h).exp()),
                xe,
                tb_over_tg: yv,
                pot: photon_potentials(&Self::lie_data(&state)),
                jg: state.jg.clone(),
                jn: state.jn.clone(),
                gauss,
            });
            if step == steps {
                break;
            }
            if let Some((rtol, atol)) = imex_tol {
                // R161: adaptive IMEX between storage points, no regime switch.
                let ctrl = crate::ode::imex::Control { rtol, atol, h_init: 1e-3 * h, h_max: h, ..Default::default() };
                let mut prob = BgImex { bg: &bg, src: &src, mt: &mt, template: state.clone(), rate: |e: f64, l: f64| thomson_rate(e, l).0, polarized };
                let mut y_vec = state.pack();
                crate::ode::imex::integrate(&mut prob, &tableau, &ctrl, eta, eta + h, &mut y_vec, &mut h_imex)
                    .map_err(|e| format!("background IMEX failed near eta = {eta}: {e}"))?;
                state = state.unpack(&y_vec);
            } else {
            // Strang substeps: Thomson half step, RK4 free step, Thomson half step.
            let nsub = bg.settings.substeps.max(1);
            let hs = h / nsub as f64;
            for j in 0..nsub {
                let es = eta + j as f64 * hs;
                let (qs, _, _) = bg.kinematics(&state, es, &src, &mt);
                let (r1, _) = thomson_rate(es + 0.25 * hs, state.ln_h - (1.0 + qs) * 0.25 * hs);
                Self::thomson_model(bg.settings.lmax, &mut state.jg, 0.5 * hs * r1, false, polarized);
                let k1 = bg.rhs(&state, es, &src, &mt);
                let k2 = bg.rhs(&state.axpy(0.5 * hs, &k1), es + 0.5 * hs, &src, &mt);
                let k3 = bg.rhs(&state.axpy(0.5 * hs, &k2), es + 0.5 * hs, &src, &mt);
                let k4 = bg.rhs(&state.axpy(hs, &k3), es + hs, &src, &mt);
                let mut next = state.axpy(hs / 6.0, &k1);
                next = next.axpy(hs / 3.0, &k2);
                next = next.axpy(hs / 3.0, &k3);
                next = next.axpy(hs / 6.0, &k4);
                state = next;
                bg.project_gauss(&mut state, es + hs, &src, &mt);
                let (r2, _) = thomson_rate(es + 0.75 * hs, state.ln_h + (1.0 + qs) * 0.25 * hs);
                Self::thomson_model(bg.settings.lmax, &mut state.jg, 0.5 * hs * r2, false, polarized);
            }
            }
            // Baryon temperature: dy/deta = Gamma (1 - y) - y with frozen Gamma.
            let gam = compton;
            let y_eq = gam / (gam + 1.0);
            y = y_eq + (y - y_eq) * (-(gam + 1.0) * h).exp();
            conformal += h * 0.5 * ((-eta - bg.points.last().unwrap().ln_h).exp() + (-(eta + h) - state.ln_h).exp());
            if !state.ln_h.is_finite() || state.sigma.iter().flatten().any(|v| !v.is_finite()) {
                return Err(format!("background became nonfinite at eta = {}", eta + h));
            }
        }
        // Today: photon monopole temperature equals T_CMB.
        let temp = |p: &BgPoint| t_ini * (-p.eta).exp() * ((4.0 * PI).sqrt() * p.jg[0][0].re / og_ini).powf(0.25);
        let target = cos.t_cmb;
        let pos = bg.points.windows(2).position(|w| temp(&w[0]) >= target && temp(&w[1]) < target);
        bg.eta0 = match pos {
            Some(i) => {
                let (t0, t1) = (temp(&bg.points[i]), temp(&bg.points[i + 1]));
                bg.points[i].eta + h * (t0 - target) / (t0 - t1)
            }
            // A run that stops before today (z_end > 0) has no observer.
            None if bg.settings.z_end > 0.0 => f64::NAN,
            None => return Err("background never reaches T_CMB; lower z_end".into()),
        };
        Ok(bg)
    }

    /// (q, [Omega_gamma, Omega_nu, Omega_m, Omega_Lambda], trace-free stress Pi in H units)
    /// of a stored point (R161 C5 consistency harness).
    pub fn kinematics_at(&self, p: &BgPoint) -> (f64, [f64; 4], T3) {
        let st = State { sigma: p.sigma, n: p.n, a: p.a, ln_h: p.ln_h, m: p.m, jg: p.jg.clone(), jn: p.jn.clone() };
        let src = Sources { omega_b: self.omega_b_ini, omega_c: self.omega_c_ini, omega_l: self.omega_l };
        self.kinematics(&st, p.eta, &src, &MomentTables::new())
    }

    /// Index of the stored point at `eta` (must lie on the storage grid).
    #[inline]
    pub fn at(&self, eta: f64) -> &BgPoint {
        let i = (eta / self.settings.step).round() as usize;
        &self.points[i.min(self.points.len() - 1)]
    }

    pub fn last_eta(&self) -> f64 {
        self.points.last().map(|p| p.eta).unwrap_or(0.0)
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    pub fn flat_cosmology() -> Cosmology {
        Cosmology { h: 0.6736, omega_b: 0.02237, omega_c: 0.12, omega_lambda: 0.6847, t_cmb: 2.7255, n_eff: 3.046, y_he: 0.245, z_ini: 1e6 }
    }

    pub fn toy_ionization() -> IonizationTable {
        // Fully ionized above 1500, a smooth step through recombination, residual 2e-4.
        let mut rows = Vec::new();
        let mut z: f64 = 0.0;
        while z < 3e4 {
            let x: f64 = 2e-4 + (1.08 - 2e-4) / (1.0 + ((1100.0 - z) / 80.0f64).exp());
            rows.push([z, x, 0.0]);
            z += if z < 3000.0 { 5.0 } else { 100.0 };
        }
        IonizationTable::new(rows, false).unwrap()
    }

    #[test]
    fn flrw_background_reproduces_the_friedmann_rate() {
        let cos = flat_cosmology();
        let bg = Background::build(
            BackgroundSettings { cosmology: cos.clone(), lie: InitialLie::default(), lmax: 4, step: 0.005, z_end: -0.02, substeps: 4, collisions: Default::default() },
            &toy_ionization(),
        )
        .unwrap();
        let rc = Cosmology::rho_crit_100();
        let h0 = cos.h * H100_S;
        for p in bg.points.iter().step_by(400) {
            let z = (1.0 + cos.z_ini) * (-p.eta).exp() - 1.0;
            let rho = (cos.omega_gamma_h2() + cos.omega_nu_h2()) * rc * (1.0 + z).powi(4)
                + (cos.omega_b + cos.omega_c) * rc * (1.0 + z).powi(3)
                + cos.omega_lambda * cos.h * cos.h * rc;
            let h = (8.0 * PI * G_NEWTON / 3.0 * rho).sqrt();
            let ours = bg.h_ini_s * p.ln_h.exp();
            assert!((ours / h - 1.0).abs() < 1e-12, "eta {} H {} vs {}", p.eta, ours, h);
            assert!(p.gauss.abs() < 1e-13, "gauss {}", p.gauss);
        }
        // Today: T = T_CMB at a = 1 within the step.
        assert!((bg.eta0 - (1.0 + cos.z_ini).ln()).abs() < 1e-5, "eta0 {}", bg.eta0);
        let p0 = bg.at(bg.eta0);
        assert!(((bg.h_ini_s * p0.ln_h.exp()) / h0 - 1.0).abs() < 1e-3);
        // Conformal time today vs the integral of dz/H.
        assert!(bg.max_dipole < 1e-14);
    }

    /// R161 VT3 (H side): benchmark B-P1 on the background driver. Axisymmetric
    /// Bianchi I with photons only (negligible matter, no neutrinos), Thomson rate
    /// nu0 exp(-eta) through the test hook. Returns (V, V_CE).
    pub fn bp1_h(nu0: f64, polarized: bool, imex: Option<(f64, f64)>, step: f64) -> (f64, f64) {
        let mut cos = flat_cosmology();
        cos.omega_b = 1e-12;
        cos.omega_c = 1e-12;
        cos.omega_lambda = 0.0;
        cos.n_eff = 0.0;
        cos.z_ini = 1e6;
        let s0 = 0.02;
        let shear = [[s0, 0.0, 0.0], [0.0, s0, 0.0], [0.0, 0.0, -2.0 * s0]];
        let z_end = (1.0 + cos.z_ini) * (-3.0f64).exp() - 1.0;
        let settings = BackgroundSettings {
            cosmology: cos,
            lie: InitialLie { shear, n: [[0.0; 3]; 3], a: [0.0; 3] },
            lmax: 8,
            step,
            z_end,
            substeps: 1,
            collisions: Collisions { imex, polarized, rate_law: Some((nu0, -1.0)) },
        };
        let bg = Background::build(settings, &toy_ionization()).unwrap();
        let pts: Vec<&BgPoint> = bg.points.iter().filter(|p| p.eta <= 3.0 + 1e-9).collect();
        let (mut i_s2, mut i_on) = (0.0, 0.0);
        for w in pts.windows(2) {
            let d = w[1].eta - w[0].eta;
            let s = |p: &BgPoint| -0.5 * p.sigma[2][2];
            i_s2 += 0.5 * d * (s(w[0]).powi(2) + s(w[1]).powi(2));
            i_on += 0.5 * d * (w[0].omega_gamma / w[0].tau_rate + w[1].omega_gamma / w[1].tau_rate);
        }
        let last = pts.last().unwrap();
        let v = (-0.5 * last.sigma[2][2] / s0).ln() + last.eta - i_s2;
        let f2 = if polarized { 0.75 } else { 0.9 };
        (v, -(8.0 / (5.0 * f2)) * i_on)
    }

    /// R161 VT3, H side: the adaptive IMEX background reproduces the
    /// Chapman-Enskog shear damping (polarized f_2 = 3/4) and the independent
    /// Legendre reference (`scripts/p1_reference.py reference`, polarized
    /// nu0 = 1e2: V = -4.227823e-1); the legacy Strang path at h = 0.01 carries
    /// the numerical viscosity h/2 (ratio near 6).
    #[test]
    fn imex_background_reproduces_chapman_enskog() {
        let (v, vce) = bp1_h(1e4, true, Some((1e-9, 1e-13)), 0.01);
        assert!((v / vce - 1.0).abs() < 1e-4, "IMEX ratio {}", v / vce);
        let (v2, _) = bp1_h(1e2, true, Some((1e-9, 1e-13)), 0.01);
        assert!((v2 / -4.227823e-1 - 1.0).abs() < 2e-6, "nu0=1e2: V = {v2:.8e}");
        let (vs, vces) = bp1_h(1e4, true, None, 0.01);
        assert!(vs / vces > 4.0, "Strang ratio {}", vs / vces);
    }

    /// R161 VT5: homogeneous H-Q fixture. Axisymmetric Bianchi I, photons only,
    /// unpolarized rest-electron Thomson nu0 exp(-eta), identical initial data,
    /// one e-fold. Returns relative differences of (Sigma_zz, Omega, Pi_zz) and the
    /// absolute difference of ln H between the H background at `lmax` and Q Mode A
    /// on an n x 2n direction grid.
    pub fn hq_fixture(s0: f64, nu0: f64, lmax: usize, n_theta: usize) -> [f64; 4] {
        hq_fixture_general([s0, s0, -2.0 * s0], [0.0; 3], nu0, lmax, n_theta, 1.0)
    }

    /// General diagonal class A fixture: Sigma = diag(sd), N = diag(nd), `seg`
    /// output segments for the Q residual remap.
    pub fn hq_fixture_general(sd: [f64; 3], nd: [f64; 3], nu0: f64, lmax: usize, n_theta: usize, seg: f64) -> [f64; 4] {
        let s0 = 0.0;
        let _ = s0;
        use crate::kinetic::collide_exact::Kernel;
        use crate::kinetic::qevolve::QState;
        use crate::kinetic::radial::Tail;
        use crate::kinetic::sphere::SphereGrid;
        use crate::ode::imex::{Control, Tableau};
        let eta_end: f64 = 1.0;
        let mut cos = flat_cosmology();
        cos.omega_b = 1e-12;
        cos.omega_c = 1e-12;
        cos.omega_lambda = 0.0;
        cos.n_eff = 0.0;
        cos.z_ini = 1e6;
        let shear = [[sd[0], 0.0, 0.0], [0.0, sd[1], 0.0], [0.0, 0.0, sd[2]]];
        let ndm = [[nd[0], 0.0, 0.0], [0.0, nd[1], 0.0], [0.0, 0.0, nd[2]]];
        let z_end = (1.0 + cos.z_ini) * (-eta_end).exp() - 1.0;
        let bg = Background::build(
            BackgroundSettings {
                cosmology: cos,
                lie: InitialLie { shear, n: ndm, a: [0.0; 3] },
                lmax,
                step: 0.01,
                z_end,
                substeps: 1,
                collisions: Collisions { imex: Some((1e-10, 1e-14)), polarized: false, rate_law: Some((nu0, -1.0)) },
            },
            &toy_ionization(),
        )
        .unwrap();
        let p = bg.points.iter().filter(|p| p.eta <= eta_end + 1e-9).last().unwrap();
        assert!((p.eta - eta_end).abs() < 1e-9);
        let (_, om, pi) = bg.kinematics_at(p);
        let sph = SphereGrid::new(n_theta, 2 * n_theta);
        let s2 = (sd[0] * sd[0] + sd[1] * sd[1] + sd[2] * sd[2]) / 6.0;
        let kc = crate::geom::group::BianchiGroup::new([nd[0], nd[1], nd[2], 0.0, 0.0, 0.0], [0.0; 3]).curvature().0;
        let g0 = 3.0 * (1.0 - s2 - kc) / (4.0 * std::f64::consts::PI);
        let mut q = QState {
            s6: [sd[0], sd[1], sd[2], 0.0, 0.0, 0.0],
            n6: [nd[0], nd[1], nd[2], 0.0, 0.0, 0.0],
            a3: [0.0; 3],
            ln_h: 0.0,
            m: [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0],
            lg: vec![g0.ln(); sph.len()],
            rot: [0.0; 3],
            residual: true,
            jac_min: 1.0,
            n_p: 0,
            rad: None,
            tail: Tail::Wien,
            k_rad: 8,
            v_b: None,
        };
        let nu = |tau: f64, _l: f64| nu0 * (-tau).exp();
        let ctrl = Control { rtol: 1e-10, atol: 1e-14, h_init: 1e-5, h_max: 0.01, ..Default::default() };
        let mut h = 0.0;
        let nseg = (eta_end / seg).round() as usize;
        for k in 0..nseg {
            let (a, b) = (k as f64 * seg, (k + 1) as f64 * seg);
            q.evolve_imex(&sph, a, b, &nu, Kernel::Thomson, &Tableau::ark324(), &ctrl, &mut h).unwrap();
        }
        let (om_q, pi_q, _) = q.sources(&sph);
        let rel = |a: f64, b: f64| (a - b).abs() / b.abs().max(1e-300);
        let i = if sd[2] != 0.0 { 2 } else { 1 };
        [rel(p.sigma[i][i], q.s6[i]), rel(om[0], om_q), rel(pi[i][i], pi_q[i]), (p.ln_h - q.ln_h).abs()]
    }

    /// R161 VT5: the decomposition hierarchy (H background) and the
    /// nonperturbative direction-grid solver (Q Mode A) agree on the common
    /// homogeneous problem, from collisionless to stiff, and their difference
    /// shrinks with the H truncation until the Q angular floor.
    #[test]
    fn hierarchy_and_full_boltzmann_agree_on_homogeneous_backgrounds() {
        let d = hq_fixture(0.25, 2.0, 8, 16);
        assert!(d[0] < 1e-7 && d[1] < 1e-9 && d[2] < 1e-7 && d[3] < 1e-9, "strong shear, nu0 = 2: {d:?}");
        let d = hq_fixture(0.05, 1e3, 8, 16);
        assert!(d[0] < 1e-9 && d[1] < 1e-9 && d[2] < 1e-5 && d[3] < 1e-9, "stiff: {d:?}");
        let (c4, c8) = (hq_fixture(0.25, 0.0, 4, 16), hq_fixture(0.25, 0.0, 8, 16));
        assert!(c4[0] > 1e-4 && c8[0] < 1e-6, "truncation sequence: L4 {c4:?}, L8 {c8:?}");
        let coarse = hq_fixture_general([0.0, 0.1, -0.1], [0.0, 0.3, 0.3], 2.0, 8, 16, 0.02);
        let fine = hq_fixture_general([0.0, 0.1, -0.1], [0.0, 0.3, 0.3], 2.0, 12, 24, 0.01);
        assert!(coarse[0] < 1e-3 && fine[0] < 0.5 * coarse[0], "VII_0 refinement: {coarse:?} -> {fine:?}");
    }

    #[test]
    #[ignore]
    fn debug_hq_vii0() {
        for nu0 in [0.0, 2.0, 1e3] {
            for (lmax, nt, seg) in [(8, 16, 0.02), (12, 24, 0.01), (16, 32, 0.005)] {
                let d = hq_fixture_general([0.0, 0.1, -0.1], [0.0, 0.3, 0.3], nu0, lmax, nt, seg);
                eprintln!("VII0 nu0={nu0:.0e} L={lmax} ntheta={nt} seg={seg}: dSigma={:.2e} dOmega={:.2e} dPi={:.2e} dlnH={:.2e}", d[0], d[1], d[2], d[3]);
            }
        }
    }

    #[test]
    #[ignore]
    fn debug_hq_fixture() {
        for s0 in [0.05, 0.25] {
            for nu0 in [0.0, 2.0, 1e3, 1e5] {
                for (lmax, nt) in [(4, 16), (8, 16), (12, 24), (16, 32)] {
                    let d = hq_fixture(s0, nu0, lmax, nt);
                    eprintln!("s0={s0} nu0={nu0:.0e} L={lmax} ntheta={nt}: dSigma={:.2e} dOmega={:.2e} dPi={:.2e} dlnH={:.2e}", d[0], d[1], d[2], d[3]);
                }
            }
        }
    }

    #[test]
    #[ignore]
    fn debug_bp1_h() {
        for nu0 in [1e2, 1e4] {
            for pol in [true, false] {
                for imex in [Some((1e-9, 1e-13)), None] {
                    let (v, vce) = bp1_h(nu0, pol, imex, 0.01);
                    eprintln!("nu0={nu0:.0e} pol={pol} imex={}: V={v:.7e} V_CE={vce:.7e} ratio={:.6}", imex.is_some(), v / vce);
                }
            }
        }
    }

    #[test]
    fn thomson_block_conserves_energy_and_relaxes() {
        let lmax = 4;
        let mut j = vec![vec![C64::new(0.0, 0.0); modes(lmax)]; 3];
        j[0][0] = C64::new(1.0, 0.0);
        j[0][index(2, 1)] = C64::new(0.1, -0.05);
        j[0][index(2, -1)] = C64::new(-0.1, -0.05);
        Background::thomson(lmax, &mut j, 50.0, false);
        assert!((j[0][0] - C64::new(1.0, 0.0)).norm() < 1e-15);
        assert!(j[0][index(2, 1)].norm() < 1e-6);
        // Pure E-mode stays E-mode; B decays at the full rate.
        let mut k = vec![vec![C64::new(0.0, 0.0); modes(lmax)]; 3];
        k[1][index(2, 0)] = C64::new(1.0, 0.0);
        k[2][index(2, 0)] = C64::new(1.0, 0.0);
        Background::thomson(lmax, &mut k, 0.3, false);
        assert!((k[1][index(2, 0)] - k[2][index(2, 0)]).norm() < 1e-15);
    }

    /// V4': Bianchi I with tightly coupled photons and no neutrinos has isotropic
    /// stress, so sigma = Sigma H obeys sigma a^3 = const. The Strang split leaves a
    /// photon quadrupole of order Sigma h, so the violation is first order in the
    /// substep: it must fall by the substep ratio.
    #[test]
    fn bianchi_one_shear_decays_as_a_cubed_with_isotropic_stress() {
        let mut cos = flat_cosmology();
        cos.n_eff = 0.0;
        cos.omega_lambda = 0.0;
        let shear = [[0.02, 0.0, 0.0], [0.0, -0.005, 0.0], [0.0, 0.0, -0.015]];
        let violation = |substeps: usize| {
            let bg = Background::build(
                BackgroundSettings { cosmology: cos.clone(), lie: InitialLie { shear, n: [[0.0; 3]; 3], a: [0.0; 3] }, lmax: 4, step: 0.005, z_end: 3e4 - 1.0, substeps, collisions: Collisions { imex: None, ..Default::default() } },
                &toy_ionization(),
            )
            .unwrap();
            assert!(bg.eta0.is_nan());
            let inv = |p: &BgPoint| p.sigma[0][0] * p.ln_h.exp() * (3.0 * p.eta).exp();
            let c0 = inv(&bg.points[0]);
            let p = &bg.points[100];
            assert!(bg.points.iter().all(|q| q.gauss.abs() < 1e-12));
            (inv(p) / c0 - 1.0).abs()
        };
        let (a, b) = (violation(2), violation(8));
        assert!(a < 3e-3 && (a / b - 4.0).abs() < 0.4, "violation {a:.3e} at 2 substeps, {b:.3e} at 8");
    }

    #[test]
    #[ignore]
    fn debug_print_shear_history() {
        let mut cos = flat_cosmology();
        cos.z_ini = 1e5;
        cos.omega_lambda = 0.6861356918615494;
        let shear = [[0.6, 0.0, 0.0], [0.0, -0.3, 0.0], [0.0, 0.0, -0.3]];
        let bg = Background::build(BackgroundSettings { cosmology: cos.clone(), lie: InitialLie { shear, n: [[0.0; 3]; 3], a: [0.0; 3] }, lmax: 16, step: 0.005, z_end: -0.02, substeps: 4, collisions: Default::default() }, &toy_ionization()).unwrap();
        for p in bg.points.iter().step_by(200) {
            let z = (1.0 + cos.z_ini) * (-p.eta).exp() - 1.0;
            let j = &p.jg[0];
            let q2: f64 = (4..9).map(|i| j[i].norm_sqr()).sum::<f64>().sqrt() / j[0].norm();
            let qn: f64 = (4..9).map(|i| p.jn[i].norm_sqr()).sum::<f64>().sqrt() / p.jn[0].norm();
            println!("z {z:10.1} Sigma11 {:+.4e} q {:.4} Og {:.3e} On {:.3e} Om {:.3e} photon_quad {:.3e} nu_quad {:.3e} tau' {:.3e}", p.sigma[0][0], p.q, p.omega_gamma, p.omega_nu, p.omega_b + p.omega_c, q2, qn, p.tau_rate);
        }
    }
}
