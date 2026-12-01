//! R153: producer initial-data contract (THEORY D1-D3).
//!
//! An initial slice is specified by the Lie type constants (N, A), a shear that
//! is either explicit or the regular (curvature-slaved) one, temperature screens
//! of the photon and free-streaming species, and the velocities of the two cold
//! streams. `InitialSpec::resolve` turns that into data that satisfy the Gauss
//! and momentum constraints, or fails closed.
//!
//! Regular mode. To leading order in the curvature the non-singular solution of
//! the Lie-generated Einstein-Boltzmann system has
//!
//!   Sigma = -c_Sigma S(N, A),    Theta_nu(e) = -r_Psi Sigma_ab e_a e_b,
//!
//! with photons, baryons and cold dark matter at rest. S is the trace-free
//! 3-curvature; c_Sigma and r_Psi depend on y = rho_m/rho_r and on the
//! free-streaming fraction f of the radiation through the scalar system
//!
//!   sigma' = (q0 - 2) sigma - k - (8/5) f psi/(1 + y),  psi' = sigma,
//!   q0 = 1 - y/(2 (1 + y)),  k = y^2/(1 + y),  ' = d/d ln y,
//!
//! (c_Sigma -> 1/(3 + 4 f/5), r_Psi -> 1/2 for y -> 0; 2/5 and 1 for y -> infinity).
//! Because the frame divergence of S vanishes identically, L(Sigma_regular) = 0:
//! the regular state carries no momentum on any algebra. The leading-order state
//! is meant for an early start. The relative radiation-era shear envelope is
//! a^(-5/2) for f > 5/32; the critical root has a logarithm. For 0 < f < 5/32
//! a slower branch exists; at f = 0 the nonzero shear is relatively a^(-3).
//! Generic matter-era neutrino memory is relatively a^(-2).
//! See research/r118c4at_wing_budget/THEORY.md for the two-component transfer.
//! Photon polarization and photon multipoles of tight coupling are not initialized
//! (the solver generates them).
//!
//! Momentum constraint. L(Sigma)_a = 3 Sigma_ab A_b + eps_abc N_bd Sigma_dc must
//! equal m = 3 Omega F for the total energy flux fraction F. `Closure::Check`
//! verifies it; `Closure::Shear` adds the minimal-norm shear correction, which
//! exists only for momenta in the range of L (rank 0 for I and isotropic IX) and
//! is of order m/|N|; `Closure::Balance` keeps the shear and solves the velocity
//! of one carrier instead (relative velocities at the net flux the geometry
//! allows), the closure for early slices where |N|, |A| are small.
use super::massive::{MassiveOptions, MassiveSpecies};
use super::M;
use crate::geom::group::BianchiGroup;
use crate::kinetic::lie_history::LieInitial;
use crate::kinetic::sphere::SphereGrid;
use crate::kinetic::spin_sht::{evaluate_at, index, modes, C64};
use nalgebra::{SMatrix, SVector, Vector3};

type Tensor = [[f64; 3]; 3];

fn matrix(t: &Tensor) -> M {
    M::from_fn(|i, j| t[i][j])
}
fn tensor(m: &M) -> Tensor {
    std::array::from_fn(|i| std::array::from_fn(|j| m[(i, j)]))
}
fn packed(t: &Tensor) -> [f64; 6] {
    [t[0][0], t[1][1], t[2][2], t[0][1], t[0][2], t[1][2]]
}
fn rows6(v: &[f64]) -> Tensor {
    [[v[0], v[3], v[4]], [v[3], v[1], v[5]], [v[4], v[5], v[2]]]
}
fn trace_free_symmetric(t: &Tensor) -> bool {
    let m = matrix(t);
    m.iter().all(|x| x.is_finite())
        && (m - m.transpose()).norm() <= 1e-12 * (1. + m.norm())
        && m.trace().abs() <= 1e-12 * (1. + m.norm())
}
fn subluminal(v: &[f64; 3]) -> bool {
    v.iter().all(|x| x.is_finite()) && v.iter().map(|x| x * x).sum::<f64>() < 1.0
}

/// Temperature screen Theta(e) on propagation directions e. Momenta are
/// multiplied by exp(Theta); a massless bolometric intensity by exp(4 Theta).
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Screen {
    /// Theta contains -Psi_ab e_a e_b (Psi symmetric and trace-free).
    pub quadrupole: Tensor,
    /// Gas isotropic in the frame moving with this normal-frame velocity:
    /// Theta contains -ln(gamma (1 - beta.e)).
    pub beta: [f64; 3],
    /// Additional real multipoles sum_lm c_lm Y_lm(e), listed for m >= 0 as
    /// (l, m, [Re c, Im c]); c_{l,-m} = (-1)^m conj(c_lm).
    pub modes: Vec<(usize, i64, [f64; 2])>,
}

impl Screen {
    pub fn is_isotropic(&self) -> bool {
        self.quadrupole == [[0.; 3]; 3] && self.beta == [0.; 3] && self.modes.is_empty()
    }
    pub fn validate(&self) -> Result<(), String> {
        if !trace_free_symmetric(&self.quadrupole) {
            return Err("screen quadrupole must be finite, symmetric and trace-free".into());
        }
        if !subluminal(&self.beta) {
            return Err("screen velocity must be finite and subluminal".into());
        }
        for (l, m, c) in &self.modes {
            if !(1..=32).contains(l)
                || *m < 0
                || *m > *l as i64
                || !c.iter().all(|x| x.is_finite())
                || (*m == 0 && c[1] != 0.0)
            {
                return Err("screen modes need 1 <= l <= 32, 0 <= m <= l, finite coefficients and a real m = 0 coefficient".into());
            }
        }
        Ok(())
    }
    fn coefficients(&self) -> Option<(usize, Vec<C64>)> {
        let lmax = self.modes.iter().map(|m| m.0).max()?;
        let mut a = vec![C64::new(0., 0.); modes(lmax)];
        for (l, m, c) in &self.modes {
            let value = C64::new(c[0], c[1]);
            a[index(*l, *m)] += value;
            if *m > 0 {
                let sign = if m % 2 == 0 { 1.0 } else { -1.0 };
                a[index(*l, -*m)] += value.conj() * sign;
            }
        }
        Some((lmax, a))
    }
    /// A closure evaluating Theta (the multipole table is built once).
    pub fn evaluator(&self) -> impl Fn([f64; 3]) -> f64 + '_ {
        let table = self.coefficients();
        let psi = matrix(&self.quadrupole);
        let beta = Vector3::from(self.beta);
        let gamma = 1.0 / (1.0 - beta.norm_squared()).sqrt();
        move |e: [f64; 3]| {
            let v = Vector3::from(e);
            let mut theta = -v.dot(&(psi * v));
            if self.beta != [0.; 3] {
                theta -= (gamma * (1.0 - beta.dot(&v))).ln();
            }
            if let Some((lmax, a)) = &table {
                theta += evaluate_at(0, a, *lmax, e).re;
            }
            theta
        }
    }
    /// (energy, flux fraction) of the massless intensity exp(4 Theta) on a grid.
    pub fn radiation_flux(&self, nmu: usize, nphi: usize) -> (f64, [f64; 3]) {
        let grid = SphereGrid::new(nmu, nphi);
        let theta = self.evaluator();
        let mut energy = 0.0;
        let mut flux = Vector3::zeros();
        for k in 0..grid.len() {
            let e = [grid.ehat[3 * k], grid.ehat[3 * k + 1], grid.ehat[3 * k + 2]];
            let i = grid.w[k] * (4.0 * theta(e)).exp();
            energy += i;
            flux += Vector3::from(e) * i;
        }
        (energy, (flux / energy).into())
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RegularCoefficients {
    pub c_sigma: f64,
    pub r_psi: f64,
}

/// Regular-mode coefficients at matter-to-radiation ratio `y` for a
/// free-streaming fraction `f` of the radiation (module documentation).
pub fn regular_coefficients(y: f64, f: f64) -> Result<RegularCoefficients, String> {
    if !(y.is_finite() && y >= 0.0) || !(f.is_finite() && (0.0..=1.0).contains(&f)) {
        return Err("regular mode needs y >= 0 and a free-streaming fraction in [0, 1]".into());
    }
    let c0 = 1.0 / (3.0 + 0.8 * f);
    if y < 1e-14 {
        return Ok(RegularCoefficients {
            c_sigma: c0,
            r_psi: 0.5,
        });
    }
    // RK4 in x = ln y from the radiation-era solution at y0 << y. The two
    // homogeneous perturbations decay relative to the curvature-forced solution.
    // The rate depends on f and on the retained psi memory (C4AT theory).
    let x0 = (1e-9 * y.min(1.0)).ln();
    let steps = 4000;
    let h = (y.ln() - x0) / steps as f64;
    let rhs = |x: f64, u: [f64; 2]| -> [f64; 2] {
        let y = x.exp();
        let q = 1.0 - y / (2.0 * (1.0 + y));
        let k = y * y / (1.0 + y);
        [(q - 2.0) * u[0] - k - 1.6 * f * u[1] / (1.0 + y), u[0]]
    };
    let k0 = {
        let y0 = x0.exp();
        y0 * y0 / (1.0 + y0)
    };
    let mut u = [-c0 * k0, -0.5 * c0 * k0];
    let add = |u: [f64; 2], d: [f64; 2], s: f64| [u[0] + s * d[0], u[1] + s * d[1]];
    for i in 0..steps {
        let x = x0 + h * i as f64;
        let k1 = rhs(x, u);
        let k2 = rhs(x + 0.5 * h, add(u, k1, 0.5 * h));
        let k3 = rhs(x + 0.5 * h, add(u, k2, 0.5 * h));
        let k4 = rhs(x + h, add(u, k3, h));
        for j in 0..2 {
            u[j] += h / 6.0 * (k1[j] + 2.0 * (k2[j] + k3[j]) + k4[j]);
        }
    }
    let k = y * y / (1.0 + y);
    let out = RegularCoefficients {
        c_sigma: -u[0] / k,
        r_psi: u[1] / u[0],
    };
    if !(out.c_sigma.is_finite() && out.r_psi.is_finite()) {
        return Err("regular-mode integration failed".into());
    }
    Ok(out)
}

/// L(Sigma)_a = 3 Sigma_ab A_b + eps_abc N_bd Sigma_dc: minus the frame
/// divergence of a homogeneous symmetric trace-free tensor.
pub fn codazzi_map(shear: &Tensor, n: &Tensor, a: &[f64; 3]) -> [f64; 3] {
    let s = matrix(shear);
    let ns = matrix(n) * s;
    let axial = Vector3::new(
        ns[(1, 2)] - ns[(2, 1)],
        ns[(2, 0)] - ns[(0, 2)],
        ns[(0, 1)] - ns[(1, 0)],
    );
    (3.0 * (s * Vector3::from(*a)) + axial).into()
}

/// Frobenius-orthonormal basis of symmetric trace-free tensors.
fn basis() -> [M; 5] {
    let r = std::f64::consts::FRAC_1_SQRT_2;
    let s = 1.0 / 6.0_f64.sqrt();
    [
        M::new(r, 0., 0., 0., -r, 0., 0., 0., 0.),
        M::new(s, 0., 0., 0., s, 0., 0., 0., -2.0 * s),
        M::new(0., r, 0., r, 0., 0., 0., 0., 0.),
        M::new(0., 0., r, 0., 0., 0., r, 0., 0.),
        M::new(0., 0., 0., 0., 0., r, 0., r, 0.),
    ]
}

fn codazzi_matrix(n: &Tensor, a: &[f64; 3]) -> SMatrix<f64, 3, 5> {
    let b = basis();
    SMatrix::<f64, 3, 5>::from_fn(|i, j| codazzi_map(&tensor(&b[j]), n, a)[i])
}

/// Rank of L on this algebra (0 for I and isotropic IX, 2 or 3 otherwise).
pub fn codazzi_rank(n: &Tensor, a: &[f64; 3]) -> usize {
    let sv = codazzi_matrix(n, a).svd(false, false).singular_values;
    let top = sv.max();
    if top == 0.0 {
        return 0;
    }
    sv.iter().filter(|s| **s > 1e-12 * top).count()
}

/// Minimal Frobenius-norm shear correction d with L(d) = target; an error if the
/// target has a component outside the range of L.
pub fn shear_correction(n: &Tensor, a: &[f64; 3], target: [f64; 3]) -> Result<Tensor, String> {
    let l = codazzi_matrix(n, a);
    let t = Vector3::from(target);
    if t.norm() == 0.0 {
        return Ok([[0.; 3]; 3]);
    }
    let svd = l.svd(true, true);
    let top = svd.singular_values.max();
    let x: SVector<f64, 5> = svd
        .solve(&t, 1e-12 * top.max(1e-300))
        .map_err(|e| format!("shear closure: {e}"))?;
    if !((l * x - t).norm() <= 1e-10 * t.norm()) {
        return Err(format!(
            "momentum {:?} has a component outside the range of the Codazzi operator (rank {}): no shear can carry it",
            target,
            codazzi_rank(n, a)
        ));
    }
    let b = basis();
    let mut d = M::zeros();
    for j in 0..5 {
        d += b[j] * x[j];
    }
    Ok(tensor(&d))
}

#[derive(Clone, Debug, PartialEq)]
pub enum ShearSpec {
    Explicit(Tensor),
    /// Curvature-slaved shear plus an explicit (irregular) addition.
    Regular {
        extra: Tensor,
    },
}

/// Species whose velocity a `Closure::Balance` solves.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Carrier {
    Photon,
    /// The free-streaming screen (massless and massive species).
    Neutrino,
    Baryon,
    Cdm,
    /// Photons and baryons with one common velocity (the tightly coupled plasma).
    Plasma,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Closure {
    Check,
    Shear,
    /// Keep the shear and solve the velocity of one carrier so that the species
    /// momentum equals L(Sigma): relative velocities with the net flux the
    /// geometry allows (zero on a regular or type-I slice). This is the closure
    /// for an early slice: there |N|, |A| are small and `Shear` would need a
    /// shear of order momentum/|N|.
    Balance(Carrier),
}

impl Closure {
    pub fn name(self) -> &'static str {
        match self {
            Self::Check => "check",
            Self::Shear => "shear",
            Self::Balance(Carrier::Photon) => "balance photon",
            Self::Balance(Carrier::Neutrino) => "balance neutrino",
            Self::Balance(Carrier::Baryon) => "balance baryon",
            Self::Balance(Carrier::Cdm) => "balance cdm",
            Self::Balance(Carrier::Plasma) => "balance plasma",
        }
    }
}

/// The text contract `bass.initial/1` (see `InitialSpec::parse`).
#[derive(Clone, Debug, PartialEq)]
pub struct InitialSpec {
    pub n: Tensor,
    pub a: [f64; 3],
    pub shear: ShearSpec,
    pub photon: Screen,
    pub neutrino: Screen,
    /// Add the regular quadrupole -r_Psi Sigma_regular to the neutrino screen
    /// (default for a regular shear).
    pub neutrino_regular: bool,
    pub baryon_beta: [f64; 3],
    pub cdm_beta: [f64; 3],
    pub closure: Closure,
}

/// Composition of the initial slice, as the solver will build it.
#[derive(Clone, Debug)]
pub struct Composition<'a> {
    pub omega_lambda: f64,
    /// Cold-stream share of the matter energy (Gauss total minus Lambda).
    pub dust_fraction: f64,
    /// Rest-mass share of the baryon stream among the two cold streams.
    pub baryon_fraction: f64,
    /// Massless free-streaming share of the non-dust energy.
    pub neutrino_fraction: f64,
    pub massive: &'a [MassiveOptions],
    pub nmu: usize,
    pub nphi: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct InitialReport {
    pub regular: Option<RegularCoefficients>,
    pub matter_to_radiation: f64,
    pub free_streaming_fraction: f64,
    pub omega_total: f64,
    pub curvature: f64,
    pub curvature_stf_norm: f64,
    pub codazzi_rank: usize,
    /// m = 3 Omega F of the species.
    pub momentum: [f64; 3],
    /// m - L(Sigma) after the closure.
    pub codazzi_residual: [f64; 3],
    pub shear_correction_norm: f64,
    pub closure: Closure,
    pub iterations: usize,
    /// Velocity solved by `Closure::Balance`.
    pub balance_beta: Option<[f64; 3]>,
}

/// Resolved, constraint-satisfying initial data.
#[derive(Clone, Debug)]
pub struct InitialData {
    pub lie: LieInitial,
    pub photon: Screen,
    /// Screen of the massless and massive free-streaming species.
    pub neutrino: Screen,
    pub baryon_beta: [f64; 3],
    pub cdm_beta: [f64; 3],
    pub report: InitialReport,
}

impl InitialSpec {
    /// Parse the whitespace contract. Rows (`#` starts a comment):
    ///
    /// ```text
    /// n  n11 n22 n33 n12 n13 n23          (required)
    /// a  a1 a2 a3                         (required)
    /// shear regular | s11 s22 s33 s12 s13 s23   (required)
    /// shear-extra s11 ... s23             (irregular addition to a regular shear)
    /// photon-beta bx by bz | neutrino-beta ... | baryon-beta ... | cdm-beta ...
    /// photon-quadrupole p11 ... p23 | neutrino-quadrupole regular|none|p11 ... p23
    /// photon-mode L M re im | neutrino-mode L M re im   (repeatable, m >= 0)
    /// codazzi check | shear | balance photon|neutrino|baryon|cdm|plasma
    /// ```
    ///
    /// Tensors are Hubble-normalized in the Fermi frame; quadrupoles Psi enter the
    /// screen as Theta = -Psi:ee; velocities are normal-frame beta.
    pub fn parse(text: &str) -> Result<Self, String> {
        let mut n = None;
        let mut a = None;
        let mut shear: Option<ShearSpec> = None;
        let mut extra = None;
        let mut photon = Screen::default();
        let mut neutrino = Screen::default();
        // Some(None) = regular, Some(Some(q)) = explicit.
        let mut neutrino_quadrupole: Option<Option<Tensor>> = None;
        let mut neutrino_none = false;
        let mut betas: [Option<[f64; 3]>; 4] = [None; 4];
        let mut photon_quadrupole = None;
        let mut closure = None;
        for (i, line) in text.lines().enumerate() {
            let content = line.split('#').next().unwrap_or("");
            // final_state.txt writes its geometry rows as `n=...`, `a=...`, `shear=...`;
            // accept that spelling so the rows can be copied into an initial file.
            let content = match content.split_once('=') {
                Some((key, value)) if matches!(key.trim(), "n" | "a" | "shear") => {
                    format!("{} {}", key.trim(), value)
                }
                _ => content.to_string(),
            };
            let mut fields = content.split_whitespace();
            let Some(label) = fields.next() else { continue };
            let rest: Vec<&str> = fields.collect();
            let at = |what: &str| format!("initial data line {}: {what}", i + 1);
            let numbers = |count: usize| -> Result<Vec<f64>, String> {
                let v: Result<Vec<f64>, _> = rest.iter().map(|s| s.parse::<f64>()).collect();
                let v = v.map_err(|_| at("expected numbers"))?;
                if v.len() != count || !v.iter().all(|x| x.is_finite()) {
                    return Err(at(&format!("{label} needs {count} finite entries")));
                }
                Ok(v)
            };
            let once = |seen: bool| -> Result<(), String> {
                if seen {
                    Err(at(&format!("repeated {label}")))
                } else {
                    Ok(())
                }
            };
            match label {
                "n" => {
                    once(n.is_some())?;
                    n = Some(rows6(&numbers(6)?));
                }
                "a" => {
                    once(a.is_some())?;
                    let v = numbers(3)?;
                    a = Some([v[0], v[1], v[2]]);
                }
                "shear" => {
                    once(shear.is_some())?;
                    shear = Some(if rest == ["regular"] {
                        ShearSpec::Regular {
                            extra: [[0.; 3]; 3],
                        }
                    } else {
                        ShearSpec::Explicit(rows6(&numbers(6)?))
                    });
                }
                "shear-extra" => {
                    once(extra.is_some())?;
                    extra = Some(rows6(&numbers(6)?));
                }
                "photon-quadrupole" => {
                    once(photon_quadrupole.is_some())?;
                    photon_quadrupole = Some(rows6(&numbers(6)?));
                }
                "neutrino-quadrupole" => {
                    once(neutrino_quadrupole.is_some() || neutrino_none)?;
                    if rest == ["regular"] {
                        neutrino_quadrupole = Some(None);
                    } else if rest == ["none"] {
                        neutrino_none = true;
                    } else {
                        neutrino_quadrupole = Some(Some(rows6(&numbers(6)?)));
                    }
                }
                "photon-beta" | "neutrino-beta" | "baryon-beta" | "cdm-beta" => {
                    let slot = match label {
                        "photon-beta" => 0,
                        "neutrino-beta" => 1,
                        "baryon-beta" => 2,
                        _ => 3,
                    };
                    once(betas[slot].is_some())?;
                    let v = numbers(3)?;
                    betas[slot] = Some([v[0], v[1], v[2]]);
                }
                "photon-mode" | "neutrino-mode" => {
                    if rest.len() != 4 {
                        return Err(at("mode needs L M re im"));
                    }
                    let l: usize = rest[0].parse().map_err(|_| at("invalid L"))?;
                    let m: i64 = rest[1].parse().map_err(|_| at("invalid M"))?;
                    let re: f64 = rest[2].parse().map_err(|_| at("invalid coefficient"))?;
                    let im: f64 = rest[3].parse().map_err(|_| at("invalid coefficient"))?;
                    let target = if label == "photon-mode" {
                        &mut photon
                    } else {
                        &mut neutrino
                    };
                    if target.modes.iter().any(|x| x.0 == l && x.1 == m) {
                        return Err(at("repeated mode"));
                    }
                    target.modes.push((l, m, [re, im]));
                }
                "codazzi" => {
                    once(closure.is_some())?;
                    closure = Some(match rest.as_slice() {
                        ["check"] => Closure::Check,
                        ["shear"] => Closure::Shear,
                        ["balance", "photon"] => Closure::Balance(Carrier::Photon),
                        ["balance", "neutrino"] => Closure::Balance(Carrier::Neutrino),
                        ["balance", "baryon"] => Closure::Balance(Carrier::Baryon),
                        ["balance", "cdm"] => Closure::Balance(Carrier::Cdm),
                        ["balance", "plasma"] => Closure::Balance(Carrier::Plasma),
                        _ => {
                            return Err(at(
                                "codazzi must be check, shear or balance photon|neutrino|baryon|cdm|plasma",
                            ))
                        }
                    });
                }
                _ => return Err(at(&format!("unknown row {label}"))),
            }
        }
        let mut shear = shear.ok_or("initial data lacks a shear row")?;
        match (&mut shear, extra) {
            (ShearSpec::Regular { extra: slot }, Some(e)) => *slot = e,
            (ShearSpec::Explicit(_), Some(_)) => {
                return Err("shear-extra requires 'shear regular'".into())
            }
            _ => {}
        }
        let regular = matches!(shear, ShearSpec::Regular { .. });
        let neutrino_regular = match (&neutrino_quadrupole, neutrino_none) {
            (Some(None), _) => {
                if !regular {
                    return Err("neutrino-quadrupole regular requires 'shear regular'".into());
                }
                true
            }
            (Some(Some(q)), _) => {
                neutrino.quadrupole = *q;
                false
            }
            (None, true) => false,
            (None, false) => regular,
        };
        if let Some(q) = photon_quadrupole {
            photon.quadrupole = q;
        }
        // A balanced carrier's velocity is an output of the closure.
        if let Some(Closure::Balance(carrier)) = closure {
            let solved: &[usize] = match carrier {
                Carrier::Photon => &[0],
                Carrier::Neutrino => &[1],
                Carrier::Baryon => &[2],
                Carrier::Cdm => &[3],
                Carrier::Plasma => &[0, 2],
            };
            if solved.iter().any(|k| betas[*k].is_some()) {
                return Err(
                    "the velocity of the balanced carrier is solved by 'codazzi balance'; remove its beta row"
                        .into(),
                );
            }
        }
        photon.beta = betas[0].unwrap_or([0.; 3]);
        neutrino.beta = betas[1].unwrap_or([0.; 3]);
        Ok(Self {
            n: n.ok_or("initial data lacks an n row")?,
            a: a.ok_or("initial data lacks an a row")?,
            shear,
            photon,
            neutrino,
            neutrino_regular,
            baryon_beta: betas[2].unwrap_or([0.; 3]),
            cdm_beta: betas[3].unwrap_or([0.; 3]),
            closure: closure.unwrap_or(Closure::Check),
        })
    }

    /// Solve the constraints for the composition the solver will use.
    pub fn resolve(&self, c: &Composition) -> Result<InitialData, String> {
        let n = matrix(&self.n);
        let a = Vector3::from(self.a);
        if !n.iter().chain(a.iter()).all(|x| x.is_finite())
            || (n - n.transpose()).norm() > 1e-12 * (1. + n.norm())
        {
            return Err("N must be finite and symmetric and A finite".into());
        }
        if (n * a).norm() > 1e-12 * n.norm() * a.norm() {
            return Err("initial Lie algebra violates Jacobi N A = 0".into());
        }
        self.photon.validate()?;
        self.neutrino.validate()?;
        if !subluminal(&self.baryon_beta) || !subluminal(&self.cdm_beta) {
            return Err("stream velocities must be finite and subluminal".into());
        }
        let f_massive: f64 = c.massive.iter().map(|m| m.fraction).sum();
        if !(0.0..1.0).contains(&c.dust_fraction)
            || !(0.0..1.0).contains(&c.neutrino_fraction)
            || !(c.neutrino_fraction + f_massive < 1.0)
            || !(c.omega_lambda.is_finite() && c.omega_lambda >= 0.0)
            || !(0.0 < c.baryon_fraction && c.baryon_fraction < 1.0)
        {
            return Err("invalid initial composition".into());
        }
        for m in c.massive {
            m.validate()?;
        }
        if c.dust_fraction == 0.0 && (self.baryon_beta != [0.; 3] || self.cdm_beta != [0.; 3]) {
            return Err("stream velocities require cold matter".into());
        }
        let (curvature, stf) = BianchiGroup::new(packed(&self.n), self.a).curvature();
        let y = c.dust_fraction / (1.0 - c.dust_fraction);
        let free = c.neutrino_fraction + f_massive;
        let mut neutrino = self.neutrino.clone();
        let (mut shear, regular) = match &self.shear {
            ShearSpec::Explicit(s) => {
                if !trace_free_symmetric(s) {
                    return Err("shear must be finite, symmetric and trace-free".into());
                }
                (matrix(s), None)
            }
            ShearSpec::Regular { extra } => {
                if !trace_free_symmetric(extra) {
                    return Err("shear-extra must be finite, symmetric and trace-free".into());
                }
                let k = regular_coefficients(y, free)?;
                let slaved = -k.c_sigma * stf;
                if self.neutrino_regular {
                    let q = matrix(&neutrino.quadrupole) + k.r_psi * slaved;
                    neutrino.quadrupole = tensor(&q);
                }
                (slaved + matrix(extra), Some(k))
            }
        };
        if self.neutrino_regular && regular.is_none() {
            return Err("a regular neutrino quadrupole requires a regular shear".into());
        }
        neutrino.validate()?;
        // Energy shares and flux fractions of the species (Gauss fixes the total).
        let flux_of = |photon: &Screen,
                       neutrino: &Screen,
                       baryon: &[f64; 3],
                       cdm: &[f64; 3]|
         -> Result<Vector3<f64>, String> {
            let f_photon = Vector3::from(photon.radiation_flux(c.nmu, c.nphi).1);
            let f_neutrino = Vector3::from(neutrino.radiation_flux(c.nmu, c.nphi).1);
            let mut flux = (1.0 - c.dust_fraction)
                * ((1.0 - c.neutrino_fraction - f_massive) * f_photon
                    + c.neutrino_fraction * f_neutrino);
            let theta = neutrino.evaluator();
            for m in c.massive {
                let species = MassiveSpecies::new(m, 1.0, &theta)?;
                flux +=
                    (1.0 - c.dust_fraction) * m.fraction * Vector3::from(species.moments()?.flux);
            }
            if c.dust_fraction > 0.0 {
                let gamma =
                    |b: &[f64; 3]| 1.0 / (1.0 - b.iter().map(|x| x * x).sum::<f64>()).sqrt();
                let (gb, gc) = (gamma(baryon), gamma(cdm));
                let (fb, fc) = (c.baryon_fraction, 1.0 - c.baryon_fraction);
                flux += c.dust_fraction
                    * (Vector3::from(*baryon) * (fb * gb) + Vector3::from(*cdm) * (fc * gc))
                    / (fb * gb + fc * gc);
            }
            Ok(flux)
        };
        let mut photon = self.photon.clone();
        let (mut baryon_beta, mut cdm_beta) = (self.baryon_beta, self.cdm_beta);
        let rank = codazzi_rank(&self.n, &self.a);
        let mut correction = M::zeros();
        let mut iterations = 0;
        let mut balance_beta = None;
        if let Closure::Balance(carrier) = self.closure {
            // The shear is kept, so Gauss fixes Omega and the flux the geometry
            // allows, F = L(Sigma)/(3 Omega); one carrier velocity supplies it.
            let omega = 1.0 - shear.norm_squared() / 6.0 - curvature - c.omega_lambda;
            if !(omega.is_finite() && omega > 0.0) {
                return Err("initial Gauss surface has nonpositive matter density".into());
            }
            let target =
                Vector3::from(codazzi_map(&tensor(&shear), &self.n, &self.a)) / (3.0 * omega);
            let moved = |beta: &Vector3<f64>| -> (Screen, Screen, [f64; 3], [f64; 3]) {
                let b: [f64; 3] = (*beta).into();
                let (mut p, mut n, mut baryon, mut cdm) =
                    (photon.clone(), neutrino.clone(), baryon_beta, cdm_beta);
                match carrier {
                    Carrier::Photon => p.beta = b,
                    Carrier::Neutrino => n.beta = b,
                    Carrier::Baryon => baryon = b,
                    Carrier::Cdm => cdm = b,
                    Carrier::Plasma => {
                        p.beta = b;
                        baryon = b;
                    }
                }
                (p, n, baryon, cdm)
            };
            let eval = |beta: &Vector3<f64>| -> Result<Vector3<f64>, String> {
                let (p, n, baryon, cdm) = moved(beta);
                flux_of(&p, &n, &baryon, &cdm)
            };
            let mut beta = Vector3::zeros();
            let mut flux = eval(&beta)?;
            // Flux response of the carrier (its energy share times 1 or 4/3).
            let probe = 1e-4;
            let slope = (eval(&Vector3::new(probe, 0.0, 0.0))? - flux).x / probe;
            if !(slope.is_finite() && slope.abs() > 1e-12) {
                return Err("the balanced carrier has no energy share on this slice".into());
            }
            loop {
                let miss = flux - target;
                if miss.norm() <= 1e-15 {
                    break;
                }
                if iterations == 60 {
                    return Err(format!(
                        "balance closure did not converge (flux mismatch {:e})",
                        miss.norm()
                    ));
                }
                beta -= miss / slope;
                if !(beta.norm() < 1.0) {
                    return Err(
                        "no subluminal velocity of the balanced carrier supplies the momentum"
                            .into(),
                    );
                }
                flux = eval(&beta)?;
                iterations += 1;
            }
            let (p, n, baryon, cdm) = moved(&beta);
            photon = p;
            neutrino = n;
            baryon_beta = baryon;
            cdm_beta = cdm;
            balance_beta = Some(beta.into());
        }
        // R154 (F0): the absolute tolerance of the constraint loop below cannot see a
        // violated momentum constraint on an early slice, where |N||Sigma| is 1e-14
        // or less. When every species is fluxless by symmetry (no velocity, no odd
        // screen multipole) the momentum is exactly zero (its quadrature value is
        // roundoff) and an L(Sigma) comparable with |N||Sigma| is rejected. The 1e-2
        // leaves room for a restart on an evolved shear, whose L(Sigma) is a second
        // order flux. Roundoff: of a curvature-slaved shear, and of an evolved shear
        // that vanishes analytically (type V keeps |Sigma| of order 1e-17).
        // The test only rejects.
        let odd = |s: &Screen| s.beta != [0.; 3] || s.modes.iter().any(|m| m.0 % 2 == 1);
        if self.closure != Closure::Shear
            && !odd(&photon)
            && !odd(&neutrino)
            && baryon_beta == [0.; 3]
            && cdm_beta == [0.; 3]
        {
            let structure = n.norm() + 3.0 * a.norm();
            let l = Vector3::from(codazzi_map(&tensor(&shear), &self.n, &self.a));
            let roundoff = 1e-13 * structure.powi(3) + 1e-15 * structure;
            if !(l.norm() <= 1e-2 * structure * shear.norm() + roundoff) {
                return Err(format!(
                    "initial data violate the momentum constraint: the species carry no flux but L(Sigma) = {:?} is not small against |N||Sigma| = {:e}; change the shear or use a 'codazzi shear' closure",
                    <[f64; 3]>::from(l),
                    structure * shear.norm()
                ));
            }
        }
        let flux_fraction = flux_of(&photon, &neutrino, &baryon_beta, &cdm_beta)?;
        if !(flux_fraction.norm() < 1.0) {
            return Err("initial species carry a superluminal total flux".into());
        }
        let (omega, momentum, residual) = loop {
            let omega = 1.0 - shear.norm_squared() / 6.0 - curvature - c.omega_lambda;
            if !(omega.is_finite() && omega > 0.0) {
                return Err("initial Gauss surface has nonpositive matter density".into());
            }
            let momentum = flux_fraction * (3.0 * omega);
            let residual = momentum - Vector3::from(codazzi_map(&tensor(&shear), &self.n, &self.a));
            let small = residual.norm() <= 1e-13 * (1.0 + momentum.norm());
            match self.closure {
                Closure::Check | Closure::Balance(_) => {
                    if !small {
                        return Err(format!(
                            "initial data violate the momentum constraint: m - L(Sigma) = {:?} (m = {:?}, rank of L = {rank}); change the data or use a 'codazzi shear' or 'codazzi balance' closure",
                            <[f64; 3]>::from(residual),
                            <[f64; 3]>::from(momentum)
                        ));
                    }
                    break (omega, momentum, residual);
                }
                Closure::Shear => {
                    if small {
                        break (omega, momentum, residual);
                    }
                    if iterations == 40 {
                        return Err("shear closure did not converge".into());
                    }
                    let d = matrix(&shear_correction(&self.n, &self.a, residual.into())?);
                    shear += d;
                    correction += d;
                    iterations += 1;
                }
            }
        };
        Ok(InitialData {
            lie: LieInitial {
                shear: tensor(&((shear + shear.transpose()) * 0.5)),
                n: self.n,
                a: self.a,
            },
            photon,
            neutrino,
            baryon_beta,
            cdm_beta,
            report: InitialReport {
                regular,
                matter_to_radiation: y,
                free_streaming_fraction: free,
                omega_total: omega,
                curvature,
                curvature_stf_norm: stf.norm(),
                codazzi_rank: rank,
                momentum: momentum.into(),
                codazzi_residual: residual.into(),
                shear_correction_norm: correction.norm(),
                closure: self.closure,
                iterations,
                balance_beta,
            },
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::lie::canonical_algebra;
    use nalgebra::Rotation3;

    fn composition(massive: &[MassiveOptions]) -> Composition<'_> {
        Composition {
            omega_lambda: 0.0,
            dust_fraction: 0.03,
            baryon_fraction: 0.157,
            neutrino_fraction: 0.4,
            massive,
            nmu: 10,
            nphi: 24,
        }
    }

    /// Representative algebras: canonical families plus unequal-n deformations.
    fn algebras() -> Vec<(String, Tensor, [f64; 3])> {
        let rot = Rotation3::from_euler_angles(0.7, -0.4, 1.9).into_inner();
        let mut out = Vec::new();
        for family in [
            "I", "II", "III", "IV", "V", "VI0", "VIh:-0.3", "VIstar", "VII0", "VIIh:0.6", "VIII",
            "IX",
        ] {
            for r in [M::identity(), rot] {
                let (n, a) = canonical_algebra(family, 0.3, &r).unwrap();
                out.push((family.to_string(), n, a));
            }
        }
        for (name, n) in [
            ("VII0u", [0., 0.36, 0.24]),
            ("IXu", [0.3, 0.33, 0.27]),
            ("VIIIu", [-0.3, 0.36, 0.24]),
        ] {
            let m = rot * M::from_diagonal(&Vector3::from(n)) * rot.transpose();
            out.push((
                name.to_string(),
                tensor(&((m + m.transpose()) * 0.5)),
                [0.; 3],
            ));
        }
        out
    }

    #[test]
    fn curvature_is_divergence_free_on_every_algebra() {
        // THEORY D1.1: L(S(N, A)) = 0.
        let mut worst = 0.0_f64;
        for (name, n, a) in algebras() {
            let (_, s) = BianchiGroup::new(packed(&n), a).curvature();
            let scale = (matrix(&n).norm() + Vector3::from(a).norm()).powi(3);
            let l = Vector3::from(codazzi_map(&tensor(&s), &n, &a));
            if scale > 0.0 {
                worst = worst.max(l.norm() / scale);
            }
            assert!(l.norm() <= 1e-14 * scale, "{name}: {l:?}");
        }
        println!("V2 max |L(S)|/(|N|+|A|)^3 = {worst:e}");
    }

    #[test]
    fn codazzi_rank_is_the_type_invariant_of_the_theory() {
        let rank = |family: &str| {
            let (n, a) = canonical_algebra(family, 0.3, &M::identity()).unwrap();
            codazzi_rank(&n, &a)
        };
        for (family, expected) in [
            ("I", 0),
            ("IX", 0),
            ("II", 2),
            ("VII0", 2),
            ("VIII", 2),
            ("VI0", 3),
            ("IV", 3),
            ("V", 3),
            ("VIh:-0.3", 3),
            ("VIIh:0.6", 3),
            ("III", 3),
            // Exceptional VI*_{-1/9}: 9 A^2 + n2 n3 = 0 removes one constraint.
            ("VIstar", 2),
        ] {
            assert_eq!(rank(family), expected, "{family}");
        }
        assert_eq!(
            codazzi_rank(&rows6(&[0., 0.36, 0.24, 0., 0., 0.]), &[0.; 3]),
            3
        );
        assert_eq!(
            codazzi_rank(&rows6(&[0.3, 0.33, 0.27, 0., 0., 0.]), &[0.; 3]),
            3
        );
    }

    #[test]
    fn regular_coefficients_have_the_derived_limits() {
        for f in [0.0, 0.4089, 1.0] {
            let early = regular_coefficients(1e-7, f).unwrap();
            assert!((early.c_sigma - 1.0 / (3.0 + 0.8 * f)).abs() < 2e-8);
            assert!((early.r_psi - 0.5).abs() < 2e-8);
            let late = regular_coefficients(1e7, f).unwrap();
            assert!((late.c_sigma - 0.4).abs() < 1e-6 && (late.r_psi - 1.0).abs() < 1e-5);
            let exact = regular_coefficients(0.0, f).unwrap();
            assert_eq!(exact.c_sigma, 1.0 / (3.0 + 0.8 * f));
        }
        // Independent Python prototype (research scratch, RK4 with 8000 steps).
        let k = regular_coefficients(0.034, 0.408_913_583_165_858_8).unwrap();
        assert!(
            (k.c_sigma - 0.302_262_756_362).abs() < 1e-9,
            "{}",
            k.c_sigma
        );
        assert!((k.r_psi - 0.504_627_170_138).abs() < 1e-9, "{}", k.r_psi);
        assert!(regular_coefficients(-1.0, 0.1).is_err());
        assert!(regular_coefficients(1.0, 1.5).is_err());
    }

    #[test]
    fn regular_state_satisfies_both_constraints_without_momentum() {
        let massive = [MassiveOptions {
            fraction: 0.05,
            mass_over_temperature: 0.01,
            n_momentum: 8,
            n_mu: 6,
            n_phi: 12,
        }];
        for (name, n, a) in algebras() {
            let spec = InitialSpec {
                n,
                a,
                shear: ShearSpec::Regular {
                    extra: [[0.; 3]; 3],
                },
                photon: Screen::default(),
                neutrino: Screen::default(),
                neutrino_regular: true,
                baryon_beta: [0.; 3],
                cdm_beta: [0.; 3],
                closure: Closure::Check,
            };
            let c = composition(&massive);
            let data = spec.resolve(&c).unwrap_or_else(|e| panic!("{name}: {e}"));
            let r = &data.report;
            let k = r.regular.unwrap();
            let (_, s) = BianchiGroup::new(packed(&n), a).curvature();
            assert!((matrix(&data.lie.shear) + k.c_sigma * s).norm() < 1e-15);
            assert!((matrix(&data.neutrino.quadrupole) + k.r_psi * k.c_sigma * s).norm() < 1e-15);
            assert!(Vector3::from(r.codazzi_residual).norm() < 1e-13, "{name}");
            assert!(Vector3::from(r.momentum).norm() < 1e-13, "{name}");
            assert_eq!(r.shear_correction_norm, 0.0);
            let gauss = matrix(&data.lie.shear).norm_squared() / 6.0 + r.curvature + r.omega_total;
            assert!((gauss - 1.0).abs() < 1e-15);
            assert!((r.matter_to_radiation - 0.03 / 0.97).abs() < 1e-15);
            assert!((r.free_streaming_fraction - 0.45).abs() < 1e-15);
        }
    }

    #[test]
    fn momentum_closures_fail_closed_or_project_minimally() {
        // A boosted neutrino gas carries momentum.
        let mut spec = InitialSpec {
            n: rows6(&[0., 0.36, 0.24, 0., 0., 0.]),
            a: [0.; 3],
            shear: ShearSpec::Explicit([[0.; 3]; 3]),
            photon: Screen::default(),
            neutrino: Screen {
                beta: [1e-3, -2e-3, 5e-4],
                ..Screen::default()
            },
            neutrino_regular: false,
            baryon_beta: [0.; 3],
            cdm_beta: [0.; 3],
            closure: Closure::Check,
        };
        let c = composition(&[]);
        assert!(spec
            .resolve(&c)
            .unwrap_err()
            .contains("momentum constraint"));
        spec.closure = Closure::Shear;
        let data = spec.resolve(&c).unwrap();
        let r = &data.report;
        assert!(Vector3::from(r.codazzi_residual).norm() < 2e-13);
        assert!(r.shear_correction_norm > 0.0 && r.iterations >= 1);
        let l = Vector3::from(codazzi_map(&data.lie.shear, &data.lie.n, &data.lie.a));
        assert!((l - Vector3::from(r.momentum)).norm() < 2e-13);
        // Minimal norm: the correction lies in the row space of L (rank 3 here).
        let vt = codazzi_matrix(&spec.n, &spec.a)
            .svd(false, true)
            .v_t
            .unwrap();
        let b = basis();
        let coords =
            SVector::<f64, 5>::from_fn(|j, _| (b[j].transpose() * matrix(&data.lie.shear)).trace());
        let projected = vt.transpose() * (vt * coords);
        assert!((projected - coords).norm() < 1e-12 * coords.norm());
        // Flux of a boosted isotropic gas: F = 4 beta / (3 + beta^2).
        let (e, f) = Screen {
            beta: [0., 0., 0.02],
            ..Screen::default()
        }
        .radiation_flux(10, 24);
        assert!(e > 0.0 && (f[2] - 4.0 * 0.02 / (3.0 + 0.02 * 0.02)).abs() < 1e-13);
        // Type I: no shear can carry momentum, under either closure.
        let type_i = InitialSpec {
            n: [[0.; 3]; 3],
            shear: ShearSpec::Explicit([[0.; 3]; 3]),
            closure: Closure::Check,
            neutrino: Screen {
                beta: [0., 0., 0.02],
                ..Screen::default()
            },
            photon: Screen {
                beta: [0., 0., -0.02 * 0.4 / 0.6],
                ..Screen::default()
            },
            ..spec.clone()
        };
        assert!(type_i.resolve(&c).is_err());
        let mut projected_i = type_i.clone();
        projected_i.closure = Closure::Shear;
        assert!(projected_i
            .resolve(&c)
            .unwrap_err()
            .contains("outside the range"));
        // Exactly balanced counter-streaming gases pass the check in type I.
        let balance = |b: f64| 4.0 * b / (3.0 + b * b);
        let target = 0.4 * balance(0.02) / 0.6;
        // Invert 4 b/(3 + b^2) = target for the photon velocity.
        let b = (2.0 - (4.0 - 3.0 * target * target).sqrt()) / target;
        let balanced = InitialSpec {
            photon: Screen {
                beta: [0., 0., -b],
                ..Screen::default()
            },
            ..type_i
        };
        let ok = balanced.resolve(&c).unwrap();
        assert!(Vector3::from(ok.report.momentum).norm() < 1e-13);
        assert_eq!(ok.report.codazzi_rank, 0);
    }

    /// R154 (F0): a shear that violates L(Sigma) = 0 at order one is rejected on a
    /// slice of any scale, and the regular state of every algebra is accepted there.
    #[test]
    fn fluxless_momentum_check_is_relative_to_the_shear_of_the_slice() {
        let c = composition(&[]);
        for scale in [1.0, 1e-2, 2e-5, 2e-6] {
            for (name, n, a) in algebras() {
                let n = tensor(&(matrix(&n) * scale));
                let a = a.map(|x| x * scale);
                let spec = |shear: ShearSpec, closure| InitialSpec {
                    n,
                    a,
                    neutrino_regular: matches!(&shear, ShearSpec::Regular { .. }),
                    shear,
                    photon: Screen::default(),
                    neutrino: Screen::default(),
                    baryon_beta: [0.; 3],
                    cdm_beta: [0.; 3],
                    closure,
                };
                for closure in [Closure::Check, Closure::Balance(Carrier::Plasma)] {
                    let regular = ShearSpec::Regular {
                        extra: [[0.; 3]; 3],
                    };
                    spec(regular, closure)
                        .resolve(&c)
                        .unwrap_or_else(|e| panic!("{name} x {scale}: {e}"));
                }
                // The roundoff shear of an evolved isotropic slice stays admissible.
                let e = 2e-17;
                let noise = [
                    [e, 0.7 * e, 0.4 * e],
                    [0.7 * e, -0.3 * e, -0.6 * e],
                    [0.4 * e, -0.6 * e, -0.7 * e],
                ];
                assert!(spec(ShearSpec::Explicit(noise), Closure::Check)
                    .resolve(&c)
                    .is_ok());
                // A generic shear of the size of the regular one.
                let u = 0.1 * scale * scale;
                let bad = [
                    [u, 0.7 * u, 0.4 * u],
                    [0.7 * u, -0.3 * u, -0.6 * u],
                    [0.4 * u, -0.6 * u, -0.7 * u],
                ];
                let l = Vector3::from(codazzi_map(&bad, &n, &a)).norm();
                let structure = matrix(&n).norm() + 3.0 * Vector3::from(a).norm();
                let verdict = spec(ShearSpec::Explicit(bad), Closure::Check).resolve(&c);
                assert_eq!(
                    verdict.is_err(),
                    l > 1e-6 * structure * matrix(&bad).norm(),
                    "{name} x {scale}: L = {l:e}"
                );
            }
        }
    }

    #[test]
    fn balance_closure_solves_one_carrier_velocity_at_the_allowed_flux() {
        let massive = [MassiveOptions {
            fraction: 0.1,
            mass_over_temperature: 0.5,
            n_momentum: 8,
            n_mu: 6,
            n_phi: 12,
        }];
        let c = composition(&massive);
        let beta_c = [3e-4, 1e-4, -2e-4];
        // A regular slice of tiny structure constants (early universe): no net
        // flux is allowed, and the shear closure would need an O(1) shear.
        let (n, a) = canonical_algebra("VIIh:0.6", 2e-5, &M::identity()).unwrap();
        let mut spec = InitialSpec {
            n,
            a,
            shear: ShearSpec::Regular {
                extra: [[0.; 3]; 3],
            },
            photon: Screen::default(),
            neutrino: Screen::default(),
            neutrino_regular: true,
            baryon_beta: [0.; 3],
            cdm_beta: beta_c,
            closure: Closure::Check,
        };
        assert!(spec.resolve(&c).is_err());
        spec.closure = Closure::Shear;
        let sheared = spec.resolve(&c).unwrap();
        assert!(sheared.report.shear_correction_norm > 1e-2);
        for carrier in [
            Carrier::Plasma,
            Carrier::Photon,
            Carrier::Neutrino,
            Carrier::Baryon,
        ] {
            spec.closure = Closure::Balance(carrier);
            let data = spec.resolve(&c).unwrap();
            let r = &data.report;
            let beta = Vector3::from(r.balance_beta.unwrap());
            assert!(Vector3::from(r.momentum).norm() < 1e-14, "{carrier:?}");
            assert!(Vector3::from(r.codazzi_residual).norm() < 1e-14);
            assert_eq!(r.shear_correction_norm, 0.0);
            assert!(r.iterations >= 1 && r.iterations <= 6, "{}", r.iterations);
            // The carrier counter-streams along -beta_c.
            let cosine = -beta.dot(&Vector3::from(beta_c)) / (beta.norm() * 3.741_657e-4);
            assert!((cosine - 1.0).abs() < 1e-6, "{carrier:?}: {cosine}");
            assert_eq!(data.cdm_beta, beta_c);
            match carrier {
                Carrier::Plasma => {
                    assert_eq!(data.photon.beta, data.baryon_beta);
                    // (4/3) rho_gamma + rho_b against rho_c at leading order.
                    let share = 0.97 * 0.5 * 4.0 / 3.0 + 0.03 * 0.157;
                    let expected = 0.03 * 0.843 * 3.741_657e-4 / share;
                    assert!((beta.norm() / expected - 1.0).abs() < 1e-6);
                }
                Carrier::Photon => assert_eq!(data.baryon_beta, [0.; 3]),
                Carrier::Neutrino => assert_eq!(data.photon.beta, [0.; 3]),
                Carrier::Baryon => assert!(beta.norm() > 1e-3),
                Carrier::Cdm => unreachable!(),
            }
        }
        // An explicit shear with L(Sigma) != 0: the carrier supplies that flux.
        let (n, a) = canonical_algebra("V", 0.2, &M::identity()).unwrap();
        let explicit = InitialSpec {
            n,
            a,
            shear: ShearSpec::Explicit(rows6(&[2e-3, -1e-3, -1e-3, 1.5e-3, 0., 0.])),
            cdm_beta: [0.; 3],
            closure: Closure::Balance(Carrier::Cdm),
            neutrino_regular: false,
            ..spec.clone()
        };
        let data = explicit.resolve(&c).unwrap();
        let l = Vector3::from(codazzi_map(&data.lie.shear, &data.lie.n, &data.lie.a));
        assert!(l.norm() > 1e-4);
        assert!((l - Vector3::from(data.report.momentum)).norm() < 1e-15);
        assert!(Vector3::from(data.cdm_beta).norm() > 1e-3);
        // No energy share, no carrier; a solved velocity cannot also be given.
        let mut empty = composition(&[]);
        empty.dust_fraction = 0.0;
        let photons_only = InitialSpec {
            cdm_beta: [0.; 3],
            closure: Closure::Balance(Carrier::Cdm),
            ..spec.clone()
        };
        assert!(photons_only
            .resolve(&empty)
            .unwrap_err()
            .contains("no energy share"));
        assert!(InitialSpec::parse(
            "n 0 0 0 0 0 0\na 0 0 0\nshear regular\ncdm-beta 1e-4 0 0\ncodazzi balance cdm\n"
        )
        .is_err());
        let parsed = InitialSpec::parse(
            "n 0 0 0 0 0 0\na 0 0 0\nshear regular\ncdm-beta 1e-4 0 0\ncodazzi balance plasma\n",
        )
        .unwrap();
        assert_eq!(parsed.closure, Closure::Balance(Carrier::Plasma));
        assert_eq!(parsed.closure.name(), "balance plasma");
    }

    #[test]
    fn screens_evaluate_boosts_quadrupoles_and_real_modes() {
        let s = Screen {
            quadrupole: rows6(&[0.01, -0.004, -0.006, 0.002, 0., 0.001]),
            beta: [0.1, 0., 0.],
            modes: vec![(3, 0, [0.02, 0.0]), (2, 1, [0.01, -0.03])],
        };
        s.validate().unwrap();
        let theta = s.evaluator();
        let e = [0.6, 0.0, 0.8];
        let gamma = 1.0 / (1.0_f64 - 0.01).sqrt();
        let quad = -(0.01 * 0.36 - 0.006 * 0.64);
        let boost = -(gamma * (1.0 - 0.06)).ln();
        let y30 = 0.25 * (7.0 / std::f64::consts::PI).sqrt() * (5.0 * 0.512 - 3.0 * 0.8);
        // Y_21 = -sqrt(15/8pi) sin cos e^{i phi}; real field 2 Re(c Y).
        let y21 = -(15.0 / (8.0 * std::f64::consts::PI)).sqrt() * 0.6 * 0.8;
        let expected = quad + boost + 0.02 * y30 + 2.0 * 0.01 * y21;
        assert!(
            (theta(e) - expected).abs() < 1e-14,
            "{} vs {expected}",
            theta(e)
        );
        assert!(Screen {
            modes: vec![(0, 0, [0.1, 0.0])],
            ..Screen::default()
        }
        .validate()
        .is_err());
        assert!(Screen {
            beta: [1.0, 0., 0.],
            ..Screen::default()
        }
        .validate()
        .is_err());
        assert!(Screen::default().is_isotropic() && !s.is_isotropic());
    }

    #[test]
    fn parser_reads_the_contract_and_rejects_inconsistent_rows() {
        let text = "# bass.initial/1\nn 0 0.012 0.008 0 0 0\na 0 0 0\nshear regular\nshear-extra 1e-9 -1e-9 0 0 0 0\nneutrino-mode 3 1 1e-6 2e-6\nbaryon-beta 1e-4 0 0\ncdm-beta -1.8e-5 0 0\ncodazzi shear\n";
        let spec = InitialSpec::parse(text).unwrap();
        assert_eq!(spec.n, rows6(&[0., 0.012, 0.008, 0., 0., 0.]));
        assert!(spec.neutrino_regular && spec.closure == Closure::Shear);
        assert_eq!(
            spec.shear,
            ShearSpec::Regular {
                extra: rows6(&[1e-9, -1e-9, 0., 0., 0., 0.])
            }
        );
        assert_eq!(spec.neutrino.modes, vec![(3, 1, [1e-6, 2e-6])]);
        assert_eq!(spec.baryon_beta, [1e-4, 0., 0.]);
        assert_eq!(spec.cdm_beta, [-1.8e-5, 0., 0.]);
        for bad in [
            "n 0 0 0 0 0 0\na 0 0 0\n",
            "n 0 0 0 0 0 0\na 0 0 0\nshear 0 0 0 0 0 0\nshear-extra 0 0 0 0 0 0\n",
            "n 0 0 0 0 0 0\na 0 0 0\nshear 0 0 0 0 0 0\nneutrino-quadrupole regular\n",
            "n 0 0 0 0 0 0\na 0 0 0\nshear regular\nshear regular\n",
            "n 0 0 0 0 0 0\na 0 0 0\nshear regular\ntilt 1 2 3\n",
            "n 0 0 0 0 0\na 0 0 0\nshear regular\n",
            "n 0 0 0 0 0 0\na 0 0 0\nshear regular\ncodazzi maybe\n",
            "n 0 0 0 0 0 0\na 0 0 0\nshear regular\nphoton-beta 0 0 0\nphoton-beta 0 0 0\n",
        ] {
            assert!(InitialSpec::parse(bad).is_err(), "{bad}");
        }
        let explicit = InitialSpec::parse("n 0 0 0 0 0 0\na 0 0 0\nshear 0 0 0 0 0 0\n").unwrap();
        assert!(!explicit.neutrino_regular && explicit.closure == Closure::Check);
        // The geometry rows of final_state.txt (`key=values`) parse to the same data;
        // its other keys are still rejected.
        let pasted = InitialSpec::parse(
            "n=0e0 1.2e-2 8e-3 0 0 0\na=0 0 0\nshear=1e-9 -1e-9 0 0 0 0\n",
        )
        .unwrap();
        let spaced =
            InitialSpec::parse("n 0 0.012 0.008 0 0 0\na 0 0 0\nshear 1e-9 -1e-9 0 0 0 0\n")
                .unwrap();
        assert_eq!(pasted.n, spaced.n);
        assert_eq!(pasted.shear, spaced.shear);
        assert!(InitialSpec::parse("n=0 0 0 0 0 0\na=0 0 0\nshear=regular\neta=1.0\n").is_err());
        let none = InitialSpec::parse(
            "n 0 0.1 0.2 0 0 0\na 0 0 0\nshear regular\nneutrino-quadrupole none\n",
        )
        .unwrap();
        assert!(!none.neutrino_regular);
    }
}
