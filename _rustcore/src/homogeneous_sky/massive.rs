//! R153: massive collisionless species on any Bianchi algebra (THEORY D4).
//!
//! A homogeneous Vlasov gas is carried by Lagrangian particles: momenta
//! y = p/T_i on a generalized Gauss-Laguerre rule for the Fermi-Dirac weight
//! y^2/(e^y + 1), directions on the Gauss-Legendre grid. In Hubble-normalized
//! frame data on the e-fold clock each particle obeys the universal law
//!
//!   (ln p)' = -1 - e.Sigma.e,
//!   e'      = -(Sigma e - (e.Sigma.e) e) + (R + v A x e + v N e) x e,
//!   (ln W)' = -3 + 2 v A.e,        v = p/E, E = sqrt(m^2 + p^2),
//!
//! (the cold-stream law of `kinetic::tilted_dust` for every momentum; v = 1 is
//! the photon law). f is constant along the flow, W = f d^3p. The isotropic
//! parts -1 and -3 are carried exactly by the clock; only the anisotropic
//! increments are integrated, so a weak anisotropy keeps full relative precision.
//!
//! Moments are plain sums: rho = sum W E, q = sum W p e, P = sum W p v e e^T.
//! No closure, no fluid limit and no small-anisotropy expansion is used. The
//! species is collisionless and enters the solver only through these moments.
use super::{M, V};
use crate::kinetic::lie_history::RayNode;
use crate::kinetic::sphere::SphereGrid;
use nalgebra::{DMatrix, SymmetricEigen};

/// One massive species of the mixture.
#[derive(Clone, Debug, PartialEq)]
pub struct MassiveOptions {
    /// Share of the initial non-dust (radiation-like) energy carried by the
    /// species, evaluated with its actual initial energy including rest mass.
    pub fraction: f64,
    /// Rest mass over the initial temperature of the species, m/T_i.
    pub mass_over_temperature: f64,
    /// Momentum nodes of the Fermi-Dirac rule.
    pub n_momentum: usize,
    /// Direction grid (Gauss-Legendre in mu, uniform in phi).
    pub n_mu: usize,
    pub n_phi: usize,
}

impl MassiveOptions {
    pub fn validate(&self) -> Result<(), String> {
        if !(self.fraction.is_finite() && self.fraction > 0.0 && self.fraction < 1.0)
            || !(self.mass_over_temperature.is_finite() && self.mass_over_temperature >= 0.0)
            || !(2..=64).contains(&self.n_momentum)
            || self.n_mu < 2
            || self.n_phi < 4
        {
            return Err("massive species needs 0 < fraction < 1, m/T >= 0, 2..=64 momentum nodes and an angular grid of at least 2 x 4".into());
        }
        Ok(())
    }
}

/// Nodes and weights of sum_k g_k phi(y_k) ~ int_0^inf y^2 phi(y) / (e^y + 1) dy
/// (Golub-Welsch for the Laguerre weight y^2 e^-y, times 1/(1 + e^-y)).
/// Measured relative error of the massless energy integral: 4e-6 (n = 8),
/// 5e-8 (16), 2e-11 (32); a mildly relativistic integrand sqrt(y^2 + 0.09)
/// converges more slowly (1e-6 at 16, 8e-8 at 32).
pub fn fermi_dirac_rule(n: usize) -> Result<(Vec<f64>, Vec<f64>), String> {
    if !(2..=64).contains(&n) {
        return Err("Fermi-Dirac rule supports 2..=64 nodes".into());
    }
    let alpha = 2.0;
    let mut jacobi = DMatrix::<f64>::zeros(n, n);
    for i in 0..n {
        jacobi[(i, i)] = 2.0 * i as f64 + alpha + 1.0;
        if i > 0 {
            let b = (i as f64 * (i as f64 + alpha)).sqrt();
            jacobi[(i, i - 1)] = b;
            jacobi[(i - 1, i)] = b;
        }
    }
    let eig = SymmetricEigen::new(jacobi);
    let mut rule: Vec<(f64, f64)> = (0..n)
        .map(|k| {
            let y = eig.eigenvalues[k];
            // Gamma(alpha + 1) = 2 times the squared first eigenvector component.
            let w = 2.0 * eig.eigenvectors[(0, k)].powi(2);
            (y, w / (1.0 + (-y).exp()))
        })
        .collect();
    rule.sort_by(|a, b| a.0.total_cmp(&b.0));
    if rule
        .iter()
        .any(|(y, w)| !(y.is_finite() && *y > 0.0 && w.is_finite() && *w >= 0.0))
    {
        return Err("Fermi-Dirac rule failed".into());
    }
    Ok(rule.into_iter().unzip())
}

#[derive(Clone, Debug)]
struct Particle {
    e: V,
    /// Anisotropic part of ln(p/p_initial) (the isotropic part is -eta).
    shift: f64,
    /// Anisotropic part of ln(W/W_initial) (the isotropic part is -3 eta).
    area: f64,
    /// Initial momentum y = p/T_i and normalized initial weight.
    y: f64,
    w0: f64,
}

/// Normal-frame moments in the fixed energy units of the solver
/// (energy density over 3 H_emit^2).
#[derive(Clone, Debug, PartialEq)]
pub struct MassiveMoments {
    pub number: f64,
    pub energy: f64,
    /// q / E.
    pub flux: [f64; 3],
    /// P / E; its trace is 3 w, between 0 (cold) and 1 (massless).
    pub pressure: [[f64; 3]; 3],
    /// Number flux over number density.
    pub drift: [f64; 3],
}

#[derive(Clone, Debug)]
pub struct MassiveSpecies {
    mu: f64,
    particles: Vec<Particle>,
    /// e-folds since the initial slice.
    eta: f64,
    /// Largest |e| - 1 met before a renormalization (diagnostic).
    pub max_direction_drift: f64,
}

#[derive(Clone, Copy)]
struct Coefficients {
    s: M,
    n: M,
    a: V,
    r: V,
}

impl Coefficients {
    fn from_node(node: &RayNode) -> Result<Self, String> {
        let m = |rows: [[f64; 3]; 3]| M::from_fn(|i, j| rows[i][j]);
        let c = Self {
            s: m(node.shear),
            n: m(node.n),
            a: node.a.into(),
            r: node.rotation.into(),
        };
        if !c
            .s
            .iter()
            .chain(c.n.iter())
            .chain(c.a.iter())
            .chain(c.r.iter())
            .all(|x| x.is_finite())
            || (c.n - c.n.transpose()).norm() > 1e-10 * (1. + c.n.norm())
            || (c.s - c.s.transpose()).norm() > 1e-10 * (1. + c.s.norm())
            || c.s.trace().abs() > 1e-10 * (1. + c.s.norm())
        {
            return Err(
                "massive species requires finite symmetric N and trace-free symmetric shear".into(),
            );
        }
        Ok(c)
    }
    fn lerp(&self, right: &Self, t: f64) -> Self {
        Self {
            s: self.s + (right.s - self.s) * t,
            n: self.n + (right.n - self.n) * t,
            a: self.a + (right.a - self.a) * t,
            r: self.r + (right.r - self.r) * t,
        }
    }
    fn norm_bound(&self) -> f64 {
        self.s.norm() + self.a.norm() + self.n.norm() + self.r.norm()
    }
    /// (e', anisotropic (ln p)', anisotropic (ln W)') at speed v.
    fn rates(&self, e: &V, v: f64) -> (V, f64, f64) {
        let se = self.s * e;
        let ese = e.dot(&se);
        let omega = self.r + (self.a.cross(e) + self.n * e) * v;
        (
            -(se - e * ese) + omega.cross(e),
            -ese,
            2.0 * v * self.a.dot(e),
        )
    }
}

impl MassiveSpecies {
    /// Fermi-Dirac gas f0(p e^{-Theta(e)} / T_i) of total initial normal-frame
    /// energy `energy` (solver units). `screen` is the temperature screen Theta on
    /// propagation directions; zero gives an isotropic gas at rest.
    pub fn new(
        options: &MassiveOptions,
        energy: f64,
        screen: &dyn Fn([f64; 3]) -> f64,
    ) -> Result<Self, String> {
        options.validate()?;
        if !(energy.is_finite() && energy > 0.0) {
            return Err("massive species needs finite positive initial energy".into());
        }
        let (nodes, weights) = fermi_dirac_rule(options.n_momentum)?;
        let grid = SphereGrid::new(options.n_mu, options.n_phi);
        let mut particles = Vec::with_capacity(nodes.len() * grid.len());
        for j in 0..grid.len() {
            let e = V::new(grid.ehat[3 * j], grid.ehat[3 * j + 1], grid.ehat[3 * j + 2]);
            let theta = screen(e.into());
            if !theta.is_finite() {
                return Err("non-finite initial temperature screen".into());
            }
            for (y, g) in nodes.iter().zip(&weights) {
                particles.push(Particle {
                    e,
                    shift: theta,
                    area: 3.0 * theta,
                    y: *y,
                    w0: g * grid.w[j],
                });
            }
        }
        let mut species = Self {
            mu: options.mass_over_temperature,
            particles,
            eta: 0.0,
            max_direction_drift: 0.0,
        };
        let raw = species.moments()?.energy;
        for p in &mut species.particles {
            p.w0 *= energy / raw;
        }
        Ok(species)
    }

    pub fn mass_over_temperature(&self) -> f64 {
        self.mu
    }
    pub fn len(&self) -> usize {
        self.particles.len()
    }
    pub fn is_empty(&self) -> bool {
        self.particles.is_empty()
    }

    /// Advance all particles across [left.eta, right.eta] with RK4 substeps on
    /// linearly interpolated frame data (second order in the step, like the
    /// photon and stream transports that share these nodes).
    pub fn advance(&self, left: &RayNode, right: &RayNode) -> Result<Self, String> {
        let dt = right.eta - left.eta;
        let c0 = Coefficients::from_node(left)?;
        let c1 = Coefficients::from_node(right)?;
        let bound = dt.abs() * c0.norm_bound().max(c1.norm_bound());
        if !dt.is_finite() || !bound.is_finite() || bound > 20000. {
            return Err("nonfinite or underresolved massive-species interval".into());
        }
        let count = (bound / 0.2).ceil().max(1.) as usize;
        let h = dt / count as f64;
        let mut out = self.clone();
        let mu = self.mu;
        let speed = |y: f64, eta: f64, shift: f64| {
            if mu == 0.0 {
                1.0
            } else {
                let p = y * (shift - eta).exp();
                p / mu.hypot(p)
            }
        };
        for k in 0..count {
            let start = c0.lerp(&c1, k as f64 / count as f64);
            let mid = c0.lerp(&c1, (k as f64 + 0.5) / count as f64);
            let end = c0.lerp(&c1, (k as f64 + 1.0) / count as f64);
            let t0 = self.eta + h * k as f64;
            for p in &mut out.particles {
                let (e0, s0, w0) = (p.e, p.shift, p.area);
                let (de1, ds1, dw1) = start.rates(&e0, speed(p.y, t0, s0));
                let e2 = e0 + de1 * (0.5 * h);
                let (de2, ds2, dw2) = mid.rates(&e2, speed(p.y, t0 + 0.5 * h, s0 + 0.5 * h * ds1));
                let e3 = e0 + de2 * (0.5 * h);
                let (de3, ds3, dw3) = mid.rates(&e3, speed(p.y, t0 + 0.5 * h, s0 + 0.5 * h * ds2));
                let e4 = e0 + de3 * h;
                let (de4, ds4, dw4) = end.rates(&e4, speed(p.y, t0 + h, s0 + h * ds3));
                let e = e0 + (de1 + (de2 + de3) * 2.0 + de4) * (h / 6.0);
                let norm = e.norm();
                out.max_direction_drift = out.max_direction_drift.max((norm - 1.0).abs());
                p.e = e / norm;
                p.shift = s0 + (ds1 + 2.0 * (ds2 + ds3) + ds4) * (h / 6.0);
                p.area = w0 + (dw1 + 2.0 * (dw2 + dw3) + dw4) * (h / 6.0);
                if !(p.e.iter().all(|x| x.is_finite()) && p.shift.is_finite() && p.area.is_finite())
                {
                    return Err("massive-species step produced a nonfinite particle".into());
                }
            }
        }
        out.eta = self.eta + dt;
        Ok(out)
    }

    /// (number, energy, q, J, P) as absolute sums in solver units.
    fn sums(&self) -> (f64, f64, V, V, M) {
        let (mut number, mut energy) = (0.0, 0.0);
        let mut flux = V::zeros();
        let mut drift = V::zeros();
        let mut pressure = M::zeros();
        for p in &self.particles {
            let w = p.w0 * (p.area - 3.0 * self.eta).exp();
            let mom = p.y * (p.shift - self.eta).exp();
            let e = self.mu.hypot(mom);
            let v = if self.mu == 0.0 { 1.0 } else { mom / e };
            number += w;
            energy += w * e;
            flux += p.e * (w * mom);
            drift += p.e * (w * v);
            pressure += p.e * p.e.transpose() * (w * mom * v);
        }
        (number, energy, flux, drift, pressure)
    }

    pub fn moments(&self) -> Result<MassiveMoments, String> {
        let (number, energy, flux, drift, pressure) = self.sums();
        if !(energy.is_finite() && energy > 0.0 && number.is_finite() && number > 0.0) {
            return Err("invalid massive-species integral".into());
        }
        Ok(MassiveMoments {
            number,
            energy,
            flux: (flux / energy).into(),
            pressure: std::array::from_fn(|i| std::array::from_fn(|j| pressure[(i, j)] / energy)),
            drift: (drift / number).into(),
        })
    }

    /// Right-hand sides of the exact moment balances (THEORY D4.3) evaluated from
    /// the particles on the frame data of `node`: (n', rho', q'). A diagnostic of
    /// the transport, independent of the particle integrator.
    pub fn balance(&self, node: &RayNode) -> Result<(f64, f64, [f64; 3]), String> {
        let c = Coefficients::from_node(node)?;
        let (number, rho, q, j, p_tensor) = self.sums();
        let np = c.n * p_tensor;
        let axial = V::new(
            np[(1, 2)] - np[(2, 1)],
            np[(2, 0)] - np[(0, 2)],
            np[(0, 1)] - np[(1, 0)],
        );
        let dn = -3.0 * number + 2.0 * c.a.dot(&j);
        let drho = -3.0 * rho - p_tensor.trace() - (c.s * p_tensor).trace() + 2.0 * c.a.dot(&q);
        let dq = -4.0 * q - c.s * q + c.r.cross(&q) + 3.0 * (p_tensor * c.a)
            - c.a * p_tensor.trace()
            + axial;
        Ok((dn, drho, dq.into()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kinetic::characteristics::{char_rhs_p, Background};
    use crate::kinetic::tilted_dust::Dust;

    fn options(mu: f64, ny: usize) -> MassiveOptions {
        MassiveOptions {
            fraction: 0.1,
            mass_over_temperature: mu,
            n_momentum: ny,
            n_mu: 8,
            n_phi: 16,
        }
    }

    fn class_b_node(eta: f64) -> RayNode {
        RayNode {
            eta,
            shear: [
                [0.11, 0.03, -0.02],
                [0.03, -0.07, 0.05],
                [-0.02, 0.05, -0.04],
            ],
            n: [[0., 0., 0.], [0., 0.31, 0.09], [0., 0.09, -0.22]],
            a: [0.17, 0., 0.],
            rotation: [0.02, -0.03, 0.05],
            ..Default::default()
        }
    }

    #[test]
    fn fermi_dirac_rule_reproduces_known_integrals() {
        let zeta3 = 1.202_056_903_159_594_2_f64;
        let pi = std::f64::consts::PI;
        for (n, gate) in [(8, 3e-5), (16, 1e-7), (32, 5e-11)] {
            let (y, g) = fermi_dirac_rule(n).unwrap();
            let number: f64 = g.iter().sum();
            let energy: f64 = y.iter().zip(&g).map(|(y, g)| y * g).sum();
            let err = (number / (1.5 * zeta3) - 1.0)
                .abs()
                .max((energy / (7.0 * pi.powi(4) / 120.0) - 1.0).abs());
            println!("V6 Fermi-Dirac rule n = {n}: relative error {err:e}");
            assert!(err < gate, "n {n}: {err:e}");
        }
        // A massive energy integrand converges as well (reference n = 64).
        let integral = |n: usize, mu: f64| {
            let (y, g) = fermi_dirac_rule(n).unwrap();
            y.iter().zip(&g).map(|(y, g)| g * mu.hypot(*y)).sum::<f64>()
        };
        for mu in [0.3, 3.0, 30.0] {
            let reference = integral(64, mu);
            assert!((integral(16, mu) / reference - 1.0).abs() < 2e-6, "mu {mu}");
            assert!((integral(32, mu) / reference - 1.0).abs() < 1e-7, "mu {mu}");
        }
        assert!(fermi_dirac_rule(1).is_err() && fermi_dirac_rule(65).is_err());
    }

    #[test]
    fn particle_law_equals_the_legacy_geodesic_kernel() {
        // char_rhs_p is the Q2 kernel validated against coordinate geodesics.
        let node = class_b_node(0.);
        let c = Coefficients::from_node(&node).unwrap();
        let pack = |m: [[f64; 3]; 3]| [m[0][0], m[1][1], m[2][2], m[0][1], m[0][2], m[1][2]];
        let bg = Background {
            h: 1.,
            sigma: pack(node.shear),
            rot: node.rotation,
            n: pack(node.n),
            a: node.a,
        };
        for (mass, p) in [
            (0.0, [0.3, -0.7, 0.5]),
            (0.8, [0.3, -0.7, 0.5]),
            (25.0, [-0.2, 0.1, 0.9]),
        ] {
            let pv = V::from(p);
            let mom = pv.norm();
            let e = pv / mom;
            let v = if mass == 0.0 {
                1.0
            } else {
                mom / f64::hypot(mass, mom)
            };
            let (de, ds, _) = c.rates(&e, v);
            let mine = e * (mom * (-1.0 + ds)) + de * mom;
            let legacy = V::from(char_rhs_p(&p, mass, &bg));
            assert!((mine - legacy).norm() < 4e-16 * (1.0 + mom), "mass {mass}");
        }
    }

    #[test]
    fn flrw_gas_redshifts_exactly_and_interpolates_between_radiation_and_dust() {
        let flat = |eta: f64| RayNode {
            eta,
            ..Default::default()
        };
        for mu in [0.0, 2.0, 400.0] {
            let s = MassiveSpecies::new(&options(mu, 16), 1.0, &|_| 0.0).unwrap();
            let later = s.advance(&flat(0.), &flat(1.3)).unwrap();
            let m = later.moments().unwrap();
            // Independent quadrature of rho(a) with the same rule.
            let (y, g) = fermi_dirac_rule(16).unwrap();
            let rho = |a: f64| -> f64 {
                y.iter()
                    .zip(&g)
                    .map(|(y, g)| g * f64::hypot(mu, y / a))
                    .sum::<f64>()
                    / a.powi(3)
            };
            let a = 1.3_f64.exp();
            let gap = (m.energy * rho(1.0) / rho(a) - 1.0).abs();
            println!("V6 FLRW redshift mu = {mu}: relative gap {gap:e}");
            assert!(gap < 1e-13, "mu {mu}: {gap:e}");
            assert!(m.flux.iter().all(|x| x.abs() < 1e-15));
            let w = (m.pressure[0][0] + m.pressure[1][1] + m.pressure[2][2]) / 3.0;
            assert!(w > -1e-15 && w <= 1.0 / 3.0 + 1e-15);
            if mu == 0.0 {
                assert!((w - 1.0 / 3.0).abs() < 1e-15);
                assert!((m.energy - (-4.0 * 1.3_f64).exp()).abs() < 1e-15);
            }
            if mu == 400.0 {
                assert!(w < 1e-4);
            }
            assert!(later.max_direction_drift < 4e-16);
        }
    }

    #[test]
    fn cold_limit_follows_a_dust_stream() {
        // A single particle with the momentum of a stream obeys the stream law;
        // the stream uses an integrating-factor midpoint, so the two integrators
        // agree at second order in the step.
        let beta = [0.012, -0.007, 0.004];
        let gamma = 1.0 / (1.0 - beta.iter().map(|b| b * b).sum::<f64>()).sqrt();
        let mut stream = Dust::coflow(1.0, [0.0; 3]).unwrap();
        stream.streams[0].p = beta.map(|b| gamma * b);
        let mu = 1.0;
        let p0 = V::from(stream.streams[0].p) * mu;
        let species = MassiveSpecies {
            mu,
            particles: vec![Particle {
                e: p0 / p0.norm(),
                shift: 0.0,
                area: 0.0,
                y: p0.norm(),
                w0: 1.0,
            }],
            eta: 0.0,
            max_direction_drift: 0.0,
        };
        let run = |n: usize| {
            let mut d = stream.clone();
            let mut m = species.clone();
            for i in 0..n {
                let (l, r) = (
                    class_b_node(0.4 * i as f64 / n as f64),
                    class_b_node(0.4 * (i + 1) as f64 / n as f64),
                );
                d = d.advance(&l, &r).unwrap();
                m = m.advance(&l, &r).unwrap();
            }
            let q = &m.particles[0];
            let pm = q.e * (q.y * (q.shift - m.eta).exp()) / mu;
            let ps = V::from(d.streams[0].p);
            let number = (q.area - 3.0 * m.eta) - d.streams[0].log_number_ratio;
            ((pm - ps).norm() / ps.norm(), number.abs())
        };
        let (g4, n4) = run(4);
        let (g8, n8) = run(8);
        println!("V6 cold limit: momentum gap {g4:e} -> {g8:e}, log-number gap {n4:e} -> {n8:e}");
        assert!(g4 < 1e-4 && g8 < 0.3 * g4 + 1e-13 && n8 < 0.3 * n4 + 1e-13);
    }

    #[test]
    fn moment_balances_hold_along_the_transport() {
        // Centered differences of the transported moments against the exact
        // balance right-hand sides (THEORY D4.3) on constant frame data.
        let node = class_b_node(0.);
        for mu in [0.0, 1.5, 40.0] {
            let s0 =
                MassiveSpecies::new(&options(mu, 12), 1.0, &|e| 0.02 * e[0] - 0.03 * e[1] * e[2])
                    .unwrap();
            let mut gaps = Vec::new();
            for h in [2e-3, 1e-3] {
                let at = |eta: f64| RayNode {
                    eta,
                    ..node.clone()
                };
                let mid = s0.advance(&at(0.), &at(h)).unwrap();
                let end = mid.advance(&at(h), &at(2.0 * h)).unwrap();
                let (m0, m2) = (s0.moments().unwrap(), end.moments().unwrap());
                let (dn, drho, dq) = mid.balance(&at(h)).unwrap();
                let fd_n = (m2.number - m0.number) / (2.0 * h);
                let fd_rho = (m2.energy - m0.energy) / (2.0 * h);
                let fd_q: [f64; 3] = std::array::from_fn(|i| {
                    (m2.energy * m2.flux[i] - m0.energy * m0.flux[i]) / (2.0 * h)
                });
                let gap = ((fd_n - dn) / dn)
                    .abs()
                    .max(((fd_rho - drho) / drho).abs())
                    .max((0..3).map(|i| (fd_q[i] - dq[i]).abs()).fold(0.0, f64::max) / drho.abs());
                gaps.push(gap);
            }
            println!(
                "V6 moment balance mu = {mu}: {:e} -> {:e}",
                gaps[0], gaps[1]
            );
            // Centered differences: second order.
            assert!(gaps[1] < 0.3 * gaps[0] + 1e-11 && gaps[1] < 1e-4, "mu {mu}");
        }
    }

    #[test]
    fn options_fail_closed() {
        let mut o = options(1.0, 8);
        o.fraction = 0.0;
        assert!(o.validate().is_err());
        assert!(options(-1.0, 8).validate().is_err());
        assert!(options(1.0, 1).validate().is_err());
        assert!(MassiveSpecies::new(&options(1.0, 8), 0.0, &|_| 0.0).is_err());
        assert!(MassiveSpecies::new(&options(1.0, 8), 1.0, &|_| f64::NAN).is_err());
    }
}
