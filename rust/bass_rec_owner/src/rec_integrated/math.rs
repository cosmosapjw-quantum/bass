//! Small deterministic numerical primitives; no BLAS, Python, FFI, or donor runtime.
use std::ops::{Add, Div, Mul, Neg, Sub};
pub const KB: f64 = 8.617333262145179e-5;
pub const C: f64 = 299792458.;
pub const H: f64 = 6.62607015e-34;
pub const EV: f64 = 1.602176634e-19;
pub const HBAR: f64 = 1.0545718176461565e-34;
pub const KB_J: f64 = 1.380649e-23;
pub const PI: f64 = std::f64::consts::PI;
pub fn sum(x: impl IntoIterator<Item = f64>) -> f64 {
    let (mut a, mut c) = (0., 0.);
    for v in x {
        let y = v - c;
        let t = a + y;
        c = (t - a) - y;
        a = t;
    }
    a
}
#[derive(Clone, Copy, Debug, Default)]
pub struct Dd(pub f64, pub f64);
impl Dd {
    pub fn v(self) -> f64 {
        self.0 + self.1
    }
    fn norm(a: f64, b: f64) -> Self {
        let s = a + b;
        let z = s - a;
        Self(s, (a - (s - z)) + (b - z))
    }
}
impl From<f64> for Dd {
    fn from(v: f64) -> Self {
        Self(v, 0.)
    }
}
impl Add for Dd {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        let s = self.0 + b.0;
        let z = s - self.0;
        let e = (self.0 - (s - z)) + (b.0 - z);
        Self::norm(s, e + self.1 + b.1)
    }
}
impl Neg for Dd {
    type Output = Self;
    fn neg(self) -> Self {
        Self(-self.0, -self.1)
    }
}
impl Sub for Dd {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        self + (-b)
    }
}
impl Mul for Dd {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let p = self.0 * b.0;
        Self::norm(
            p,
            self.0.mul_add(b.0, -p) + self.0 * b.1 + self.1 * b.0 + self.1 * b.1,
        )
    }
}
impl Div for Dd {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        let q = self.0 / b.0;
        let r = self - b * Dd::from(q);
        let q2 = r.0 / b.0;
        let r2 = r - b * Dd::from(q2);
        Dd::from(q) + Dd::from(q2) + Dd::from(r2.0 / b.0)
    }
}
#[derive(Clone, Copy, Debug, Default)]
pub struct Cd(pub Dd, pub Dd);
impl Cd {
    pub fn new(a: f64, b: f64) -> Self {
        Self(a.into(), b.into())
    }
    pub fn real(a: Dd) -> Self {
        Self(a, 0.0.into())
    }
    pub fn pow(self, n: usize) -> Self {
        let mut q = Self::new(1., 0.);
        for _ in 0..n {
            q = q * self;
        }
        q
    }
}
impl Add for Cd {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self(self.0 + b.0, self.1 + b.1)
    }
}
impl Sub for Cd {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self(self.0 - b.0, self.1 - b.1)
    }
}
impl Mul for Cd {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self(self.0 * b.0 - self.1 * b.1, self.0 * b.1 + self.1 * b.0)
    }
}
impl Div for Cd {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        let d = b.0 * b.0 + b.1 * b.1;
        Self(
            (self.0 * b.0 + self.1 * b.1) / d,
            (self.1 * b.0 - self.0 * b.1) / d,
        )
    }
}
pub fn lnfac(n: usize) -> f64 {
    (2..=n).map(|i| (i as f64).ln()).sum()
}
pub fn lag(n: usize, a: usize, x: f64) -> f64 {
    if n == 0 {
        return 1.;
    }
    let (mut p, mut q) = (1., 1. + a as f64 - x);
    for k in 2..=n {
        let r = ((2 * k - 1 + a) as f64 - x) * q - (k - 1 + a) as f64 * p;
        p = q;
        q = r / k as f64;
    }
    q
}
pub fn gauss(n: usize) -> Vec<(f64, f64)> {
    let mut a = vec![(0., 0.); n];
    for i in 0..n.div_ceil(2) {
        let mut z = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut dp = 0.;
        for _ in 0..80 {
            let (mut p, mut q) = (1., 0.);
            for j in 1..=n {
                let old = q;
                q = p;
                p = ((2 * j - 1) as f64 * z * q - (j - 1) as f64 * old) / j as f64;
            }
            dp = n as f64 * (z * p - q) / (z * z - 1.);
            let dz = p / dp;
            z -= dz;
            if dz.abs() < 2e-15 {
                break;
            }
        }
        let w = 2. / ((1. - z * z) * dp * dp);
        a[i] = (-z, w);
        a[n - 1 - i] = (z, w);
    }
    a
}
pub fn read_f64(bytes: &[u8]) -> Vec<f64> {
    assert_eq!(bytes.len() % 8, 0);
    bytes
        .chunks_exact(8)
        .map(|a| f64::from_le_bytes(a.try_into().unwrap()))
        .collect()
}
pub fn laguerre(n: usize) -> Vec<(f64, f64)> {
    let a = match n {
        64 => include_bytes!("../../data/rec_integrated/lag64.bin").as_slice(),
        128 => include_bytes!("../../data/rec_integrated/lag128.bin").as_slice(),
        192 => include_bytes!("../../data/rec_integrated/lag192.bin").as_slice(),
        _ => panic!("unsupported quadrature"),
    };
    read_f64(a).chunks_exact(2).map(|v| (v[0], v[1])).collect()
}
#[derive(Clone)]
pub struct Lu {
    n: usize,
    a: Vec<f64>,
    p: Vec<usize>,
    sc: Vec<f64>,
}
impl Lu {
    pub fn new(mut a: Vec<f64>, n: usize) -> Result<Self, String> {
        if n == 0 || a.len() != n * n || a.iter().any(|x| !x.is_finite()) {
            return Err("LU shape/domain".into());
        }
        let sc: Vec<_> = a
            .chunks_exact(n)
            .map(|r| r.iter().fold(0_f64, |v, x| v.max(x.abs())))
            .collect();
        if sc.iter().any(|x| *x == 0.) {
            return Err("zero row".into());
        }
        for i in 0..n {
            for j in 0..n {
                a[i * n + j] /= sc[i];
            }
        }
        let mut p = vec![0; n];
        for k in 0..n {
            let mut i = k;
            for j in k + 1..n {
                if a[j * n + k].abs() > a[i * n + k].abs() {
                    i = j
                }
            }
            p[k] = i;
            if a[i * n + k].abs() < 1e-18 {
                return Err(format!("LU pivot {k}"));
            }
            if i != k {
                for j in 0..n {
                    a.swap(k * n + j, i * n + j);
                }
            }
            let piv = a[k * n + k];
            let (left, right) = a.split_at_mut((k + 1) * n);
            let row = &left[k * n..(k + 1) * n];
            for r in right.chunks_exact_mut(n) {
                let f = r[k] / piv;
                r[k] = f;
                for j in k + 1..n {
                    r[j] -= f * row[j];
                }
            }
        }
        Ok(Self { n, a, p, sc })
    }
    pub fn solve(&self, b: &[f64]) -> Vec<f64> {
        let n = self.n;
        assert_eq!(b.len(), n);
        let mut x: Vec<_> = b.iter().zip(&self.sc).map(|(b, s)| b / s).collect();
        for k in 0..n {
            x.swap(k, self.p[k]);
        }
        for k in 0..n {
            for j in 0..k {
                x[k] -= self.a[k * n + j] * x[j]
            }
        }
        for k in (0..n).rev() {
            for j in k + 1..n {
                x[k] -= self.a[k * n + j] * x[j]
            }
            x[k] /= self.a[k * n + k]
        }
        x
    }
    pub fn transpose(&self, b: &[f64]) -> Vec<f64> {
        let n = self.n;
        assert_eq!(b.len(), n);
        let mut x = b.to_vec();
        for k in 0..n {
            for j in 0..k {
                x[k] -= self.a[j * n + k] * x[j]
            }
            x[k] /= self.a[k * n + k]
        }
        for k in (0..n).rev() {
            for j in k + 1..n {
                x[k] -= self.a[j * n + k] * x[j]
            }
        }
        for k in (0..n).rev() {
            x.swap(k, self.p[k]);
        }
        for (x, s) in x.iter_mut().zip(&self.sc) {
            *x /= s;
        }
        x
    }
}
pub fn phi(z: f64, k: usize) -> f64 {
    assert!(z.is_finite() && z >= 0. && k > 0);
    if z < 1.0 {
        let mut v = (1..=k).fold(1., |x, j| x / j as f64);
        let mut t = v;
        for j in 1..=80 {
            t *= -z / (k + j) as f64;
            v += t;
            if t.abs() < 1e-17 * v.abs() {
                break;
            }
        }
        v
    } else {
        let mut v = -(-z).exp_m1() / z;
        for j in 2..=k {
            v = ((1..j).fold(1., |x, i| x / i as f64) - v) / z;
        }
        v
    }
}
#[derive(Clone, Copy, Debug)]
pub struct Thermal {
    pub temperature_residual_k: f64,
    pub energy_residual: f64,
    pub identity_defect: f64,
    pub compton: f64,
    pub adiabatic: f64,
    pub capacity: f64,
}
/// Frozen heat capacity midpoint; endpoints Kelvin. dln(a) clock; signed owned heat into gas.
pub fn thermal(
    xp: f64,
    xn: f64,
    tp: f64,
    tn: f64,
    dt: f64,
    tr0: f64,
    tr1: f64,
    trm: f64,
    h: f64,
    recoil: f64,
    owned: f64,
    fhe: f64,
) -> Thermal {
    let cg = 1. + fhe + 0.5 * (xp + xn);
    let kt = 1.5 * KB;
    let b = 4.914668e-22 * trm.powi(4) / h * 0.5 * (xp + xn) / cg;
    let z = (2. + b) * dt;
    let v1 = dt * phi(z, 1);
    let v2 = dt * dt * phi(z, 2);
    let v3 = dt * dt * dt * phi(z, 3);
    let cap = kt * 0.5 * (tp + tn) * (xn - xp);
    let f = b * tr0 - (recoil + cap - owned) / (kt * cg * dt);
    let slope = b * (tr1 - tr0) / dt;
    let pred = (-z).exp() * tp + v1 * f + v2 * slope;
    let integ = v1 * tp + v2 * f + v3 * slope;
    let du = kt * ((1. + fhe + xn) * tn - (1. + fhe + xp) * tp);
    let comp = kt * cg * b * (dt * 0.5 * (tr0 + tr1) - integ);
    let adi = 2. * kt * cg * integ;
    let re = du - comp + adi + recoil - owned;
    Thermal {
        temperature_residual_k: tn - pred,
        energy_residual: re,
        identity_defect: re - kt * cg * (tn - pred),
        compton: comp,
        adiabatic: adi,
        capacity: cap,
    }
}
