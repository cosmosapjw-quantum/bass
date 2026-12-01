//! Deterministic compensated sums, GL quadrature, row-scaled pivoted LU from REC donor.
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

pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    sum(a.iter().zip(b).map(|(x, y)| x * y))
}
pub fn norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}
pub fn relative(a: &[f64], b: &[f64]) -> f64 {
    sum(a.iter().zip(b).map(|(x, y)| (x - y).powi(2))).sqrt() / norm(b).max(1e-300)
}
pub struct Reader {
    v: Vec<f64>,
    i: usize,
}
impl Reader {
    pub fn new(b: &[u8]) -> Self {
        Self {
            v: read_f64(b),
            i: 0,
        }
    }
    pub fn take(&mut self, n: usize) -> Vec<f64> {
        let v = self.v[self.i..self.i + n].to_vec();
        self.i += n;
        v
    }
    pub fn get(&mut self) -> f64 {
        let v = self.v[self.i];
        self.i += 1;
        v
    }
    pub fn done(&self) -> bool {
        self.i == self.v.len()
    }
}
