//! The state is (intensity, two dipole components, axial quadrupole).
//! The skew drift and the Thomson operator act on every stage of every route.
use bianchi_rustcore::kinetic::collision;

pub type State = [f64; 4];
pub const INITIAL: State = [1.7, 0.8, -0.4, -0.2];

#[derive(Clone, Copy)]
pub struct Block {
    pub width: f64,
    pub rate: f64,
    pub omega: f64,
}

pub const BLOCKS: [Block; 3] = [
    Block {
        width: 1.,
        rate: 0.2,
        omega: 0.7,
    },
    Block {
        width: 0.75,
        rate: 18.,
        omega: -0.4,
    },
    Block {
        width: 0.8,
        rate: 0.05,
        omega: 1.3,
    },
];

impl Block {
    pub fn rhs(self, y: State) -> State {
        let dipole = -self.rate * collision::damping(1);
        [
            0.,
            dipole * y[1] - self.omega * y[2],
            self.omega * y[1] + dipole * y[2],
            -self.rate * collision::damping(2) * y[3],
        ]
    }
    /// Solve (I-a A)x=y in the full four-dimensional state.
    fn solve(self, y: State, a: f64) -> State {
        let diag = 1. + a * self.rate * collision::damping(1);
        let off = a * self.omega;
        let det = diag * diag + off * off;
        [
            y[0],
            (diag * y[1] - off * y[2]) / det,
            (off * y[1] + diag * y[2]) / det,
            y[3] / (1. + a * self.rate * collision::damping(2)),
        ]
    }
    /// Independent exponential of the physical generator.
    pub fn exact(self, y: State, t: f64) -> State {
        let (s, c) = (self.omega * t).sin_cos();
        let d = (-self.rate * t).exp();
        [
            y[0],
            d * (c * y[1] - s * y[2]),
            d * (s * y[1] + c * y[2]),
            y[3] * (-0.9 * self.rate * t).exp(),
        ]
    }
}

/// Four contiguous components, no heap temporaries or FMA reassociation.
/// SSE2 is part of the x86_64 baseline. Other targets use the scalar form.
#[inline(always)]
pub fn axpy<const VECTOR: bool>(x: State, a: f64, y: State) -> State {
    #[cfg(target_arch = "x86_64")]
    if VECTOR {
        use std::arch::x86_64::*;
        let mut out = [0.; 4];
        // SAFETY: both unaligned pairs fit within each four-element array.
        unsafe {
            let aa = _mm_set1_pd(a);
            for i in [0usize, 2] {
                let xx = _mm_loadu_pd(x.as_ptr().add(i));
                let yy = _mm_loadu_pd(y.as_ptr().add(i));
                _mm_storeu_pd(out.as_mut_ptr().add(i), _mm_add_pd(xx, _mm_mul_pd(aa, yy)));
            }
        }
        return out;
    }
    std::array::from_fn(|i| x[i] + a * y[i])
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Method {
    Rk4,
    Sdirk2,
}
impl Method {
    pub fn name(self) -> &'static str {
        match self {
            Self::Rk4 => "RK4",
            Self::Sdirk2 => "SDIRK2",
        }
    }
}
pub fn route(previous: Method, depth: f64) -> Result<Method, &'static str> {
    if !depth.is_finite() || depth < 0. {
        return Err("invalid optical depth");
    }
    Ok(if depth >= 8. {
        Method::Sdirk2
    } else if depth <= 3. {
        Method::Rk4
    } else {
        previous
    })
}

#[derive(Default, Clone, Copy, Debug, PartialEq)]
pub struct Work {
    pub accepted: u64,
    pub rejected: u64,
    pub rhs: u64,
    pub solves: u64,
}

fn step<const V: bool>(b: Block, m: Method, y: State, h: f64, work: &mut Work) -> State {
    match m {
        Method::Rk4 => {
            let k1 = b.rhs(y);
            let k2 = b.rhs(axpy::<V>(y, 0.5 * h, k1));
            let k3 = b.rhs(axpy::<V>(y, 0.5 * h, k2));
            let k4 = b.rhs(axpy::<V>(y, h, k3));
            work.rhs += 4;
            let slopes = axpy::<V>(axpy::<V>(axpy::<V>(k1, 2., k2), 2., k3), 1., k4);
            axpy::<V>(y, h / 6., slopes)
        }
        Method::Sdirk2 => {
            let g = 1. - std::f64::consts::FRAC_1_SQRT_2;
            let first = b.solve(y, g * h);
            let k1 = b.rhs(first);
            work.rhs += 1;
            work.solves += 2;
            b.solve(axpy::<V>(y, (1. - g) * h, k1), g * h)
        }
    }
}

pub fn difference_norm(a: State, b: State) -> f64 {
    a.iter()
        .zip(b)
        .map(|(&v, w)| (v - w) * (v - w))
        .sum::<f64>()
        .sqrt()
}

fn hermite<const V: bool>(a: State, b: State, fa: State, fb: State, h: f64, u: f64) -> State {
    let v = 1. - u;
    let delta = axpy::<V>(b, -1., a);
    let y = axpy::<V>(a, u * u * (3. - 2. * u), delta);
    axpy::<V>(axpy::<V>(y, h * u * v * v, fa), -h * u * u * v, fb)
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Segment {
    pub error: f64,
    pub budget: f64,
    pub drift: f64,
    pub endpoint: State,
    pub work: Work,
}

pub fn integrate<const V: bool>(
    b: Block,
    m: Method,
    start: State,
    truth: State,
    rtol: f64,
    n: usize,
) -> Result<Segment, &'static str> {
    if n < 2
        || !(rtol > 0. && rtol.is_finite())
        || !(b.width > 0. && b.width.is_finite())
        || !(b.rate >= 0. && b.rate.is_finite() && b.omega.is_finite())
        || !start.iter().chain(truth.iter()).all(|x| x.is_finite())
    {
        return Err("invalid segment");
    }
    let order = match m {
        Method::Rk4 => 4,
        Method::Sdirk2 => 2,
    };
    let fac = ((1u64 << order) - 1) as f64;
    let mut t = 0.;
    let mut h = b.width.min(0.08);
    let mut y = start;
    let mut previous = start;
    let mut next = 1usize;
    let mut out = Segment {
        error: difference_norm(start, truth),
        budget: 0.,
        drift: 0.,
        endpoint: start,
        work: Work::default(),
    };
    while t < b.width {
        if out.work.accepted + out.work.rejected >= 1_000_000 {
            return Err("step budget");
        }
        h = h.min(b.width - t);
        if t + h <= t {
            return Err("step underflow");
        }
        let full = step::<V>(b, m, y, h, &mut out.work);
        let half = step::<V>(b, m, y, 0.5 * h, &mut out.work);
        let fine = step::<V>(b, m, half, 0.5 * h, &mut out.work);
        // Richardson cancellation of the leading local defect. The coarse/fine
        // gap remains the estimator; use the corrected state for continuation.
        let delta = axpy::<V>(fine, -1., full);
        let corrected = axpy::<V>(fine, 1. / fac, delta);
        let f0 = b.rhs(y);
        let f1 = b.rhs(corrected);
        out.work.rhs += 2;
        let middle = hermite::<V>(y, corrected, f0, f1, h, 0.5);
        let mut err: f64 = 0.;
        for i in 0..4 {
            let scale = rtol * (1e-3 + y[i].abs().max(fine[i].abs()));
            let step_error = (fine[i] - full[i]).abs() / fac;
            err = err.max(step_error.max((middle[i] - half[i]).abs()) / scale);
        }
        if !corrected.iter().all(|x| x.is_finite()) || !err.is_finite() {
            return Err("nonfinite trial");
        }
        let factor = if err == 0. {
            3.
        } else {
            (0.9 * err.powf(-1. / f64::from((order + 1).min(4)))).clamp(0.15, 3.)
        };
        if err <= 1. {
            out.work.accepted += 1;
            let end = if h == b.width - t { b.width } else { t + h };
            while next < n {
                let sample = if next == n - 1 {
                    b.width
                } else {
                    b.width * (next as f64) / ((n - 1) as f64)
                };
                if sample > end {
                    break;
                }
                let value = if sample == end {
                    corrected
                } else {
                    hermite::<V>(y, corrected, f0, f1, h, (sample - t) / h)
                };
                out.error = out
                    .error
                    .max(difference_norm(value, b.exact(truth, sample)));
                out.drift = out.drift.max((value[0] - start[0]).abs());
                let ds = sample - b.width * ((next - 1) as f64) / ((n - 1) as f64);
                let slope = std::array::from_fn(|i| (value[i] - previous[i]) / ds);
                out.budget += ds
                    * difference_norm(slope, b.rhs(previous))
                        .max(difference_norm(slope, b.rhs(value)));
                previous = value;
                next += 1;
            }
            t = end;
            y = corrected;
        } else {
            out.work.rejected += 1;
        }
        h *= factor;
    }
    if next != n {
        return Err("missing terminal sample");
    }
    out.endpoint = y;
    Ok(out)
}
