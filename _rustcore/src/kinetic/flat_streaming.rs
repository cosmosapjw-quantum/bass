//! RKTE/COVSPIN continuum-to-Galerkin control for source-free flat streaming.
//!
//! Scope: a fixed orthonormal spin-weighted observer sphere, fixed `(s,m)`,
//! unit-norm initial data at one angular rank `l0`, and the exact characteristic
//! `exp(-i x mu)` with dimensionless `x = c |k| Delta_eta_conf`, where
//! `d eta_conf = dt/a` (not the native e-fold clock). The finite evolution
//! is `exp(-i x P_L M P_L)`, where `M` multiplies by `mu` and `||M|| <= 1`.
//! Collisions, sources, curved Bianchi evolution and floating-point/quadrature
//! error are outside this bound. This does not replace the sampled LOS tail.
//!
//! Source: RKTE--BHIF report, COVSPIN proposition "Continuum tail and projected
//! streaming error" (2026-12-05, Prop. 11.18; `editorial/covspin_controls.tex`).
//! The defining positive majorant is evaluated with an analytic geometric
//! remainder. The returned floating-point estimates are not interval-certified.

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FlatBoundEvaluation {
    /// At exactly zero phase all three exact-operator errors vanish.
    ExactZero,
    /// Floating-point evaluation of the positive series plus geometric tail.
    SeriesEstimate,
    /// Safe unitary norm bounds, used when the majorant is uninformative or
    /// exhausts the finite evaluation budget, or risks overflow.
    UnitaryFallback,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FlatStreamingBounds {
    /// L2 continuum angular tail bound estimate (unit initial norm), not power.
    pub angular_tail: f64,
    /// L2 difference of projected exact and finite states: `<= |x| bar_T`.
    pub projected_state: f64,
    /// L2 full continuum/finite difference, from orthogonal tail and retained
    /// errors, capped by the exact unitary bound 2.
    pub whole_state: f64,
    pub evaluation: FlatBoundEvaluation,
    /// Numerical estimate of `bar_T`, including a geometric bound on all
    /// uncomputed positive terms. Absent for the unitary fallback.
    pub series_upper_estimate: Option<f64>,
    pub omitted_series_upper_estimate: Option<f64>,
    pub summed_terms: usize,
    /// Positive quantities below the normal f64 range were replaced by
    /// `f64::MIN_POSITIVE`; a tiny nonzero phase is never reported as exact zero.
    pub positive_underflow_guard: bool,
}

const EVALUATION_TERM_BUDGET: usize = 16_384;

fn unitary(summed_terms: usize) -> FlatStreamingBounds {
    FlatStreamingBounds {
        angular_tail: 1.,
        projected_state: 2.,
        whole_state: 2.,
        evaluation: FlatBoundEvaluation::UnitaryFallback,
        series_upper_estimate: None,
        omitted_series_upper_estimate: None,
        summed_terms,
        positive_underflow_guard: false,
    }
}

fn positive_floor(value: f64, guarded: &mut bool) -> f64 {
    if value < f64::MIN_POSITIVE {
        *guarded = true;
        f64::MIN_POSITIVE
    } else {
        value
    }
}

/// Evaluate the scoped flat-streaming bound for a unit single-rank initial state.
///
/// Requires finite phase and `L >= l0 >= max(|s|, |m|)`. There is no fixed
/// angular ceiling. Negative phase has the same bound. For a
/// nonunit initial state multiply all three bounds by its L2 norm.
///
/// With `N = L-l0+1`, the positive series is
/// `bar_T = sum_{n>=N} a_n`,
/// `a_n = |x|^n/(2n-1)!! * exp[x^2/(2(2n+3))]`.
/// Since `a_(n+1)/a_n <= q_n = |x|/(2n+1)`, after including term `n` and
/// reaching `q_n < 1`, **all** remaining terms are bounded by
/// `a_n*q_n/(1-q_n)`. No infinite positive tail is silently discarded.
///
/// This is an exact-operator theorem with a floating-point evaluation. It is
/// not an outward-rounded certificate and does not include numerical solver,
/// eigendecomposition, or reference-quadrature errors. Each evaluation loop
/// has a 16,384-term work budget; beyond it the valid unitary bounds are
/// returned instead of rejecting a physical angular rank.
pub fn flat_single_rank_bounds(
    spin: i64,
    m: i64,
    l0: usize,
    lmax: usize,
    phase: f64,
) -> Result<FlatStreamingBounds, String> {
    if !phase.is_finite()
        || lmax < l0
        || spin.unsigned_abs() > l0 as u64
        || m.unsigned_abs() > l0 as u64
    {
        return Err("flat bound needs finite phase and max(|s|,|m|) <= l0 <= L".into());
    }
    let x = phase.abs();
    if x == 0. {
        return Ok(FlatStreamingBounds {
            angular_tail: 0.,
            projected_state: 0.,
            whole_state: 0.,
            evaluation: FlatBoundEvaluation::ExactZero,
            series_upper_estimate: Some(0.),
            omitted_series_upper_estimate: Some(0.),
            summed_terms: 0,
            positive_underflow_guard: false,
        });
    }
    // These exact unitary bounds hold at every phase; no overflowing series
    // value is interpreted as a computed continuum certificate.
    if x > 1e150 {
        return Ok(unitary(0));
    }
    let Some(mut n) = (lmax - l0).checked_add(1) else {
        return Ok(unitary(0));
    };
    if n > EVALUATION_TERM_BUDGET {
        return Ok(unitary(0));
    }
    let log_double_factorial: f64 = (1..=n).map(|j| (2. * j as f64 - 1.).ln()).sum();
    let log_term = n as f64 * x.ln() - log_double_factorial + x * x / (2. * (2. * n as f64 + 3.));
    if !log_term.is_finite() || log_term >= 0. {
        return Ok(unitary(0));
    }
    let mut guarded = false;
    let mut term = positive_floor(log_term.exp(), &mut guarded);
    let mut sum = term;
    let mut terms = 1;
    loop {
        let q = x / (2. * n as f64 + 1.);
        if q < 1. {
            let remainder = positive_floor(term * q / (1. - q), &mut guarded);
            if remainder <= 1e-14 * sum || term == f64::MIN_POSITIVE {
                let upper = sum + remainder;
                let tail = upper.min(1.);
                let projected = positive_floor(x * upper, &mut guarded).min(2.);
                return Ok(FlatStreamingBounds {
                    angular_tail: tail,
                    projected_state: projected,
                    whole_state: tail.hypot(projected).min(2.),
                    evaluation: FlatBoundEvaluation::SeriesEstimate,
                    series_upper_estimate: Some(upper),
                    omitted_series_upper_estimate: Some(remainder),
                    summed_terms: terms,
                    positive_underflow_guard: guarded,
                });
            }
        }
        if sum >= 1. || terms >= EVALUATION_TERM_BUDGET {
            return Ok(unitary(terms));
        }
        let ratio = q * (-(x / (2. * n as f64 + 3.)) * (x / (2. * n as f64 + 5.))).exp();
        term = positive_floor(term * ratio, &mut guarded);
        sum += term;
        let Some(next_n) = n.checked_add(1) else {
            return Ok(unitary(terms));
        };
        n = next_n;
        terms += 1;
    }
}
