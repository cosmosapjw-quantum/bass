//! Saha ionization equilibrium of hydrogen and helium and the early part of a
//! BASS ionization table (BASS R153 THEORY D5).
//!
//! Fractions are per hydrogen nucleus; n_e = n_H x_e with
//!
//!   x_HII x_e / x_HI     = s(T, chi_H) / n_H,
//!   x_HeII x_e / x_HeI   = 4 s(T, chi_HeI) / n_H,
//!   x_HeIII x_e / x_HeII = s(T, chi_HeII) / n_H,
//!   x_e = x_HII + x_HeII + 2 x_HeIII,
//!
//! s = (2 pi m_e k T / h^2)^(3/2) exp(-chi / kT). The neutrality residual is
//! decreasing in x_e, so the root is unique and bracketed on (0, 1 + 2 f_He].
//!
//! This is an equilibrium state, not a recombination model. It is intended for
//! redshifts above the start of a kinetic reference history, where helium is in
//! He III/He II equilibrium and hydrogen is fully ionized. [`bass_table`] joins
//! such a prefix to a supplied (z, x_e) history without smoothing and reports the
//! difference at the join.
use crate::hydrogen_peebles::{HYREC_EI_EV, HYREC_KB_EV_K, HYREC_SAHA_PER_CM3_EV32};

/// He I and He II ionization energies [eV] (the values of `species_thermal`).
pub const HE1_IONIZATION_EV: f64 = 24.587_389;
pub const HE2_IONIZATION_EV: f64 = 54.417_765;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SahaState {
    pub xe: f64,
    pub x_hii: f64,
    pub x_heii: f64,
    pub x_heiii: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SahaError {
    Domain,
    NoConvergence,
}

/// s(T, chi) / n_H: the dimensionless Saha ratio of one ionization stage with
/// unit statistical-weight factor.
fn ratio(n_h_m3: f64, t_k: f64, chi_ev: f64) -> f64 {
    let t = HYREC_KB_EV_K * t_k;
    HYREC_SAHA_PER_CM3_EV32 * 1e6 * t.powf(1.5) * (-chi_ev / t).exp() / n_h_m3
}

/// Ion fractions at a trial electron fraction `xe` > 0. Helium weights
/// HeI : HeII : HeIII = 1 : a : a b with a = r_1/xe, b = r_2/xe are evaluated
/// through reciprocals so that a fully ionized stage gives no inf/inf.
fn stages(xe: f64, r_h: f64, r_1: f64, r_2: f64, f_he: f64) -> SahaState {
    let x_hii = if r_h.is_infinite() {
        1.0
    } else {
        r_h / (xe + r_h)
    };
    let a = r_1 / xe;
    let b = r_2 / xe;
    let (x_heii, x_heiii) = if a == 0.0 {
        (0.0, 0.0)
    } else if b == 0.0 || !(1.0 / b).is_finite() {
        (f_he / (1.0 + 1.0 / a), 0.0)
    } else {
        let (ia, ib) = (1.0 / a, 1.0 / b);
        let d = 1.0 + ib + ia * ib;
        (f_he * ib / d, f_he / d)
    };
    SahaState {
        xe: x_hii + x_heii + 2.0 * x_heiii,
        x_hii,
        x_heii,
        x_heiii,
    }
}

/// Equilibrium ionization at hydrogen density `n_h_m3` [m^-3], temperature
/// `t_k` [K] and helium-to-hydrogen number ratio `f_he`.
pub fn saha_equilibrium(n_h_m3: f64, t_k: f64, f_he: f64) -> Result<SahaState, SahaError> {
    if !(n_h_m3.is_finite() && n_h_m3 > 0.0)
        || !(t_k.is_finite() && t_k > 0.0)
        || !(f_he.is_finite() && (0.0..1.0).contains(&f_he))
    {
        return Err(SahaError::Domain);
    }
    let r_h = ratio(n_h_m3, t_k, HYREC_EI_EV);
    let r_1 = 4.0 * ratio(n_h_m3, t_k, HE1_IONIZATION_EV);
    let r_2 = ratio(n_h_m3, t_k, HE2_IONIZATION_EV);
    if r_h.is_nan() || r_1.is_nan() || r_2.is_nan() {
        return Err(SahaError::Domain);
    }
    let full = 1.0 + 2.0 * f_he;
    if r_h == 0.0 {
        // Hydrogen (and therefore helium) is neutral to working precision.
        return Ok(SahaState {
            xe: 0.0,
            x_hii: 0.0,
            x_heii: 0.0,
            x_heiii: 0.0,
        });
    }
    let g = |x: f64| stages(x, r_h, r_1, r_2, f_he).xe - x;
    // g decreases and g(full) <= 0; halve to a lower bracket with g >= 0.
    let mut hi = full;
    let mut ghi = g(hi);
    let mut lo = full;
    let mut glo = ghi;
    if ghi < 0.0 {
        for _ in 0..1100 {
            lo *= 0.5;
            glo = g(lo);
            if glo >= 0.0 {
                break;
            }
            hi = lo;
            ghi = glo;
        }
        if !(glo >= 0.0) {
            return Err(SahaError::NoConvergence);
        }
    }
    let mut side = 0i8;
    for _ in 0..400 {
        if glo == 0.0 || ghi == 0.0 || hi - lo <= 4.0 * f64::EPSILON * hi {
            break;
        }
        let mut x = (lo * ghi - hi * glo) / (ghi - glo);
        if !(x > lo && x < hi) {
            x = 0.5 * (lo + hi);
        }
        let gx = g(x);
        if gx > 0.0 {
            lo = x;
            glo = gx;
            if side == 1 {
                ghi *= 0.5;
            }
            side = 1;
        } else {
            hi = x;
            ghi = gx;
            if side == -1 {
                glo *= 0.5;
            }
            side = -1;
        }
    }
    let x = if g(lo).abs() <= g(hi).abs() { lo } else { hi };
    let state = stages(x, r_h, r_1, r_2, f_he);
    if !state.xe.is_finite() || (state.xe - x).abs() > 64.0 * f64::EPSILON * full {
        return Err(SahaError::NoConvergence);
    }
    Ok(state)
}

/// FLRW anchors of a reference history: present hydrogen density [m^-3], present
/// radiation temperature [K] and helium-to-hydrogen number ratio.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Composition {
    pub n_h0_m3: f64,
    pub t_cmb_k: f64,
    pub f_he: f64,
}

impl Composition {
    /// Anchors of the committed REC HyRec reference (`rec_owned_history`).
    pub fn rec_reference() -> Self {
        Self {
            n_h0_m3: 11.223_846_333_047 * 0.0224 * (1.0 - 0.2454),
            t_cmb_k: 2.7255,
            f_he: 0.2454 / ((1.0 - 0.2454) * 3.971_53),
        }
    }
    pub fn at_redshift(&self, z: f64) -> Result<SahaState, SahaError> {
        if !(z.is_finite() && z > -1.0) {
            return Err(SahaError::Domain);
        }
        saha_equilibrium(
            self.n_h0_m3 * (1.0 + z).powi(3),
            self.t_cmb_k * (1.0 + z),
            self.f_he,
        )
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct JoinReport {
    /// Highest redshift owned by the supplied history (None: no Saha prefix).
    pub z_join: Option<f64>,
    /// Saha value minus the history value at `z_join`.
    pub jump_at_join: f64,
    pub saha_knots: usize,
    pub history_knots: usize,
    pub xe_emit: f64,
    pub xe_end: f64,
}

/// BASS ionization table (eta = ln[(1 + z_emit)/(1 + z)], x_e per H) from
/// `z_emit` down to `z_end`. Redshifts above the highest history redshift are
/// owned by Saha equilibrium on knots spaced by `saha_dlna` in ln(1 + z); the
/// supplied history owns its own knots at and below it. The history is not
/// extrapolated, smoothed or rescaled; it must reach `z_end`.
pub fn bass_table(
    z_emit: f64,
    z_end: f64,
    saha_dlna: f64,
    history: &[(f64, f64)],
    composition: &Composition,
) -> Result<(Vec<(f64, f64)>, JoinReport), String> {
    if !(z_emit.is_finite() && z_end.is_finite() && z_end >= 0.0 && z_emit > z_end)
        || !(saha_dlna.is_finite() && saha_dlna > 0.0)
    {
        return Err("early history needs z_emit > z_end >= 0 and a positive Saha step".into());
    }
    if history.len() < 2
        || history
            .iter()
            .any(|(z, x)| !(z.is_finite() && *z >= 0.0 && x.is_finite() && *x >= 0.0))
    {
        return Err("history needs at least two finite rows with z >= 0 and x_e >= 0".into());
    }
    let mut hist = history.to_vec();
    hist.sort_by(|a, b| b.0.total_cmp(&a.0));
    if hist.windows(2).any(|w| !(w[1].0 < w[0].0)) {
        return Err("history redshifts must be distinct".into());
    }
    let (z_top, z_bottom) = (hist[0].0, hist[hist.len() - 1].0);
    if z_bottom > z_end {
        return Err("history does not reach the requested final redshift".into());
    }
    let eta = |z: f64| ((1.0 + z_emit) / (1.0 + z)).ln();
    let interpolate = |z: f64| -> f64 {
        // Linear in z between the two neighbouring history rows (descending order).
        let i = hist
            .partition_point(|row| row.0 > z)
            .clamp(1, hist.len() - 1);
        let (a, b) = (hist[i - 1], hist[i]);
        b.1 + (a.1 - b.1) * (z - b.0) / (a.0 - b.0)
    };
    let mut out = Vec::new();
    let mut saha_knots = 0;
    let (z_join, jump) = if z_emit > z_top {
        let span = ((1.0 + z_emit) / (1.0 + z_top)).ln();
        let steps = (span / saha_dlna).ceil().max(1.0) as usize;
        for k in 0..steps {
            let z = (1.0 + z_emit) * (-span * k as f64 / steps as f64).exp() - 1.0;
            let state = composition
                .at_redshift(z)
                .map_err(|e| format!("Saha prefix at z = {z}: {e:?}"))?;
            out.push((if k == 0 { 0.0 } else { eta(z) }, state.xe));
            saha_knots += 1;
        }
        let at_join = composition
            .at_redshift(z_top)
            .map_err(|e| format!("Saha at the join: {e:?}"))?;
        (Some(z_top), at_join.xe - hist[0].1)
    } else {
        out.push((0.0, interpolate(z_emit)));
        (None, 0.0)
    };
    let mut history_knots = 0;
    for (z, x) in &hist {
        if *z >= z_emit || *z < z_end {
            continue;
        }
        out.push((eta(*z), *x));
        history_knots += 1;
    }
    if hist.iter().all(|(z, _)| *z != z_end) {
        out.push((eta(z_end), interpolate(z_end)));
        history_knots += 1;
    }
    if out.windows(2).any(|w| !(w[1].0 > w[0].0)) {
        return Err("early history produced non-increasing eta".into());
    }
    let report = JoinReport {
        z_join,
        jump_at_join: jump,
        saha_knots,
        history_knots,
        xe_emit: out[0].1,
        xe_end: out[out.len() - 1].1,
    };
    Ok((out, report))
}

/// Analytic local responses of the ideal H/He equilibrium electron fraction.
/// Temperature and hydrogen-density derivatives are with respect to their
/// natural logarithms; the helium derivative is with respect to n_He/n_H.
/// All other independent inputs are held fixed in each partial derivative.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SahaResponse {
    pub state: SahaState,
    pub dxe_dln_t: f64,
    pub dxe_dln_n_h: f64,
    pub dxe_df_he: f64,
}

/// Derivatives of the same equilibrium root returned by [`saha_equilibrium`].
/// This does not differentiate a kinetic recombination history or change the
/// unsmoothed Saha/history join. At f_he=0 the helium response is the trace-species
/// limit. If the original root rounds to zero, return machine-neutral derivatives;
/// this is not an assertion of exactly zero ionization at finite temperature.
pub fn saha_response(n_h_m3: f64, t_k: f64, f_he: f64) -> Result<SahaResponse, SahaError> {
    let state = saha_equilibrium(n_h_m3, t_k, f_he)?;
    let x = state.xe;
    if x == 0.0 {
        return Ok(SahaResponse {
            state,
            dxe_dln_t: 0.0,
            dxe_dln_n_h: 0.0,
            dxe_df_he: 0.0,
        });
    }
    let t = HYREC_KB_EV_K * t_k;
    let common = (HYREC_SAHA_PER_CM3_EV32 * 1e6).ln() + 1.5 * t.ln() - n_h_m3.ln();
    let lh = common - HYREC_EI_EV / t - x.ln();
    let l1 = 4.0_f64.ln() + common - HE1_IONIZATION_EV / t - x.ln();
    let l2 = l1 + common - HE2_IONIZATION_EV / t - x.ln();
    let hm = lh.max(0.0);
    let h0 = (-hm).exp();
    let h1 = (lh - hm).exp();
    let hn = h0 + h1;
    let (h0, h1) = (h0 / hn, h1 / hn);
    let m = 0.0_f64.max(l1).max(l2);
    let p0 = (-m).exp();
    let p1 = (l1 - m).exp();
    let p2 = (l2 - m).exp();
    let norm = p0 + p1 + p2;
    let (p0, p1, p2) = (p0 / norm, p1 / norm, p2 / norm);
    // Pairwise positive variances avoid subtracting nearly equal moments.
    let vh = h0 * h1;
    let vhe = p0 * p1 + 4.0 * p0 * p2 + p1 * p2;
    let v = vh + f_he * vhe;
    let (bh, b1, b2) = (
        1.5 + HYREC_EI_EV / t,
        1.5 + HE1_IONIZATION_EV / t,
        1.5 + HE2_IONIZATION_EV / t,
    );
    let at = vh * bh + f_he * (p0 * p1 * b1 + 2.0 * p0 * p2 * (b1 + b2) + p1 * p2 * b2);
    let gain = x / (x + v);
    let out = SahaResponse {
        state,
        dxe_dln_t: gain * at,
        dxe_dln_n_h: -gain * v,
        dxe_df_he: gain * (p1 + 2.0 * p2),
    };
    if [out.dxe_dln_t, out.dxe_dln_n_h, out.dxe_df_he]
        .iter()
        .all(|v| v.is_finite())
    {
        Ok(out)
    } else {
        Err(SahaError::Domain)
    }
}
