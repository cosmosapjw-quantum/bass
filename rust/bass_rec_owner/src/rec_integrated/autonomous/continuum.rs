//! REI ground-state Milne/Verner packet transfer and RKTE frame event ledger.
//! Independent tracer radiation on prescribed Saha gas; no double counting
//! ground-state feedback in the canonical effective-atom solver.
use super::*;
use crate::rec_integrated::material::{FIT, ground, photo, verner};
use crate::{frame::MaterialVelocity, saha::saha_equilibrium};
fn cross_section(a: usize, e: f64) -> Result<f64> {
    verner(a, e)
}
fn mean_frac(tau: f64) -> f64 {
    if tau < 1e-4 {
        0.5 - tau / 12. + tau.powi(3) / 720.
    } else if tau > 700. {
        1. / tau
    } else {
        1. / tau - 1. / tau.exp_m1()
    }
}
fn p4(mu: f64) -> f64 {
    (35. * mu.powi(4) - 30. * mu * mu + 3.) / 8.
}
/// RKTE material-frame event count; four-vector is transformed from the
/// independently accumulated normal-frame removal ledger.
pub fn continuum_audit() -> Result<Vec<f64>> {
    let mut out = Vec::new();
    for beta in [0., 0.02, 0.2, 0.6] {
        let v = MaterialVelocity::new([0., 0., beta]).map_err(|e| format!("{e:?}"))?;
        let mut absorbed = [0.; 2];
        let mut defect = 0_f64;
        let mut charge = 0_f64;
        let mut pdef = 0_f64;
        for (j, sgn) in [-1., 1.].into_iter().enumerate() {
            let mut normal = [0.; 4];
            let mut rest = [0.; 4];
            for (mu, w) in gauss(128) {
                let dir = [(1. - mu * mu).sqrt(), 0., mu];
                let e = 13.7;
                let ray = v
                    .normal_to_material_ray(e, dir)
                    .map_err(|e| format!("{e:?}"))?;
                let em = ray.energy_material_ev();
                let tau = ray.doppler() * cross_section(0, em)? * 1e22;
                let n = 0.5 * w * (1. + sgn * 0.5 * p4(mu)) * (-(-tau).exp_m1());
                if n == 0. {
                    continue;
                }
                let q = photo(0, n, em)?;
                absorbed[j] += n;
                defect = defect.max((q.heat + q.binding + q.radiation).abs());
                charge = charge.max((q.de - q.dhii - q.dheii - 2. * q.dheiii).abs());
                let nr = [e, e * dir[0], e * dir[1], e * dir[2]];
                let dm = ray.direction_material();
                let mr = [em, em * dm[0], em * dm[1], em * dm[2]];
                for k in 0..4 {
                    normal[k] += n * nr[k];
                    rest[k] += n * mr[k];
                }
            }
            let transformed = v
                .normal_to_material_four_vector(normal)
                .map_err(|e| format!("{e:?}"))?;
            pdef = pdef.max(rel(&transformed, &rest));
        }
        out.extend([
            beta,
            absorbed[0],
            absorbed[1],
            absorbed[1] - absorbed[0],
            defect,
            charge,
            pdef,
        ]);
    }
    Ok(out)
}
/// Normalized LTE Milne emission spectrum for one recombination event.
/// Same Verner shape and stimulated factor as material::ground; includes
/// the fit-threshold convention. No fitted source strength.
fn spectrum(a: usize, tr: f64, n: usize) -> Result<Vec<(f64, f64)>> {
    let t = KB * tr;
    let mut p = Vec::new();
    for (q, w) in laguerre(n) {
        let e = FIT[a] + q * t;
        p.push((e, w * e * e * cross_section(a, e)? / (-(-e / t).exp_m1())));
    }
    let norm = sum(p.iter().map(|x| x.1));
    for v in &mut p {
        v.1 /= norm;
    }
    let g = ground(a, tr, tr, n)?;
    let mean = sum(p.iter().map(|(e, w)| (e - FIT[a]) * w));
    if (mean - g.k / g.alpha).abs() > 1e-11 {
        return Err(format!("Milne spectral moment {mean} {}", g.k / g.alpha));
    }
    Ok(p)
}
fn transfer(
    d: &Inputs,
    a: usize,
    zi: f64,
    shear: f64,
    n: usize,
    steps: usize,
) -> Result<[f64; 11]> {
    let ui = -(1. + zi).ln();
    let span = 0.4;
    let p = spectrum(a, d.tr(ui), n)?;
    let mut totals = [0.; 11];
    for (e, w) in p {
        for (mu, aw) in gauss(12) {
            let w = w * aw / 2.;
            let energy = |u: f64| {
                e * (-u).exp()
                    * ((1. - mu * mu) * (2. * shear * u).exp() + mu * mu * (-4. * shear * u).exp())
                        .sqrt()
            };
            let mut cuts: Vec<_> = (0..=steps)
                .map(|i| span * i as f64 / steps as f64)
                .collect();
            // All fit thresholds are sharp: split the ray interval at exact
            // crossing before freezing the opacity within each segment.
            for &chi in &FIT {
                if energy(0.) > chi && energy(span) < chi {
                    let (mut l, mut r) = (0., span);
                    for _ in 0..55 {
                        let m = (l + r) / 2.;
                        if energy(m) > chi { l = m } else { r = m }
                    }
                    cuts.push((l + r) / 2.);
                }
            }
            cuts.sort_by(f64::total_cmp);
            let mut stock = w;
            let mut abs = [0.; 3];
            let (mut heat, mut binding, mut work) = (0., 0., 0.);
            for lr in cuts.windows(2) {
                if stock == 0. {
                    break;
                }
                let l = lr[0];
                let r = lr[1];
                let m = (l + r) / 2.;
                let em = energy(m);
                let nh = d.nh(ui + m);
                let t = d.tr(ui + m);
                let hh = d.hflrw(ui + m);
                let ion = saha_equilibrium(nh, t, d.fhe).map_err(|e| format!("Saha {e:?}"))?;
                let targets = [1. - ion.x_hii, d.fhe - ion.x_heii - ion.x_heiii, ion.x_heii];
                let mut tau = [0.; 3];
                for k in 0..3 {
                    // roundoff in subtraction of two nearly equal abundance
                    // values is guarded here, not a population projection.
                    if targets[k] < -2e-16 {
                        return Err("negative Saha target".into());
                    }
                    tau[k] = (r - l) * C * nh * targets[k].max(0.) * cross_section(k, em)? / hh;
                }
                let depth = sum(tau);
                let old = stock;
                let lost = old * (-(-depth).exp_m1());
                stock = old * (-depth).exp();
                let el = energy(l);
                let er = energy(r);
                // Exact conditional mean absorption time for frozen rate,
                // linear energy over this subinterval. Work independently
                // integrated from the exponential survival profile.
                let eabs = el + (er - el) * mean_frac(depth);
                let mean_survival = if depth == 0. { old } else { lost / depth };
                work += (el - er) * mean_survival;
                if depth > 0. {
                    for k in 0..3 {
                        let amount = lost * tau[k] / depth;
                        if amount == 0. {
                            continue;
                        }
                        let q = photo(k, amount, eabs)?;
                        abs[k] += amount;
                        heat += q.heat;
                        binding += q.binding;
                    }
                }
            }
            totals[0] += w * e;
            for k in 0..3 {
                totals[1 + k] += abs[k];
            }
            totals[4] += stock;
            totals[5] += heat;
            totals[6] += binding;
            totals[7] += work;
            totals[8] += stock * energy(span);
            totals[9] = totals[9].max((w - stock - sum(abs)).abs());
            totals[10] =
                totals[10].max((w * e - heat - binding - work - stock * energy(span)).abs());
        }
    }
    Ok(totals)
}
pub fn continuum_run(n: usize, steps: usize) -> Result<Vec<f64>> {
    if ![64, 128, 192].contains(&n) || steps < 4 {
        return Err("quadrature/domain".into());
    }
    let d = Inputs::load();
    let mut result = Vec::new();
    for (a, zi) in [(1, 2200.), (2, 6000.)] {
        for s in [0., 0.02, -0.02] {
            result.extend([a as f64, zi, s]);
            result.extend(transfer(&d, a, zi, s, n, steps)?);
        }
    }
    Ok(result)
}

/// REI spectral_ff relaxation port (isotropic frozen cell), with self-consistent
/// gas temperature solved against the net spectral exchange. Per H units eV.
pub fn ff_cell_audit(n: usize) -> Result<Vec<[f64; 8]>> {
    use crate::rec_integrated::material::{free_free, gaunt};
    let d = Inputs::load();
    let u = d.u[0];
    let tr = d.tr(u);
    let nh = d.nh(u);
    let xe = 0.1598;
    let cap = 1.5 * KB * (1. + d.fhe + xe);
    let bb = 8. * PI.powi(5) * KB_J.powi(4) * tr.powi(4) / (15. * H.powi(3) * C.powi(3) * nh * EV);
    let dt = 1e-2 / d.hflrw(u);
    let dl = (60. / 1e-8_f64).ln() / n as f64;
    let grid: Vec<_> = (0..n)
        .map(|i| 1e-8 * ((i as f64 + 0.5) * dl).exp())
        .collect();
    let exchange = |tm: f64| -> Result<(f64, f64, f64)> {
        let g2 = 13.605693122994 / (KB * tm);
        let l0 = 1e-10_f64.ln();
        let h = (60_f64.ln() - l0) / 2048.;
        let mut norm = 0.;
        for j in 0..=2048 {
            let x = (l0 + h * j as f64).exp();
            let w = if j == 0 || j == 2048 {
                1.
            } else if j % 2 == 0 {
                2.
            } else {
                4.
            };
            norm += w * x * (-x).exp() * gaunt(g2, x)?;
        }
        norm *= h / 3.;
        let (_, gross) = free_free(tm, tr, 0., 2048)?;
        let b = gross * nh * xe * xe * dt;
        let mut net = 0.;
        let mut min = f64::INFINITY;
        let mut mx = 0_f64;
        for &x in &grid {
            let p = bb * 15. / PI.powi(4) * x.powi(4) * dl;
            let y = x * tr / tm;
            let a = b / norm * y * gaunt(g2, y)? * dl;
            let tau = a * (-(-y).exp_m1()) / p;
            let diff = planck_diff(x, (tr / tm).ln());
            let delta = diff * (-(-tau).exp_m1());
            let fp = if tau > 36. {
                planck(y) + (planck(x) - planck(y)) * (-tau).exp()
            } else {
                planck(x) + delta
            };
            if !fp.is_finite() || fp < 0. {
                return Err("negative spectral occupation".into());
            }
            net += p * delta;
            min = min.min(fp);
            mx = mx.max(tau);
        }
        Ok((net, min, mx))
    };
    let mut out = Vec::new();
    for delta in [-0.1, 0., 0.1] {
        let old = tr + delta;
        let (mut lo, mut hi) = (old.min(tr), old.max(tr));
        for _ in 0..48 {
            let t = (lo + hi) / 2.;
            let q = exchange(t)?.0;
            if cap * (t - old) + q > 0. {
                hi = t
            } else {
                lo = t
            }
        }
        let t = (lo + hi) / 2.;
        let (q, min, mx) = exchange(t)?;
        out.push([
            n as f64,
            old - tr,
            t - tr,
            q,
            cap * (t - old),
            cap * (t - old) + q,
            min,
            mx,
        ]);
    }
    Ok(out)
}

/// Finite moving-material absorption cell. Normal photon four-momentum is
/// removed exactly, and the material invariant mass is updated in its
/// previous rest frame. Binding and internal heat are counted once.
/// This is a bounded H-only reaction/transport cell, not an Einstein evolution.
pub fn moving_cell(steps: usize) -> Result<Vec<[f64; 10]>> {
    let mut rows = Vec::new();
    for sgn in [-1., 1.] {
        let m0 = 9.3878299831e8;
        let mut m = m0;
        let mut beta = [0., 0., 0.02];
        let mut x = 0.15;
        let e = 13.7;
        let mut rays: Vec<_> = gauss(128)
            .into_iter()
            .map(|(mu, w)| (mu, 0.05 * w / 2. * (1. + sgn * 0.5 * p4(mu))))
            .collect();
        let mut rest = 0.;
        let mut heat = 0.;
        let mut absorbed = 0.;
        let mut lost4 = [0.; 4];
        let v0 = MaterialVelocity::new(beta).map_err(|e| format!("{e:?}"))?;
        let p0 = [v0.gamma() * m, 0., 0., v0.gamma() * m * beta[2]];
        for _ in 0..steps {
            let v = MaterialVelocity::new(beta).map_err(|e| format!("{e:?}"))?;
            let mut qn = [0.; 4];
            let mut bind = 0.;
            let mut num = 0.;
            for (mu, w) in &mut rays {
                // axisymmetric azimuth-average; transverse impulses cancel.
                let dir = [(1. - *mu * *mu).sqrt(), 0., *mu];
                let r = v
                    .normal_to_material_ray(e, dir)
                    .map_err(|e| format!("{e:?}"))?;
                let depth = 1e22 / steps as f64
                    * (1. - x)
                    * r.doppler()
                    * verner(0, r.energy_material_ev())?;
                let lost = *w * (-(-depth).exp_m1());
                *w *= (-depth).exp();
                if lost > 0. {
                    let q = photo(0, lost, r.energy_material_ev())?;
                    bind += q.binding;
                    num += q.de;
                    qn[0] += lost * e;
                    qn[3] += lost * e * *mu;
                }
            }
            let qm = v
                .normal_to_material_four_vector(qn)
                .map_err(|e| format!("{e:?}"))?;
            let ds = 2. * m * qm[0] + qm[0] * qm[0] - qm[3] * qm[3];
            let dm = ds / ((m * m + ds).sqrt() + m);
            let pn = [
                v.gamma() * m + qn[0],
                0.,
                0.,
                v.gamma() * m * beta[2] + qn[3],
            ];
            m += dm;
            rest += dm;
            heat += dm - bind;
            absorbed += num;
            x += num;
            beta = [0., 0., pn[3] / pn[0]];
            for k in 0..4 {
                lost4[k] += qn[k];
            }
        }
        let v = MaterialVelocity::new(beta).map_err(|e| format!("{e:?}"))?;
        let pn = [v.gamma() * m, 0., 0., v.gamma() * m * beta[2]];
        let residual = (pn[0] - p0[0] - lost4[0])
            .abs()
            .max((pn[3] - p0[3] - lost4[3]).abs());
        rows.push([
            steps as f64,
            sgn,
            absorbed,
            x,
            beta[2] - 0.02,
            rest,
            heat,
            rest - heat - absorbed * crate::rec_integrated::material::BIND[0],
            0.05 - absorbed - sum(rays.iter().map(|x| x.1)),
            residual,
        ]);
    }
    Ok(rows)
}
