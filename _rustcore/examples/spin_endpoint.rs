//! Bounded spin-resolved LOS on native perturbation histories; writes CSV to stdout.
use bianchi_rustcore::kinetic::spin_sht::{index, modes};
use bianchi_rustcore::perturb::{
    algebra::C64,
    background::{Background, BackgroundSettings, Cosmology, InitialLie, IonizationTable},
    los::{LineOfSight, SkySettings},
    mode::{Engine, ModeRecord, ModeSettings},
};
fn norm(v: &[C64]) -> f64 {
    v.iter().map(|x| x.norm_sqr()).sum::<f64>().sqrt()
}
fn diff(x: &[C64], y: &[C64]) -> f64 {
    norm(&x.iter().zip(y).map(|(a, b)| *a - *b).collect::<Vec<_>>())
}
fn main() -> Result<(), String> {
    let a: Vec<String> = std::env::args().collect();
    if a.len() != 7 {
        return Err("spin_endpoint controls|mode|gauge step lmax ray_lmax shear xe".into());
    }
    let kind = &a[1];
    let step: f64 = a[2].parse().map_err(|_| "step")?;
    let lm = a[3].parse().map_err(|_| "lmax")?;
    let ray = a[4].parse().map_err(|_| "ray")?;
    let shear: f64 = a[5].parse().map_err(|_| "shear")?;
    let xe: f64 = a[6].parse().map_err(|_| "xe")?;
    let cos = Cosmology {
        h: 0.6736,
        omega_b: 0.02237,
        omega_c: 0.12,
        omega_lambda: 0.6847,
        t_cmb: 2.7255,
        n_eff: 3.046,
        y_he: 0.245,
        z_ini: 2000.,
    };
    let ion = IonizationTable::new(vec![[0., xe, 0.], [2000., xe, 0.]], false)?;
    let bg = Background::build(
        BackgroundSettings {
            cosmology: cos,
            lie: InitialLie {
                shear: [
                    [-shear, 0.22 * shear, 0.13 * shear],
                    [0.22 * shear, -0.5 * shear, 0.19 * shear],
                    [0.13 * shear, 0.19 * shear, 1.5 * shear],
                ],
                ..Default::default()
            },
            lmax: lm,
            step,
            z_end: -0.02,
            substeps: 4,
            collisions: Default::default(),
        },
        &ion,
    )?;
    let los = LineOfSight::new(
        &bg,
        SkySettings {
            lmax: 4,
            remainder_lmax: 4,
            ray_lmax: ray,
            ..Default::default()
        },
    )?;
    let z = C64::new(0., 0.);
    let k0 = [0.; 3];
    let empty = vec![vec![z; modes(lm)]; 3];
    let mut ini = empty.clone();
    println!("case,channel,signal,absolute_error,relative_error");
    if kind == "controls" {
        let ends = [los.i_start, los.i_obs];
        let mut rec = ModeRecord {
            index: ends.to_vec(),
            eta: ends.map(|i| bg.points[i].eta).to_vec(),
            scatter: vec![vec![z; 27]; 2],
            metric: vec![vec![z; 27]; 2],
            ibp: vec![z; 2],
        };
        for (slot, row) in ini.iter_mut().enumerate() {
            row[index(4, 1)] = C64::new(0.15 * (slot + 1) as f64, -0.21 * (3 - slot) as f64);
        }
        let d = los.direct_stokes(&k0, &rec, &ini)?;
        if shear == 0. && xe == 0. {
            let jbar = bg.points[los.i_obs].jg[0][0].re / (4. * std::f64::consts::PI).sqrt();
            let fac = 1. / (4. * jbar);
            let ix = index(4, 1);
            let vals = [
                ini[0][ix] * fac,
                -(ini[2][ix] + ini[1][ix]) * (0.5 * fac),
                (ini[2][ix] - ini[1][ix]) * C64::new(0., 0.5 * fac),
            ];
            for s in 0..3 {
                let mut want = vec![z; modes(4)];
                want[ix] = vals[s];
                let e = diff(&d[s], &want);
                println!(
                    "l4_boundary,{s},{:.16e},{e:.16e},{:.16e}",
                    norm(&want),
                    e / norm(&want)
                );
                if e / norm(&want) > 1e-10 {
                    return Err("analytic spin endpoint mismatch".into());
                }
            }
        }
        for coef in &mut rec.metric {
            for s in 0..3 {
                coef[9 * s + index(2, 1)] = C64::new(0.15 * (s + 1) as f64, -0.21 * (3 - s) as f64);
            }
        }
        let a = los.direct_stokes(&k0, &rec, &empty)?;
        // Legacy Cartesian tensor route needs three time knots for its IBP spline.
        let mid = (ends[0] + ends[1]) / 2;
        rec.index.insert(1, mid);
        rec.eta.insert(1, bg.points[mid].eta);
        rec.metric.insert(1, rec.metric[0].clone());
        rec.scatter.insert(1, rec.scatter[0].clone());
        rec.ibp.push(z);
        let cmp = los.respond(&k0, &rec)?;
        for (s, y) in [cmp.t, cmp.e, cmp.b].iter().enumerate() {
            let e = diff(&a[s], y);
            println!(
                "cartesian,{s},{:.16e},{e:.16e},{:.16e}",
                norm(y),
                e / norm(y).max(1e-300)
            );
            if shear == 0. && xe == 0. && e / norm(y).max(1e-300) > 1e-9 {
                return Err("Cartesian convention mismatch".into());
            }
        }
        let mut bad = rec;
        bad.ibp[0] = C64::new(1., 0.);
        if los.direct_stokes(&k0, &bad, &empty).is_ok() {
            return Err("IBP removed source accepted".into());
        }
        bad.ibp[0] = z;
        bad.metric[0][0] = C64::new(f64::NAN, 0.);
        if los.direct_stokes(&k0, &bad, &empty).is_ok() {
            return Err("nonfinite source accepted".into());
        }
        bad.metric[0][0] = z;
        bad.eta[1] = -1.;
        if los.direct_stokes(&k0, &bad, &empty).is_ok() {
            return Err("source on a different time grid accepted".into());
        }
        let mut corrupt = empty.clone();
        corrupt[2].clear();
        if los.local_stokes(&corrupt).is_ok() {
            return Err("mismatched local helicity blocks accepted".into());
        }
        return Ok(());
    }
    let en = Engine::new(
        &bg,
        ModeSettings {
            source_lmax: lm,
            ibp: false,
            closure: false,
            dmax: 2. * step,
            vis_dmax: 2. * step,
            ..Default::default()
        },
    )?;
    for kmpc in [0.0001, 0.0003] {
        let q = kmpc * bg.kappa_per_mpc;
        let k = [0.36 * q, -0.48 * q, 0.8 * q];
        let (rec, initial, local) = match kind.as_str() {
            "mode" => {
                let (state, rec, _) = en.run_to_with_state(&k, los.i_obs)?;
                let initial = if los.i_start == 0 {
                    en.initial_state(&k)
                } else {
                    en.run_to_with_state(&k, los.i_start)?.0
                };
                (rec, initial.jg, state.jg)
            }
            "gauge" => {
                let xi = [0.4 / q, 0.7 / q, -0.2 / q];
                (
                    en.spatial_gauge_record(&k, &xi, los.i_obs)?,
                    en.spatial_gauge_state(los.i_start, &k, &xi)?.jg,
                    en.spatial_gauge_state(los.i_obs, &k, &xi)?.jg,
                )
            }
            _ => return Err("case".into()),
        };
        let a = los.direct_stokes(&k, &rec, &initial)?;
        let b = los.local_stokes(&local)?;
        for s in 0..3 {
            let e = diff(&a[s], &b[s]);
            let n = norm(&b[s]);
            println!(
                "{kind}_{kmpc},{s},{n:.16e},{e:.16e},{:.16e}",
                e / n.max(1e-300)
            );
        }
    }
    Ok(())
}
