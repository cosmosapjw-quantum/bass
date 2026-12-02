//! Controlled donor-opacity substitution. Not a self-consistent new
//! cosmology: same FLRW H, CAMB Tb and exterior ionization in each lane.
use bianchi_rustcore::perturb::algebra::C64;
use bianchi_rustcore::perturb::{
    background::{Background, BackgroundSettings, Cosmology, InitialLie, IonizationTable},
    los::{LineOfSight, SkySettings},
    mode::{Engine, ModeSettings},
};
use std::path::Path;
fn norm(v: &[C64]) -> f64 {
    v.iter().map(|v| v.norm_sqr()).sum::<f64>().sqrt()
}
fn donor(case: &str) -> Result<Vec<(f64, f64)>, String> {
    let mut out: Vec<(f64, f64)> = match case {
        "CAMB" => vec![],
        "REI_ZERO" | "REI_PLUS" => {
            let b: &[u8] = if case == "REI_ZERO" {
                include_bytes!("../../rust/bass_integrated/data/receivers/rei_zero.bin")
            } else {
                include_bytes!("../../rust/bass_integrated/data/receivers/rei_plus.bin")
            };
            b.chunks_exact(40)
                .map(|v| {
                    let f =
                        |i: usize| f64::from_le_bytes(v[8 * i..8 * (i + 1)].try_into().unwrap());
                    (1. / f(0) - 1., f(2))
                })
                .collect()
        }
        "REC_CANONICAL" | "REC_FINITE20" => {
            let path = if case == "REC_CANONICAL" {
                "research/bass_axial_native_20261202/REC_new_canonical.csv"
            } else {
                "research/bass_axial_native_20261202/REC_new_finite20.csv"
            };
            let s = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
            s.lines()
                .skip(1)
                .map(|l| {
                    let c: Vec<_> = l.split(',').collect();
                    let u = c[1].parse::<f64>().map_err(|e| e.to_string())?;
                    let x = c[2].parse::<f64>().map_err(|e| e.to_string())?;
                    Ok(((-u).exp() - 1., x))
                })
                .collect::<Result<Vec<_>, String>>()?
        }
        _ => return Err("case".into()),
    };
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(out)
}
fn ionization(case: &str) -> Result<IonizationTable, String> {
    let path = "research/r160_cloud_perturbed_lie_sky/RESULTS/camb_xe_tb.txt";
    let base = IonizationTable::load(Path::new(path))?;
    let s = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    let mut zz: Vec<f64> = s
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(|l| l.split_whitespace().next().unwrap().parse::<f64>().unwrap())
        .collect();
    let d = donor(case)?;
    zz.extend(d.iter().step_by(8).map(|q| q.0));
    if let Some(q) = d.last() {
        zz.push(q.0);
    }
    zz.sort_by(f64::total_cmp);
    zz.dedup();
    let mut rows = vec![];
    for z in zz {
        let mut xe = base.xe_at(z);
        if !d.is_empty() && z > d[0].0 && z < d.last().unwrap().0 {
            let i = d.partition_point(|v| v.0 <= z) - 1;
            let p = d[i];
            let q = d[i + 1];
            let t = (z - p.0) / (q.0 - p.0);
            let v = p.1 + t * (q.1 - p.1);
            // C1 taper at both edges; no extrapolation. Same taper for pair.
            let h = (d.last().unwrap().0 - d[0].0) * 0.1;
            let t = ((z - d[0].0) / h)
                .min((d.last().unwrap().0 - z) / h)
                .clamp(0., 1.);
            xe += (v - xe) * t * t * (3. - 2. * t);
        }
        rows.push([z, xe, base.tb_at(z).unwrap_or(0.)]);
    }
    IonizationTable::new(rows, true)
}
fn main() -> Result<(), String> {
    let a: Vec<_> = std::env::args().collect();
    let case = &a[1];
    let step = a[2].parse::<f64>().unwrap();
    let lm = a[3].parse::<usize>().unwrap();
    let shear = a[4].parse::<f64>().unwrap();
    let cos = Cosmology {
        h: 0.6736,
        omega_b: 0.02237,
        omega_c: 0.12,
        omega_lambda: 0.6847,
        t_cmb: 2.7255,
        n_eff: 3.046,
        y_he: 0.245,
        z_ini: 1e6,
    };
    let ion = ionization(case)?;
    let bg = Background::build(
        BackgroundSettings {
            cosmology: cos,
            lie: InitialLie {
                shear: [[-shear, 0., 0.], [0., -shear, 0.], [0., 0., 2. * shear]],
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
            ray_lmax: 12,
            ..Default::default()
        },
    )?;
    let eng = Engine::new(
        &bg,
        ModeSettings {
            dmax: step,
            source_lmax: lm,
            ibp: false,
            closure: false,
            ..Default::default()
        },
    )?;
    let l2 = |v: &[C64]| norm(&v[4..9]);
    println!("k,t2,e2,b2,full_t2,local_t2,full_local,low_local,ham,mom,tau");
    for kmpc in [0.0001, 0.0003, 0.001] {
        let q = kmpc * bg.kappa_per_mpc;
        let k = [0.36 * q, -0.48 * q, 0.8 * q];
        let (r, d) = eng.run_to(&k, los.i_obs)?;
        let mut raw = r.clone();
        let nl = (lm + 1) * (lm + 1);
        for v in raw.scatter.iter_mut().chain(raw.metric.iter_mut()) {
            let mut w = vec![];
            for i in 0..3 {
                w.extend_from_slice(&v[i * nl..i * nl + 9]);
            }
            *v = w;
        }
        let old = los.respond(&k, &raw)?;
        let initial = if los.i_start == 0 {
            eng.initial_state(&k)
        } else {
            eng.final_state(&k, (los.i_start as f64 - 0.25) * step)?
        };
        let end = eng.final_state(&k, (los.i_obs as f64 - 0.25) * step)?;
        let local = los.local_intensity(&end.jg[0])?;
        let full = los.direct_intensity(&k, &r, &initial.jg[0])?;
        let low = los.direct_intensity(&k, &raw, &initial.jg[0])?;
        let err = |v: &[C64]| {
            norm(
                &v.iter()
                    .zip(&local)
                    .map(|(x, y)| *x - *y)
                    .collect::<Vec<_>>(),
            ) / norm(&local).max(1e-300)
        };
        println!(
            "{kmpc},{},{},{},{},{},{},{},{},{},{}",
            l2(&old.t),
            l2(&old.e),
            l2(&old.b),
            l2(&full),
            l2(&local),
            err(&full),
            err(&low),
            d.hamiltonian,
            d.momentum,
            bg.points[los.i_obs].tau
        );
    }
    Ok(())
}
