use bianchi_rustcore::perturb::{
    background::{Background, BackgroundSettings, Cosmology, InitialLie, IonizationTable},
    los::{LineOfSight, SkySettings},
    mode::{Engine, ModeSettings},
};
fn main() -> Result<(), String> {
    let a: Vec<_> = std::env::args().collect();
    let step: f64 = a[1].parse().unwrap();
    let lm: usize = a[2].parse().unwrap();
    let shear: f64 = a[3].parse().unwrap();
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
    let ion = IonizationTable::new(vec![[0., 0., 0.], [2000., 0., 0.]], false)?;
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
    let engine = Engine::new(
        &bg,
        ModeSettings {
            source_lmax: lm,
            ibp: false,
            closure: false,
            ..Default::default()
        },
    )?;
    let low = Engine::new(
        &bg,
        ModeSettings {
            source_lmax: 2,
            ibp: false,
            closure: false,
            ..Default::default()
        },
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
    let norm = |x: &[bianchi_rustcore::perturb::algebra::C64]| {
        x.iter().map(|v| v.norm_sqr()).sum::<f64>().sqrt()
    };
    let rel = |x: &[bianchi_rustcore::perturb::algebra::C64],
               y: &[bianchi_rustcore::perturb::algebra::C64]| {
        norm(&x.iter().zip(y).map(|(x, y)| *x - *y).collect::<Vec<_>>()) / norm(y).max(1e-300)
    };
    println!("k,i,spatial_n,spatial_g,fd_n,fd_g,fd_z,rot_fd,source_tail,source_norm,full_direct,low_direct,old_los,local_norm");
    for kmpc in [0.0001, 0.001, 0.01] {
        let q = kmpc * bg.kappa_per_mpc;
        let k = [0.36 * q, -0.48 * q, 0.8 * q];
        let xi = [0.4 / q, 0.7 / q, -0.2 / q];
        let rec = engine.spatial_gauge_record(&k, &xi, los.i_obs)?;
        let r0 = engine.spatial_gauge_state(los.i_start, &k, &xi)?;
        let obs = engine.spatial_gauge_state(los.i_obs, &k, &xi)?;
        let want = los.local_intensity(&obs.jg[0])?;
        let f = los.direct_intensity(&k, &rec, &r0.jg[0])?;
        let rr = low.spatial_gauge_record(&k, &xi, los.i_obs)?;
        let l = los.direct_intensity(&k, &rr, &r0.jg[0])?;
        let old = los.respond(&k, &rr)?.t;
        let n = norm(&want);
        for i in [los.i_obs / 4, los.i_obs / 2, 3 * los.i_obs / 4] {
            let r = engine.spatial_gauge_audit(&k, &xi, i)?;
            println!(
                "{kmpc},{i},{},{:.17e},{:.17e},{:.17e},{n:.17e}",
                r.iter()
                    .map(|x| format!("{x:.17e}"))
                    .collect::<Vec<_>>()
                    .join(","),
                rel(&f, &want),
                rel(&l, &want),
                rel(&old, &want)
            );
        }
    }
    Ok(())
}
