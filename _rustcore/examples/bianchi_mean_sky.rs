//! Mean (homogeneous-background) CMB temperature sky per Bianchi type (R161).
//!
//! For each family the full-cosmology H background (Lie hierarchy, adaptive IMEX
//! Thomson, photons, neutrinos, baryons, CDM, Lambda, recombination history) is
//! integrated from z_ini to today, and `los::mean_sky` reads the observed
//! temperature anisotropy off the photon harmonics at the observer (exact for a
//! homogeneous background: no line-of-sight sum is needed). The map is written on a
//! longitude-latitude grid for plotting.
//!
//! cargo run --release --example bianchi_mean_sky -- OUT_DIR [LMAX] [IONIZATION_TSV]

use bianchi_rustcore::kinetic::spin_sht::index;
use bianchi_rustcore::perturb::background::{Background, BackgroundSettings, Collisions, Cosmology, InitialLie, IonizationTable};
use bianchi_rustcore::perturb::los::{mean_sky, ylm_all};
use std::io::Write;

type T3 = [[f64; 3]; 3];

fn diag(a: f64, b: f64, c: f64) -> T3 {
    [[a, 0.0, 0.0], [0.0, b, 0.0], [0.0, 0.0, c]]
}

fn main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().collect();
    let out = std::path::PathBuf::from(args.get(1).ok_or("usage: bianchi_mean_sky OUT_DIR [LMAX] [IONIZATION_TSV]")?);
    let lmax: usize = args.get(2).map(|s| s.parse().unwrap()).unwrap_or(12);
    std::fs::create_dir_all(&out).map_err(|e| e.to_string())?;
    let ion = match args.get(3) {
        Some(p) => IonizationTable::load(std::path::Path::new(p))?,
        None => {
            // fully ionized early, smooth recombination at z ~ 1090, residual 2e-4
            let rows = (0..400)
                .map(|i| {
                    let z = 10f64.powf(-1.0 + 7.5 * i as f64 / 399.0);
                    let xe = 2e-4 + (1.16 - 2e-4) / (1.0 + ((1090.0 - z) / 60.0).exp());
                    [z, xe, 0.0]
                })
                .collect();
            IonizationTable::new(rows, false)?
        }
    };
    let cos = Cosmology { h: 0.6736, omega_b: 0.02237, omega_c: 0.12, omega_lambda: 0.6847, t_cmb: 2.7255, n_eff: 3.046, y_he: 0.245, z_ini: 1e6 };
    // Hubble-normalized data on the initial slice (z = 1e6); every choice is
    // diagonal, so the untilted Codazzi constraint holds (class B: Sigma_11 = 0,
    // N_11 = 0 with A along e_1).
    let (s, n, a) = (1e-4, 3e-6, 3e-6);
    let fam: Vec<(&str, InitialLie)> = vec![
        ("FLRW", InitialLie { shear: diag(0.0, 0.0, 0.0), n: diag(0.0, 0.0, 0.0), a: [0.0; 3] }),
        ("I", InitialLie { shear: diag(2.0 * s, -s, -s), n: diag(0.0, 0.0, 0.0), a: [0.0; 3] }),
        ("II", InitialLie { shear: diag(-2.0 * s, s, s), n: diag(n, 0.0, 0.0), a: [0.0; 3] }),
        ("VI0", InitialLie { shear: diag(0.0, s, -s), n: diag(0.0, n, -n), a: [0.0; 3] }),
        ("VII0", InitialLie { shear: diag(0.0, s, -s), n: diag(0.0, n, n), a: [0.0; 3] }),
        ("VIII", InitialLie { shear: diag(2.0 * s, -s, -s), n: diag(-n, n, n), a: [0.0; 3] }),
        ("IX", InitialLie { shear: diag(2.0 * s, -s, -s), n: diag(n, n, n), a: [0.0; 3] }),
        ("IV", InitialLie { shear: diag(0.0, s, -s), n: diag(0.0, 0.0, n), a: [a, 0.0, 0.0] }),
        ("V", InitialLie { shear: diag(0.0, s, -s), n: diag(0.0, 0.0, 0.0), a: [a, 0.0, 0.0] }),
        ("VIh", InitialLie { shear: diag(0.0, s, -s), n: diag(0.0, n, -n), a: [a, 0.0, 0.0] }),
        ("VIIh", InitialLie { shear: diag(0.0, s, -s), n: diag(0.0, n, n), a: [a, 0.0, 0.0] }),
    ];
    let t_uk = cos.t_cmb * 1e6;
    let (nlon, nlat) = (240usize, 120usize);
    let mut summary = std::fs::File::create(out.join("summary.tsv")).map_err(|e| e.to_string())?;
    writeln!(summary, "family\trms_uK\tC2\tC3\tC4\tC5\tC6\tsigma2_today\tN_today\tA_today\tseconds").unwrap();
    for (name, lie) in fam {
        let t0 = std::time::Instant::now();
        let set = BackgroundSettings { cosmology: cos.clone(), lie, lmax, step: 0.005, z_end: -0.02, substeps: 4, collisions: Collisions::default() };
        let bg = Background::build(set, &ion)?;
        let i_obs = (bg.eta0 / bg.settings.step).round() as usize;
        let [at, _, _] = mean_sky(&bg, i_obs, lmax, &[0.0; 3], t_uk)?;
        let p = &bg.points[i_obs];
        let mut f = std::fs::File::create(out.join(format!("{name}.tsv"))).map_err(|e| e.to_string())?;
        writeln!(f, "lon_deg\tlat_deg\tdT_uK").unwrap();
        let mut sum2 = 0.0;
        let mut wsum = 0.0;
        for j in 0..nlat {
            let lat = -90.0 + 180.0 * (j as f64 + 0.5) / nlat as f64;
            for i in 0..nlon {
                let lon = -180.0 + 360.0 * (i as f64 + 0.5) / nlon as f64;
                let (cl, sl) = (lat.to_radians().cos(), lat.to_radians().sin());
                let e = [cl * lon.to_radians().cos(), cl * lon.to_radians().sin(), sl];
                let y = ylm_all(lmax, &e);
                // the monopole (l = 0) is the mean temperature; the dipole of an
                // untilted background vanishes up to truncation
                let t: f64 = (1..=lmax).map(|l| (-(l as i64)..=(l as i64)).map(|m| (at[index(l, m)] * y[index(l, m)]).re).sum::<f64>()).sum();
                writeln!(f, "{lon:.3}\t{lat:.3}\t{t:.6e}").unwrap();
                sum2 += t * t * cl;
                wsum += cl;
            }
        }
        let cl_of = |l: usize| (-(l as i64)..=(l as i64)).map(|m| at[index(l, m)].norm_sqr()).sum::<f64>() / (2 * l + 1) as f64;
        let s2: f64 = p.sigma.iter().flatten().map(|v| v * v).sum::<f64>() / 6.0;
        let nn: f64 = p.n.iter().flatten().map(|v| v * v).sum::<f64>().sqrt();
        let aa: f64 = p.a.iter().map(|v| v * v).sum::<f64>().sqrt();
        let el = t0.elapsed().as_secs_f64();
        writeln!(summary, "{name}\t{:.4e}\t{:.4e}\t{:.4e}\t{:.4e}\t{:.4e}\t{:.4e}\t{s2:.3e}\t{nn:.3e}\t{aa:.3e}\t{el:.1}",
            (sum2 / wsum).sqrt(), cl_of(2), cl_of(3), cl_of(4), cl_of(5), cl_of(6)).unwrap();
        eprintln!("{name}: rms {:.3e} uK, C2 {:.3e}, |N| {nn:.2e}, |A| {aa:.2e}, {el:.1} s", (sum2 / wsum).sqrt(), cl_of(2));
    }
    Ok(())
}
