//! R160: covariance of the observed CMB harmonics C^{XY}_{lm,l'm'} for linear
//! primordial perturbations on a nonperturbative Bianchi background (THEORY D1-D10
//! of research/r160_cloud_perturbed_lie_sky). Every Bianchi family enters only
//! through its Hubble-normalized Lie data (N, A); the shear is integrated exactly.
use bianchi_rustcore::geom::lie::canonical_algebra;
use bianchi_rustcore::perturb::background::{Background, BackgroundSettings, Cosmology, InitialLie, IonizationTable, H100_S};
use bianchi_rustcore::perturb::covariance::{assemble, flrw_spectra, Band, CovarianceSettings, Diagnostics, Primordial, RadialGrid, PAIR_NAMES};
use bianchi_rustcore::perturb::los::{mean_sky, LineOfSight, SkySettings};
use bianchi_rustcore::perturb::mode::{Engine, ModeSettings};
use bianchi_rustcore::kinetic::spin_sht::index;
use nalgebra::Matrix3;
use std::collections::BTreeMap;
use std::fs;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

const HELP: &str = "perturbed_sky --out NEW_DIRECTORY --ionization TABLE \
[--family FLRW|I|II|III|IV|V|VI0|VIh[:h]|VIstar|VII0|VIIh[:h]|VIII|IX --scale S | --n 'n11 n22 n33 n12 n13 n23' --a 'a1 a2 a3'] \
[--shear 's11 s22 s33 s12 s13 s23'] (Hubble-normalized Lie data and shear on the initial slice; the shear must carry no Codazzi flux) \
[--h 0.6736 --omega-b 0.02237 --omega-c 0.12 --omega-lambda flat|X --t-cmb 2.7255 --n-eff 3.046 --y-he 0.245 --z-ini 1e6] \
[--bg-lmax 12 --step 0.005 --cfl 0.25 --dmax 0.04] \
[--lmax 12 --remainder-lmax 4 --ray-lmax 8 --boost 'bx by bz'] \
[--k-min 1e-5 --k-lin 2e-3 --k-max 0.02 --n-log 60 --dk 1e-4 --n-mu 8 --n-phi 16 --band 2] \
[--a-s 2.1e-9 --n-s 0.9649 --k-pivot 0.05] \
[--flat-min-ratio 10] [--control flrw|none --flrw-k-max 0.05 --flrw-dk 3.6e-5 --flrw-n-log 120]. \
TABLE: columns z x_e [T_b] (x_e per hydrogen). Writes run.txt, cl.tsv, clm.tsv, band.tsv, biposh.tsv, \
flrw_cl.tsv and mean_alm.tsv (muK, muK^2).";

type Error = Box<dyn std::error::Error>;

fn args() -> Result<BTreeMap<String, String>, Error> {
    let known = [
        "out", "ionization", "family", "scale", "n", "a", "shear", "h", "omega-b", "omega-c", "omega-lambda", "t-cmb", "n-eff", "y-he", "z-ini",
        "bg-lmax", "step", "cfl", "dmax", "lmax", "remainder-lmax", "ray-lmax", "boost", "k-min", "k-lin", "k-max", "n-log", "dk", "n-mu", "n-phi",
        "band", "a-s", "n-s", "k-pivot", "flat-min-ratio", "control", "flrw-k-max", "flrw-dk", "flrw-n-log",
    ];
    let mut out = BTreeMap::new();
    let mut it = std::env::args().skip(1);
    while let Some(k) = it.next() {
        if k == "--help" || k == "-h" {
            println!("{HELP}");
            std::process::exit(0);
        }
        let key = k.strip_prefix("--").ok_or("expected --option value pairs")?;
        if !known.contains(&key) {
            return Err(format!("unknown option --{key}\n{HELP}").into());
        }
        out.insert(key.to_string(), it.next().ok_or("missing option value")?);
    }
    Ok(out)
}

fn num(a: &BTreeMap<String, String>, k: &str, d: f64) -> Result<f64, Error> {
    match a.get(k) {
        Some(v) => Ok(v.parse::<f64>().map_err(|_| format!("--{k}: not a number"))?),
        None => Ok(d),
    }
}

fn list<const N: usize>(a: &BTreeMap<String, String>, k: &str) -> Result<Option<[f64; N]>, Error> {
    let Some(v) = a.get(k) else { return Ok(None) };
    let x: Result<Vec<f64>, _> = v.split(|c: char| c == ',' || c.is_whitespace()).filter(|s| !s.is_empty()).map(str::parse::<f64>).collect();
    let x = x.map_err(|_| format!("--{k}: expected {N} numbers"))?;
    if x.len() != N {
        return Err(format!("--{k}: expected {N} numbers").into());
    }
    Ok(Some(std::array::from_fn(|i| x[i])))
}

fn sym(v: [f64; 6]) -> [[f64; 3]; 3] {
    [[v[0], v[3], v[4]], [v[3], v[1], v[5]], [v[4], v[5], v[2]]]
}

fn writer(dir: &Path, name: &str) -> Result<BufWriter<fs::File>, Error> {
    Ok(BufWriter::new(fs::File::create(dir.join(name))?))
}

fn diag_line(d: &Diagnostics) -> String {
    format!(
        "modes {} seconds {:.1} max_remainder_tail {:.3e} max_hamiltonian {:.3e} max_momentum {:.3e} max_antisymmetric_ricci {:.3e}",
        d.modes, d.seconds, d.max_tail, d.max_hamiltonian, d.max_momentum, d.max_antisymmetric_ricci
    )
}

fn main() -> Result<(), Error> {
    let a = args()?;
    let out = PathBuf::from(a.get("out").ok_or(HELP)?);
    if out.exists() {
        return Err(format!("{} exists; --out must name a new directory", out.display()).into());
    }
    let ion = IonizationTable::load(Path::new(a.get("ionization").ok_or("--ionization TABLE is required")?))?;
    let step = num(&a, "step", 0.005)?;
    let mut cos = Cosmology {
        h: num(&a, "h", 0.6736)?,
        omega_b: num(&a, "omega-b", 0.02237)?,
        omega_c: num(&a, "omega-c", 0.12)?,
        omega_lambda: 0.0,
        t_cmb: num(&a, "t-cmb", 2.7255)?,
        n_eff: num(&a, "n-eff", 3.046)?,
        y_he: num(&a, "y-he", 0.245)?,
        z_ini: num(&a, "z-ini", 1e6)?,
    };
    cos.omega_lambda = match a.get("omega-lambda").map(String::as_str) {
        None | Some("flat") => 1.0 - (cos.omega_b + cos.omega_c + cos.omega_gamma_h2() + cos.omega_nu_h2()) / (cos.h * cos.h),
        Some(v) => v.parse::<f64>().map_err(|_| "--omega-lambda: flat or a number")?,
    };
    // Today (T = T_CMB) on the storage grid in FLRW.
    cos.z_ini = (((1.0 + cos.z_ini).ln() / step).round() * step).exp() - 1.0;
    let (n, avec) = match (list::<6>(&a, "n")?, list::<3>(&a, "a")?) {
        (Some(n), a3) => (sym(n), a3.unwrap_or([0.0; 3])),
        (None, Some(a3)) => ([[0.0; 3]; 3], a3),
        (None, None) => {
            let fam = a.get("family").map(String::as_str).unwrap_or("FLRW");
            canonical_algebra(fam, num(&a, "scale", 0.0)?, &Matrix3::identity())?
        }
    };
    let shear = list::<6>(&a, "shear")?.map(sym).unwrap_or([[0.0; 3]; 3]);
    let bg_lmax = num(&a, "bg-lmax", 12.0)? as usize;
    let lie = InitialLie { shear, n, a: avec };
    let mset = ModeSettings { cfl: num(&a, "cfl", 0.25)?, dmax: num(&a, "dmax", 0.04)?, ..Default::default() };
    let boost = list::<3>(&a, "boost")?.unwrap_or([0.0; 3]);
    let sky = SkySettings {
        lmax: num(&a, "lmax", 12.0)? as usize,
        remainder_lmax: num(&a, "remainder-lmax", 4.0)? as usize,
        ray_lmax: num(&a, "ray-lmax", 8.0)? as usize,
        boost,
        ..Default::default()
    };
    let prim = Primordial { a_s: num(&a, "a-s", 2.1e-9)?, n_s: num(&a, "n-s", 0.9649)?, k_pivot: num(&a, "k-pivot", 0.05)? };
    let cset = CovarianceSettings {
        radial: RadialGrid {
            k_min: num(&a, "k-min", 1e-5)?,
            k_lin: num(&a, "k-lin", 2e-3)?,
            k_max: num(&a, "k-max", 0.02)?,
            n_log: num(&a, "n-log", 60.0)? as usize,
            dk: num(&a, "dk", 1e-4)?,
        },
        n_mu: num(&a, "n-mu", 8.0)? as usize,
        n_phi: num(&a, "n-phi", 16.0)? as usize,
        band: num(&a, "band", 2.0)? as usize,
        primordial: prim,
    };
    let control = a.get("control").map(String::as_str).unwrap_or("flrw");
    if !matches!(control, "flrw" | "none") {
        return Err("--control flrw|none".into());
    }
    let t_all = std::time::Instant::now();
    let bg = Background::build(BackgroundSettings { cosmology: cos.clone(), lie: lie.clone(), lmax: bg_lmax, step, z_end: -0.02, substeps: 4, collisions: Default::default() }, &ion)?;
    let eng = Engine::new(&bg, mset.clone())?;
    let los = LineOfSight::new(&bg, sky.clone())?;
    // E7: the flat-symbol approximation is not a curved-space harmonic
    // basis at small k. Fail the entire requested domain, never silently
    // remove a direction or radial point from the covariance measure.
    let guard=num(&a,"flat-min-ratio",10.)?;
    let (radial,_)=cset.radial.nodes()?;
    let mut min_ratio=f64::INFINITY;
    for (direction,_) in bianchi_rustcore::perturb::covariance::hemisphere(cset.n_mu,cset.n_phi)?{
        let k=direction.map(|v|v*radial[0]*bg.kappa_per_mpc);
        min_ratio=min_ratio.min(eng.guard_flat_symbol(&k,los.i_obs,guard)?);
    }
    fs::create_dir_all(&out)?;
    let t_uk = cos.t_cmb * 1e6;
    let p_obs = &bg.points[los.i_obs];
    let sig2_obs: f64 = p_obs.sigma.iter().flatten().map(|v| v * v).sum::<f64>() / 6.0;
    let mut run = writer(&out, "run.txt")?;
    writeln!(run, "flat_symbol_guard factor {guard} sampled_min_ratio {min_ratio}")?;
    writeln!(run, "R160 perturbed_sky (THEORY D1-D10); options {:?}", a)?;
    writeln!(run, "cosmology h {} omega_b {} omega_c {} omega_lambda {:.12} t_cmb {} n_eff {} y_he {} z_ini {:.6}", cos.h, cos.omega_b, cos.omega_c, cos.omega_lambda, cos.t_cmb, cos.n_eff, cos.y_he, cos.z_ini)?;
    writeln!(run, "initial lie n {:?} a {:?} shear {:?}", lie.n, lie.a, lie.shear)?;
    writeln!(
        run,
        "background eta0 {:.6} eta_obs {:.6} H0/(100 km/s/Mpc) {:.6} Sigma^2_obs {:.3e} N_obs {:?} A_obs {:?} max_gauss {:.2e} max_dipole {:.2e} tau_obs {:.6e} i_start {} nodes {}",
        bg.eta0,
        p_obs.eta,
        bg.h_ini_s * p_obs.ln_h.exp() / H100_S,
        sig2_obs,
        p_obs.n,
        p_obs.a,
        bg.max_gauss,
        bg.max_dipole,
        los.tau_obs,
        los.i_start,
        los.nodes()
    )?;
    // FLRW reference (control variate) on the same cosmology and ionization history.
    let reference = if control == "flrw" {
        let bgf = Background::build(BackgroundSettings { cosmology: cos.clone(), lie: InitialLie::default(), lmax: bg_lmax, step, z_end: -0.02, substeps: 4, collisions: Default::default() }, &ion)?;
        Some(bgf)
    } else {
        None
    };
    let ref_parts = match &reference {
        Some(bgf) => {
            let ef = Engine::new(bgf, mset.clone())?;
            let lf = LineOfSight::new(bgf, SkySettings { boost: [0.0; 3], ..sky.clone() })?;
            let dense = RadialGrid { k_max: num(&a, "flrw-k-max", 0.05)?, dk: num(&a, "flrw-dk", 3.6e-5)?, n_log: num(&a, "flrw-n-log", 120.0)? as usize, ..cset.radial.clone() };
            let (cl, d) = flrw_spectra(&ef, &lf, &dense, &prim)?;
            writeln!(run, "flrw_dense {}", diag_line(&d))?;
            let mut f = writer(&out, "flrw_cl.tsv")?;
            writeln!(f, "ell\tTT\tEE\tTE\tBB")?;
            for (l, c) in cl.iter().enumerate() {
                writeln!(f, "{l}\t{:.10e}\t{:.10e}\t{:.10e}\t{:.10e}", c[0] * t_uk * t_uk, c[1] * t_uk * t_uk, c[2] * t_uk * t_uk, c[3] * t_uk * t_uk)?;
            }
            Some((ef, lf, cl))
        }
        None => None,
    };
    let (band, diag) = assemble((&eng, &los), ref_parts.as_ref().map(|(e, l, c)| (e, l, c.as_slice())), &cset)?;
    writeln!(run, "covariance {} control {control}", diag_line(&diag))?;
    write_band(&out, &band, t_uk * t_uk)?;
    let mean = mean_sky(&bg, los.i_obs, sky.lmax, &boost, t_uk)?;
    let mut f = writer(&out, "mean_alm.tsv")?;
    writeln!(f, "ell\tm\tT_re\tT_im\tE_re\tE_im\tB_re\tB_im")?;
    for l in 0..=sky.lmax {
        for m in -(l as i64)..=(l as i64) {
            let i = index(l, m);
            writeln!(f, "{l}\t{m}\t{:.10e}\t{:.10e}\t{:.10e}\t{:.10e}\t{:.10e}\t{:.10e}", mean[0][i].re, mean[0][i].im, mean[1][i].re, mean[1][i].im, mean[2][i].re, mean[2][i].im)?;
        }
    }
    writeln!(run, "total_seconds {:.1}", t_all.elapsed().as_secs_f64())?;
    println!("wrote {}", out.display());
    Ok(())
}

fn write_band(out: &Path, band: &Band, unit: f64) -> Result<(), Error> {
    let mut f = writer(out, "cl.tsv")?;
    writeln!(f, "ell\t{}", PAIR_NAMES.join("\t"))?;
    for (l, c) in band.cl().iter().enumerate() {
        write!(f, "{l}")?;
        for v in c {
            write!(f, "\t{:.10e}", v * unit)?;
        }
        writeln!(f)?;
    }
    let mut f = writer(out, "clm.tsv")?;
    writeln!(f, "ell\tm\tTT\tEE\tBB\tTE_re\tTE_im\tTB_re\tTB_im\tEB_re\tEB_im")?;
    for l in 0..=band.lmax {
        for m in -(l as i64)..=(l as i64) {
            let g = |p: usize| band.get(p, l, m, l, m).unwrap() * unit;
            let (tt, te, tb, ee, eb, bb) = (g(0), g(1), g(2), g(3), g(4), g(5));
            writeln!(f, "{l}\t{m}\t{:.10e}\t{:.10e}\t{:.10e}\t{:.10e}\t{:.10e}\t{:.10e}\t{:.10e}\t{:.10e}\t{:.10e}", tt.re, ee.re, bb.re, te.re, te.im, tb.re, tb.im, eb.re, eb.im)?;
        }
    }
    let mut f = writer(out, "band.tsv")?;
    writeln!(f, "pair\tell\tm\tellp\tmp\tre\tim")?;
    for (p, name) in PAIR_NAMES.iter().enumerate() {
        for l in 0..=band.lmax {
            for lp in l.saturating_sub(band.band)..=(l + band.band).min(band.lmax) {
                for m in -(l as i64)..=(l as i64) {
                    for mp in -(lp as i64)..=(lp as i64) {
                        let v = band.get(p, l, m, lp, mp).unwrap() * unit;
                        writeln!(f, "{name}\t{l}\t{m}\t{lp}\t{mp}\t{:.10e}\t{:.10e}", v.re, v.im)?;
                    }
                }
            }
        }
    }
    let mut f = writer(out, "biposh.tsv")?;
    writeln!(f, "pair\tL\tell\tellp\tM\tre\tim")?;
    for (p, name) in PAIR_NAMES.iter().enumerate() {
        for big_l in 0..=band.band {
            for (l, lp, bm, v) in band.biposh(p, big_l) {
                let v = v * unit;
                writeln!(f, "{name}\t{big_l}\t{l}\t{lp}\t{bm}\t{:.10e}\t{:.10e}", v.re, v.im)?;
            }
        }
    }
    Ok(())
}
