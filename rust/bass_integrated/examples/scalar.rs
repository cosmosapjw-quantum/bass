use bass_integrated::{scalar::*, Result};
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let k: f64 = a[1].parse().unwrap();
    let l: usize = a[2].parse().unwrap();
    let order: usize = a[3].parse().unwrap();
    let threshold: f64 = a[4].parse().unwrap();
    let rtol: f64 = a[5].parse().unwrap();
    let aware = a[6] == "1";
    let consistent = a[7] == "1";
    let c = Case {
        k,
        l,
        order,
        threshold,
        derivative_aware: aware,
    };
    let o = Opacity::new();
    let t = std::time::Instant::now();
    let (y, w, sw, ham) = run(&o, c, rtol, consistent)?;
    let ls = [2, 20, 100, 200, 500, 1000, 1500, 2000];
    let dl = los(&o, c, &y, &ls);
    eprintln!("CASE,{k},{l},{order},{threshold},{rtol},{aware},{consistent},switch_z={:.12e},ham={ham:.12e},work={w:?},seconds={:.6}",(-sw).exp()-1.,t.elapsed().as_secs_f64());
    eprintln!("LOS,{dl:?}");
    println!("u,dg,db,dc,vb,vg,vc,phi,psi,Pi,slip,ham_max");
    for r in y {
        println!(
            "{}",
            r.iter()
                .map(|v| format!("{v:.17e}"))
                .collect::<Vec<_>>()
                .join(",")
        );
    }
    Ok(())
}
