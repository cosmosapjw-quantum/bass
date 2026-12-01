use bass_integrated::{geometry::*, tensor::*, Result};
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let o = std::io::stdout();
    if a[1] == "lie" {
        return lie_audit(o.lock());
    }
    if a[1] == "oracle" {
        println!("dense_collision_relative,{:.17e}", collision_oracle()?);
        return Ok(());
    }
    let y = evolve_with(
        a[1].parse().unwrap(),
        a[2].parse().unwrap(),
        a[3].parse().unwrap(),
        a[4].parse().unwrap(),
        a[5] == "1",
        a.get(6).is_some_and(|v| v == "exp"),
        o.lock(),
    )?;
    let m = sky_modes(&y, 8)?;
    for l in 2..=8 {
        let mut pow = [0.; 3];
        for v in &m {
            if v.ell == l {
                for (j, p) in pow.iter_mut().enumerate() {
                    *p += (v.alm[j][0].powi(2) + v.alm[j][1].powi(2)) / (2 * l + 1) as f64;
                }
            }
        }
        eprintln!("SKY {l} {pow:?}");
    }
    Ok(())
}
