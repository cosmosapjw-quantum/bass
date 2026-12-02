use bass_integrated::{axial::*, Result};
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let f = |i: usize| a[i].parse::<f64>().unwrap();
    let n = |i: usize| a[i].parse::<usize>().unwrap();
    match a[1].as_str() {
        "gauge" => println!("{:?}", gauge_audit(n(2), n(3), f(4), f(5))?),
        "separate" => println!("{:?}", separate_universe(n(2), n(3), f(4), f(5))?),
        "run" | "adaptive" | "budgeted" => {
            let phase = a[6] == "1";
            let r = if a[1] == "run" {
                evolve(f(2), f(3), n(4), n(5), phase, false)?
            } else if a[1] == "budgeted" {
                adaptive_budgeted(f(2), f(3), n(4), f(5), phase, f(7))?
            } else {
                adaptive(f(2), f(3), n(4), f(5), phase)?
            };
            eprintln!(
                "RESULT h={} v={} pi={} gauss={} work={} reject={} accepted={}",
                r.final_h(),
                r.points.last().unwrap().v,
                r.points.last().unwrap().pi,
                r.max_gauss,
                r.work,
                r.rejected,
                r.points.len() - 1
            );
            eprintln!("MEMORY {:?}", memory_audit(&r)?);
            if f(2) == 0. && r.points.len() < 10000 {
                eprintln!("WEINBERG {}", flrw_memory_error(&r));
            }
            r.write(std::io::stdout().lock())?;
        }
        _ => return Err("mode".into()),
    }
    Ok(())
}
