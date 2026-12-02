use bass_integrated::receivers::signed_visibility;
fn main() -> Result<(), String> {
    let n = std::env::args()
        .nth(1)
        .unwrap_or("1".into())
        .parse::<usize>()
        .map_err(|e| e.to_string())?;
    let (r, q) = signed_visibility(n)?;
    println!("a,k0,dk,tau0,dtau,g0,dg,direct");
    for p in r {
        println!(
            "{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
            p.a, p.k0, p.dk, p.tau0, p.dtau, p.g0, p.dg, p.direct
        );
    }
    eprintln!("RECEIVER {:?}", q);
    Ok(())
}
