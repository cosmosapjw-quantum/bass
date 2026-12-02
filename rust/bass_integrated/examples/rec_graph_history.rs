#[cfg(feature = "rec-owner")]
fn main() -> Result<(), String> {
    use bass_integrated::rec_owner::rec_integrated::autonomous::run_graph;
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 4 {
        return Err("rec_graph_history path mesh finite_shells".into());
    }
    let mesh = args[2].parse::<usize>().map_err(|e| e.to_string())?;
    let shells = args[3].parse::<usize>().map_err(|e| e.to_string())?;
    let group = match mesh {
        8 => 281,
        16 => 561,
        _ => return Err("mesh".into()),
    };
    let graph = std::fs::read(&args[1]).map_err(|e| e.to_string())?;
    run_graph(
        0.034,
        1134,
        mesh,
        group,
        if shells == 0 { 600 } else { 0 },
        16,
        std::io::stdout().lock(),
        if shells == 0 { None } else { Some(shells) },
        Some(&graph),
    )
}
#[cfg(not(feature = "rec-owner"))]
fn main() -> Result<(), String> {
    Err("build with --features rec-owner".into())
}
