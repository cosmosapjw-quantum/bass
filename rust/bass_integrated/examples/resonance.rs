fn main() -> Result<(), String> {
    use bass_integrated::resonance::*;
    let a = std::env::args().nth(1).unwrap_or_default();
    let stdout = std::io::stdout();
    let o = stdout.lock();
    match a.as_str() {
        "8" => graph_audit(o, 8),
        "16" => graph_audit(o, 16),
        "canonical" => replay(false, o),
        "finite20" => replay(true, o),
        _ => Err("argument".into()),
    }
}
