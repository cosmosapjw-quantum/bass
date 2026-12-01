fn main() -> Result<(), String> {
    for k in [0.035, 0.14, 0.2] {
        for s in [64, 128] {
            let a = bass_integrated::scalar::memory(k, 12, s)?;
            println!(
                "{k},{s},{}",
                a.iter()
                    .map(|x| format!("{x:.17e}"))
                    .collect::<Vec<_>>()
                    .join(",")
            );
        }
    }
    Ok(())
}
