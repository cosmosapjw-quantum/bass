fn main() -> Result<(), String> {
    for k in [0.035, 0.14, 0.2] {
        for w in [4, 16, 32, 64, 128] {
            let a = bass_integrated::scalar::memory_window(k, 12, 128, w)?;
            println!(
                "{k},{w},{}",
                a.iter()
                    .map(|x| format!("{x:.17e}"))
                    .collect::<Vec<_>>()
                    .join(",")
            );
        }
    }
    Ok(())
}
