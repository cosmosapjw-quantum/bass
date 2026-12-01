fn main() -> Result<(), String> {
    let a: Vec<_> = std::env::args().collect();
    bass_integrated::tilted::run(
        a[1].parse().unwrap(),
        a[2].parse().unwrap(),
        std::io::stdout().lock(),
    )
}
