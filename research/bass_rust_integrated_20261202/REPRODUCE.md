# Independent Rust package

From archive root, with a Rust toolchain and no network:

cargo test --release --offline --locked --manifest-path rust/bass_integrated/Cargo.toml
cargo build --release --offline --locked --examples --manifest-path rust/bass_integrated/Cargo.toml
cargo run --release --offline --locked --manifest-path rust/bass_integrated/Cargo.toml --example scalar -- 0.14 32 2 0.03 2e-10 1 1
cargo run --release --offline --locked --manifest-path rust/bass_integrated/Cargo.toml --example geometry -- 20 40 4096 30 0
cargo run --release --offline --locked --manifest-path rust/bass_integrated/Cargo.toml --example geometry -- lie
cargo run --release --offline --locked --manifest-path rust/bass_integrated/Cargo.toml --example tilted -- 24 200
cargo run --release --offline --locked --manifest-path rust/bass_integrated/Cargo.toml --example memory
cargo run --release --offline --locked --manifest-path rust/bass_integrated/Cargo.toml --example memory_window
cargo run --release --offline --locked --manifest-path rust/bass_integrated/Cargo.toml --example resonance -- 8
cargo run --release --offline --locked --manifest-path rust/bass_integrated/Cargo.toml --example resonance -- 16
cargo run --release --offline --locked --manifest-path rust/bass_integrated/Cargo.toml --example resonance -- canonical
cargo run --release --offline --locked --manifest-path rust/bass_integrated/Cargo.toml --example resonance -- finite20

Scalar CLI k,L,order,threshold,rtol,derivative-aware flag,consistent-IC flag;
threshold=0 runs full. Geometry CLI n_theta,n_phi,steps,collision
coefficient,LRS flag; or lie/oracle. stdout CSV, stderr diagnostics.
Data included in crate with include_bytes!, no other repository or Python
needed for Rust runtime. Numerical archive audit optionally uses NumPy:
python3 research/bass_rust_integrated_20261202/verify.py

Offline input regeneration scripts export_graph.py, parents/plan.py and
parents/run.py require original source-bound BASS and REC worktrees and
Python/SciPy. They are not part of standalone Rust execution. The
scalar_reference.py BDF oracle also uses the previous classical.py.
DONORS.txt and source manifests bind exact upstream input identities.
This is a scoped independent research bundle, not entire BASS history.
