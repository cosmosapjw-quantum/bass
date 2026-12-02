# Reproduce (repo root)

Standalone Rust, no external project or Python needed:
  export CARGO_TARGET_DIR=/tmp/bass_axial_repro
  cargo test --offline --locked --release --features rec-owner --manifest-path rust/bass_integrated/Cargo.toml
  cargo build --offline --locked --release --features rec-owner --manifest-path rust/bass_integrated/Cargo.toml --examples
  $CARGO_TARGET_DIR/release/examples/axial run 0.18 3 64 1024 0
  $CARGO_TARGET_DIR/release/examples/axial separate 48 1024 0.18 0.0001
  $CARGO_TARGET_DIR/release/examples/axial gauge 32 512 0.18 30
  $CARGO_TARGET_DIR/release/examples/axial budgeted 0.18 3 128 1e-5 0 1e-8
  $CARGO_TARGET_DIR/release/examples/rec_receiver audit
  $CARGO_TARGET_DIR/release/examples/rec_receiver new 8 .034 1134 600 0
  $CARGO_TARGET_DIR/release/examples/rec_receiver new 8 .034 1134 0 20
  $CARGO_TARGET_DIR/release/examples/rec_receiver old 16 .034 1134 600 0
  $CARGO_TARGET_DIR/release/examples/receivers 1

REC args label/mesh/span/number prep/prescribed prep/finite shells (0 canonical), followed internally by 16 actual receiving steps. Expected canonical zero prescribed refusal; preserve its result. Optical point fields only on actual REC geometry. No donor runtime dependencies. See data manifests for source qualification. Original REC vendor source and license bundled. Python export_graph_delta.py regenerates compact input from pinned C4BD graphs (included in full local archive). Python verify.py validates all already recorded raw results.

Native R160 (requires locked dependencies available; not standalone crate):
  cargo test --offline --locked --release --manifest-path _rustcore/Cargo.toml --lib --no-fail-fast
  cargo build --offline --locked --release --manifest-path _rustcore/Cargo.toml --example gauge_probe --example perturbed_sky --example receiver_probe
  $CARGO_TARGET_DIR/release/examples/gauge_probe .0025 12 .15
  $CARGO_TARGET_DIR/release/examples/receiver_probe REI_PLUS .0025 12 0
  $CARGO_TARGET_DIR/release/examples/receiver_probe REC_FINITE20 .0025 12 0

All direct gauge diagnostic cases: step/lmax/shear .01/4/.15, .005/8/.15, .0025/12/.15, .005/8/.03, .0025/8/.15, .005/12/.15, .00125/12/.15. Curvature refusal examples with R160 CAMB source and zini1e5, scale3e-6, kmin1e-6, klin2e-6,kmax3e-6. Raw input, actual exits and logs in same directory. No canonical update.
