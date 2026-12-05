# BASS X0.1 and same-equation numerical routes

The original DAG execution record is [M0_baseline.md](../r162_full_boltzmann_completion/RESULTS/M0_baseline.md). THEORY.md covers the independent finite-system residual bound, its coordinate invariance and the separate hierarchy truncation error. TRACE.json fixes the original source-program count. This branch adds an opt-in experiment; the reference product still uses its selected fixed method.

## Replay at the research branch

Use Rust 1.94.1 and the pinned dependencies. From the repository root run the native finite-block and Q-state examples. Python is optional and translates the historical command-line entry points to native execution.

```bash
export RUSTUP_TOOLCHAIN=1.94.1
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$PWD/_rustcore/target}"
cargo build --offline --release --locked --manifest-path _rustcore/Cargo.toml --example x01_thomson --example x01_native_poly
x01="$CARGO_TARGET_DIR/release/examples/x01_thomson"
RAYON_NUM_THREADS=4 "$x01" physics
RAYON_NUM_THREADS=4 "$x01" sampling
"$x01" metric
RAYON_NUM_THREADS=4 "$CARGO_TARGET_DIR/release/examples/x01_native_poly"
```

The active Rust finite block uses the native Thomson damping, a prescribed skew dipole rotation and the same full operator in every segment. Its fixed RK4/SDIRK2 routes and opacity-based selection all satisfy the analytic error and residual tests. The scalar and packed-lane results are identical for the checked cases. The primary results, timings, allocation test and frontend checks are in [native/rust/README.md](native/rust/README.md). C9 commit 49024aa43182efae44f9f86dcfbf55d98c18f943 preserves the original SciPy DOP853/Radau comparison; PHYSICS_CHECK.json and SAMPLING.json record those legacy results.

The Rust example evolves a self-consistent finite Bianchi I Mode A geometry/brightness state through the existing QState::evolve_imex with the same native Thomson operator in every method. Twelve fixed observation windows share an initial state, physical rates, angular grid, tolerances, constrained variables and source functions. The adaptive method switches among ARS222 and ARK324 with a dimensionless hysteresis rule. At initial rate 35 and tolerance 1e-8 it used nine ARK and three ARS windows and attained goal error 1.79e-6. Its 6294 collision rate evaluations plus 12 selector samples exceed the fixed ARK count of 4158 and are fewer than fixed ARS at 12555. A coarse-tolerance row exceeds the predeclared budget. Angular resolution is compared via observer goals on different grids. See native/results.tsv and native/REVIEW.json. Independent trajectories now run in a bounded Rayon batch with serial reproducibility and memory measurements in [native/QSTATE_BATCH.md](native/QSTATE_BATCH.md). Native replay and R4/reference controls are independent of any downstream full-sky claim.

## Continue from here

Use the actual admission decision and failure rows in M0_baseline.json. The coordinator cannot infer task completion from a stage commit. Record an accepted X0.1 receipt only when SW1, REP3, NUM1 and the five original diagnostic executions are satisfied at the documented scope. If the source-built regression requires the development flag, preserve the fresh-source and historical-production identities and the default full-suite result individually. Future method work needs temporal refinement at frozen physical truncation, angular refinement separately, declared state/observable accuracy and cost comparison. Keep the whole physical RHS intact across accepted states.

## Numerical implementation contract

New scientific numerical paths must execute in optimized Rust. Keep Python at the public boundary for input normalization, configuration, presentation and native dispatch. Fix the Rust settings, Rayon worker count and problem size when measuring throughput and memory. Preserve serial controls and compare them with parallel results using declared accuracy gates. A missing native backend must terminate explicitly. The Python/SciPy numerical programs and their recorded outputs in the locked X0.1 cycle are historical comparison fixtures. The active X0.1 finite-block commands invoke the Rust replacement and fail explicitly on a missing native backend. Its published parity, error and work checks are in native/rust.
