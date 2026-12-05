# BASS X0.1 and same-equation numerical routes

The original DAG execution record is [M0_baseline.md](../r162_full_boltzmann_completion/RESULTS/M0_baseline.md). THEORY.md covers the independent finite-system residual bound, its coordinate invariance and the separate hierarchy truncation error. TRACE.json fixes the original source-program count. This branch adds an opt-in experiment; the reference product still uses its selected fixed method.

## Replay at the research branch

Use the baseline environment in M0_baseline.md. The root source layout must be on the Python import path. Run from the repository root.

```bash
d=research/bass_x01_20261205
python "$d/verify_defect.py"
PYTHONPATH="$PWD" python "$d/check_routes.py"
PYTHONPATH="$PWD" python "$d/collision_probe.py" --output /tmp/bass-collision.json
PYTHONPATH="$PWD" python "$d/check_sampling.py"
cargo run --offline --release --locked --manifest-path _rustcore/Cargo.toml --example x01_native_poly
```

The Python block applies the actual rest-frame Thomson collision function to the monopole, transverse signed dipole and axial quadrupole under prescribed skew rotation. Its reference is the commuting exponential on each constant-rate interval. The auto mode selects DOP853/Radau with a dimensionless optical-depth dead band. This policy is empirical. PHYSICS_CHECK.json records all fixed/auto error and work and SAMPLING.json checks the residual bound for a piecewise-linear reconstruction. Increasing the sampling grid controls the reconstruction envelope. Oracle comparisons measure time-integration error directly.

The Rust example evolves a self-consistent finite Bianchi I Mode A geometry/brightness state through the existing QState::evolve_imex with the same native Thomson operator in every method. Twelve fixed observation windows share an initial state, physical rates, angular grid, tolerances, constrained variables and source functions. The adaptive method switches among ARS222 and ARK324 with a dimensionless hysteresis rule. At initial rate 35 and tolerance 1e-8 it used nine ARK and three ARS windows and attained goal error 1.79e-6. Its 6294 collision rate evaluations plus 12 selector samples exceed the fixed ARK count of 4158 and are fewer than fixed ARS at 12555. A coarse-tolerance row exceeds the predeclared budget. Angular resolution is compared via observer goals on different grids. See native/results.tsv and native/REVIEW.json. Native replay and R4/reference controls are independent of any downstream full-sky claim.

## Continue from here

Use the actual admission decision and failure rows in M0_baseline.json. The coordinator cannot infer task completion from a stage commit. Record an accepted X0.1 receipt only when SW1, REP3, NUM1 and the five original diagnostic executions are satisfied at the documented scope. If the source-built regression requires the development flag, preserve the fresh-source and historical-production identities and the default full-suite result individually. Future method work needs temporal refinement at frozen physical truncation, angular refinement separately, declared state/observable accuracy and cost comparison. Keep the whole physical RHS intact across accepted states.

## Numerical implementation contract

New scientific numerical paths must execute in optimized Rust. Keep Python at the public boundary for input normalization, configuration, presentation and native dispatch. Fix the Rust settings, Rayon worker count and problem size when measuring throughput and memory. Preserve serial controls and compare them with parallel results using declared accuracy gates. A missing native backend must terminate explicitly. The Python/SciPy numerical programs and their recorded outputs in the locked X0.1 cycle are historical comparison fixtures. Publish a native replacement and its parity/error/work checks before adopting its output as a continuing numerical result.
