# REI.R4 · 반응별 photon·thermal ledger와 spectral feedback 확장

Owner repository **rei_bianchi**

Source baseline **0fbf72b0accc513b4863496e03662475c4302678**

This brief prepares the controller's native-agent dispatch. The controller launches the agent.

Use lower-tier coding agents for native implementation tasks. The controller supplies fixed scientific instructions and handles scientific decisions. Assign one writer per repository.

Inspect the worktree before editing. Preserve existing modifications and untracked files. Do not overwrite them, and limit edits to the task's owned paths or original plan section.

## Native computation contract

Current research results, final code and every future BASS, REC, REI and joint DAG task with a computational deliverable.

- Run physics, collision terms, integration, linear algebra, quadrature, interpolation, numerical diagnostics, scoring and computational reference checks in Rust. Python may parse commands, validate schemas, marshal input/output, invoke Rust and present or plot native results. Report an unavailable native backend as an error.
- Use contiguous data and vectorized kernels on independent lanes. Record hardware/compiler evidence or direct SIMD versus portable scalar parity. Keep data-dependent recurrences scalar where required for correctness and batch independent instances.
- Parallelize independent modes, rays, cells, profiles or trajectories, reusing workers and choosing grain size for the available work. Preserve temporal dependencies, deterministic reductions and one-thread reproducibility.
- Reuse work buffers, avoid per-element heap traffic and excess copies in the hot loop, and measure peak memory or allocations on the named workload.
- Record toolchain, release command, fixed physical RHS, resolution, accuracy, one-thread and multi-thread parity, and measured work or timings and memory. Treat a slower parallel or adaptive run as a measured cost. Preserve failures, coverage limits and admission owners.
- Adapt numerical kernels to measured error and stiffness on the complete declared finite system. Specify state, physical time, closure and basis cutoffs, and compare at fixed precision. Preserve TCA/FSA and FLRW-specific closure prohibitions. Existing product admission requirements and pins apply.

## Plan sources

- BASS root / PLAN-NEXT.md
- BASS root / DEVELOPMENT-DAG.json
- BASS root / docs/native-compute-contract.json
- BASS root / docs/plans/2026-12-05-three-repository-co-development.md
- rei_bianchi root / PLAN-NEXT.md
- BASS root / research/tri_repo_rkte_20261205/REI_NODES.json

## Completed hard predecessors

- REI.R1 at e86f03707b32228cac9328e0d7adca8e23c6db99
  - https://github.com/cosmosapjw-quantum/rei_bianchi/blob/e86f03707b32228cac9328e0d7adca8e23c6db99/research/rkte_co_development_20261205/native_patch/NODE_RESULT.json
  - https://github.com/cosmosapjw-quantum/rei_bianchi/blob/e86f03707b32228cac9328e0d7adca8e23c6db99/research/rkte_co_development_20261205/native_patch/archive_rescoring.json
  - https://github.com/cosmosapjw-quantum/rei_bianchi/blob/e86f03707b32228cac9328e0d7adca8e23c6db99/research/rkte_co_development_20261205/native_patch/native_regressions.json
  - https://github.com/cosmosapjw-quantum/rei_bianchi/blob/e86f03707b32228cac9328e0d7adca8e23c6db99/research/rkte_co_development_20261205/native_patch/rust_score/RESULTS.json
  - https://github.com/cosmosapjw-quantum/rei_bianchi/blob/e86f03707b32228cac9328e0d7adca8e23c6db99/research/rkte_co_development_20261205/native_patch/rust_score/VERIFICATION.json

## Inputs

- R1 native opt-in patch path
- rust/rei_integrated/src/atomic_feedback.rs
- rust/rei_integrated/src/evolution.rs
- rust/rei_microphysics/src/spectral_ff.rs
- research/rei_receiver_cells_20261202/REPORT.md

## Outputs

- Disjoint Case-A/ground-continuum/free-free/external-source ownership record
- Live finite-support spectral feedback with birth-time and tail accounting
- Matched baseline/off/on source-specific local comparison

## Owned paths

- rust/rei_integrated/src/atomic_feedback.rs
- rust/rei_integrated/src/evolution.rs
- rust/rei_integrated/src/transport.rs
- rust/rei_microphysics/src/spectral_ff.rs
- research/rkte_co_development_20261205/spectral_feedback/

## Acceptance

- Ground-continuum photons reassign already owned Case-A escape energy and do not remove a second electron or create a second recombination event.
- Photon absorption contributes once to species, binding energy and kinetic heat; check event legs as well as total energy residual.
- A bolometric J or conserved N/U pair cannot determine threshold-weighted Gamma or photoheat. Retain energy-resolved photon data, cross sections, angular measure and explicit source age.
- Distinguish HII bolometric Gaunt coefficient replacement from live spectral free-free photons; represented-band energy plus tail and Kirchhoff absorption have one gas owner.
- The existing RCT provider disagreement and unavailable photon-energy moment remain unresolved; no extrapolated or invented RCT feedback.
- No recreation of bass_cr, bass_he or WU088_HH standalone repos. Extend the current rei_microphysics and rei_integrated owners.
- Use existing local conservation and source-domain tolerances; additional source uncertainty is physical model error, not cured by grid refinement.

## Commands for controller review

~~~
cargo test --release --locked --offline --manifest-path rust/rei_integrated/Cargo.toml --lib --tests
~~~

~~~
cargo test --manifest-path rust/rei_microphysics/Cargo.toml --test tri_repo_exchange spectral_source_requires_energy_support -- --exact
~~~
