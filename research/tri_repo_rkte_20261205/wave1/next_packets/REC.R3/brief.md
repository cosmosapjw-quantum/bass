# REC.R3 · 원자 포획·열원 source matching과 split-domain 소유권 대조

Owner repository **rec_bianchi**

Source baseline **72ff20db50548eb7b2717eecc57ab0bd220b98fc**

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
- rec_bianchi root / PLAN-NEXT.md
- BASS root / research/tri_repo_rkte_20261205/REC_NODES.json

## Completed hard predecessors

None.

## Inputs

- 72ff20db native original-rate and finite-shell source lanes
- research/rec_thermal_twopath_20261202/LOOP.md and C8.json
- Immutable atomic rate members; finite-shell model explicitly distinct

## Outputs

- Source-matched local capture/energy derivatives at fixed Tr and IC
- Separate shell-cutoff, atomic-quadrature, interpolant and graph-comparison receipts
- Native exterior/interior ownership registry retaining original spike support

## Owned paths

- rust/rec_microphysics/src/rec_integrated/autonomous/atom.rs
- rust/rec_microphysics/src/rec_integrated/autonomous/mod.rs
- rust/rec_microphysics/src/rec_integrated/autonomous/thermal_twopath.rs
- rust/rec_microphysics/tests/thermal_twopath.rs
- docs/PR05C2C1B2B1E1C_SPLIT_DOMAIN_REPLACEMENT_PLAN.md

## Acceptance

- Compare cm^3/s table capture with m^3/s microscopic capture using exactly 1e-6; energy-rate uses eV m^3/s and explicit eV-to-joule conversion.
- Apply the positive Laplace-measure thermal derivative identity only to successful capture at fixed Tr and a fixed finite atom with finite moments; never to signed net return.
- Do not absorb canonical versus finite-shell mismatch into angular closure or fit away the recorded -1.94962%/-2.76610% N48/q192 differences.
- Matched N40/48 or higher trajectories are a separately authorized scientific node with identical geometry, IC and clocks; recorded 281/561 difference alone is not temporal or infinite-shell error.
- Keep spikes136..143, two crossing edges(135,136)/(143,144), immutable primitive data and single physical owner per channel; no operator disabled by this source comparison.

## Commands for controller review

~~~
cargo test --release --locked --manifest-path rust/rec_microphysics/Cargo.toml --test thermal_twopath common_tangent_has_proper_normalization_and_collision_sign -- --exact
~~~

~~~
cargo test --release --locked --manifest-path rust/rec_microphysics/Cargo.toml --test autonomous_research actual_native_16_source_parity -- --exact
~~~
