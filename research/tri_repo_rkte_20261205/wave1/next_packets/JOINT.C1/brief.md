# JOINT.C1 · 시계·조성·이력·스펙트럼 교환 계약과 공통 fixture 구현

Owner repository **bass**

Source baseline **63c9df815a2e7e6b02462c61698128e3140eccf9**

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
- bass root / PLAN-NEXT.md
- BASS root / research/tri_repo_rkte_20261205/JOINT_NODES.json

## Completed hard predecessors

None.

## Inputs

- docs/THREE-REPOSITORY-EXCHANGE.md
- REC.R1 and REI.R1 source declarations; not prerequisite to schema scaffolding

## Outputs

- Versioned geometry/history/spectral/reaction definitions and shared reference-validator implementation
- Shared manufactured positive/negative fixtures with explicit units and clock chart

## Owned paths

- docs/schemas/bass_background_history_v1.json
- docs/schemas/bass_ionization_table_v1.json
- docs/schemas/bass_spectral_feedback_v1.json
- docs/THREE-REPOSITORY-EXCHANGE.md
- research/tri_repo_rkte_20261205/fixtures

## Acceptance

- Implement the shared fields and capability-specific invariants in the exchange contract; declare metadata-only versus native-verified status.
- Distinguish e-fold clock origin, normal/material proper times and conformal time; preserve xe/H and helium element denominators.
- Fixture admits xe>1 when helium contributes, rejects bad helium simplex, wrong epoch/cosmology/clock and unknown units.
- Source matching checks only fields that change actual physics; do not invent global binary identity gates.
- C1 completes only after the shared reference validator executes the positive/negative manufactured fixtures. Native adapter consumption is REC.R2/REI.R2/X3.2 and coupled qualification C2, not a prerequisite of C1. Reference-fixture verification admits no science.
