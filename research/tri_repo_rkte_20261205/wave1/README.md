# BASS, REC and REI · Wave 1

The intake compared the effective 90-task graph with the integrated dossier and volumes XIV–XVI. The cycle's development sources are the Dec 5 co-development branches (BASS PR #345, REC #202, REI #379). BASS started at `e95b6bea`, REC at `5a9dc51f` and REI at `970342f2`. `PROGRESS.json` supplies each native commit, explicit acceptance and links to its scientific evidence. `STAGE_PUBLICATIONS.json` binds each of the 60 nonempty R/C stages to its tree and the remote observation recorded at its push. The independent final audit checked these commits against the three branch tips and verified each cumulative Git bundle from its recorded parent. `native_followups` records each subsequent, separately pushed Rust implementation checkpoint.

Run these commands from the BASS repository root.

```bash
python3 scripts/tri_repo_plan.py validate
python3 scripts/tri_repo_plan.py ready --progress research/tri_repo_rkte_20261205/wave1/PROGRESS.json
```

The committed readiness output is in `NEXT_WAVE.json`. The coordinator without a progress argument computes a fresh empty schedule. Make a new task packet from this progress and an unused output directory when starting the next node. Incremental native bundles depend on the corresponding intake commit.

## Physics and numerics

- **BASS.** The signed finite-system error envelope uses `G' + A*G + GA` in time-varying coordinates. Production equation choice and angular truncation remain explicit. A native Bianchi I Mode A Thomson probe compares ARS222, ARK324 and a within-trajectory selection on an unchanged semi-discrete RHS. At ν₀=35 and rtol=10⁻⁸ fixed ARK324 used 4,158 collision-rate calls with goal error 1.74×10⁻⁸. Selection used 6,294 rate calls plus 12 selector calls with goal error 1.79×10⁻⁶. The low-rate coarse example exceeded its physical goal with zero step rejections. In a separate strong-collision Bianchi I H/Q fixture with H fixed at L=8, refining the Q angular grid from 16×32 to 24×48 reduced the absolute Πzz difference from 2.31714×10⁻⁸ to 1.57942×10⁻¹⁰. Varying the restart segment from 1 to 0.025 left the relative error near 0.00255.
- **REC.** A qualified R160 port preserves the 8,001 supplied z, electron and gas-temperature knots, and legacy eta stdout for the reference case. The exporter distinguishes Saha and supplied rows at assembly. The optical readout on the finite FLRW reference gives τ=4.767972353567355. Its ray-weighted interpolation bound requires a smoothness bound in each original redshift cell and a positive optical measure. The original split-owner admission remains open.
- **REI.** On two newly integrated ZERO/PLUS resolution pairs, the guarded native path meets the original 10% signed-response tolerance at every active field/clock coordinate. Maximum relative changes are 2.2870% at fixed a and 3.1406% at fixed t. Guarded Compton trials recompute the four full midpoint residuals and retry from the accepted state. Spectrum remap mode 8 and the choice of time method are independent settings. The thresholdwise receiver bound assumes equal within-band number/energy and bounded kernel curvature. The historical native AX count remains 10/17.
- **Donors.** `vigilode_donor/` is an independently executable numerical check against a two-bin matrix exponential at VigilODE `2b479928d24ef4cff9a3bb325191af7ab9140618`. A switch reduced RHS counts at κ=1000 and added 285 linear solves. At κ=10 unsuccessful implicit trials increased work. The original BASS and REI pins remain the provenance of the corresponding native paths. Two exact-source htt_base R178 tests at `a679ba4c6454d04934c027dc73779c230a1510bb` check the mass shell, kinematics and the SI conversion. The two-bin example applies the QF–QK observable/hidden-initial-data test. New code transfers are distinguished from shared ideas. [SymBoltz.jl](https://arxiv.org/abs/2509.24740)

A separate Rust quadrature candidate recomputes the Legendre derivative after accepting the last Newton root. It improves the worst monomial moment defects through degree 2n−1 at n=24/96 from 3.775e−15/1.78e−15 to 3.192e−16/6.66e−16 in the native AVX2 compensated-lane replay. The original independent Python/native endpoint criterion still fails for each of the three reported moments. The patch and the matched- versus independent-input controls belong to the BASS research evidence.


**X0.1 baseline profile.** The full release-locked Rust suite measured 45 suites, 367 passing, 0 failing and 12 ignored. All five named R161 diagnostics and the three NUM1 tests passed. On the audited source build with four fixture corrections and the documented unverified-native development profile, the full Python harness measured 1,940 passing and 2 skipped. Before correction the same development profile had 10 failures. The pristine default source wheel was rejected by the frozen r4 authentication path (700 failing, 1,224 passing, 2 skipped, 16 errors across the complete unfiltered run). Keep the original independent-quadrature high-ℓ discrepancy and release-payload authentication failure in the ledger. These constraints inform later work touching those paths. The M0 receipt includes the tested source and fixture identities.

## Current numerical entry points

- BASS batches 28 native QState cases on an unchanged state/RHS. One and four Rayon workers produced byte-identical rows, including the recorded failed goal. Medians were 5.01 and 1.55 seconds. Previous sequential implementation took 4.64 seconds. The separate native Thomson four-state experiment compares explicit RK4 with step doubling and an L-stable SDIRK2 on the same full block. Nine cases and four interpolation samples test the finite model's error and conservation. Allocation counting in its finite segment detected zero heap allocations. Disassembly verifies SSE2, while the separately tuned scalar single-worker variant was slightly faster.
- REC ports reference and independent quadrature checks to Rust. On 1,024 ray readouts with 300 cells and identical trajectories, kernel trials used 1,536,000 function evaluations at 1 and 4 workers. Median times were 24.395 and 7.094 ms. Peak RSS was 2,952 and 2,972 KiB. The constant-measure branch emitted packed SSE2; individual adaptive callbacks are scalar. Native small-work dispatch used one worker.
- REI loads 52 native histories and scores 35 comparisons on each clock. Rust reproduced 1,812 prior scalar results exactly; the reference grid contributes 611 points per clock. Scalar and AVX builds with one and four workers reproduced identical scientific files in 12 runs. The two legacy array archives (six arrays each) matched shape, dtype and raw bytes. The final release rejects overflow during interpolation and scoring, including two finite-input CSV mutations. The final median under warm-file conditions was 0.97 s for one scalar worker and 0.27 s for four workers with AVX. These measurements cover the score calculation; the original integration/AX acceptance retains its own controls.


## Rust calculation ownership and migration

FBC 2.0.0 and `docs/native-compute-contract.json` govern this wave and subsequent DAG tasks. All numerical deliverables execute in Rust. Use Python for parsing, serialization, dispatch, plotting and report presentation. Provide a clear error if the native binary is unavailable. Vectorize independent lanes and parallelize independent batches in release builds. Preserve time order and deterministic accumulation. Record exact paths, input shape, feature selection, scalar/packed and one/multiple worker parity, actual work and memory. Product admission still requires the original physical comparisons.

| Existing runnable computational path | Native migration owner |
|---|---|
| BASS `bianchi/q/integrate.py` event bisection and Strang/RK evolution, `bianchi/matter/tilted_integrate.py` degenerate mass solve/RK4, `bianchi/integrate.py` Diffrax solver | V0.1, V1.2 and V1.3 |
| REC `src/full_bianchi_hyrec/trajectory/causal_history_step.py` JVP and tridiagonal solve; `src/full_bianchi_hyrec/recoil/thermal_deposition.py` scattering samples | REC.R3, REC.R5 |
| REI `src/rei_bianchi/joint_sink_reservoir_history.py` nonlinear least squares and `src/rei_bianchi/node_resolved_joint_history.py` photon/chemistry/thermal loop | REI.R2, REI.R4 |

These examples identify runnable backlog. The cited Rust evidence has a named workload and a fixed source. The audit has no denominator for a repository-wide Rust percentage.
