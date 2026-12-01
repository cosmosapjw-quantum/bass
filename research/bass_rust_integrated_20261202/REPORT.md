# BASS independent Rust research cycle, 2026-12-02

Baseline 95ec57519f3b3460c61c28856813c83ab984bdac, separate worktree
and branch research/bass-rust-integrated-20261202. BASS original branch,
REC, REI and VigilODE not modified. Five bounded theory/coding routes
(THEORY.md), not five full ten-stage loops. Native subagent tool not exposed;
direct execution with parallel numerical jobs. Previous active records and
donor implementations consulted; no claim of rerunning all historical work.

## Verified results

- Scalar: 66 successful Rust trajectories across six k, including tolerance,
  L32/64, TCA order and derivative-switch ablations. Six independent BDF
  references. Full L32 fine sampled LOS relative L2 vs BDF <=8.680e-6;
  same tight tolerance L32/64 LOS gap <=4.232e-7 (not exact hierarchy convergence).
  Max stage original-equation residual 4.880e-16. TCA2 + derivative-aware
  .03 switch relative LOS error 1.075e-6 to 1.607e-5 vs full L32 fine.
  Core+tail operation-count proxy relative to full L32 same tolerance
  0.4273--0.7314; this excludes basis RHS assembly and not measured
  speedup or equal-error comparison. At k=.005, derivative-aware
  TCA1 is BETTER than derivative-aware TCA2 (3.61e-6 vs 1.55e-5);
  TCA2 without derivative awareness is worse than TCA1 without it.
  At the four larger k the derivative criterion does not change switch,
  so the second-order improvement is isolated. Preserve the .08 switch
  failures/worse accuracy and all ablations. Constraint residual not zero:
  finest full L32 max across six k is 5.903e-7. Only the controlled FLRW
  model, finite LOS sample; no neutrinos or late sources.
- Non-diagonal BI: 18 runs with 12x24/20x40 angular grids, 64--4096 steps,
  dimensionless collision coefficients 0/30/300. The independent H
  constraint drift decreases from about 1.96e-3 (64) to 4.79e-7 (4096).
  Finest angular area defect <=2.67e-15. Finite discrete Thomson
  low-rank solve vs full 96-dimensional solve 3.9703e-16 relative.
  Positive screen eigenvalues throughout. At depth coefficient 300,
  finite 256 to 4096 time changes deterministic quadrupole; convergence
  of that receiver is not established by constraint convergence alone.
  At 4096, relative brightness T quadrupole power 0.07054679, 5.14019e-5,
  4.77947e-7 for 0/30/300. These are dimensionless deterministic
  brightness powers, not physical observed CMB C_ell.
- Prescribed Lie-frame: 12 representatives, energy derivative absolute
  defect <=7.913e-11; omitting class-B flux contribution leaves up to
  .0680399. No general class-B Einstein initial constraint solution.
- Moving Thomson: six runs, two positive polarization preparations each.
  RKTE finite-tilt cell with Hermitian screens, independent four-force.
  At GL24 x 48, 200 steps max force residual 6.514e-15,
  total four-momentum absolute drift 5.461e-11,
  photon number drift 7.772e-15, minimum eigenvalue .1323.
  Polarization preparations have different final beta_x (difference
  7.42747e-5). This is a dimensionless moving dust cell, not live geometry.
- QF-QK-inspired discrete memory: six k/time lanes, 15 memory-window
  comparisons. Exact explicit history reproduces original slow state to
  <=1.138e-15. Omitting prepared hidden initial term gives max relative
  slow errors 3.308e-5--7.448e-5. At window64 of 128 the three k errors
  are 3.786e-5,1.859e-6,4.380e-5. The Pi receiver error is separate.
  Naively extending instantaneous TCA2 outside its domain diverges
  catastrophically; do not use that as a comparison to valid switched TCA.
  No demonstrated compressed-history speed advantage.
- Graphs: 12 new high-order microscopic parent evaluations, four physical
  states, two meshes. All 8 assembled graph checks pass: max relative
  energy row 4.530e-16, second moment 1.448e-16. After replacement,
  21/459 refined parents per state; 438 still unrefined. Max projected
  embedded gross 4.056e-14 (previous receiver weights, not continuum bound).
  The microscopic quadrature/input compiler remains existing Python/REC;
  self-contained Rust owns finite graph assembly/evolution/dual.
- Native frozen replay: 13 canonical and 16 finite20 steps. Old stock
  relative difference <=3.369e-16 vs actual archived histories.
  New graph stock relative change <=1.649e-5; cumulative recoil difference
  2.9206365e-14 / 3.3019012e-14 eV/H (stable direct).
  Exact mixed discrete contractions 2.9205080e-14 / 3.3021913e-14;
  absolute defects 1.285e-18 / 2.901e-18 eV/H. First-order tangent
  3.4608952e-14 / 3.8636193e-14, noticeably different.
  Original matrix relative residual <=1.861e-11; transpose residual
  <=2.041e-16. Woodbury vs dense before flux refinement <=3.184e-9.
  Same gas/causal history frozen; no live root or thermal feedback.
  State1329 held-out graph has no role in these 29 live step factors.
- Verification: 98 successful exit receipts, nine new Rust tests, 66
  scalar histories, 8 graph invariants, 18 BI histories, six tilt
  runs (each two preparations), two memory programs and 29 frozen
  updates. Receipt count is not a count of independent full cosmologies.
  Initial export path/index errors are preserved in GRAPH_EXPORT_FAILED*
  logs; source extraction corrected and rerun. Build warnings preserved
  and corrected; original native wheel ABI regression not rerun/repaired.
  Exact binary fixture and reference-result hashes in verify.py/RESULT.json.

## Decision

R118-C2F-SOURCE-STATE-CALIBRATED-LIVE-RESONANCE-EVOLUTION-01 remains
PARTIAL_ADVANCE_NOT_ADMITTED. Prior canonical refusal at step14 is
unchanged; no new nonlinear thermal root solve in this turn. No full
inhomogeneous non-diagonal Bianchi perturbation/constraint solver,
general dynamical class B, full BASS-REC-REI causal backreaction,
infinite-shell/higher-mesh convergence, or certified global error bound.
The independent Rust crate is a source-qualified reference, not a
replacement of production BASS. Keep old failed results, and proceed
only from the next measured scientific obligation.

The sole staged whitespace finding is the final blank line in the raw Cargo test transcript; original bytes preserved, scoped diff check excludes TEST.log only.
