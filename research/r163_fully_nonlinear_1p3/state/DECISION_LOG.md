# R163 Decision Log

Format: decision — reason — cost if wrong. All decisions are provisional (deep run). The gate
below was written inline by the author of the candidates; it is not an independent gate,
because the standing instruction allows subagents only when the user asks.

## D1 (2026-12-02) Conventions follow the dossier
Decision: Vol IX uses Vol I/II conventions, including Vol II's Omega (W = [Omega x]); the R163
check scripts keep Omega_chk = -Omega and every converted equation is stated with the dossier sign.
Reason: one convention across the dossier and the code (`geom::group`, `perturb::algebra`).
Cost if wrong: sign errors in Omega terms; guarded by VN1 (generated RHS against the scripts with
the sign map applied).

## D2 Formalism: normal frame, not matter frame
Decision: evolve in the vorticity-free normal frame (F2/F2b); matter-frame quantities by exact
boosts. F1 rejected as primary.
Reason: a global time and a grid need a hypersurface-orthogonal congruence; fluids tilt, rotate and
cross.
Cost if wrong: none found; F1 remains available as a diagnostic.

## D3 Meaning of "fully nonlinear"
Decision: solve the exact Delta-form dDelta/dt = N̄[J Delta + Q(Delta, Delta) + R(Delta)] by direct
time stepping; n-th order theory is n Picard steps of the same equation and is used only for
verification.
Reason: Vol IX Proposition 6.2 (degree two) makes all orders cost one bilinear evaluation per step.
Cost if wrong: if a matter map is badly conditioned (v -> 1, mu -> 0) R(Delta) needs care; the
indicators I_SC and primitive-recovery failures stop the run.

## D4 Slicing: CMC primary, fixed background lapse as verification twin
Decision: F2b (CMC, lapse from -D^2 N + V N = N̄ V̄) is the production gauge; F2 (N = N̄(t)) is kept
exactly quadratic for verification (VN4, VN8).
Reason: CMC is homogeneous for tilted Bianchi backgrounds, leaves no time gauge on compact domains,
and has Newtonian-like power counting; fixed lapse is synchronous-type with kappa^2 growth.
Cost if wrong: elliptic cost per step; non-invertibility near IX (indicator I_CMC, fallback).

## D5 Gauge of triad and coordinates
Decision: Omega = Omega̅(t) (background frame rotation), zero shift.
Reason: keeps the polynomial structure; field equations are coordinate free (Vol IX Prop. 7.1).
Cost if wrong: grid distortion over long runs (indicator I_E); a shift can be added without
changing the frame equations.

## D6 Photons
Decision: intensity moments k = 3 and 4 in the PSTF hierarchy (Vol IX Prop. 5.2, verified);
polarization on a direction grid (verified co-rotation) until the E/B PSTF couplings exist (R164-P1).
Reason: verified coefficients; avoid unverified E/B couplings.
Cost if wrong: H–Q polarization cross-check delayed.

## D7 Vol VIII open items
Decision: section 9 items (1) and (2) are closed structurally by Vol IX (Jacobian of the generated
RHS; CMC slicing); item (3) reduced to the conformal method (recalled literature, to be checked);
E6 transverse sector reframed (does not arise in the normal-frame route; VN8 decides);
IX/VIII high-l unchanged (open).
Reason: Vol IX sections 7–9.
Cost if wrong: H6.1/Q9.1 scoping proposal (Roadmap P1) would need revision.

## D8 Scope and tiers
Decision: implementation order G2 (1+1) first, then 3+1 on compact class-A quotients at low l,
then causal-window domains for VIII and class B; no direct 3+1 attempt at l = 2500.
Reason: memory estimate (Vol IX section 12): 128^3 with L_max = 6 is about 4.7 GB in float64;
l = 2500 needs about 5600^3 cells.
Cost if wrong: if the user's target is a high-l nonlinear spectrum, the plan must use the hybrid
route (linear families plus Picard corrections) and that route needs its own design (QUESTIONS Q1, Q6).

## D9 No contract edits this round
Decision: changes to `docs/full-boltzmann-contract.json` and the R162 DAG are proposals only
(ROADMAP P1–P4).
Reason: the user has not decided whether the nonlinear solver is a third family inside the Full
Boltzmann contract or a separate contract (QUESTIONS Q7).
Cost if wrong: one more round of bookkeeping.

## Gate (inline, provisional)

| family | evidence | validity | novelty | testability | risk | decision |
|---|---|---|---|---|---|---|
| F2b normal frame + CMC + Delta-form | equations verified; literature for each part | D for equations, I for uniqueness and well-posedness | synthesis, not new field equations | VN1–VN12 | elliptic cost, IX invertibility, well-posedness | PROMOTE to implementation planning (G2 first) |
| F2 normal frame + fixed lapse | same | D | same | VN4, VN8 | synchronous growth | PROMOTE as verification twin |
| F1 matter frame | literature | valid locally | none | n/a | no global time | REJECT as primary; diagnostic only |
| F3 BSSN + conservative Boltzmann | literature, codes exist | valid | none for BASS | external cross-check | loses ONF/PSTF and Bianchi link | HOLD as fallback |
| F4 fixed-order series | SONG etc. | valid to order n | none | Picard steps | violates requirement | HOLD as verification device |
| F5 zeta_a | Langlois–Vernizzi | valid | none | VN6 | none | PROMOTE as diagnostic |
| F6 null-cone coordinates | literature | valid | none | ray tracing | none | HOLD (absorbed into observables) |

## R163b (2026-12-02, 19:06 KST user decisions)

## D10 CPU-only target
Decision: the nonlinear solver targets CPUs; no accelerator path in the plan.
Reason: user decision. Classical optimizations: structure-of-arrays layout, SIMD across cells,
cache tiling, kernel fusion, work-stealing threads, multigrid for the CMC lapse (Vol IX A.2).
Cost if wrong: none for correctness; an accelerator port later would reuse the factorized operator.

## D11 Adaptive multipole order, no hard-coded multipole bounds (supersedes the multipole parts of D8)
Decision: L_max is chosen adaptively from I_HQ (difference from the direction-grid family) and I_L;
neither L_max nor the sky multipole has an upper bound in code or documents; a run whose memory
estimate exceeds the declared budget stops and reports instead of capping.
Reason: user decision; the direction-grid solver has no multipole truncation and is the reference.
Cost if wrong: the comparison doubles cost where it runs; calibration volumes and a cadence limit it.

## D12 VigilODE alongside IMEX
Decision: IMEX (BASS core) stays the reference; VigilODE serves unsplit matrix-free RODAS5P with
exact JVPs (V1), implicit stages inside IMEX (V2), background dense output (V3), rays (V4), and the
cross-integrator test (V5/VN13). Declared paths only, no runtime switching, until VigilODE's own
gates admit it. Exact-collision Strang splitting is excluded as a default (R161 Proposition 2).
Reason: user decision; the degree-two structure gives exact JVPs (Vol IX Prop. 16.2).
Cost if wrong: VN13 failure keeps VigilODE out of delivered products; IMEX remains.

## D13 Dropbox mirror
Decision: Volume IX source and the eight check files go to both dossier locations; the PDF cannot
go through the connector (UTF-8 text only).
