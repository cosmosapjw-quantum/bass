# Current task dispatch

Use `DEVELOPMENT-DAG.json`, `PLAN-NEXT.md` and `scripts/tri_repo_plan.py packet` for the current three-repository task. The2026-12-05 request authorizes scoped native REC/REI work; production pins and scientific owners remain protected. The core task context below remains applicable where not superseded by that current authority.

# CODE_TASK — complete the full Boltzmann solver in both families

Current entry (2026-12-05): `PLAN-NEXT.md`, FBC **1.3.1**, and `docs/RKTE-BHIF-INTEGRATION.md`. Source R166 `4d27a99516a4efb2f348742b874cd50907856e00` plus bounded repairs. All 69 tasks and protected targets remain; this revision does not mark the full program implemented.

Direction: cloud research session (R162) to local coding agent. Base `53f77b5d`.
Contract: `docs/FULL-BOLTZMANN-CONTRACT.md`, `docs/full-boltzmann-contract.json`.
Validation: `VALIDATION_MATRIX.md`. Process: `SUBAGENT_PROTOCOL.md`.

## User-visible outcome

- `cargo run --release --example fbc_run -- PROBLEM.json OUT_DIR` and
  `bianchi.fullsky.run(problem, out_dir)` produce, for a chosen solver family (H or Q),
  any of the eleven required Bianchi families, untilted or tilted: background
  diagnostics with indicators; the observed mean sky a_lm^{T,E,B} (l >= 2) with an exact
  observer boost; the observed covariance C^{XY}_{lm,l'm'} with its isotropic part C_l,
  the bipolar coefficients and a per-multipole validity mask. `product.json` carries
  provenance (git SHA, contract version, problem hash, ionization table hash and kind,
  REC/REI revisions) and the coverage verdict of every sector.
- Requests outside coverage fail closed with the reason and the plan task that would
  lift the limit.
- Each milestone leaves an H-Q consistency report in `RESULTS/`.

## Scientific purpose

BASS computes CMB temperature and polarization statistics in nonperturbative Bianchi
backgrounds without approximations that presume FLRW or a regime. Two representations of
the same kinetic equations, the Lie/PSTF hierarchy (H) and the direction grid (Q),
validate each other where both converge. Q is the reference in the nonperturbative
regime where H's truncation fails, and H must recognize that regime rather than return a
silently wrong number.

## In scope

- Shared foundations: contract loaders, traceability, coverage enforcement, problem and
  product schema, constraint-satisfying initial data, ionization provenance and
  handshake (M0).
- Homogeneous parity: Q IMEX through Python, the last Q operator split removed, polarized
  Q, Q species in Rust, the H truncation indicator and closure policy, the H-Q background
  matrix over eleven families, the mean sky in both families (M1).
- Tilt and boost: tilted fluids, moving-electron Thomson in H and Q, the tilted H-Q
  matrix, the exact observer boost (M2).
- Perturbations: shared sector extraction, mode basis and guard, H mode cost, E6 (theory
  gate), the polarized velocity term, the Q perturbation engine (transport, gravity,
  Thomson, polarization, neutrinos, band limit, records, direct evolution), the H-Q mode
  matrix (M3).
- Sky and covariance: high-l FLRW validation against CAMB, the anisotropic covariance in
  H and Q, the H-Q covariance matrix (M4).
- Extensions: Q Mode B on IMEX, tilted perturbations (theory gate), exact bases for VII0
  and IX (theory gate), the required Q integral form (answered user decision) (M5).
- Release: parallel performance with deterministic reductions, run API, coverage
  document, closeout (M6).

## Out of scope

Kompaneets, Klein-Nishina and Faraday terms (transport core freeze); massive neutrinos
(`QUESTIONS.md` Q4); perturbations of the ionization fraction beyond n_e (1 + delta_b);
lensing; nonlinear structure; GPU kernels; edits to rec_bianchi, rei_bianchi, their pinned
revisions or `legacy/`; merges into `main`; new physics derivations by the implementing
agent (theory gates go back to research).

## Acceptance criterion

The program is done when:

1. every non-optional plan task is complete under `SUBAGENT_PROTOCOL.md` section 3, or
   theory-gated and recorded as blocked with its to-research handoff;
2. every coverage cell is SUPPORTED or GUARDED with passing rows, or
   UNSUPPORTED_FAIL_CLOSED with its reason, and `docs/FBC-COVERAGE.md` is generated from
   the JSON;
3. every validation row is EXISTS and passes at its tolerance; the only TBD keys left are
   those waiting for a user answer, each listed in the closeout;
4. the consistency rows XB1-XB4, XS1, XM1, XC1 and XNP1 pass;
5. SCI11-low and SCI11-high (FIXED, user decision Q2) hold, and PERF2 (FIXED ratio 10) is
   measured for every required family, untilted and tilted;
6. the full regression and the traceability check are green, and
   `RESULTS/FBC_CLOSEOUT.md` exists.

## Approval boundary

Stop and ask before: merging into `main` or an integration branch; force push, history
rewrite or remote branch deletion; changing conventions, FIXED tolerances, the forbidden
list, a SUPPORTED coverage row (downgrade), the approval boundary or the required
families; deleting or weakening an existing test; changing the pinned rec_bianchi or
rei_bianchi production revisions; lifting the transport core freeze;
editing `legacy/` or committing `project/`.

## Inputs

- Code: `_rustcore/src/{ode/imex.rs, perturb/, kinetic/qevolve.rs, kinetic/lie_hierarchy.rs,
  geom/, homogeneous_sky/, microphysics/}`, `bianchi/q/`, `bianchi/matter/`.
- Theory: `research/r160_cloud_perturbed_lie_sky/THEORY.md` (D1-D11, E3, E6, E7),
  `research/r161_cloud_approxfree_dual/THEORY.md` (T1-T10), `PLAN-Q-nonperturbative-backend.md`,
  `PLAN-H5-tilted.md`, `PLAN-H5d-boosted-quadrature.md`, `docs/Q-CONTRACT.md`.
- Evidence: `research/r161_cloud_approxfree_dual/CODING.md` (C1-C10),
  `research/r161_cloud_approxfree_dual/RESULTS/`, `research/r160_cloud_perturbed_lie_sky/RESULTS/camb_xe_tb.txt`.


## R162b addendum (user decisions of 2026-12-02 15:15 KST; dossier Volume VIII)

Scope additions: products of both families to the run's declared l_target (contract
section 15, R164: adaptive, no hard-coded bound; formerly l_max = 2500) (mean sky by exact
characteristics X5.3; high-l covariance H5.3, Q8.2, X8.2 with bipolar coefficients above
l_full); the Q characteristic form for every k (B2.1, required); exact mode bases for every
curved family (B0.1, B1.1-B1.5); the ionization exchange with rec_bianchi and rei_bianchi
(X3.2, X3.3 with an external gate); PERF2 tracking and campaign (X9.0, X9.2); the
wave-aligned frame for H modes (H3.2). The plan now has 57 tasks.

Theory source: `theory/volume_VIII.tex` (dossier Volume VIII). Its O items stay theory gates:
tilted perturbations, IX and VIII at high l (products stop at the affordable block sum and
say so; QUESTIONS Q13), the semidirect kernel bandwidth bound, and the transverse sector of
the E6 rearrangement (decided by the pure-gauge test VT9).

## R164 addendum (user decision of 2026-12-02 20:40 KST)

The multipole range is adaptive (contract section 15): no hard-coded bound on l_target,
L_max, N_dir or the bipolar degree; L_max follows I_HQ (key IND-HQ), I_L (IND-H) and the
goal-oriented indicator I_goal (IND-GOAL, dossier Volume X Section 4.3); acceptance by the
doubling test; resource budgets fail closed before allocation. In DAG titles "to l_max"
means "to the run's declared l_target". Dossier Volume X (R164) adds the generalized-harmonic
form of the photon and polarization hierarchy and the IX, VIII and class B routes.

## R166 addendum (requests of 2026-12-03 04:03 and 04:14 KST; contract section 16)

Scope additions (12 tasks; 69 in total):

- L lane, shared line of sight (L1.1-L1.6; dossier Volume XII): a RayMap per background,
  observation event and electron velocity field; ray and adjoint evaluators that agree
  (LOS-HQ); ModeRecord v2 with sources of every rank (LOS-ALLRANK); tilt through the
  extinction and the boosted source only (LOS-TILT); the exact observer map with Wigner
  rotation and spin phase (LOS-BOOST, LOS-P1); exact bases and the class B twist on the ray
  side (LOS-B); polarized tilted line of sight (LOS-P2); the spectral diagnostic and the
  reported temperature (LOS-SPEC, after Q16).
- V lane, VigilODE (V0.1-V1.4, V2.1): an adapter behind the cargo feature `vigilode` with
  fixed-method routes only; H hierarchies on RODAS5P with banded Jacobians; tilted blocks
  dense or JVP; Q grids sparse or JVP; RayMap families on `Dopri5Ensemble`; a twin of the IMEX
  default on every PR that touches a solver path (VG1); provenance and the lint against
  automatic routes (VG2); fail-closed stops (VG3); the route review for PERF2 (VG4).

Out of scope additions: GPU backends (CPU only, user decision of 2026-12-02 19:06 KST); edits
or pushes to the VigilODE repository; VigilODE automatic selection or method switching in a
product path (AP-F5, QUESTIONS Q14).

Acceptance additions: the LOS and VG rows of `VALIDATION_MATRIX.md` (R166 addendum) at their
milestone gates, with keys TBD until a ruling names a measurement.

Approval boundary: unchanged. A change of the pinned VigilODE revision is a ledger ruling with
evidence until the user answers Q15; editing the VigilODE repository is outside the worktree
and needs the user.

Reference scripts (read only): `research/r166_bianchi_los_handoff/theory/checks/` (L1-L2, L3,
L4, L6, V1) reproduce every number that the LOS and VG proposals cite.
