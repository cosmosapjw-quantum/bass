# CODE_TASK — complete the full Boltzmann solver in both families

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
  and IX (theory gate), the optional Q integral form (user decision) (M5).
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
5. SCI11-low still holds and SCI11-high is measured (and asserted if the user has set it);
6. the full regression and the traceability check are green, and
   `RESULTS/FBC_CLOSEOUT.md` exists.

## Approval boundary

Stop and ask before: merging into `main` or an integration branch; force push, history
rewrite or remote branch deletion; changing conventions, FIXED tolerances, the forbidden
list, a SUPPORTED coverage row (downgrade), the approval boundary or the required
families; deleting or weakening an existing test; changing the pinned rec_bianchi or
rei_bianchi revisions or editing those repositories; lifting the transport core freeze;
editing `legacy/` or committing `project/`.

## Inputs

- Code: `_rustcore/src/{ode/imex.rs, perturb/, kinetic/qevolve.rs, kinetic/lie_hierarchy.rs,
  geom/, homogeneous_sky/, microphysics/}`, `bianchi/q/`, `bianchi/matter/`.
- Theory: `research/r160_cloud_perturbed_lie_sky/THEORY.md` (D1-D11, E3, E6, E7),
  `research/r161_cloud_approxfree_dual/THEORY.md` (T1-T10), `PLAN-Q-nonperturbative-backend.md`,
  `PLAN-H5-tilted.md`, `PLAN-H5d-boosted-quadrature.md`, `docs/Q-CONTRACT.md`.
- Evidence: `research/r161_cloud_approxfree_dual/CODING.md` (C1-C10),
  `research/r161_cloud_approxfree_dual/RESULTS/`, `research/r160_cloud_perturbed_lie_sky/RESULTS/camb_xe_tb.txt`.
