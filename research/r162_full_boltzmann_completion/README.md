# R162 — Full Boltzmann Completion (FBC): delegation package

Current entry (2026-12-05): `PLAN-NEXT.md`, FBC **1.3.1**, and `docs/RKTE-BHIF-INTEGRATION.md`. Source R166 `4d27a99516a4efb2f348742b874cd50907856e00` plus bounded repairs. All 69 tasks and protected targets remain; this revision does not mark the full program implemented.

Round R162 (cloud, 2026-12-02) writes the contract, DAG, specification, plan and
subagent-driven development protocol that let a local coding agent complete both BASS
solver families — H (hierarchy decomposition) and Q (direction grid, no decomposition) —
up to the observed T/E/B covariance for the eleven required Bianchi families, untilted
and tilted. No code changes in this round. Base: `53f77b5d`
(`research/r161-cloud-approxfree-dual-20261202`); branch
`research/r162-full-boltzmann-dag-20261202`.

## Read order

| # | file | role |
|---|---|---|
| 1 | `HANDOFF_PROMPT.md` | the prompt to paste into the local session |
| 2 | `CODE_TASK.md` | outcome, purpose, scope, acceptance, approval boundary |
| 3 | `docs/FULL-BOLTZMANN-CONTRACT.md` | scientific contract (meaning) |
| 4 | `docs/full-boltzmann-contract.json` | scientific contract (numbers, coverage, statuses) |
| 5 | `docs/superpowers/specs/2026-12-02-full-boltzmann-completion-design.md` | design: starting point, architecture, decisions D1-D13, components, indicators, risks |
| 6 | `docs/superpowers/plans/2026-12-02-full-boltzmann-completion.md` | 57 tasks in superpowers format (`### Task <ID>`) |
| 7 | `DAG.yaml`, `DAG.md` | dependencies, milestones M0-M6, serial order, critical path |
| 8 | `VALIDATION_MATRIX.md` | 63 rows: software, scientific, numerical, cross-family, reproducibility, performance, indicators |
| 9 | `SUBAGENT_PROTOCOL.md` | roles, per-task loop, rulings, theory gates, milestone gates, stop conditions |
| 10 | `QUESTIONS.md` | open decisions with the ruling followed until answered; answers of 2026-12-02 15:15 KST |
| 11 | `theory/volume_VIII.tex` | dossier Volume VIII (R162): derivations behind the theory gates, each marked D, R or O |
| — | `README_KO.md` | Korean summary |

The handoff-brief deliverables map as follows: `CODE_TASK.md` here; the scientific
contract is `docs/FULL-BOLTZMANN-CONTRACT.md` with its JSON (kept in `docs/` with the
repository's other contracts); `VALIDATION_MATRIX.md` here.

## Program in one paragraph

Both families take one `fullsky::Problem`, the same constraint-satisfying initial data
and the same ionization table, and write one product schema. They share the IMEX core,
the perturbation gravity and matter sector, the mode basis with its guard, the line of
sight and the covariance assembly; they differ only in how the radiation field is
represented. H keeps its truncated hierarchy and gains a truncation indicator, a closure
policy, tilt, E6 and the polarized velocity term. Q gains IMEX through Python, removal of
its last operator split, polarization, species and moving electrons in Rust, a mean-sky
product and a perturbation engine on the direction grid, band-limited by an indicator.
Cross-family matrices (background, mean sky, modes, covariance) run as soon as both sides
exist; tolerances come from measured refinement errors; where H's truncation fails in
the nonperturbative regime, Q is the reference and H must flag the case.

## Status

All tasks TODO. Theory gates: H4.1 (E6 explicit G_v), H6.1 and Q9.1 (tilted
perturbations), B1.1 and B1.2 (exact bases), B2.1 (optional Q integral form, needs Q5).

## R162b update (2026-12-02, after the user's answers and the 15:22 KST request)

User decisions (QUESTIONS.md, contract section 14): l_max = 2500 for every product
(superseded on 2026-12-02 20:40 KST by contract section 15: adaptive l_target, no
hard-coded bound);
SCI11-high and PERF2 FIXED; exact bases for every curved family; no band-limited product
(B2.1 required); rec_bianchi and rei_bianchi own ionization. Derivations requested at
15:22 KST are in `theory/volume_VIII.tex` (dossier Volume VIII; the PDF is built with
`pdflatex volume_VIII.tex` and mirrored in Dropbox `/dossier/`), with two numerical checks in
`theory/checks/`. The plan has 57 tasks and the matrix 63 rows. Theory gates now open
(status D): H4.1 (VT9 decides the transverse sector), X5.3, B0.1, B1.1-B1.5 (VIII Plancherel
constants by sum rule), and the Bianchi I and semidirect parts of H5.3 and B2.1. Still
closed (status O): H6.1 and Q9.1 (tilted perturbations), IX and VIII at high l. External
gate: X3.3.

## R166 update (2026-12-03, requests of 04:03 and 04:14 KST)

Branch `research/r166-bianchi-los-fbc-handoff-20261203` (from `12893e59`) carries the
revised package; the local agent starts there and its draft PR targets it.

- Contract v1.3 (JSON 1.3.0), section 16: shared line of sight on every Bianchi type with tilt
  and observer boost (dossier Volume XII, `research/r166_bianchi_los_handoff/theory/volume_XII.tex`);
  VigilODE fixed-method routes in the allowed numerics and `external_dependencies.vigilode`;
  CPU only replaces the GPU question; theory sources Volumes VIII-XII.
- Spec D22-D28 (section 11). Plan: 69 tasks; new lanes L (L1.1-L1.6, line of sight) and V
  (V0.1-V1.4, V2.1, VigilODE); changed X5.3, H4.1, Q7.5, H6.1, Q9.1, B1.4, X9.0, X11.1.
- DAG.yaml: 69 nodes, acyclic, serial order consistent with the hard dependencies; DAG.md R166
  section with the new edges.
- Validation matrix: 83 rows (13 new: LOS-HQ, LOS-RAY, LOS-ALLRANK, LOS-TILT, LOS-BOOST, LOS-B,
  LOS-P1, LOS-P2, LOS-SPEC, VG1-VG4; plus IND-RAY and the registration of the R164 keys IND-HQ
  and IND-GOAL). Plan, DAG, matrix and JSON pass the X0.3 registry rules as written (checked in
  R166 with a throwaway script; the R164 rows ADP1-ADP4 are now cited and registered).
- SUBAGENT_PROTOCOL section 13 and CODE_TASK R166 addendum; QUESTIONS Q14-Q18 (VigilODE
  automatic selection, pin, reported temperature, placement of the nonlinear program, VigilODE
  requests).
- `HANDOFF_PROMPT.md`: the R166 prompt at the top; the R162 prompt kept below as superseded.

Read order change: item 1 is the R166 prompt; add dossier Volume XII (section 1, then the
sections a task names) after item 11.
