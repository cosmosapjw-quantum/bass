# BASS — current development entry

5 December 2026 · FBC 1.3.1 · branch `research/bass-rkte-bhif-upgrade-20261205`.

## Source and present outcome

The source base is R166 `4d27a99516a4efb2f348742b874cd50907856e00`, 31 commits
after the earlier spin-C2F tip `1092dd41bee48553cad94c64752ec84510706bfe`.
The present branch contains a bounded RKTE–BHIF integration: revised dossier
VIII–XII and XIII, an explicit screen bridge, negative-carrier integration repair,
scoped angular-error controls, portable reference checks and corrected FBC documents.
Read the exact execution results in
`research/rkte_bhif_upgrade_20261205/IMPLEMENTATION_REPORT.md`.

The Full Boltzmann contract remains `HANDOFF_DRAFT_NOT_IMPLEMENTED`. The inherited
69-task plan remains the completion program; this upgrade does not claim M0–M6
completed. Its historical coverage and all 70 tolerance records are preserved.

## Read in this order

1. `docs/FULL-BOLTZMANN-CONTRACT.md` and `docs/full-boltzmann-contract.json`.
2. `docs/RKTE-BHIF-INTEGRATION.md` and the equation/task requirement map in
   `research/rkte_bhif_upgrade_20261205/THEORY_TRANSFER_REQUIREMENTS.json`.
3. `docs/superpowers/specs/2026-12-02-full-boltzmann-completion-design.md`.
4. `docs/superpowers/plans/2026-12-02-full-boltzmann-completion.md`.
5. `research/r162_full_boltzmann_completion/DAG.yaml`, `VALIDATION_MATRIX.md` and
   the current `HANDOFF_PROMPT.md`.

The human DAG is generated from the same 69-node graph. Its edges and execution
order have not changed. The seven malformed YAML titles are corrected.
The earlier root STATE snapshot is retained under this revision's research directory.

## Next implementation decision

Resume the first incomplete FBC task using the exact baseline and current evidence.
X0.1 is not complete: the bounded native unit regressions and dossier checks in this
upgrade do not replace the full Rust, Python-extension and R161 diagnostic baseline
required by that task. X0.2 requires contract major.minor **1.3**; a PARTIAL cell
cannot emit an admitted product in X1.1. The document checker available now is
a bounded structural aid, not completion of the entire X0.3 family lint.

Use the existing dependency order after baseline completion. Attach the 15 RKTE
requirements to their existing owners. In particular:

- preserve the fixed orthonormal local S² code; spatial domain, measure, Gram,
  observer-clock mass and moving-basis terms belong to B0.1/B1.x and the actual LOS
  consumer;
- preserve native polarization and the existing arrival antipode; the naming
  adapter exchanges independent complex helicities;
- keep all-rank sources, initial boundary and the mass adjoint; a spatial-gauge
  check does not close general temporal E6;
- use I_H for angular order and I_L for bipolar degree; sampled tail power is not
  a continuum certificate;
- preserve adaptive l_target with no physics cap, CPU-only execution, fixed-method
  VigilODE routes and REC/REI ownership.

Q14–Q18 keep their documented rulings. This revision does not infer answers to
them, change a dependency pin or start a new broad parameter campaign.

## Verification and publication

Use the reproduction commands in the implementation report and revised dossier
check README. Keep failures, numerical warnings and missing-binary SKIP records.
Commit and push a reviewable task branch under the existing automatic PR policy.
Merging into main or an integration branch remains a separate decision.
