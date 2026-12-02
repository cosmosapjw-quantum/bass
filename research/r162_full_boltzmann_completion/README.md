# R162 — Full Boltzmann Completion (FBC): delegation package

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
| 6 | `docs/superpowers/plans/2026-12-02-full-boltzmann-completion.md` | 44 tasks in superpowers format (`### Task <ID>`) |
| 7 | `DAG.yaml`, `DAG.md` | dependencies, milestones M0-M6, serial order, critical path |
| 8 | `VALIDATION_MATRIX.md` | 53 rows: software, scientific, numerical, cross-family, reproducibility, performance, indicators |
| 9 | `SUBAGENT_PROTOCOL.md` | roles, per-task loop, rulings, theory gates, milestone gates, stop conditions |
| 10 | `QUESTIONS.md` | open decisions with the ruling followed until answered |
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
