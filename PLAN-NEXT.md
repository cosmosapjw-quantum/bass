# Continue the BASS, REC and REI development graph

This wave records **3/90 completed development nodes**. The per-node profile and original admission boundaries are in [the wave result](research/tri_repo_rkte_20261205/wave1/README.md) and [the progress record](research/tri_repo_rkte_20261205/wave1/PROGRESS.json). The next working set is `JOINT.C1`, `REC.R3`, `REI.R4`.

```bash
python3 scripts/tri_repo_plan.py validate
python3 scripts/tri_repo_plan.py ready --progress research/tri_repo_rkte_20261205/wave1/PROGRESS.json
```

## Prior task-branch record

BASS — current three-repository development entry

5 December2026 · FBC1.3.2 · branch `research/bass-rkte-co-development-20261205`.

The effective plan is **`DEVELOPMENT-DAG.json`**:69 imported BASS core tasks,8 REC,
7 REI and6 joint tasks (90 total). BASS coordinates the work; each repository owns
its scientific evolution. Full scientific implementation is still pending.

## Read and dispatch

1. `docs/FULL-BOLTZMANN-CONTRACT.md` and `docs/full-boltzmann-contract.json`.
2. `docs/plans/2026-12-05-three-repository-co-development.md`.
3. `docs/THREE-REPOSITORY-EXCHANGE.md` and dossiers XIV–XVI.
4. Each native repository's current `PLAN-NEXT.md` and2026-12-05 plan.
5. The relevant original core69 task and validation rows.

```bash
python scripts/tri_repo_plan.py validate
python scripts/tri_repo_plan.py ready
python scripts/tri_repo_plan.py packet X0.1 --output-dir /tmp/bass-X0.1-task
python scripts/tri_repo_plan.py packet REC.R1 --output-dir /tmp/rec-R1-task
python scripts/tri_repo_plan.py packet REI.R1 --output-dir /tmp/rei-R1-task
```

The first default parallel wave is **X0.1 / REC.R1 / REI.R1**, with one writer per
repository. JOINT.C1 and REC.R3 are independently ready as well; no whole-BASS
baseline is required for schema work or the local REC source comparison. The
controller dispatches actual native workers using these briefs; the CLI itself
does not spawn agents or run scientific jobs.

## Present boundary

X0.1 is incomplete; selected native tests do not replace its full Rust/Python/R161
baseline. X0.2 keeps contract major.minor1.3. REC original admission remains
PARTIAL_ADVANCE_NOT_ADMITTED; REI keeps10 accepted original AX nodes. All new
science tasks start planned. Existing numeric tolerances, product coverage,
CPU-only/fixed-method rules and Cargo production pins are preserved.

The old external-repository editing restriction is superseded by the user's explicit
co-development request; physical ownership and production-pin qualification remain.
Use `research/r162_full_boltzmann_completion/HANDOFF_PROMPT.md` for the current
controller handoff. Exact implemented changes and executed checks are in
`research/tri_repo_rkte_20261205/IMPLEMENTATION_REPORT.md`.
