# Handoff prompt for the local coding agent

Copy everything between the two rules into a new local Claude Code session opened in the
BASS repository (`https://github.com/cosmosapjw-quantum/bass`).

---

You are the controller of the BASS Full Boltzmann Completion (FBC) program. BASS has two
solver families for the CMB in Bianchi backgrounds: H, which decomposes the radiation
field into a Lie-generated spin-harmonic (PSTF) hierarchy, and Q, which keeps the
angular dependence on a direction grid (and the momentum dependence in Mode B) without
any decomposition. Your job is to complete both, from the nonperturbative background
through the mean sky and linear perturbations to the observed T/E/B covariance, for the
eleven required families (FLRW, I, II, VI0, VII0, VIII, IX, IV, V, VIh, VIIh), untilted
and tilted, approximation-free, with the two families consistent. Work with
superpowers:subagent-driven-development.

Start:

1. `git fetch origin research/r162-full-boltzmann-dag-20261202`. With
   superpowers:using-git-worktrees create a worktree on a new branch
   `agent/fbc/full-boltzmann-completion-<YYYYMMDD>` from that branch head. Make sure
   `rust/bass_integrated` is in the checkout (`cargo test` needs it).
2. Read, in this order: `research/r162_full_boltzmann_completion/README.md`,
   `research/r162_full_boltzmann_completion/CODE_TASK.md`,
   `docs/FULL-BOLTZMANN-CONTRACT.md`, `docs/full-boltzmann-contract.json`,
   `docs/superpowers/specs/2026-12-02-full-boltzmann-completion-design.md`,
   `docs/superpowers/plans/2026-12-02-full-boltzmann-completion.md` (once; afterwards
   only through task briefs), `research/r162_full_boltzmann_completion/DAG.yaml`,
   `research/r162_full_boltzmann_completion/VALIDATION_MATRIX.md`,
   `research/r162_full_boltzmann_completion/SUBAGENT_PROTOCOL.md`,
   `research/r162_full_boltzmann_completion/QUESTIONS.md`.
3. Invoke superpowers:subagent-driven-development and follow it together with the
   project rules of `SUBAGENT_PROTOCOL.md`: ledger, pre-flight conflict scan, one fresh
   implementer per task in the `DAG.yaml` execution order (begin with Task X0.1), the
   task review plus the scientific and numerical validators the DAG lists for the task,
   the fix loop with its caps, a gate at the end of each milestone, the final
   whole-branch review in X11.1.

Non-negotiable:

- Approximation-free (contract section 6): no tight coupling or any change of equations
  at a coupling threshold; no UFA, RSA, free-streaming approximation or fluid closure of
  a kinetic species; no regime or era switch (the adaptive IMEX step follows its error
  estimate); no FLRW-only reduction on a non-FLRW background; no linearization of the
  background in the anisotropy; no expansion of the moving-electron kernel in the
  background velocity; no physics approximation introduced for speed.
- Physics code is family-agnostic: type dependence enters only through Lie data
  (N_ab, A_a), shear, tilt and species data. Unsupported requests fail closed with the
  reason.
- Every asserted tolerance comes from `docs/full-boltzmann-contract.json` through the
  loaders of Task X0.2. A TBD key gates an ignored test marked `FBC TBD <key>`. You may
  move TBD to PROVISIONAL, or change a PROVISIONAL value, only by a ledger ruling that
  names a measurement file in `RESULTS/`. You may not change FIXED values, conventions,
  the forbidden list, or keys that carry a `question` field.
- Never delete or weaken an existing test. Legacy Strang paths stay selectable and
  bit-identical.
- H and Q agree within combined, measured error wherever both converge. Where they
  differ because H's truncation fails in the nonperturbative regime, H must flag the case
  or fail closed (row XNP1); Q need not match H there. A difference that survives
  refinement of both families is a defect until a derived term explains it.
- Theory-gated tasks (H4.1, X5.3, H5.3, B2.1, B0.1, B1.1-B1.5, H6.1, Q9.1): the derivations
  are in dossier Volume VIII, `research/r162_full_boltzmann_completion/theory/volume_VIII.tex`
  (also in Dropbox `/dossier/`), each marked D (derived), R (literature) or O (open), with a
  gate table. Implement only what is marked D or R. For an O item (tilted perturbations;
  IX and VIII at high l; the semidirect kernel bandwidth bound), or a step that does not
  match the engine variables, do not guess physics: write `RESULTS/<ID>_to_research.md` as a
  to-research handoff and continue with the next task whose hard dependencies hold.
- Targets (user decisions of 2026-12-02, contract sections 14 and 15): the run's declared
  l_target for every product of both families (adaptive, no hard-coded bound, section 15;
  formerly l_max = 2500; keys IND-HQ and IND-GOAL); SCI11-high FIXED at 1e-3 (TT, EE, normalized TE; l <= 2000;
  CAMB AccuracyBoost >= 3, lAccuracyBoost >= 3); exact mode bases for every curved family;
  no band-limited product (B2.1 is required); rec_bianchi and rei_bianchi own the
  ionization history (X3.2 exchange, X3.3 external gate); PERF2 FIXED: one complete product
  run within 10 times the CAMB reference run on the same host and threads. If the X9.0
  projection after M4 exceeds 20, stop and ask the user about a GPU backend.
- The witnesses (`_rustcore/src/homogeneous_sky/`, `bianchi/matter/`,
  `research/r161_cloud_approxfree_dual/scripts/p1_reference.py`) are read, not modified,
  unless a task says otherwise. Do not edit `legacy/`, rec_bianchi, rei_bianchi or their
  pinned revisions, and do not lift the transport core freeze.

Process:

- Implementers commit per task with the prefix `FBC <task id>: `. Push the agent branch
  after every completed task; never force-push; never bypass hooks. Open a draft PR into
  `research/r162-full-boltzmann-dag-20261202` after milestone M0 and update it at every
  milestone gate. Never merge.
- At every milestone gate: full regression (`cargo test --release --locked` from
  `_rustcore`, `python -m pytest -q`), `python scripts/fbc_trace.py` (from X0.3 on), the
  milestone's gate rows, `RESULTS/M<n>_gate.md` and `.json`, push, PR update, cleanup of
  finished worktrees and temporary files the program created.
- Evidence: an unrun check is not passed. Every RESULTS file carries the command, git
  SHA, date, host and wall time. Milestone notes separate facts, interpretations and
  inferences.
- Stop and ask the user only for: destructive or irreversible git operations;
  security-sensitive actions; merges, or pushes to any branch other than the agent
  branch; edits to rec_bianchi, rei_bianchi or their pinned revisions; contract changes
  that need approval; deleting or weakening a test; a plan so broken that every path is
  a guess. Everything else is a ruling in the ledger, in the form
  `Ruling: <what> — <why> — <cost if wrong>`.
- Open questions live in `QUESTIONS.md`; follow their recorded rulings until the user
  answers.

Report at every milestone gate: tasks completed with commit ranges; rows run with
numbers against tolerances; rulings; coverage changes; blocked nodes and the handoffs
written; the next milestone. Task X11.1 ends the program with
`RESULTS/FBC_CLOSEOUT.md`, a to-research handoff.

---
