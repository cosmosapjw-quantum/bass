# FBC subagent-driven development protocol

This protocol adapts superpowers:subagent-driven-development (SDD) to the Full Boltzmann
Completion program. The SDD skill and its reference files stay authoritative for the
mechanics (briefs, review packages, fix loop, caps, final review); this file adds the
project roles, gates and stop conditions. Read it once at setup and again after any
interruption.

## 1. Roles

| role | who | owns | never |
|---|---|---|---|
| user | Jiwon | answers `QUESTIONS.md`, approves boundary items (contract section 12) | — |
| controller | the local main session, most capable model | ledger, dispatches, rulings, milestone gates, pushes, PR text, to-research handoffs | writes production code or tests itself (bookkeeping files excepted) |
| implementer | one fresh subagent per task, tier from `DAG.yaml` | code, tests, RESULTS files and commits of its task | dispatches subagents, edits files outside the brief's list without saying so in its report |
| task reviewer | superpowers task reviewer, standard tier at least | spec compliance and code quality verdicts | edits files |
| scientific validator | `physmath-coding-harness:scientific-validator` | dimensions, signs, normalization, symmetry, conservation, limits, regime of validity against the contract | edits files |
| numerical validator | `physmath-coding-harness:numerical-validator` | convergence, tolerance and stiffness sweeps, stability, reproducibility | edits files |
| final reviewer | most capable model: superpowers final review plus `physmath-coding-harness:scientific-diff-reviewer` | whole-branch review before X11.1 closes | edits files |

If the validator agent types are not installed locally, the controller dispatches a
general-purpose reviewer with the validator's checklist (section 9) and records the
substitution as a ruling.

Model tiers (always pass the model explicitly):

| tier | used for | Claude Code model |
|---|---|---|
| cheap | single-file mechanical fix rounds; transcription tasks | haiku, or the local Qwen route if the user's harness provides one |
| standard | integration tasks, task reviews, numerical validation of standard tasks | sonnet |
| most_capable | physics and numerics design tasks, scientific validation of most_capable tasks, fix-loop escalation, final review | opus |

## 2. Setup (once)

1. Fetch `research/r162-full-boltzmann-dag-20261202` from `origin`
   (`https://github.com/cosmosapjw-quantum/bass`). Create the working worktree with
   superpowers:using-git-worktrees on a new branch
   `agent/fbc/full-boltzmann-completion-<YYYYMMDD>` from that head. Make sure
   `rust/bass_integrated` is in the checkout.
2. Run the SDD workspace script on
   `docs/superpowers/plans/2026-12-02-full-boltzmann-completion.md`; create the ledger
   `progress.md` with its identity line.
3. Read once: `HANDOFF_PROMPT.md`, `CODE_TASK.md`, `docs/FULL-BOLTZMANN-CONTRACT.md`,
   `docs/full-boltzmann-contract.json`, the spec, the plan, `DAG.yaml`,
   `VALIDATION_MATRIX.md`, `QUESTIONS.md`, this file.
4. Run the SDD pre-flight conflict scan; put its table and rulings in the ledger. Known
   tensions to rule on explicitly: (a) the SDD default is serial implementers, the DAG has
   parallel lanes; serial order from `DAG.yaml` governs; (b) theory-gated nodes; (c) TBD
   tolerances; (d) the shared sector (X6.2) touches H code that later H tasks also touch.
5. Create one todo per task in `DAG.yaml` execution order.

## 3. Per-task loop

1. Pick the next task in execution order whose hard dependencies are complete in the
   ledger. B2.1 is required since the user's answer to Q5 (R162b, section 12).
2. Record BASE (`git rev-parse HEAD`).
3. Extract the brief with the SDD `task-brief` script and the task ID (for example
   `X0.1`, `Q7.2`).
4. Dispatch the implementer with: one line on where the task sits (milestone, lane);
   the brief path ("read this first — it is your requirements, with the exact values to
   use verbatim"); the path of a file holding the plan's Global Constraints block
   verbatim; interfaces and rulings from earlier tasks (from the ledger, not pasted
   history); the report path; the explicit model.
5. Handle the report as SDD prescribes. A theory-gated task returning NEEDS_CONTEXT goes
   to section 5.
6. Build the review package with the SDD `review-package` script from BASE to HEAD.
7. Dispatch the task reviewer with the brief, the report, the package and the Global
   Constraints block verbatim.
8. If `DAG.yaml` lists `sci` or `num` for the task, dispatch those validators with the
   same three paths, the contract paths and the task's validation rows. They may run any
   test or diagnostic they need.
9. Fix loop per SDD (re-read its fix-loop reference before every round): resume the
   implementer, scoped re-review, caps, escalation tier.
10. Complete: ledger line `Task <ID>: complete (commits <base7>..<head7>, ...)`; confirm
    the matrix status cells the task owns now read EXISTS; push the branch; mark the todo.

A task is complete only when: the task reviewer reports spec compliance and approves
quality; every validator verdict is PASS, or CONCERN with a ruling; each acceptance row
passes, or its gated test exists with the `FBC TBD <key>` marker and the ruling names the
measurement that will set the key; the full regression is green or the ledger documents
an unrelated pre-existing failure.

## 4. Rulings and contract edits

- Ledger format: `Ruling: <what you decided> — <why> — <what it costs if wrong>`.
- Allowed by ruling: TBD to PROVISIONAL with an evidence path; PROVISIONAL value changes
  with evidence; dependency additions named in the plan (for example `serde_json`,
  `sha2`); implementation choices the plan marks as a ruling; coverage upgrades with
  passing rows in the same commit; retiring a tracked approximation whose replacement
  test passes (AP-T9 after H4.2).
- Each contract edit: bump the JSON patch version, append one line to section 13 of
  `docs/FULL-BOLTZMANN-CONTRACT.md` (append only), name the evidence file.
- Not allowed by ruling (stop and ask): FIXED values, conventions, the forbidden list,
  downgrading a SUPPORTED row, the approval boundary, keys that carry a `question` field.

## 5. Theory gates and to-research handoffs

Tasks H4.1, H6.1, Q9.1, B1.1, B1.2 and B2.1 need derivations. When the derivation is not
in the repository:

1. The implementer returns NEEDS_CONTEXT without writing physics guesses.
2. The controller writes `RESULTS/<ID>_to_research.md`: the exact quantity needed, the
   equations and code that exist (file and section), the waiting tests and rows, what a
   derivation must state to be implementable, and the follow-up questions. Facts,
   interpretations and inferences are labelled.
3. The ledger marks the node `BLOCKED (theory)`; the controller continues with the next
   node whose hard dependencies hold.
4. When the derivation lands (the user brings it from a research session), the node
   resumes from its brief.

## 6. Milestone gates

At the end of each milestone of `DAG.yaml`:

1. Full regression (SW1) and, from X0.3 on, `python scripts/fbc_trace.py` (SW3).
2. Run the milestone's gate rows, including ignored diagnostics; record the commands.
3. Write `RESULTS/M<n>_gate.md` and `RESULTS/M<n>_gate.json`: rows run, verdicts, numbers
   against tolerances, rulings of the milestone, coverage changes, blocked nodes,
   handoffs written, unrun checks listed as unrun.
4. Push; update the draft PR body with the milestone section.
5. Clean up: `git worktree prune`; remove temporary binaries and scratch directories the
   program created outside the repository; keep the SDD workspace until the final review
   is clean; never delete files the program did not create.

## 7. Stop conditions

Stop and ask the user only for:

- an irreversible or destructive operation (history rewrite, branch deletion, force push);
- a security-sensitive action;
- an outside-the-worktree side effect that needs consent: merging into `main` or an
  integration branch, pushing to a branch other than the agent branch, publishing,
  changing the pinned REC/REI revisions or editing those repositories;
- a contract change that needs approval (contract section 0) or deleting or weakening an
  existing test;
- a plan so broken that every path forward is a guess.

Everything else is a ruling in the ledger.

## 8. Commits, pushes and the pull request

- Implementers commit with the prefix `FBC <task id>: `. Hooks are never bypassed.
- The controller pushes the agent branch after every completed task; never with
  `--force`.
- One draft PR from the agent branch into `research/r162-full-boltzmann-dag-20261202`
  (not `main`), opened after M0, updated at every milestone gate. Merging is the user's
  decision.

## 9. Review checklist (task reviewer and validators, in addition to the SDD templates)

- No forbidden approximation (AP-F1 to AP-F9): look for thresholds on nu, k tau, tau' or
  the visibility that change equations, regime flags, fluid closures of kinetic species,
  expansions in the background velocity.
- No per-family branch in physics code; type dependence only through Lie data.
- Every asserted number comes from the contract JSON, except exact identities and
  roundoff bounds written in the brief.
- Fail-closed paths return informative errors; no silent fallback (`unwrap_or` with a
  physics default, swallowed `Err`, clamping that hides a failure).
- Legacy and unchanged paths bit-identical where the brief says so.
- RESULTS files carry `command`, `git_sha`, `date`, `host`, `seconds`.
- Coverage rows change only together with passing rows.
- Scientific validator: units and normalization (Hubble-normalized variables, e-fold
  time, nu per e-fold), signs (POL_SIGN, sqrt(6) sign, COMMUTATOR rotation), symmetry
  (rotation covariance, parity), conservation (number, energy, momentum with drag),
  limits (FLRW, collisionless, stiff, v -> 0, k -> 0), regime of validity (indicators).
- Numerical validator: observed orders against expected (time 3 for ARK3(2)4L[2]SA,
  spectral in angle, at least 6 radial), tolerance independence, stiffness sweep
  continuity, step statistics, run-to-run determinism.

## 10. Evidence discipline

Unrun means not passed. Long runs go to the background with logs under `RESULTS/logs/`
and are checked before any claim. Milestone notes and the closeout separate facts
(measured, with command), interpretations (what the numbers mean) and inferences (what
follows beyond the measurement).

## 11. Resuming

After a context loss, follow the SDD resuming reference: the ledger and `git log` are the
record; never re-dispatch a task the ledger marks complete.

## 12. R162b addendum (user decisions of 2026-12-02 15:15 KST; dossier Volume VIII)

This section supersedes section 5's task list and the B2.1 rule of the per-task loop
where they differ.

Theory source. The derivations are in dossier Volume VIII
(`theory/volume_VIII.tex`, also in Dropbox `/dossier/`). Each result is marked D (derived),
R (literature) or O (open), and its gate table maps tasks to sections. The controller passes
the section number to the implementer in the dispatch; the implementer reads that section
only. A step that does not match the engine variables is a NEEDS_CONTEXT, not a guess.

Theory-gated tasks and their status: H4.1 (section 4, D; transverse sector decided by the
pure-gauge test VT9), X5.3 (section 6, D), H5.3 and B2.1 (sections 7 and 8, D for Bianchi I
and the semidirect formulation, O for IX and VIII), B0.1 (sections 1 and 3, D), B1.1, B1.3
and B1.5 (section 2.1, D), B1.2 (section 2.2, D), B1.4 (section 2.3, D; Plancherel constants
fixed by the sum rule before any covariance), H6.1 and Q9.1 (section 9, O: they return
NEEDS_CONTEXT and the controller writes the to-research handoff naming items (1)-(3) there).

External gate. X3.3 waits on tables from rec_bianchi and rei_bianchi in
`bass.ionization_table/v1`. Without them the ledger marks `BLOCKED (external)`, FlrwControl
stays the labelled default, and the controller continues. The controller never edits those
repositories.

Performance tracking. X9.0 appends a PERF2 projection at every milestone gate from M3 on.
If the projection after M4 exceeds 20 (twice the FIXED ratio), the controller stops and asks
the user whether a GPU backend enters the scope (spec D19). This is a stop condition in
addition to section 9.

Targets. Every product reaches the run's declared l_target (contract section 15: adaptive, no
hard-coded bound; formerly l_max = 2500); SCI11-high and PERF2 are FIXED; no product may
be band-limited below l_target. IX and VIII stop at the affordable block sum and say so until
the open item of Volume VIII section 7.6 closes (QUESTIONS Q13 ruling).

## 13. R166 addendum (2026-12-03; contract section 16, spec D22-D28, dossier Volume XII)

This section supersedes sections 7, 8 and 12 where they differ.

Base and pull request. The program starts from the head of
`research/r166-bianchi-los-fbc-handoff-20261203` (it contains the R162-R166 revisions). The
agent branch is `agent/fbc/full-boltzmann-completion-<YYYYMMDD>` from that head; the draft PR
targets `research/r166-bianchi-los-fbc-handoff-20261203`, never `main`. Merging stays the
user's decision.

CPU only. The GPU stop of section 12 is withdrawn (user decision of 2026-12-02 19:06 KST, R163
QUESTIONS Q6). If the X9.0 projection after M4 exceeds 20 (twice the FIXED PERF2 ratio), the
controller stops, reports the projection with the CPU levers (layout, SIMD, cache tiling,
kernel fusion, threads, the route review of V2.1) and asks whether to relax PERF2 or the scope.
It never proposes a GPU backend or a physics approximation.

Theory sources. Dossier Volumes VIII-XII (contract JSON `authority.theory`). The controller
passes the volume and section to the implementer; the implementer reads that section of the
`.tex` source only. Gate status after R166: L1.1, L1.3 and L1.4 on dossier XII sections 3-5
and 9 (D for FLRW, Bianchi I and static IX); L1.2 on XII Proposition 4.3 (the class B twist is
status I: a failure of LOS-B is a to-research handoff, not a guess); L1.6 waits for the user's
answer to Q16 (ledger `BLOCKED (user:Q16)`, continue); H6.1 and Q9.1 now have a derivation route
(IX sections 8.1-8.3 and XII section 3) and return NEEDS_CONTEXT only for a step that does not
map to the engine variables; B1.4 uses the derived Plancherel constants (XI Proposition 7.3).

Lanes and dispatch. The L lane (shared line of sight) and the V lane (VigilODE) follow the same
per-task loop. Reviewer sets are those of `DAG.yaml`. Implementers of V tasks may read the
VigilODE sources in the cargo registry or a read-only clone; they never edit the VigilODE
repository. An edit there, or a push to it, is a stop condition (outside-the-worktree side
effect).

Review checklist additions (task reviewer and validators):

- Line of sight: on a non-FLRW background no metric source is truncated to l <= 2 (AP-F6); tilt
  enters only through the extinction nu gamma (1 - v.e) and the boosted source, never through
  the characteristics; the RayMap does not depend on the perturbation label; both evaluators
  exist and LOS-HQ is asserted or ignored with its TBD marker; the observer map is applied once,
  at the end; FLRW outputs stay bit-identical (SW6).
- VigilODE: only the fixed-method entry points of contract section 16 item 2 appear in product
  paths; the route is a run parameter, recorded in the RunRecord (tag, commit, toolchain,
  route, Jacobian form, counters) and never changed inside a run; complex systems use the
  interleaved real split with blocks [[x, -y], [y, x]]; band widths are measured from the
  operator pattern; a non-success stop fails closed (VG3); the VigilODE pin changes only by a
  ledger ruling with V1 and VG1 evidence (Q15).
- Evidence: VigilODE wall times are reported only from VG4 runs at equal accuracy; the R166 twin
  times are not a VigilODE measurement.

Questions added: Q14 (automatic selection and AP-F5), Q15 (pin), Q16 (reported temperature),
Q17 (placement of the nonlinear program), Q18 (VigilODE requests VX1-VX5). Follow their
rulings until the user answers.
