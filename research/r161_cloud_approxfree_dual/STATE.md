# R161-CLOUD state ledger

Round: R161-CLOUD, approximation-free adaptive integration and two-solver
consistency for BASS. Branch `research/r161-cloud-approxfree-dual-20261202`,
created from `origin/research/bass-spin-c2f-20261202` at 1092dd41 (newest BASS
head on 2026-12-02; it contains the R160 perturbation engine 54097350 and the
local spin/Mode B work). Each theory phase T1-T10 and coding phase C1-C10 is
committed and pushed separately. This file is appended, never rewritten.

## Request (verbatim, 2026-12-02 10:42 KST)

> bass/rec/rei의 최신상태를 다시 확인하고 이론 10단계 및 이에 뒤따르는 코딩
> 10단계 연구 루프를 시행해줘. blocker에 대한 해소 연구 외 병행으로 같이
> 할수있는 순수 이론 연구들도 하나씩 같이 진행해줘. 매 단계마다 push해주고
> local backup/worktree를 정리해줘. 이 코드에는 decomposition을 이용한
> boltzmann hierarchy를 이용한 코드가 있고, nonperturbative full boltzmann
> solver 코드 두개가 있어. 두개를 모두 같이 개발하고 양측의 결과가
> 일관적이어야해. 단 후자는 nonperturbative하므로 전자의 결과와 무조건
> 일치해야 하는 것은 아니야. 또한 이 코드는 TCA/FSA 같은 특정 모델을 전제하는
> 근사법으로부터 자유로운 symboltz.jl같은 방식을 택해서 FLRW에서만 성립하는
> 근사법을 적용하지 말고 상황에 따라 적분기가 유연하게 대응하는 방식으로
> 개발해야해.

## T0 · repository heads and cleanup (2026-12-02)

Remote heads at the start of the round:

| repo | branch | head |
|---|---|---|
| bass | research/bass-spin-c2f-20261202 | 1092dd41 (base of this round) |
| bass | research/bass-axial-native-20261202 | 9277efff |
| bass | research/r160-cloud-perturbed-lie-sky-20261202 | 54097350 (ancestor of base) |
| rec_bianchi | research/rec-thermal-twopath-20261202 | 72ff20db |
| rec_bianchi | research/rec-autonomous-rust-20261202 | 946199bf |
| rec_bianchi | research/r160-cloud-perturbed-lie-sky-20261202 | f8edced9 |
| rei_bianchi | research/rei-ax11-screen-20261202 | 50fa4aee |
| rei_bianchi | research/rei-receiver-cells-20261202 | 4e2d1a10 |

REC and REI are consumed through their exported histories only; this round
does not modify them.

Cleanup of the cloud workspace. Before deletion each local-only branch was
checked against the GitHub compare API: every local branch was `identical` to
or `behind` a pushed branch (bass r109-base, rec r109-base, rei
htt-tilted-base, rei r107-lowz-continuation, htt_base r50-local, r69-latest),
or its tip commit exists on GitHub (htt_base r54-theorems 3b231892). Deleted:
6 bass, 4 rec, 3 rei and 8 htt_base local branches; scratch under
`/home/claude/work` (R160 git bundles of 207 MB, finished run directories,
old exploration scripts and logs). Kept: each repository's `main`, the branch
in use, and the scratch `dossier`. `git worktree prune` left only main
worktrees. Rollback for any deleted branch: `git fetch origin <branch>`.

## Solver families named in the request

- H, decomposition hierarchy: Lie/PSTF multipole hierarchy for the homogeneous
  background (`_rustcore/src/kinetic/lie_hierarchy.rs`, driven by
  `src/perturb/background.rs`) and the Fourier-mode perturbation hierarchy
  with line of sight (`src/perturb/{algebra,mode,los,covariance}.rs`).
- Q, nonperturbative full Boltzmann: comoving direction-grid brightness
  (Mode A) and full occupation f(p, n) (Mode B) in
  `src/kinetic/qevolve.rs`, with Python drivers in `bianchi/q`
  (`model.run_adaptive`, `adaptive.evolve`).

Both families currently advance collisions by an exact collision substep in a
Strang split around an RK4 transport step (H background: `substeps` loop;
H modes: `Engine::strang`; Q: `qevolve` and `fast.evolve`). Q has a
step-doubling controller (local C8-C10); H has fixed steps with CFL and
visibility caps.

## Phase table

| phase | content | commit |
|---|---|---|
| T0 | heads, cleanup, branch | T1 commit |
| T1 | research contract | T1 commit |
| T2 | evidence acquisition (E1-E10, conflicts X1-X5, gaps G1-G4) | T2 commit |
| T3 | claim audit A1-A11; P1 part 1 (Chapman-Enskog viscosity, shear law, benchmark B-P1) | T3 commit |
| T4 | hypothesis families H1-H14; P1 part 2 numerical check (ratio 1 to 2e-6) | T4 commit |
| T5 | adversarial review R1-R9 with fixed-step scheme table; P2 formulated | T5 commit |
| T6 | Strang transfer (z/2)coth(z/2); IMEX transfer = 1; R3 withdrawn; P2 map; E6 mechanism; E7 scale | T6 commit |
| T7 | verification design VT1-VT9 | T7 commit |
| T8 | decision gate: promote ARK3(2)4L[2]SA IMEX, P1, Strang transfer; hold E6, P2 claim | T8 commit |
| T9 | propositions 1-4; P3 part 1: Bianchi IX Laplacian = asymmetric top, flat-symbol variance defect 3/(4j(j+1)) | T9 commit |
| T10 | theory closeout; handoff to coding (CODING.md) | T10 commit |
| C1 | baseline (42 suites, 349 passed) and code map | C1 commit |
| C2 | `ode::imex` core: ARK3(2)4L[2]SA, ARS(2,2,2), ARS(4,4,3); VT1, VT2, VT4 | C2 commit |
| C3 | Q Mode A on IMEX; B-P1 to 1e-5, seven digits against the reference | C3 commit |
| C4 | H background on IMEX (default); B-P1, identical Strang defect in H and Q | C4 commit |
| C5 | H versus Q homogeneous harness (Bianchi I, VII_0) | C5 commit |
| C6 | H modes on IMEX; Strang misses the k = 0.05/Mpc recombination source by order one | C6 commit |
| C7 | separate-universe test of the k = 0 mode | C7 commit |
| C8 | Bianchi IX asymmetric-top check for the E7 guard; E6 hold | C8 commit |
| C9 | full suite 358 passed; FLRW V8 vs CAMB 0.26% TT (Strang 0.78%) | C9 commit |
| C10 | closeout, handoff, Korean summary | C10 commit |
