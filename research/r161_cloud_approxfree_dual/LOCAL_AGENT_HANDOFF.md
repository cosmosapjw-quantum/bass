# R161-CLOUD handoff to the local agent

Branch `research/r161-cloud-approxfree-dual-20261202` (base
`research/bass-spin-c2f-20261202` at 1092dd41). Twenty commits, one per phase
(T1-T10, C1-C10). Read THEORY.md (propositions 1-4, P3 part 1), CODING.md
(contract, results, open items) and STATE.md (heads, cleanup, phase table).

## What changed in behaviour

- `_rustcore/src/ode/imex.rs` (new): adaptive IMEX Runge-Kutta
  (ARK3(2)4L[2]SA with embedded error control; ARS(2,2,2), ARS(4,4,3) with step
  doubling). Problems supply explicit and implicit parts and the closed-form
  implicit stage solve.
- `perturb/background.rs`: `BackgroundSettings.collisions` (new field,
  `Collisions::default()` = adaptive IMEX, polarized Thomson). The legacy
  Strang path is `Collisions { imex: None, .. }`. Every construction site must
  set the field; all 13 sites in this repository do.
- `perturb/mode.rs`: `ModeSettings.imex` (default `Some((1e-5, 1e-10))`),
  `imex_tableau` (`ModeTableau::Ark324` default, `Ars222`), `imex_floor`;
  `Engine::evolve_from(k, state, end)`; `ModeDiagnostics.imex_steps`,
  `imex_rejected`. `cfl` is ignored on the IMEX path; `dmax` caps the step.
- `kinetic/qevolve.rs`: `QState::evolve_imex(...)` for Mode A with rest
  electrons. The Python driver `bianchi.q.adaptive.evolve` is unchanged and
  still uses Strang trials.

Consequences for existing results: every legacy result with a stiff collision
rate carries the numerical viscosity h/2 of Proposition 2. In particular the
legacy mode path misses the recombination source at k = 0.05/Mpc by order one
(CODING C6). FLRW C_l at l <= 30 move by up to 0.5% in TT toward CAMB (C9).

## Tasks, in order

1. Bind `QState::evolve_imex` in `bindings.rs` and switch
   `bianchi.q.adaptive.evolve` (Mode A) to it; keep the Strang trial path as an
   explicit option. Rerun the local dual tests at nu = 2 and add nu = 1e3, 1e5
   against `scripts/p1_reference.py reference` (unpolarized:
   V = -3.469734e-1 at nu_0 = 1e2, three e-folds, s_0 = 0.02).
2. Rerun any production or validation run that used the legacy collision
   paths with a stiff rate (background `substeps`, mode `strang`, Q
   `strang_step_at`) and record the change.
3. V8 at higher l (R160 handoff settings with R160_LOUT=60, R160_KMAX=0.1)
   with the IMEX modes against CAMB.
4. The open items 2-8 of CODING C10.

## Commands

See CODING C10 "Reproduction". The full suite needs `rust/bass_integrated` in
the checkout (the `receiver_probe` example embeds its data).
