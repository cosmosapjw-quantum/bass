# R161-CLOUD coding loop

Append-only. Each phase C1-C10 adds one section and is pushed separately.

## Coding contract (handoff from T10)

### Task

Replace the exact-collision Strang split by an adaptive IMEX integrator
(Kennedy-Carpenter ARK3(2)4L[2]SA, explicit transport and geometry, implicit
Thomson in closed form, embedded error control) in the three evolution paths:
the H homogeneous background (`src/perturb/background.rs`), the H perturbation
modes (`src/perturb/mode.rs`) and Q Mode A (`src/kinetic/qevolve.rs`). Keep the
Strang paths selectable as controls. Build the homogeneous H-Q consistency
harness and the separate-universe test. No tight-coupling, free-streaming or
fluid approximation, no era switch: the step size follows the error estimate.

Out of scope: Q Mode B implicit collisions, tilted backgrounds, REC/REI
changes, E6 implementation beyond its gauge test, production anisotropic C_l.

### Scientific contract

- Conventions as THEORY T1 (e-fold time, Hubble-normalized geometry,
  POL_SIGN = -1, nu = n_e sigma_T/H per e-fold).
- Implicit operator: rest-electron Thomson. Polarized: (T2, E2) block with
  eigenvalues -nu, -0.3 nu, B2 and l = 1, l >= 3 damped at nu, monopole
  conserved. Unpolarized: T2 at 0.9 nu, polarization damped. Q Mode A:
  K = P_0 + P_2/10 on the physical-weight projections.
- Invariants: photon number and energy conserved by the collision step;
  Gauss constraint projection unchanged; the implicit stage solve is exact
  (closed form), not iterative.
- Reference cases: B-P1 (Proposition 1), the collisionless tracer of the
  local dual tests, FLRW Friedmann rate, R160 V1-V12.
- Failure semantics: step-size underflow, non-finite state or exhausted step
  budget return an error; the caller's state is not modified on failure.

### Validation matrix

| id | check | where |
|---|---|---|
| VT1 | classical order of the tableaux | C2 unit tests |
| VT2 | R(z) = 1 for z up to 1e8 | C2 unit tests |
| VT3 | B-P1 ratio within 1e-3 in H background and Q Mode A | C3, C4 |
| VT4 | error control tracks the tolerance | C2-C4 |
| VT5 | H versus Q homogeneous fixture | C5 |
| VT6 | perturbation modes: IMEX versus fine reference, Strang overdamping, FLRW regression | C6 |
| VT7 | separate universe | C7 |
| VT8 | E7 guard | C8 |
| regression | full `cargo test` green | every phase |

## C1 · Baseline

Environment: 2 cores, rustc stable, `cargo test --release --locked` in
`_rustcore` (release profile with thin LTO). The example `receiver_probe`
embeds `rust/bass_integrated/data/receivers/*.bin`, so the checkout must
include `rust/bass_integrated` (added to the sparse checkout; 33 files,
55 MB); without it the test build fails before any test runs.

Baseline on 1092dd41 + R161 documents (no code change):

| quantity | value |
|---|---|
| release test build | 4 min 03 s |
| full suite | 42 suites, 349 passed, 0 failed, 4 ignored, 30 s |
| R160 V4' (H background, Strang) | shear violation ratio 4 for 2 versus 8 substeps (first order, recorded in R160) |

Code map of the change (functions that advance collisions):

| path | current method | file and function |
|---|---|---|
| H background | Strang: Thomson half step, RK4, Thomson half step, `substeps` per storage step | `perturb/background.rs`, `Background::build` loop, `Background::thomson` |
| H modes | Strang with exact Thomson block and drag, RK4 transport, `dmax`/`cfl`/`vis_dmax` caps | `perturb/mode.rs`, `Engine::strang`, `Engine::collide`, `Engine::evolve_to` |
| Q Mode A/B | Strang: exact collision half steps, residual advection half steps, RK4 geometry and log transport | `kinetic/qevolve.rs`, `QState::strang_step_at`, `QState::collide`, `cm::collide_exact_log` |

The new code goes into one generic module `src/ode/imex.rs` (tableaux,
stage loop, embedded error, PI controller) used by all three paths through a
small trait: explicit right-hand side, implicit right-hand side, and the
closed-form solve of y - gamma h f_I(t, y) = r.

## C2 · IMEX core (`_rustcore/src/ode/imex.rs`)

New module `ode::imex`: trait `ImexRhs` (explicit part, implicit part,
closed-form solve of Y - c f_I(t, Y) = r, error scale, optional projection),
`Tableau` (ARK3(2)4L[2]SA with embedded weights, ARS(2,2,2), ARS(4,4,3)),
`step` (one stage loop; returns the embedded error estimate when present),
`integrate` (error-controlled, lands exactly on the end point, carries the
step size between segments, leaves the caller's state untouched on failure;
step doubling with 1/(2^p - 1) scaling for tableaux without embedded weights).

Tests (`cargo test --release --locked --lib ode::imex`, 3 passed):

- VT1 `imex_pairs_reach_their_classical_order`: self-convergence on a
  coupled nonlinear problem; observed orders within 0.2 of 3 (ARK3(2)4L[2]SA),
  2 (ARS(2,2,2)), 3 (ARS(4,4,3)), and 2 for the ARK embedded weights. This
  verifies the recalled ARS(4,4,3) tableau (A4, G4 closed).
- VT2 `imex_slow_rate_is_exact_for_every_stiffness`: one-step map of the
  relaxation pair; the slow eigenvalue reproduces exp(mu h) with
  |R - 1| < 1e-5 for z = 1e-2 ... 1e8 for all three pairs, and the fast
  eigenvalue never exceeds one (Proposition 3 in code). The exact rate is
  evaluated as mu = -2 sigma^2/(lambda + sqrt(lambda^2 - 4 sigma^2)); the
  textbook form loses all digits at z >= 1e4, which also explains the 0.99956
  printed for every scheme at z = 1e4 in the T6 scan (reference-formula
  cancellation, not a scheme property).
- VT4 `error_control_tracks_tolerance_in_a_stiff_problem`: Prothero-Robinson
  with lambda = -1e6 on [0, 10]; error below 100 rtol for rtol = 1e-4, 1e-6,
  1e-8 with ARK (embedded) and ARS(2,2,2) (step doubling); accepted steps grow
  monotonically as the tolerance tightens. No regime switch is involved.
