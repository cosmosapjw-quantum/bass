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

## C3 · Q Mode A on the IMEX integrator (`kinetic/qevolve.rs`)

`QState::evolve_imex(sph, tau0, tau1, nu(tau, ln_h), kernel, tableau,
control, &mut h)` advances Mode A with rest electrons. State: the 25 packed
geometry entries and G_i = exp(lg_i - lref). Explicit part: the native
geometry equations and the log transport (dG = G d lg). Implicit part:
nu (K - I) G with K = U diag(k_l) U^T W from the physical directions and
weights of the stage geometry; the stage equation is solved exactly by a
Woodbury reduction to the Gram system of the active harmonics (6 x 6 for
Thomson), so the solve is consistent with the discrete operator even where
the distorted grid is not exactly orthonormal. The residual-curvature remap
(identity in Bianchi I) stays as half segments around each IMEX segment; it is
non-stiff and is the only split left in this path. Mode B and moving electrons
return an error.

Benchmark B-P1 through the native Q code (12 x 24 grid, s_0 = 0.02,
nu = nu_0 e^-tau, three e-folds, unpolarized Thomson f_2 = 9/10; diagnostic
`debug_bp1_q`, ignored test):

| path | nu_0 | output segment | V | V_CE | V/V_CE | steps |
|---|---|---|---|---|---|---|
| IMEX, rtol 1e-9 | 1e2 | 0.01 | -3.469734e-1 | -3.392950e-1 | 1.022631 | 3310 |
| Strang | 1e2 | 0.01 | -3.481759e-1 | -3.392950e-1 | 1.026175 | 300 |
| IMEX, rtol 1e-9 | 1e4 | 0.01 | -3.392908e-3 | -3.392945e-3 | 0.999989 | 4860 |
| Strang | 1e4 | 0.01 | -2.411355e-2 | -3.392946e-3 | 7.107 | 300 |
| Strang | 1e4 | 0.0025 | -6.909586e-3 | -3.392919e-3 | 2.036 | 1200 |

At nu_0 = 1e2 the IMEX value equals the independent Legendre reference of
T4 (unpolarized, V = -3.469734e-1) to seven digits: the Q transport, shear
coupling and Thomson kernel agree with a code that shares nothing with BASS.
At nu_0 = 1e4 the Strang ratios 7.1 and 2.0 match Proposition 2 (numerical
viscosity h/2 against 1/(f_2 nu)); this defect is present in every existing
Q run with a stiff collision rate.

Tests (`cargo test --release --locked --lib kinetic::qevolve`, 10 passed,
1 ignored): `imex_mode_a_reproduces_chapman_enskog_where_strang_fails`
asserts |V/V_CE - 1| < 1e-4 at nu_0 = 1e4, a Strang ratio above 5, and the
seven-digit agreement with the reference at nu_0 = 1e2. The controller now
rejects a step with a non-finite error norm instead of propagating it.

## C4 · H background on the IMEX integrator (`perturb/background.rs`)

`BackgroundSettings` gains `collisions: Collisions { imex, polarized,
rate_law }`. Default: adaptive IMEX with (rtol, atol) = (1e-8, 1e-12),
polarized Thomson, physical rate. Between two storage points the state is
packed (geometry, ln H, frame, photon and neutrino harmonics) and advanced by
`ode::imex::integrate`; explicit part: the existing `Background::rhs`
(geometry, Lie streaming, neutrinos); implicit part: the Thomson generator on
the photon slots with closed-form resolvent (2 x 2 (T2, E2) block, B and other
multipoles damped; unpolarized option: T2 at 0.9). The Gauss projection runs
after every accepted step through the `project` hook. `imex = None` keeps the
legacy Strang path (`thomson_model` now honours the polarization flag there
too). `rate_law = Some((nu0, slope))` is a test hook for the benchmark. All 13
construction sites in `src/perturb` and the examples set
`collisions: Default::default()`; the V4' test pins the legacy path because it
documents the Strang defect.

B-P1 through the H background (photons only, lmax 8, storage step 0.01,
`debug_bp1_h`):

| Thomson | path | nu_0 = 1e2: V | V/V_CE | nu_0 = 1e4: V/V_CE |
|---|---|---|---|---|
| polarized | IMEX | -4.2278228e-1 | 1.038384 | 0.999992 |
| polarized | Strang, h = 0.01 | -4.2399071e-1 | 1.041352 | 5.983 |
| unpolarized | IMEX | -3.4697343e-1 | 1.022631 | 0.999994 |
| unpolarized | Strang, h = 0.01 | -3.4817475e-1 | 1.026171 | 7.107 |

Cross-checks: polarized IMEX equals the independent reference (-4.227823e-1)
and unpolarized IMEX equals both the reference and the Q IMEX value of C3
(-3.469734e-1) to seven digits. The unpolarized Strang ratio 7.106966 at
nu_0 = 1e4 is identical in H and Q: the two solver families shared the same
numerical viscosity, as anticipated in T5-R2.

Tests: `imex_background_reproduces_chapman_enskog` (|V/V_CE - 1| < 1e-4 at
nu_0 = 1e4, agreement with the reference to 2e-6 at nu_0 = 1e2, Strang ratio
above 4). Full suite: 42 suites, 354 passed, 0 failed, 6 ignored (the two new
ignored tests are the B-P1 diagnostics); library tests 4.8 s.

## C5 · Hierarchy versus full Boltzmann, homogeneous (VT5)

Harness `perturb::background::tests::hq_fixture_general`: identical diagonal
class A data (Sigma, N), photons only, unpolarized rest-electron Thomson
nu_0 e^-eta, one e-fold; H = background Lie hierarchy at truncation L with
adaptive IMEX (rtol 1e-10); Q = Mode A on an n x 2n direction grid with
adaptive IMEX (rtol 1e-10). Compared at eta = 1: relative differences of
Sigma_ii, Omega_gamma, Pi_ii and the absolute difference of ln H. New accessor
`Background::kinematics_at` returns (q, Omega, Pi) of a stored point.

Bianchi I, Sigma = diag(s, s, -2s) (`debug_hq_fixture`):

| s_0 | nu_0 | L, n | dSigma | dOmega | dPi | dlnH |
|---|---|---|---|---|---|---|
| 0.05 | 0 | 4, 16 | 1.1e-5 | 7.8e-13 | 1.2e-7 | 1.3e-10 |
| 0.05 | 0 | 8, 16 | 1.2e-7 | 3.7e-13 | 4.2e-10 | 1.3e-10 |
| 0.05 | 2 | 8, 16 | 8.8e-10 | 1.1e-12 | 2.1e-9 | 1.4e-10 |
| 0.05 | 1e3 | 8, 16 | 8.7e-11 | 8.8e-11 | 1.3e-6 | 5.3e-11 |
| 0.05 | 1e5 | 12, 24 | 3.2e-11 | 7.2e-11 | 5.8e-5 | 3.0e-11 |
| 0.25 | 0 | 4, 16 | 1.7e-3 | 3.2e-8 | 7.6e-5 | 1.0e-7 |
| 0.25 | 0 | 8, 16 | 1.5e-7 | 4.0e-12 | 7.8e-9 | 1.4e-10 |
| 0.25 | 0 | 12, 24 | 1.5e-8 | 6.3e-12 | 3.3e-10 | 1.4e-10 |
| 0.25 | 2 | 12, 24 | 1.4e-9 | 3.8e-11 | 1.3e-9 | 1.7e-10 |
| 0.25 | 1e3 | 12, 24 | 1.5e-10 | 3.9e-10 | 1.8e-7 | 1.4e-10 |
| 0.25 | 1e5 | 8, 16 | 2.8e-7 | 3.1e-6 | 2.6e-3 | 2.7e-7 |
| 0.25 | 1e5 | 12, 24 | 1.4e-10 | 3.5e-10 | 1.7e-5 | 1.4e-10 |

Reading. Collisionless and weakly collisional: the difference falls with the
H truncation L until the Q angular floor (s_0 = 0.25: 1.7e-3, 1.5e-7, 1.5e-8
for L = 4, 8, 12). Stiff (nu_0 = 1e3, 1e5): geometry and energy agree to
1e-10 once Q resolves the distorted grid; the residual relative difference of
Pi is the viscous stress Pi ~ Sigma/nu itself, small in absolute terms and
limited by Q's angular resolution (2.6e-3 at n = 16, 1.7e-5 at n = 24). The
strong-shear case (the brightness varies by a factor of about 20 over the sky
without collisions) is nonperturbative in the anisotropy for both solvers;
neither linearizes in Sigma, and they agree to 1.5e-8.

Bianchi VII_0, Sigma = diag(0, 0.1, -0.1), N = diag(0, 0.3, 0.3)
(`debug_hq_vii0`; Q needs the residual-curvature remap, applied as half
segments of length seg):

| nu_0 | L, n, seg | dSigma | dOmega | dPi | dlnH |
|---|---|---|---|---|---|
| 0 | 8, 16, 0.02 | 4.5e-4 | 6.8e-5 | 8.6e-4 | 1.7e-5 |
| 0 | 12, 24, 0.01 | 1.1e-4 | 1.6e-5 | 2.2e-4 | 3.9e-6 |
| 0 | 16, 32, 0.005 | 3.9e-5 | 5.2e-6 | 7.7e-5 | 1.3e-6 |
| 2 | 16, 32, 0.005 | 3.2e-5 | 3.4e-6 | 6.6e-5 | 9.1e-7 |
| 1e3 | 16, 32, 0.005 | 3.9e-7 | 1.7e-8 | 1.4e-4 | 5.5e-9 |

With curvature the agreement is limited by Q's semi-Lagrangian remap and its
segment split (about a factor 3 to 4 per joint refinement), not by the
integrator; the difference converges toward zero. This is the one remaining
split in Q; moving the remap into the explicit right-hand side is the next
step for Q.

Test `hierarchy_and_full_boltzmann_agree_on_homogeneous_backgrounds` (7.3 s)
asserts the strong-shear, stiff, truncation-sequence and VII_0 refinement
statements above.

## C6 · Perturbation modes on the IMEX integrator (`perturb/mode.rs`)

`ModeSettings.imex = Some((rtol, atol))` (default (1e-5, 1e-10)) integrates each
Fourier mode with ARK3(2)4L[2]SA. Explicit part: `Engine::rhs` (metric,
matter, streaming, perturbed generator on J_bg, anisotropic-background
collision terms) with the background linearly interpolated at the stage time.
Implicit part: rest-electron Thomson at rate tau' with the momentum-conserving
dipole-baryon drag ([1 + c, -c a1; -c b1, 1 + c a1 b1] per component, closed
form) and the polarized (T2, E2) block of C4. Segments run between storage
points, as long as the current step allows and as short as `vis_dmax`
requires near the visibility; sources are recorded at every landing point.
`dmax` caps the step; `cfl` is not used on this path. `imex = None` keeps the
legacy Strang loop. New diagnostics `imex_steps`, `imex_rejected`; new entry
point `Engine::evolve_from(k, state, end)` for custom initial data (C7).

FLRW single-mode diagnostic (`debug_imex_modes`; relative differences against
IMEX at rtol 1e-9; S0 is the l = 0 scattering source at the record nearest
z = 1090, dc the CDM contrast today):

| k [1/Mpc] | path | S0 | dc | steps | time |
|---|---|---|---|---|---|
| 0.05 | Strang (dmax 0.04, cfl 0.25, vis 0.01) | 8.8e-1 | 2.6e-3 | 3534 | 0.15 s |
| 0.05 | IMEX 1e-5 | 7.0e-5 | 1.1e-6 | 10561 | 0.96 s |
| 0.05 | IMEX 1e-7 | 5.9e-7 | 8.1e-9 | 57116 | 4.8 s |
| 0.2 | Strang | 2.6e-1 | 8.3e-3 | 12229 | 0.43 s |
| 0.2 | IMEX 1e-5 | 5.2e-6 | 3.1e-7 | 32325 | 2.6 s |
| 0.2 | IMEX 1e-7 | 1.4e-7 | 4.2e-10 | 178946 | 15.2 s |

At k = 0.05/Mpc (l of several hundred) the legacy path misses the
recombination source by order one: the tight-coupling numerical viscosity of
Proposition 2 acts on the acoustic oscillation for the whole radiation era. The
R160 V8 validation stopped at l = 30, where this is invisible. The IMEX mode
converges with the tolerance at two to six times the Strang cost at
rtol 1e-5; per-component error weights that discount the tiny high-l
tight-coupling multipoles are the obvious next saving.

Test `imex_mode_converges_where_strang_misses_the_acoustic_source` (6 s):
rtol 1e-5 against 1e-7 within 1e-3 (source) and 1e-5 (dc) at a common record,
Strang off by more than 0.1. The FLRW C_l regression (R160 V8 settings with the
IMEX defaults) is running and is reported in C9.

## C7 · Separate universe (VT7, Proposition 4)

Test `perturb::mode::tests::kappa_zero_mode_is_the_homogeneous_shear_response`:
the kappa = 0 synchronous-gauge mode of the perturbation engine, started with
Z = diag(1, 1, -2) and nothing else (both constraints hold identically at
kappa = 0), against the symmetric finite difference of two Bianchi I
backgrounds with initial shear +-eps diag(1, 1, -2), eps = 1e-3, both families
on the IMEX integrator (background rtol 1e-10, mode rtol 1e-9), polarized
Thomson, neutrinos, toy ionization history. A traceless perturbation leaves H,
Omega and the clock unchanged at first order, so the comparison is at equal
e-fold time; the engine's closure is switched off to match the background
truncation (no effect at kappa = 0 in practice).

| eta | z | shear Sigma_33 | photon J_20 | neutrino J_20 |
|---|---|---|---|---|
| 1 | 3.7e5 | 6.9e-7 | 1.8e-5 | 6.5e-7 |
| 4 | 1.8e4 | 5.2e-7 | 1.4e-6 | 3.1e-7 |
| 7 | 910 | 1.4e-6 | 1.6e-4 | 1.1e-6 |
| 7.5 | 550 | 4.6e-6 | 8.6e-5 | 1.0e-6 |
| 10 | 45 | 4.3e-6 | 3.8e-4 | 1.3e-6 |

(relative differences; tau' = 7e4 at eta = 1, 7.0 at eta = 7, 0.05 at
eta = 7.5). The shear and the neutrino quadrupole agree to a few 1e-6
through tight coupling, recombination and free streaming. The photon
quadrupole after recombination differs by up to 4e-4; halving the storage step
of the background (0.005 to 0.0025) cuts this to 3.6e-5, 2.4e-5, 1.4e-4: the
residual is the linear interpolation of the stored background in the engine
(tau' falls by several e-folds per e-fold), not a defect of the k -> 0 limit.
A first attempt with eps = 1e-5 showed 8.5e-3 at eta = 1: the slaved
quadrupole of order eps Sigma/tau' (2e-11) sat at the absolute tolerance of the
background runs; the Chapman-Enskog value, 2.279e-6 per unit eps at that
instant, matches the engine.

Status of P2: part (i) of Proposition 4 is confirmed numerically for the
shear sector of Bianchi I from an FLRW base. Open: the trace (volume) sector,
where the clock map of V-P2 enters, curved class A bases, and the O(kappa^2)
departure, which needs initial data that satisfy the momentum constraint at
kappa != 0. Assertions: 2e-5 for shear and neutrinos, 1e-3 for the photon
quadrupole; runtime 60 s under load.

## C8 · E7 guard, P3 check and E6 status

E7. The local session (base 1092dd41) already added a fail-closed guard:
`Engine::flat_symbol_ratio(k, end)` returns min over stored points of
|kappa|/||c|| and `Engine::guard_flat_symbol(k, end, factor)` rejects a mode
below `factor`; `examples/perturbed_sky.rs` applies it to every radial node,
and `curved_symbol_guard_rejects_domain_without_dropping_modes` tests it (VT8
is therefore covered by existing code; the test passes in the full suite).
This round adds the theory for the factor. New test
`perturb::algebra::tests::bianchi_ix_laplacian_is_an_asymmetric_top_with_second_order_flat_defect`
diagonalizes -sum_a J_a^2/a_a^2 in spin j = 1, 2.5, 7, 20 for two anisotropies
and confirms tr/(2j+1) = flat mean to 1e-12 and Var/Var_flat =
1 - 3/(4 j(j+1)) to 1e-10 (P3 part 1). Reading for the guard: a mode-level
quantity carries a defect of order ||c||/|kappa| (R160 measurement, V-E7), a
scalar trace-level quantity (2) only (3/4)(||c||/|kappa|)^2. The guard factor
stays mode-level (factor 1e3 for 1e-3) until P3-C, the same statement for the
kinetic operator, is shown; with P3-C a covariance-level accuracy eps would
need factor ~ sqrt(3/(4 eps)) (27 for 1e-3).

E6. Not implemented this round. The mechanism of V-E6 identifies the
kappa^2-growing synchronous sources as L(G_t + G_v): the transport of the
time shift and of the CDM-frame aberration/Doppler acting on the anisotropic
J_bg. The engine has no CDM velocity variable, so its residual temporal gauge
is fixed and a pure-gauge test solution is not available inside it; the
gauge test VT9 therefore needs either the explicit G_v for the spin-weighted
engine variables (rearranged line-of-sight sources) or an independent
small-shear Newtonian-gauge calculation. Anisotropic covariance stays HOLD.

## C9 · Regression, FLRW validation and cost

Changes in this phase. `ModeSettings` gains `imex_floor` (per-group error
floor, default 0: off) and `imex_tableau` (`ModeTableau::Ark324` default,
`Ars222` selectable); `ModeImex` reuses its state buffers and caches the
interpolated background per stage time (no measurable speed-up: the cost is
in the right-hand sides). Two R160 tests needed attention after the IMEX
default:

- V11 `rotation_by_one_ray_pixel_rotates_every_response` checks rotation
  covariance of the code at 1e-8. Adaptive steps chosen from error estimates
  that differ at roundoff level between the rotated and unrotated runs differ
  at the tolerance level, so the test now pins the fixed-step legacy path
  (it tests the code, not the integrator).
- `flrw_superhorizon_curvature_is_conserved_and_constraints_hold` (k = 1e-6/Mpc)
  failed with a relative momentum residual 2.5e-2. Diagnosis
  (`debug_superhorizon_components`, `debug_drag_conservation`): the implicit
  drag conserves momentum to roundoff and the flux map is exact; the residual
  sits in the photon dipole and baryon velocity, which are of order 1e-20 for
  this mode, far below any absolute tolerance, and ARK3(2)4L[2]SA leaves them
  19% off in relative terms at its large steps while every other variable is
  accurate to 2e-6. Pure relative control would need 43674 steps instead of 23;
  the globally stiffly accurate ARS(2,2,2) keeps them at 4.7e-4 with 23 steps.
  The test now uses `ModeTableau::Ars222`. This refines T6: the slow-mode
  transfer is exact for both pairs (Proposition 3), but global stiff accuracy
  matters for stiffly slaved components that are small in absolute terms.
  For sub-horizon modes ARK3(2)4L[2]SA stays the default: at k = 0.05/Mpc,
  ARS(2,2,2) needs 2.5 times the time for ten times the error (1.9 s and 1.4e-3
  against 0.76 s and 1.3e-4 at rtol 1e-5).

Full suite: 42 suites, 358 passed, 0 failed, 12 ignored (the ignored tests are
diagnostics printing tables of this report). Library tests 58 s.

FLRW C_l regression with the R160 V8 settings (R160_LMAX=20, KMAX=0.05,
KLIN=1e-3, NLOG=120, DK=3.6e-5, CAMB x_e table), IMEX defaults for background
and modes, 1482 modes in 3028 s on two cores (Strang: about 660 s);
RESULTS/V8_IMEX_VS_CAMB.json:

| quantity, l = 2-30 | legacy Strang (R160) | IMEX (R161) |
|---|---|---|
| max abs(TT/CAMB - 1) | 7.8e-3 | 2.6e-3 |
| max abs(EE/CAMB - 1) | 3.3e-3 | 1.8e-3 |
| max abs(TE - TE_CAMB)/sqrt(TT EE) | 8.5e-4 | 1.0e-3 |
| TT IMEX/Strang at l = 2, 10, 20, 30 | - | 1.00006, 1.00089, 1.0027, 1.0052 |

The IMEX spectra move toward CAMB, with a shift that grows with l as the
numerical viscosity of the legacy path predicts (it damps the acoustic
contribution in proportion to kappa^2 h). The cost is 4.6 times the legacy
path; the tolerance, not a regime switch, sets it.

## C10 · Closeout

### Decisions

| item | decision | evidence |
|---|---|---|
| adaptive IMEX core (`ode::imex`) | PROMOTE | VT1, VT2, VT4 (C2) |
| Q Mode A on IMEX (`QState::evolve_imex`) | PROMOTE for Mode A with rest electrons | B-P1 to 1e-5, seven-digit agreement with the independent reference (C3) |
| H background on IMEX (default) | PROMOTE | B-P1 to 1e-5, reference and Q agreement (C4) |
| H-Q homogeneous consistency | PROMOTE as standing test | Bianchi I to the Q angular floor from collisionless to nu = 1e5, VII_0 convergent (C5) |
| H modes on IMEX (default ARK3(2)4L[2]SA) | PROMOTE | VT6 (C6), FLRW V8 closer to CAMB (C9) |
| separate universe, shear sector | PROMOTE (Proposition 4 (i), shear sector) | VT7 (C7) |
| legacy exact-collision Strang | DEMOTE to control | numerical viscosity h/2 measured in all three paths |
| E7 guard | KEEP (local implementation), factor theory added | P3 part 1 test (C8) |
| E6 | HOLD | mechanism only (T6, C8) |
| Q Mode B and moving electrons on IMEX | OPEN | not implemented |

### Reproduction

From `_rustcore` with `rust/bass_integrated` in the checkout:

    cargo test --release --locked                      # 42 suites, 358 passed, 12 ignored
    cargo test --release --locked --lib ode::imex      # VT1, VT2, VT4
    cargo test --release --locked --lib kinetic::qevolve::tests::debug_bp1_q -- --ignored --nocapture
    cargo test --release --locked --lib perturb::background::tests::debug_bp1_h -- --ignored --nocapture
    cargo test --release --locked --lib perturb::background::tests::debug_hq_fixture -- --ignored --nocapture
    cargo test --release --locked --lib perturb::background::tests::debug_hq_vii0 -- --ignored --nocapture
    cargo test --release --locked --lib perturb::mode::tests::debug_imex_modes -- --ignored --nocapture
    R160_XE=../research/r160_cloud_perturbed_lie_sky/RESULTS/camb_xe_tb.txt R160_LMAX=20 R160_KMAX=0.05 \
      R160_KLIN=1e-3 R160_NLOG=120 R160_DK=3.6e-5 \
      cargo test --release --locked --lib perturb::los::tests::debug_flrw_cl -- --ignored --nocapture
    python3 ../research/r161_cloud_approxfree_dual/scripts/p1_reference.py reference|schemes

### Open items, in order

1. Expose `QState::evolve_imex` to Python (`bindings.rs`) and make
   `bianchi.q.adaptive.evolve` use it for Mode A; the Python driver still
   runs Strang trials.
2. Q: move the residual-curvature remap into the explicit right-hand side
   (the last split in Q; it limits the VII_0 agreement to 4e-5 at 32 x 64).
3. Q Mode B and moving electrons: implicit collision on the common momentum
   grid (Woodbury on the band-limited kernel per momentum shell plus the
   radial remap).
4. Mode cost: 4.6 times the legacy path at rtol 1e-5. Candidates: the drag
   and (T2, E2) blocks in a cheaper stage form, a stiffly accurate third-order
   pair with embedded estimate, coarser tolerance for modes outside the
   visibility, cubic background interpolation (also removes the 4e-4 photon
   quadrupole residual of VT7).
5. E6: explicit G_v for the spin-weighted engine variables, rearranged
   line-of-sight sources, then the strong-shear Bianchi I rerun.
6. P2: trace (volume) sector with the clock map, curved class A bases,
   O(kappa^2) departure with constraint-satisfying data.
7. P3-C: the flat-symbol defect of the kinetic operator on SU(2).
8. V8 at high l with the IMEX modes against CAMB (the legacy path is off by
   order one in the recombination source at k = 0.05/Mpc).
