# FBC validation matrix

Integration note (2026-12-05): all row IDs, numeric keys, owners and historical EXISTS/NEW/COMMAND states remain. EXISTS means a test exists, not that every condition in the row was freshly passed. Current bounded runs are in `research/rkte_bhif_upgrade_20261205/IMPLEMENTATION_REPORT.md`.

Rows are the checks of the Full Boltzmann Completion program. Tolerances live in
`docs/full-boltzmann-contract.json` under the key in column "key" (a row ID matches every
key equal to it or starting with `ID-`); `structural` rows have no numeric tolerance.
Status: EXISTS (a committed test runs it now), NEW (the owner task creates the test and
flips the cell to EXISTS), COMMAND (checked by running the command shown).
`scripts/fbc_trace.py` (plan task X0.3) keeps this table, the JSON and the plan consistent.

Rust tests are named `module::path::tests::name` relative to `_rustcore/src`; Python tests
are `tests/file.py::name`.

## Software

| ID | check | method / test | reference | key | owner | status |
|---|---|---|---|---|---|---|
| SW1 | full regression green | `cargo test --release --locked` from `_rustcore`; `python -m pytest -q` | M0 baseline | structural | X0.1, X6.2, X11.1 | COMMAND |
| SW2 | contract registry loads; schema and version pinned | `fullsky::contract::tests::fbc_contract_loads_and_matches_version`; `tests/test_fbc_contract.py::test_schema_version_status` | contract JSON | structural | X0.2 | NEW |
| SW3 | matrix, JSON, plan and tests consistent | `python scripts/fbc_trace.py`; `tests/test_fbc_traceability.py` | this file | structural | X0.3, X11.1 | NEW |
| SW4 | coverage enforced; unsupported cells fail closed | `fullsky::coverage::tests::fbc_coverage_matches_contract_rows`, `fullsky::coverage::tests::fbc_coverage_require_fails_closed`; fail-closed tests of X2.1, X3.1, X6.1, Q7.4 | contract section 9 | structural | X1.1, X2.1, X3.1, X3.2, X6.1, Q7.4 | NEW |
| SW5 | type dependence only through Lie data | family lint of `scripts/fbc_trace.py` | contract section 3 | structural | X0.3, B0.1 | NEW |
| SW6 | legacy and unchanged paths bit-identical | bitwise tests of Q1.1, H1.2, Q2.1, H2.1, Q5.1, Q6.1; `fbc_sector_extraction_is_bit_identical` | pre-change outputs | structural | Q1.1, H1.2, Q2.1, H2.1, Q5.1, X6.2, Q6.1, L1.3 | NEW |
| SW7 | product schema and writer | `fullsky::product::tests::fbc_npy_writer_matches_numpy_golden`; `tests/test_fbc_product.py::test_npy_golden_roundtrip` | numpy NPY v1.0 | structural | X1.2, X5.1, H5.2, Q8.1, X10.1 | NEW |
| SW8 | Python bindings equal Rust results | parity tests in `tests/test_fbc_q1_imex_binding.py` and later binding tests | Rust call | structural | Q1.1, Q3.1, Q4.1, X10.1 | NEW |

## Scientific

| ID | check | method / test | reference | key | owner | status |
|---|---|---|---|---|---|---|
| SCI1 | Chapman-Enskog benchmark B-P1 on every collision path | `kinetic::qevolve::tests::imex_mode_a_reproduces_chapman_enskog_where_strang_fails`, `perturb::background::tests::imex_background_reproduces_chapman_enskog`; new paths add theirs | R161 proposition 1 | SCI1 | Q1.1, Q3.1, H2.2, Q5.1, Q6.1 | EXISTS |
| SCI2 | Q Mode A against the P1 reference | `tests/test_fbc_q1_imex_binding.py` | `research/r161_cloud_approxfree_dual/scripts/p1_reference.py` | SCI2 | Q1.1, V1.3 | NEW |
| SCI3 | constraints initially and along background and mode runs | X2.1 tests; `fbc_h_background_constraints_propagate`; ModeDiagnostics checks of Q7.2, X6.1, B1.1, B1.2, H6.1 | contract invariant I1 | SCI3-init, SCI3-bg, SCI3-mode | X2.1, H1.1, Q4.1, H2.1, X6.1, Q7.2, H6.1, B0.1, B1.1, B1.2, B1.3, B1.4, B1.5 | NEW |
| SCI4 | conservation in collision and drag solves | grid conservation test of Q7.2; momentum test of H4.2 | exact | SCI4 | H4.2, Q7.2 | NEW |
| SCI5 | continuity at FLRW | bipolar linearity of H5.2; B1.1; H6.1 | linear response | SCI5 | H3.2, H5.2, H5.3, H6.1, B1.1, B1.3, B1.5 | NEW |
| SCI6 | collisionless Bianchi I against exact characteristics | rays test of X5.1 | `homogeneous_sky` `Field::Rays` | SCI6 | X5.1, X5.3, L1.1 | NEW |
| SCI7 | separate universe | `perturb::mode::tests::kappa_zero_mode_is_the_homogeneous_shear_response` | R161 proposition 4 | SCI7 | H3.1 | EXISTS |
| SCI8 | spatial gauge exists; general temporal E6 is a separate H4.1 obligation | `perturb::mode::axial_followup_tests::finite_bi_pure_spatial_gauge_kinetic_cancellation`; H4.1 tests | R160 erratum E6 | SCI8 | H4.1 | EXISTS |
| SCI9 | rotation covariance | `perturb::los::tests::rotation_by_one_ray_pixel_rotates_every_response`; rotated fixtures of X4.1 | R160 V11 | SCI9 | X4.1 | EXISTS |
| SCI10 | polarization parity and E/B conventions | tests of Q3.1, X5.1, Q7.3 | parity; CAMB sign (R160 V8) | SCI10 | Q3.1, X5.1, Q7.3 | NEW |
| SCI11 | FLRW against CAMB | `perturb::los::tests::debug_flrw_cl` (ignored; `R160_*` settings); `scripts/camb_reference.py` of H5.1 | CAMB, R160 x_e table | SCI11-low, SCI11-high | H3.1, H4.1, H5.1 | EXISTS |
| SCI12 | Q-perturbation free streaming | Q7.1 test | exp(-i k integral c dt/a) in the stated flat fixture | SCI12 | Q7.1 | NEW |
| SCI13 | tilted background: Codazzi balance, electron-frame equilibrium | tests of H2.1, H2.2, Q5.1 | Python H5, Q7b kernels | SCI13 | H2.1, H2.2, Q5.1 | NEW |
| SCI14 | exact observer boost | `perturb::los::tests::small_boost_matches_first_order_aberration` (first order); tests of X5.2, H5.2 | Challinor and van Leeuwen 2002 | SCI14 | X5.2, H5.2, L1.5 | EXISTS |
| SCI15 | superhorizon conservation | `perturb::mode::tests::flrw_superhorizon_curvature_is_conserved_and_constraints_hold`; Q7.2 analogue | analytic | SCI15 | Q7.2, H6.1 | EXISTS |
| SCI16 | line-of-sight closure against direct evolution | Q7.5 tests for Q and H | direct evolution on exact rays | SCI16 | Q7.5, L1.3 | NEW |
| SCI17 | ionization expansion handshake | X3.1 tests | background H(eta) | SCI17 | X3.1, X3.2, X3.3 | NEW |
| SCI18 | exact bases reduce to the flat-symbol results in FLRW and type I; Plancherel and heat-kernel sum rules | B0.1 and B1.x tests (dossier VIII Proposition 3.3) | flat symbol; (4 pi eps)^(-3/2)(1 + R eps/6) | SCI18 | B0.1, B1.1, B1.2, B1.3, B1.4, B1.5 | NEW |
| SCI19 | ionization self-consistency loop converged | X3.3 | previous iterate | SCI19 | X3.3 | NEW |

## Numerical

| ID | check | method / test | reference | key | owner | status |
|---|---|---|---|---|---|---|
| NUM1 | IMEX order, slow-rate exactness, error control | `ode::imex::tests::imex_pairs_reach_their_classical_order`, `ode::imex::tests::imex_slow_rate_is_exact_for_every_stiffness`, `ode::imex::tests::error_control_tracks_tolerance_in_a_stiff_problem` | Kennedy-Carpenter; Ascher-Ruuth-Spiteri | NUM1 | X0.1 | EXISTS |
| NUM2 | H lmax convergence and closure effect | H1.1 matrix; `fbc_h_closure_effect_vanishes_with_lmax`; X7.1 | refinement | NUM2 | H1.1, H1.2, H3.2, X7.1 | NEW |
| NUM3 | Q angular and radial convergence; no split error | tests of Q2.1, Q7.1, X7.1, Q6.1 | refinement; Q-CONTRACT section 4 | NUM3 | Q2.1, Q7.1, X7.1, Q6.1 | NEW |
| NUM4 | tolerance independence | H3.1 | rtol refinement | NUM4 | H3.1 | NEW |
| NUM5 | stiffness sweep without a regime switch | Q7.2 | continuity in nu_0 | NUM5 | Q7.2 | NEW |
| NUM6 | covariance quadrature convergence | H5.1, H5.2, Q8.1 | refinement | NUM6 | X5.3, H5.1, H5.2, Q8.1, Q8.2 | NEW |
| NUM7 | indicator calibration | H1.1, X4.1, X6.1, Q7.4, B1.1, B1.2 | measured errors | NUM7 | H1.1, X4.1, X6.1, Q7.4, B1.1, B1.2, B1.3, B1.5 | NEW |
| NUM8 | initial-time independence | X7.1 | eta_ini moved one e-fold | NUM8 | X7.1 | NEW |

## Cross-family

| ID | check | method / test | reference | key | owner | status |
|---|---|---|---|---|---|---|
| XB1 | H against Q, Bianchi I (R161 thresholds) | `perturb::background::tests::hierarchy_and_full_boltzmann_agree_on_homogeneous_backgrounds` | each other | XB1 | X4.1 | EXISTS |
| XB2 | H against Q, VII0 refinement; target after Q2.1 | same test; Q2.1 tests | each other | XB2 | Q2.1, X4.1 | EXISTS |
| XB3 | H against Q, all families untilted, species and polarization | `fbc_hq_background_matrix_fast` | each other | XB3 | X4.1 | NEW |
| XB4 | H against Q, tilted backgrounds | X4.2 tests | each other | XB4 | X4.2 | NEW |
| XB5 | Q against the rays witness | X5.1 test | `homogeneous_sky` `Field::Rays` | XB5 | X5.1 | NEW |
| XS1 | mean-sky a_lm, H against Q | tests of X5.1, X5.2 | each other | XS1 | X5.1, X5.2, X5.3 | NEW |
| XM1 | per-mode sources, H against Q | X7.1 (values recorded in Q7.x) | each other | XM1 | H4.2, Q7.2, Q7.3, Q7.5, X7.1, B2.1, Q9.1 | NEW |
| XM2 | E6 oracle: Q direct evolution against H line of sight | Q7.5 with H4.1 | Q direct evolution | XM2 | H4.1, Q7.5 | NEW |
| XC1 | covariance, H against Q, up to l_max | X8.1, X8.2 | each other | XC1 | X8.1, X8.2, Q9.1 | NEW |
| XNP1 | nonperturbative regime: where H departs from Q, H flags or fails closed | X4.1, X4.2, X7.1, X8.1 | Q | structural | X4.1, X4.2, X7.1, X8.1, X8.2 | NEW |
| XFS1 | exact basis against the guarded flat symbol at high k, difference falling as abs(c)/abs(kappa) | B1.x tests (dossier VIII Proposition 2.6) | flat symbol | XFS1 | B1.1, B1.2, B1.3, B1.4, B1.5 | NEW |
| XHL1 | high-l projection against brute-force direction quadrature, l <= 64 | H5.3, Q8.2 (dossier VIII section 7) | quadrature | XHL1 | H5.3, Q8.2 | NEW |

## Reproducibility, performance, indicators

| ID | check | method / test | reference | key | owner | status |
|---|---|---|---|---|---|---|
| REP1 | determinism at fixed thread count | tests of H5.2, Q8.1, X9.1 | repeated run | REP1 | H5.2, Q8.1, H5.3, Q8.2, X9.1 | NEW |
| REP2 | provenance in every product | tests of X1.2, X3.1 | `product.json` | structural | X1.2, X3.1, X3.2, X3.3 | NEW |
| REP3 | environment receipt | `RESULTS/M0_baseline.json` | none | structural | X0.1 | COMMAND |
| REP4 | every RESULTS file names its command; closeout | X10.1 test; X11.1 | none | structural | X10.1, X11.1 | NEW |
| PERF1 | mode cost against legacy Strang at equal accuracy | H3.1, X9.1 | R161 C9 | PERF1 | H3.1, X9.0, H3.2, X9.1, V2.1 | NEW |
| PERF2 | complete product run of either family over the CAMB reference run (FIXED ratio 10) | X9.0, X9.1, X9.2 | CAMB with SCI11-high settings, same host and threads | PERF2 | X9.0, X9.1, X9.2 | NEW |
| IND-H | H truncation threshold | H1.1, X4.1 | NUM7 | IND-H | H1.1, X4.1 | NEW |
| IND-Q | Q band-limit threshold | Q7.4 | NUM7 | IND-Q | Q7.4 | NEW |
| IND-FS | flat-symbol guard factor | X6.1 | R160 E7 data | IND-FS | X6.1 | NEW |
| IND-MASK | covariance mask threshold | X6.1, H5.2 | FLRW share | IND-MASK | X6.1, H5.2 | NEW |
| IND-L | bipolar truncation threshold | H5.3 | L refinement | IND-L | H5.3 | NEW |
| IND-MU | azimuthal (wave-frame) truncation threshold | H3.2, H5.3 | mu refinement | IND-MU | H3.2 | NEW |
| IND-KHAT | wave-direction degree threshold | H5.3 | degree refinement | IND-KHAT | H5.3 | NEW |
| IND-REP | representation-space truncation threshold | B0.1 | basis refinement | IND-REP | B0.1 | NEW |
| IND-DELTA | ray-remainder expansion threshold (Taylor bound) | H5.3, B2.1 (dossier VIII Proposition 7.3) | Q refinement | IND-DELTA | B2.1, H5.3 | NEW |
| IND-SRC | source-factor degree threshold | H5.3 | degree refinement | IND-SRC | H5.3 | NEW |


## R162b addendum (user decisions of 2026-12-02 15:15 KST; dossier Volume VIII)

Rows SCI18, SCI19, XFS1, XHL1, IND-L, IND-MU, IND-KHAT, IND-REP, IND-DELTA and IND-SRC are new;
their keys are TBD in the contract JSON unless stated there. SCI11-high and PERF2 are FIXED
(contract section 14). Owner cells were recomputed from the acceptance lines of the updated
plan (57 tasks). The derivations behind SCI18, XFS1, XHL1 and the new indicators are in
`theory/volume_VIII.tex`.

## R164 addendum (contract section 15: adaptive multipole range)

| ID | check | owner test or command | reference | key | tasks | status |
|---|---|---|---|---|---|---|
| ADP1 | no hard-coded bound on l_target, L_max, N_dir or the bipolar degree | structural search of code, configuration and tests for literal multipole caps | contract section 15 item 1 | structural | X0.3 | NEW |
| ADP2 | L_max rule: I_HQ, I_L and I_goal decrease as L_max rises; the rule stops at the declared thresholds | calibration matrix on FLRW, Bianchi I strong shear, VII0, IX | dossier IX VN14, dossier X VN21 | ADP2, IND-HQ, IND-GOAL | H1.2, X7.1 | NEW |
| ADP3 | doubling test of the declared outputs | refinement of steps, cells, directions and L_max | contract section 15 item 4 | ADP3 (matching cross tolerance) | X8.2 | NEW |
| ADP4 | budget fails closed before allocation | run with a budget below the estimate | contract section 15 item 7 | structural | X0.2 | NEW |

## R166 addendum (contract section 16: line of sight, VigilODE, CPU only; dossier Volume XII)

Owner cells of SW6, SCI2, SCI6, SCI14, SCI16 and PERF1 now also list the R166 tasks whose
acceptance lines name them. The R164 rows ADP1-ADP4 are now cited by the acceptance lines of
their owners (X0.3, H1.2 and X7.1, X8.2, X0.2) and registered in the JSON (ADP1 and ADP4 in
`structural_rows`, keys ADP2 and ADP3), so that every row passes the X0.3 traceability rules. The reference scripts are in
`research/r166_bianchi_los_handoff/theory/checks/` (L1-L2, L3, L4, L6, V1).

| ID | check | owner test or command | reference | key | tasks | status |
|---|---|---|---|---|---|---|
| LOS-HQ | ray (Q) and adjoint (H) evaluators agree on the same ModeRecord: FLRW, sheared Bianchi I untilted and tilted, static IX | `fullsky::los::tests::fbc_los_rays_match_adjoint` | dossier XII Prop. 4.3; R166 L1-L2 (b, d), L4 | LOS-HQ | L1.1, L1.3, L1.4, L1.2 | NEW |
| LOS-RAY | RayMap convergence under direction-grid and time-grid refinement; I_ray calibration | `fullsky::los::tests::fbc_raymap_refinement` | AP-T16 | LOS-RAY, IND-RAY | V1.4, L1.1 | NEW |
| LOS-ALLRANK | separate-universe response through the line of sight with sources of every rank against a central finite difference; miss of the l <= 2 source reported | `fullsky::los::tests::fbc_los_all_rank_separate_universe` | dossier XII Prop. 5.1; R166 L1-L2 (c) | LOS-ALLRANK | L1.3 | NEW |
| LOS-TILT | boosted equilibrium D^4 collision-free; tilted rays against the tilted hierarchy | `fullsky::los::tests::fbc_los_tilted_equilibrium_and_rays` | dossier XII Props 3.1, 3.2; R166 L1-L2 (d) | LOS-TILT | V1.2, L1.4 | NEW |
| LOS-BOOST | observer map: first-order kernel (k = 4), monopole, flux, composition with Wigner rotation | `fullsky::boost::tests::fbc_observer_map_exact` | dossier XII Props 6.1-6.3; R166 L3 | LOS-BOOST | L1.5 | NEW |
| LOS-B | class B rays with the twist Delta^(1/2) against the block hierarchy of V and VII_h | `fullsky::los::tests::fbc_raymap_class_b_twist` | dossier XII Prop. 4.3 (status I) | LOS-B | L1.2 | NEW |
| LOS-P1 | spin-2 covariance of the observer boost | `fullsky::boost::tests::fbc_spin2_boost_covariance` | dossier XII section 7; dossier X Prop. 3.3 | LOS-P1 | L1.5 | NEW |
| LOS-P2 | polarized tilted line of sight against the polarized hierarchy, sheared Bianchi I | `fullsky::los::tests::fbc_los_polarized_tilted` | dossier XII section 7 (status I) | LOS-P2 | L1.4 | NEW |
| LOS-SPEC | Mode B spectrum of a mixed-temperature sky: G and Y coefficients (key carries question Q16) | `tests/test_fbc_spectral.py::test_mixed_blackbody_y` | dossier XII Prop. 8.1; R166 L6 | LOS-SPEC | L1.6 | NEW |
| VG1 | VigilODE fixed-method route against the IMEX path on the same problem | `ode::vigil::tests::fbc_vigil_twin_h`, `..._q`, `..._tilted` | R166 V1 (RODAS5P against DOP853) | VG1 | V1.1, V1.2, V1.3 | NEW |
| VG2 | route provenance in every product (tag, commit, toolchain, route, Jacobian, counters); no automatic route reachable from a product path | `ode::vigil::tests::fbc_vigil_no_auto_route` (lint) and the product schema test | contract section 16 item 2 | structural | V0.1 | NEW |
| VG3 | a non-success VigilODE stop fails closed with trigger `vigilode_stop` and the stop reason | `ode::vigil::tests::fbc_vigil_stop_fails_closed` | contract section 9 | structural | V0.1, V1.1 | NEW |
| VG4 | cost of the VigilODE routes against IMEX at equal accuracy (steps, factorizations, right-hand sides, wall time) | `python scripts/fbc_perf_track.py --routes`; `RESULTS/V2.1_route_review.json` | PERF2 | VG4 | V1.1, V1.2, V1.3, V2.1 | NEW |
| IND-RAY | RayMap indicator threshold: NUM7 calibration of I_ray | `fullsky::los::tests::fbc_raymap_indicator_calibration` | AP-T16 | IND-RAY | L1.1 | NEW |
| IND-HQ | threshold for I_HQ (contract section 15; registered in R166 for the R164 key) | calibration inside the ADP2 matrix | dossier IX eq. 16.1 | IND-HQ | H1.2, X7.1 | NEW |
| IND-GOAL | threshold for I_goal (contract section 15; registered in R166 for the R164 key) | calibration inside the ADP2 matrix | dossier X Prop. 4.2 | IND-GOAL | H1.2, X7.1 | NEW |


## Scope of integration requirements

SCI10/LOS-P1 distinguish signed screen convention and Doppler weight.
SCI18 separates representation theorems, metric rescaling and finite sum-rule
checks. LOS-HQ preserves initial boundary, all sources, clock/mass adjoint and
detector identity. NUM7/ADP2 keep I_H angular and I_L bipolar. Sampled fractions
are not continuum certificates; standalone dossier scripts are not the future
fullsky tests named here. The bounded document checker
`python scripts/check_rkte_fbc_contract.py` does not promote SW3/SW5 or product rows.
