# FULL-BOLTZMANN-CONTRACT v1.2 — completing the H and Q solver families

Status: `HANDOFF_DRAFT_NOT_IMPLEMENTED` · date 2026-12-02 · base commit `53f77b5d`
(branch `research/r161-cloud-approxfree-dual-20261202`) · round R162 (cloud, documents only).

This contract defines what "the full Boltzmann solver is complete" means for BASS,
for both solver families, and what an implementation may and may not do on the way.
The spec (`docs/superpowers/specs/2026-12-02-full-boltzmann-completion-design.md`)
argues the design; the plan (`docs/superpowers/plans/2026-12-02-full-boltzmann-completion.md`)
breaks it into tasks; the DAG and the validation matrix live in
`research/r162_full_boltzmann_completion/`.

## 0. Authority and change rules

- Numbers (tolerances, thresholds, coverage rows, statuses) live in
  `docs/full-boltzmann-contract.json` (schema `bass.full_boltzmann_contract/v1`).
  Meaning lives here. If the two disagree, the JSON governs numbers, this file governs
  meaning, and the disagreement itself is a defect to report.
- Inherited authorities: `docs/Q-CONTRACT.md` v1.0 (Q conventions and discretization
  axes), R160 THEORY D1-D11 with errata E3, E6, E7 (perturbation equations, line of
  sight, covariance, boost), R161 THEORY T1-T10 and propositions 1-4 (IMEX transfer,
  Chapman-Enskog, separate universe), R161 CODING contract. Where they conflict with this
  file, this file governs and the conflict is entered in section 13.
- Changes that need the user's approval: conventions, FIXED tolerances, the forbidden
  list, a downgrade of a SUPPORTED coverage row, the approval boundary, the list of
  required families. A controller ruling with a measurement evidence path may move a
  tolerance from TBD to PROVISIONAL, change a PROVISIONAL value, or upgrade a coverage
  row whose validation rows pass in the same commit.
- A test gated on a TBD tolerance is written and committed but stays ignored with the
  marker `FBC TBD <key>` until the key becomes PROVISIONAL. A test never passes silently
  on a missing tolerance.

## 1. Definition of complete

For every required family (section 3), untilted and tilted, each solver family produces:

| product | content |
|---|---|
| B: background | the nonperturbative homogeneous Einstein-Boltzmann solution from z_ini to today, with diagnostics |
| S: mean sky | the observed homogeneous sky a_lm^{T,E,B}, l >= 2, with an exact observer boost |
| P: perturbations | the linear transfer record of every Fourier label (or exact-basis label) that enters a product |
| C: covariance | C^{XY}_{lm,l'm'} for X, Y in {T, E, B}, its isotropic part C_l and the bipolar coefficients A^{LM}_{ll'}, with a per-multipole validity mask |

Each (product, solver, family, tilt) cell is either SUPPORTED with its validation rows
passing, GUARDED (supported inside an indicator-defined domain, failing closed outside),
or UNSUPPORTED_FAIL_CLOSED with a stated reason. The H-Q consistency statements of
section 7 hold for every cell that both families support.

Q's perturbation and covariance products are band-limited (k <= k_Q, l <= l_Q) by the
direction-grid resolution unless the optional integral-form node B2.1 lands
(`QUESTIONS.md` Q5). H carries the products above l_Q. (Superseded by section 14:
every product of both families reaches l_max = 2500, and B2.1 is required.) (Section 15
replaces the fixed l_max = 2500 by the run's declared, adaptive l_target; B2.1 stays
required.)

## 2. Solver families and owners

| family | sector | owner |
|---|---|---|
| H (hierarchy decomposition) | background | `_rustcore/src/perturb/background.rs`, `_rustcore/src/kinetic/lie_hierarchy.rs` |
| H | perturbations | `_rustcore/src/perturb/mode.rs`, `_rustcore/src/perturb/algebra.rs` |
| H | sky | `_rustcore/src/perturb/los.rs`, `_rustcore/src/perturb/covariance.rs` |
| Q (non-decomposition) | background | `_rustcore/src/kinetic/qevolve.rs` (Mode A brightness ln G on a direction grid, Mode B ln f on direction x momentum); `bianchi/q/` (Python orchestration, species, polarization, electrons, Q-CONTRACT) |
| Q | mean sky | `_rustcore/src/kinetic/qsky.rs` (new) |
| Q | perturbations | `_rustcore/src/perturb/qmode.rs` (new) |
| shared | IMEX core | `_rustcore/src/ode/imex.rs` |
| shared | Lie data | `_rustcore/src/geom/group.rs`, `_rustcore/src/geom/lie.rs` |
| shared | gravity and matter sector of the perturbations | `_rustcore/src/perturb/sector.rs` (new, extracted from `mode.rs`) |
| shared | mode basis and guard | `_rustcore/src/perturb/basis.rs` (new) |
| shared | line of sight, covariance assembly | `perturb/los.rs`, `perturb/covariance.rs` (consume a `ModeRecord` from either family) |
| shared | contract, coverage, problem, product, initial data, ionization, cross harness | `_rustcore/src/fullsky/` (new) |
| witness | homogeneous sky by exact characteristics and by harmonics | `_rustcore/src/homogeneous_sky/` (`Field::Rays`, `Field::Harmonic`) |
| witness | tilted moments (H5), P1 reference, CAMB | `bianchi/matter/`, `research/r161_cloud_approxfree_dual/scripts/p1_reference.py`, CAMB |

A shared component has exactly one owner; neither family copies it. A witness is frozen:
it is extended only where a plan task says so, and no product number comes from a witness.

## 3. Families and parameterization

Required: FLRW, I, II, VI0, VII0, VIII, IX, IV, V, VIh, VIIh. Witness-only: III and
VI*_{-1/9} (coverage matrix of `docs/COVERAGE-11TYPES.md`).

Type dependence enters only through the Hubble-normalized structure constants
(N_ab, A_a) with the Jacobi identity n^ab a_b = 0, the shear, the tilt and the species
data. Classification uses `geom::group::BianchiGroup::classify`. Physics kernels contain no
per-family branch; per-family code is allowed only in test fixtures, coverage tables and
documentation (row SW5).

## 4. Conventions

The JSON `conventions` block is the authority. In words:

- signature (-,+,+,+); kinetic units c = G = hbar = 1; Hubble normalization
  Sigma = sigma/H, N = n/H, A = a/H, Omega = rho/(3H^2);
- time: e-fold eta, d eta = H dt, H = theta/3 of the normal congruence; Q's tau is the
  same clock;
- collision rate nu = n_e sigma_T c / H per e-fold, n_e in the electron rest frame;
- structure constants C^c_ab = eps_abd n^dc + 2 delta^c_[a a_b]; n_ab order
  (n11, n22, n33, n12, n13, n23); rotation convention COMMUTATOR; eps_123 = +1;
- sphere: theta from +z, phi from +x; outputs in complex Y_lm with the Condon-Shortley
  phase; Q may use real Y_lm internally with a documented map;
- brightness: comoving bolometric J = a^4 I (H), G-hat (Q Mode A), ln f (Q Mode B);
- polarization: I and Q +- iU as spins 0 and +-2, POL_SIGN = -1,
  E = -(a_+2 + a_-2)/2, B = i(a_+2 - a_-2)/2, the sign of sqrt(6) in R160 D5.1 fixed
  against CAMB; Q carries the transverse coherency tensor J_ab(e) and converts to Stokes
  in the (e_theta, e_phi) dyad. The conversion is tested by the polarized B-P1 benchmark
  and by mean-sky E/B parity (rows SCI1, SCI10, XS1);
- Thomson: unpolarized eigenvalues (1, 0, 1/10, 0) and the polarized (T2, E2) block
  {-nu, -3nu/10}, recomputed at run time; Chapman-Enskog factor f2 = 3/4 (polarized),
  9/10 (unpolarized), 1 (isotropic);
- outputs: microkelvin with T_CMB = 2.72548 K; k in Mpc^-1 comoving on the initial
  slice; the sky in the background orthonormal frame at the observation event; l <= 1
  is not reported as physical.

## 5. Physics content

5.1 Background. Homogeneous Einstein equations in the orthonormal frame (Raychaudhuri,
shear evolution with the anisotropic stress of every kinetic species, Gauss and Codazzi
constraints, evolution of n_ab and a_b). Species: photons (kinetic, polarized,
Thomson-coupled), massless neutrinos (kinetic, collisionless, N_eff), baryons and CDM
(pressureless fluids; tilted after H2.1 and Q5.1), Lambda. The kinetic species are never
closed as fluids; their stress is a quadrature (H: moments; Q: grid sums).

5.2 Collisions. Cold Thomson scattering in the electron rest frame. Rest electrons: the
kernel of section 4. Tilted electrons: the exact boosted kernel (aberration, D^4 for
bolometric brightness, spin phase for Stokes), not its expansion in the background
velocity (AP-F8). Mode B carries the momentum dependence exactly.

5.3 Perturbations. Linear perturbations of the nonperturbative background, synchronous
normal gauge, R160 D1-D7 (labels, perturbed frame, Einstein equations, transport,
Thomson, matter, initial data), line of sight D8, covariance D9, boost D10. H represents
the radiation perturbation by spin harmonics up to lmax; Q represents it on the direction
grid and evolves R160 (D4.3) there:

    d(dJ)/d eta = L[Lie_bg] dJ - (i kappa.e + A.e) dJ + L[dLie] J_bg + dC/H,

with L the Q transport generator (comoving form, no isotropic term), the gradient of
J_bg taken on the Q grid, and dC/H the linearization at the background state of the
same Thomson operator the Q background uses (rest or exact boosted kernel; polarized).
The gravity and matter sector is shared (section 2). E6 (R160 erratum) applies to both
families because the line of sight is shared; Q's direct evolution to the observer at
low k is the independent check (row XM2).

5.4 Ionization. x_e and T_b enter as an `IonizationTable` with provenance. A table
computed on the BASS background through the admitted REC/REI functions is the
self-consistent input; an FLRW table is a labelled control (AP-T7, plan task X3.1).
(Refined by section 14: rec_bianchi and rei_bianchi compute the tables from an exported
BASS background history; BASS does not integrate ionization histories.)

5.5 Outside this contract: Kompaneets, Klein-Nishina and Faraday terms (transport core
freeze), massive neutrinos (`QUESTIONS.md` Q4), perturbations of the ionization fraction
beyond n_e = n_e,bg (1 + delta_b), lensing, nonlinear structure, spectral distortions
beyond the Mode B witness.

## 6. Approximation policy

Reference definition of "approximation-free": SymBoltz.jl (arXiv:2509.24740) — no
approximation switching, implicit stiff integration of the full system. The JSON lists
the identifiers.

Forbidden in every family, at every stage (AP-F1 to AP-F9): tight coupling or any
equation change at a coupling threshold; the ultra-relativistic fluid approximation; the
radiation streaming approximation; the free-streaming approximation or a fluid closure
of a kinetic species; an integrator regime or era switch; an FLRW-only reduction on a
non-FLRW background (scalar-vector-tensor split, isotropic background brightness, FLRW
expansion history, an FLRW recombination presented as self-consistent); linearization of
the background in the anisotropy; expansion of the moving-electron kernel in the
background velocity; any physics approximation introduced for speed.

Tracked (allowed only with an indicator, a fail-closed threshold and a coverage label;
AP-T1 to AP-T9): H truncation at lmax (I_H); the truncation-boundary closure, where the
MB95 free-streaming closure is FLRW-derived and is admitted only as an absorbing boundary
whose effect vanishes under lmax refinement; flat-symbol labels on curved groups (ratio
r = min |kappa|/||c||, exact for FLRW and type I); Q's angular band limit (I_Q); the
linear perturbation sector; cold Thomson; the external ionization history; the MB95
growing-mode initial data with constraint projection (initial-time independence); the
omitted polarized moving-electron term of R160 D5.3, which task H4.2 removes. Section 14
adds AP-T10 to AP-T13 (bipolar truncation, azimuthal truncation in the k-aligned frame,
k-direction harmonic truncation, representation-space truncation of exact bases). Section 14.1 adds AP-T14 (ray-remainder expansion of the high-l
projection, I_Delta) and AP-T15 (source-factor degree, I_src).

Allowed numerics: adaptive IMEX ARK3(2)4L[2]SA (default), ARS(2,2,2) where global stiff
accuracy of stiffly slaved small components matters (R161 C9), ARS(4,4,3); the step
follows the error estimate and dmax only caps it. Legacy Strang paths stay as explicit
controls and never become defaults.

Detection: behavioural tests (NUM5 stiffness sweep without a switch, SCI5 continuity at
FLRW, SW5 lint) plus the review checklist of `SUBAGENT_PROTOCOL.md`.

## 7. H-Q consistency

The two families solve the same equations in different representations. Their results
must be consistent in the following sense.

- C1 (background, mean sky). For every case both support, H(lmax) and Q(grid) converge
  to a common limit, and at contract resolution their difference is at most the
  tolerance of rows XB1-XB4 and XS1. Each tolerance derives from measured refinement
  errors of both families, never from the observed H-Q difference alone.
- C2 (nonperturbative regime). Where the background anisotropy is strong enough that H's
  truncation indicator exceeds IND-H (strong shear, mixmaster walls; PLAN-Q I2b found a
  sign-flipped d ln Omega/d tau at lmax = 8), Q is the reference. H must flag the case or
  fail closed; a silent H-Q disagreement is a defect (row XNP1). This is the sense in
  which the nonperturbative solver need not match the hierarchy.
- C3 (perturbations). Inside the Q k-domain, per-mode sources agree within XM1. Outside
  it, Q fails closed and H's own lmax convergence is the evidence.
- C4 (observables). Mean-sky a_lm and covariance agree for l <= l_Q (XS1, XC1).
- C5 (persistent differences). A difference that survives refinement of both families is
  a defect until a derived term explains it, the derivation is recorded, and a test pins
  it.

## 8. Invariants

| id | invariant | rows |
|---|---|---|
| I1 | Gauss and Codazzi constraints hold initially and propagate | SCI3-init, SCI3-bg, SCI3-mode |
| I2 | collision solves conserve photon number and energy; drag conserves total momentum | SCI4 |
| I3 | Q brightness stays positive; H reports loss of positivity through I_H | IND-H |
| I4 | bolometric Stokes data transform exactly under boosts | SCI14 |
| I5 | responses rotate with the frame | SCI9 |
| I6 | outputs are continuous in the Bianchi parameters at FLRW | SCI5 |
| I7 | type dependence enters only through Lie data | SW5 |
| I8 | H and Q agree within combined error where both converge | XB1-XB4, XS1, XM1, XC1 |
| I9 | repeated runs are reproducible | REP1 |
| I10 | legacy control paths stay bit-identical | SW6 |

## 9. Coverage and failure semantics

Coverage statuses: SUPPORTED, GUARDED, PARTIAL, NOT_IMPLEMENTED,
UNSUPPORTED_FAIL_CLOSED. The JSON `coverage` rows are the authority and record the state
at `53f77b5d`; `fullsky::coverage` enforces them in code and a test keeps code and JSON
equal (plan task X1.1).

Failure is closed: the call returns an error naming the trigger and the offending values,
produces no partial product, and leaves the caller's state unchanged. Triggers: an
unsupported coverage cell; an initial constraint residual above SCI3-init; step-size
underflow, a non-finite state or an exhausted step budget; an indicator above its
threshold once the threshold is PROVISIONAL; a flat-symbol ratio below IND-FS for a mode
that enters a product; an ionization table without provenance, or a failed H(z)
handshake without the control label; a contract schema or version mismatch.

Covariance products carry a per-multipole validity mask: a multipole whose k-integral
needs excluded modes beyond the mask tolerance is masked, never filled.

## 10. Tolerance registry

Every number a test asserts in this program comes from the JSON `tolerances` block, read
through the loaders of plan task X0.2. Status meanings:

- FIXED: grounded in committed evidence (mostly R160/R161 results); a regression ceiling
  or a hard requirement; changing it needs approval.
- PROVISIONAL: set by a controller ruling from a measurement; the ruling names the
  evidence file under `research/r162_full_boltzmann_completion/RESULTS/`.
- TBD: no grounded number yet. The gating test exists and is ignored with
  `FBC TBD <key>`. The JSON may carry a non-binding `proposal`.

## 11. Reference cases

- B-P1 Chapman-Enskog benchmark (R161 proposition 1) and `scripts/p1_reference.py`.
- Collisionless Bianchi I exact characteristics (`homogeneous_sky` `Field::Rays`).
- R161 H-Q homogeneous fixture (`hq_fixture_general`) and its committed thresholds.
- Separate universe (R161 proposition 4, VT7).
- FLRW against CAMB with the R160 x_e table and identical cosmology.
- Free streaming in FLRW: dJ(eta, e) = dJ(eta_0, e) exp(-i kappa.e (eta - eta_0)) for a
  collisionless, gravity-free mode.
- Superhorizon curvature conservation (FLRW, k = 1e-6/Mpc).
- Exact observer boost of a uniform sky (D^4 series).
- Tilted H5 moments of `bianchi/matter/` (Python oracle).

## 12. Approval boundary

The implementing agent stops and asks before: a merge into `main` or an integration
branch; force push, history rewrite or remote branch deletion; any change listed in
section 0 as needing approval; deleting or weakening an existing test assertion;
changing the pinned rec_bianchi or rei_bianchi revisions or editing those repositories;
lifting the transport core freeze; edits under `legacy/` or commits of `project/`.
Pushing the working branch and opening or updating a draft PR are allowed
(`docs/development/PR_AUTOCOMMIT_POLICY.md`).

## 13. Change log

- v1.0 (2026-12-02, R162): first version, written from the state at `53f77b5d`.
- v1.1 (2026-12-02, R162b): user decisions of 15:15 KST (section 14): l_max = 2500,
  SCI11-high and PERF2 FIXED, exact bases for every curved family, Q high k required,
  ionization owned by rec_bianchi and rei_bianchi; AP-T10 to AP-T13; rows SCI18, SCI19,
  XFS1, XHL1, IND-L, IND-MU, IND-KHAT, IND-REP.
- v1.2 (2026-12-02, R164): user decision of 20:40 KST (section 15): the multipole range
  is adaptive with no hard-coded bound (`targets.l_max` null, `targets.multipole_policy`);
  PERF2 and SCI11-high keep their values at matched l_target; keys IND-HQ and IND-GOAL.

## 14. User decisions of 2026-12-02 15:15 KST (R162b)

The user answered `QUESTIONS.md` Q1, Q2, Q3, Q5, Q7 and Q8. These decisions are part of
the contract and need approval to change.

1. Multipole range (Q1): l_max at the CAMB level, fixed as l_max = 2500 (CAMB
   `set_for_lmax(2500)`), for the mean sky, the isotropic C_l and the anisotropic
   covariance of both families. Above l_full the anisotropic covariance is delivered as
   bipolar coefficients A^{LM}_{ll'} with L <= L_max (AP-T10); l_full and L_max follow from
   the indicator I_L. (Superseded by section 15: no fixed l_max; each run declares an
   adaptive l_target.)
2. FLRW acceptance (Q2): SCI11-high is FIXED at 1e-3 for TT, EE and the normalized TE,
   l = 2-2000, against CAMB with AccuracyBoost >= 3 and lAccuracyBoost >= 3, identical x_e
   table and cosmology; l = 2001-2500 is measured and reported (section 15: l = 2001 to
   the run's l_target).
3. Mode bases (Q3): every curved family gets an exact mode basis (II, VI0, VII0, VIII, IX,
   IV, V, VIh, VIIh). The covariance becomes a Plancherel integral over the unitary dual of
   the group; infinite-dimensional representation spaces are truncated with the indicator
   I_rep (AP-T13). The guarded flat symbol stays as a high-k cross-check (row XFS1).
4. High k (Q5): no band-limited product in any solver path. Interpretation recorded in
   `QUESTIONS.md`: every path that produces perturbation products (H, and Q Mode A) covers
   the k range that l_max needs; Mode B carries no perturbation product in this program.
   B2.1 is required and theory-gated; it may not switch representation at a time or
   visibility threshold (AP-F5), so its representation must hold uniformly in time.
5. Ionization (Q7): rec_bianchi and rei_bianchi compute x_e and T_b on a BASS background
   history. BASS exports the history and imports their tables through the exchange of task
   X3.2, iterates to self-consistency in task X3.3 (row SCI19), and never integrates an
   ionization history itself. This program does not edit those repositories; changing
   their pinned revisions in `_rustcore/Cargo.toml` still needs approval.
6. Performance (Q8): PERF2 is FIXED. One complete product run of either family (background,
   mean sky, covariance to l_max; section 15: to l_target, against CAMB at the same
   l_target) takes at most 10 times the CAMB reference run on the same
   host with the same thread count and the SCI11-high accuracy settings, for FLRW and every
   required family, untilted and tilted. No physics approximation may be introduced to meet
   it (AP-F9); representation truncations with indicators (AP-T10 to AP-T13) are allowed.
   Tracking starts at M3 (task X9.0).

Effects on section 1: Q is no longer band-limited; the definition of complete includes
l_max = 2500 for every product, exact bases for every curved family and PERF2. (Section 15:
the run's declared l_target for every product.)

### 14.1 Theory source after the 15:22 KST request (R162b)

The user asked (2026-12-02 15:22 KST) that the derivations draw on the BASS dossier and that
missing parts be derived and added to it. Dossier Volume VIII (R162; Dropbox `/dossier/`,
repository copy `research/r162_full_boltzmann_completion/theory/volume_VIII.tex`) now holds
them, each marked D (derived, with its check), R (literature) or O (open):

- D: frame operators and the representation substitution, with the class-B shift
  a_i (sections 1); exact bases for all semidirect families, IX and VIII (section 2; the
  VIII Plancherel constants are R and fixed by the heat-kernel sum rule of row SCI18);
  covariance and sky covariance in these bases (section 3); explicit G_t, G_v, the
  spin-harmonic boost kernel, the collision covariance and the rearranged line of sight for
  E6 (section 4); the exact linear response of polarized Thomson scattering to the electron
  velocity on untilted and tilted backgrounds (section 5, checked numerically against the
  exact boosted operator); the mean sky at any multipole by exact characteristics
  (section 6); the high-l projection for Bianchi I and its formulation for the semidirect
  families (section 7); the Volterra form of the Q characteristic solver (section 8).
- O: tilted perturbations (section 9); the high-l projection and high-k kernels of IX and
  VIII; the bandwidth bound of the semidirect covariance kernel; the transverse sector of
  the E6 rearrangement at O(Sigma), which the pure-gauge test VT9 decides.

Two tracked truncations follow from section 7 and are registered: AP-T14 (Taylor
truncation of the ray remainder, indicator I_Delta, key IND-DELTA) and AP-T15 (degree of the
smooth source factor, indicator I_src, key IND-SRC). Until the open items close, the IX and
VIII anisotropic covariance stops at the multipole where the representation-block sum is
affordable, and the product states that limit; this is a recorded gap against item 1 of
this section, not a silent band limit. (R164: dossier Volume X gives, for IX, the
single-rank multipole projection and the banded covariance with 6j coefficients for the
radial part and two-sided Berezin-Lieb bounds for SCI18; for V and VII_h with n2 = n3, the
bandwidth of the fibre covariance; for VIII, a correction of the compact-quotient statement
and an analytic-symbol bandwidth argument without a numerical check.)

## 15. User decision of 2026-12-02 20:40 KST (R164): adaptive multipole range

At 19:06 KST the user decided for the nonlinear route that the multipole order is set
adaptively from the difference with the direction-grid solver and that no hard-coded
bound on l is imposed ("\ell은 해당 solver와의 차이를 보면서 adaptive하게 추후 결정하기로
바꿀게. 우선은 \ell에 hardcoded 제약범위를 걸지 말아줘."). Asked whether the same should hold
here, the user answered at 20:40 KST (verbatim): "그곳도 adaptive로 바꾸어줘." This
decision replaces item 1 of section 14 and needs approval to change.

1. No hard-coded bound. The output multipole l_target of every product, the hierarchy
   order L_max of H, the direction resolution N_dir of Q and the bipolar degree have no
   upper limit in code, configuration or tests. `targets.l_max` is null and
   `targets.multipole_policy` holds the rule.
2. Declared target. Each run declares l_target as a run parameter. The product reports,
   per sector and multipole, the indicators that support it and masks multipoles whose
   indicators fail (as for IND-MASK); a mask is a reported gap, not a band limit.
3. Hierarchy order. L_max of H is raised while I_HQ > IND-HQ (difference with converged Q
   over the quantities that reach observables, dossier IX eq. 16.1), I_L > IND-H, or
   I_goal > IND-GOAL (adjoint-weighted truncation defect of the declared outputs, dossier
   X eq. 4.2), and lowered with hysteresis when all fall below their thresholds by a
   declared factor. L_max may vary in time and by block.
4. Acceptance. Halving every step, cell size and direction spacing and raising L_max
   changes the declared outputs by less than the matching cross tolerance.
5. What I_HQ does not certify. I_HQ sees the errors in which H and Q differ. Errors that
   both share (sources, ionization tables, background, gauge) are covered by SCI11 against
   CAMB, the conservation laws and the gauge-invariance tests (dossier X section 4.3, the
   kernel criterion of FRG Theorem XVI.3).
6. CAMB comparisons. SCI11-high keeps its FIXED value for l = 2-2000; from 2001 to l_target
   the comparison is measured and reported. The CAMB reference run of PERF2 uses
   `set_for_lmax(l_target)` with the product's own l_target. 2500 remains a reference
   setting, not a cap.
7. Budget. Memory and wall-time estimates are checked before allocation. A run that would
   exceed its declared budget stops and reports; it may not lower l_target, L_max or the
   resolution to fit.
8. Keys and rows. IND-HQ and IND-GOAL are new TBD keys; IND-H, IND-Q and IND-L keep their
   roles. Dossier IX row VN14 and dossier X row VN21 test the rule.

Effects on sections 1 and 14: "every product reaches l_max = 2500" reads "every product
reaches the run's declared l_target"; PERF2 and SCI11-high keep their values, compared at
the same l_target.
