# Full Boltzmann Completion (FBC) — Design

Round R162 (cloud, documents only), 2026-12-02. Base: `53f77b5d` on
`research/r161-cloud-approxfree-dual-20261202`. Contract:
`docs/FULL-BOLTZMANN-CONTRACT.md` with `docs/full-boltzmann-contract.json`. Plan:
`docs/superpowers/plans/2026-12-02-full-boltzmann-completion.md`. DAG, validation
matrix and the subagent protocol: `research/r162_full_boltzmann_completion/`.

## Purpose

BASS has two solver families for the CMB in Bianchi backgrounds. H decomposes the
radiation field into a Lie-generated spin-harmonic hierarchy; Q keeps the angular
dependence on a direction grid (and, in Mode B, the momentum dependence) without any
decomposition. Both must reach the same end point: for all eleven required families,
untilted and tilted, the nonperturbative background, the observed mean sky, linear
perturbations and the observed T/E/B covariance, with an exact observer boost, no
approximation switching, and consistent results across the two families in the sense of
contract section 7. This design states how, task by task, the existing code gets there.

## 1. Starting point (facts at 53f77b5d)

| component | state | evidence |
|---|---|---|
| `ode::imex` | ARK3(2)4L[2]SA (embedded), ARS(2,2,2), ARS(4,4,3) (step doubling); `ImexRhs` trait with closed-form implicit solves | R161 C2, VT1, VT2, VT4 |
| H background (`perturb::background`) | adaptive IMEX by default, polarized Thomson, photons, massless neutrinos, baryons, CDM, Lambda; any Lie data, untilted; tilted data fail closed at the Codazzi check; no truncation indicator | R161 C4; `bianchi_mean_sky` run over 11 families |
| H modes (`perturb::mode`) | IMEX by default (ARK, ARS option), flat-symbol labels, synchronous normal gauge, constraint projection; `guard_flat_symbol` exists but the covariance quadrature does not call it; E6 open; 4.6 times the legacy cost | R160 V1-V12, R161 C6, C9 |
| H sky (`perturb::los`, `perturb::covariance`) | `mean_sky`, `LineOfSight::respond` on exact background rays, `direct_intensity`, `direct_stokes`, `flrw_spectra`, `assemble`, `biposh`; FLRW C_l within 2.6e-3 (TT) of CAMB for l <= 30 | R160 D8, D9, R161 C9 |
| Q background, Rust (`kinetic::qevolve`) | Mode A on IMEX for rest electrons, unpolarized, radiation only, with the residual-curvature remap applied in half segments (the last operator split); Mode B and moving electrons on Strang paths | R161 C3, C5 |
| Q background, Python (`bianchi.q`) | `adaptive.evolve` runs Strang trials; species (photon, neutrino, CDM, fluid), polarization as a transverse coherency tensor, moving electrons, Q-CONTRACT budgets | Q-CONTRACT v1.0, STATE 87 |
| H-Q harness | `hq_fixture_general`: diagonal class A data, photons only, unpolarized; Bianchi I agreement to 1e-8 to 1e-10, VII0 convergent (4e-5 at 32 x 64, limited by the remap split) | R161 C5 |
| witness `homogeneous_sky` | exact characteristics (`Field::Rays`) and harmonic route, active Einstein feedback, tilted dust, massive species, live REC chemistry, frequency transport | R109-R153 |
| ionization | `IonizationTable` from a TSV (CAMB x_e in R160); `microphysics::{rec, rei}` adapters to the pinned REC/REI crates; live chemistry only in the witness | `perturb/background.rs`, `microphysics/` |
| Q perturbations, Q mean-sky product, product schema, coverage enforcement | absent | |

## 2. Target architecture

```mermaid
flowchart LR
  P[Problem: cosmology, Lie data, tilt, species, ionization, solver, controls] --> IC[fullsky::initial: constraint-satisfying data]
  P --> ION[fullsky::ionization: table + provenance + H(z) handshake]
  IC --> HB[H background: Lie hierarchy, IMEX]
  IC --> QB[Q background: direction grid, IMEX]
  ION --> HB
  ION --> QB
  HB --> HS[H mean sky]
  QB --> QS[Q mean sky: grid to a_lm]
  HB --> BAS[perturb::basis: flat symbol or exact basis, guard]
  QB --> BAS
  BAS --> HM[H modes: hierarchy + perturb::sector]
  BAS --> QM[Q modes: grid dJ + perturb::sector]
  HM --> REC1[ModeRecord]
  QM --> REC2[ModeRecord by quadrature]
  REC1 --> LOS[perturb::los: exact rays, gauge-safe sources]
  REC2 --> LOS
  LOS --> COV[perturb::covariance: C_lm,l'm', C_l, BiPoSH, masks]
  HS --> PR[fullsky::product + provenance]
  QS --> PR
  COV --> PR
  QM -. direct evolution at low k .-> X[cross harness]
  HB -. XB rows .-> X
  QB -. XB rows .-> X
  PR -. XS, XM, XC rows .-> X
```

## 3. Design decisions

Each decision names the ruling, why, what it costs if wrong, and the alternative a later
ruling may take.

D1. Canonical owners. H = `perturb::{background, mode, algebra, los, covariance}`;
Q = `kinetic::qevolve` (Rust) driven from `bianchi.q` (Python), plus the new
`kinetic::qsky` and `perturb::qmode`. `homogeneous_sky` is a frozen witness.
Why: R161 developed both families in these files, the perturbation and sky stack exists
only on the H side, and the witness duplicates features under different interfaces.
Cost if wrong: features that exist only in the witness (live chemistry, massive species,
frequency transport) are ported rather than reused. Alternative: promote
`homogeneous_sky::Field::Rays` to the Q background owner.

D2. One problem, two solvers. A single `fullsky::Problem` feeds either family through
`fullsky::run`; both families take identical initial data (D8) and the same ionization
table (D9) and write the same `Product` schema. Why: consistency checks compare products,
not ad hoc fixtures. Cost if wrong: an extra adapter layer. Alternative: per-family
drivers with a converter.

D3. Shared gravity and matter sector. The metric (gamma, Z), CDM and baryon equations,
the constraint projection and the Einstein sources of the perturbations move from
`perturb::mode` into `perturb::sector`, which takes the radiation density, flux and stress
from any representation. The H engine calls it with bit-identical results (no behaviour
change); the Q engine calls the same code. Why: the H-Q comparison then isolates the
radiation representation, which is the user's question, and nobody maintains two
linearized Einstein systems. Cost if wrong: a common-mode error in the sector escapes the
H-Q comparison. Mitigation: CAMB (SCI11), separate universe (SCI7), constraints (SCI3),
superhorizon conservation (SCI15), gauge audit (SCI8). Alternative: an independent Q
sector derived from scratch.

D4. Q perturbations by discrete ordinates. The Q engine evolves the grid field dJ(e_i)
of R160 (D4.3) on the Q direction grid with the Q background's transport operator.
Free streaming moves power to l ~ |kappa| delta eta, beyond any fixed grid; an absorbing
spectral filter above the band l_f < l_grid removes it, the indicator I_Q measures the
power reaching the top band, and the engine fails closed for labels whose I_Q exceeds
IND-Q. This bounds Q to k <= k_Q, which covers the low multipoles where Bianchi
signatures live (for l_grid = 64 roughly kappa delta eta <= 60, i.e. k up to a few 1e-3
per Mpc over the full history). Why: it reuses the Q background operators and needs no
new theory. Cost if wrong: no Q covariance at high l. Alternative (optional node B2.1):
an integral (characteristic) form in which only the l <= 2 sources and the matter sector
are unknowns and free streaming is carried exactly along background rays.

D5. Shared line of sight. Q hands the line of sight a `ModeRecord` built by quadrature
projection of its grid fields onto spin harmonics up to `source_lmax` (exact for
band-limited fields at grid resolution). The E6 gauge-safe rearrangement (R160 Phase 8c,
R161 T6: dJ_sync = dJ_N + G_t + G_v) lives in the shared source assembly, so one fix
serves both families. Q's direct evolution of dJ to the observer at low k does not use
the line of sight and is the independent oracle for E6 (row XM2). Cost if wrong: an E6
error common to both families; the oracle exists for exactly this reason.

D6. Mode basis. `perturb::basis` exposes the derivative operator d of R160 D1 behind one
interface. The default is the flat symbol d = i kappa + A with the guard
r = min |kappa|/||c||; covariance quadrature calls the guard for every label, and the
product carries a per-multipole mask from the FLRW control-variate share of the excluded
k-range. Exact bases (B1.1 VII0, B1.2 IX on SU(2)) plug into the same interface; R160
algebra never reorders two derivatives, so the same formulas hold once d acts on a
vector. Cost if wrong: masks remove more low-l information than an exact basis would.

D7. Tilt. Tilted baryon and CDM dynamics (Codazzi flux balance, fluid momentum
equations) have one owner in the background code and are called by H and Q. Collisions
with tilted electrons: Q uses the exact boosted kernel on the grid (Q7b physics on IMEX);
H uses the exact boost in its moment basis, truncated at lmax with the I_H indicator
(the PLAN-H5d boosted-quadrature route), validated against the Python H5 oracle. The
perturbation sector of tilted backgrounds (H6.1, Q9.1) is theory-gated: R160 D3-D6 assume
an untilted background.

D8. Initial data. `fullsky::initial` solves the Gauss and Codazzi constraints once for
given free data (shear, N_ab, A_a, tilt, species fractions, z_ini) and emits the H state
(`InitialLie`, `Cosmology`) and the Q state (`QState` geometry and grid fields). It reuses
`homogeneous_sky::initial::InitialSpec::resolve` where possible. Perturbation initial data
come from `Engine::initial_state` (R160 D7) and, for Q, the same multipoles synthesized on
the grid.

D9. Ionization. `IonizationTable` gains provenance (source id, SHA-256, kind
`BASS_BACKGROUND` or `FLRW_CONTROL`). `fullsky::ionization` computes x_e and T_b on the
BASS background through the admitted `microphysics` functions (or the witness's
partitioned chemistry if that is the admitted path; ruling), and checks that the table's
expansion history matches the background (handshake). If the REC/REI interfaces cannot
do this without edits to those repositories, the node stops at the repository boundary
and FLRW tables remain labelled controls.

D10. Contract registry. Tests read tolerances from `docs/full-boltzmann-contract.json`
through `fullsky::contract` (Rust, test-time file read) and `bianchi.full_contract`
(Python). TBD keys gate ignored tests with `FBC TBD <key>`; a traceability test keeps the
matrix, the JSON, the plan and the test sources consistent.

D11. Legacy controls. The Strang paths (`Collisions { imex: None, .. }`,
`ModeSettings { imex: None, .. }`, Q `strang_step_at`, Python Strang trials) remain
selectable and bit-identical; no default returns to them.

D12. Rust first. Production numerics are Rust; Python orchestrates, holds oracles and
exposes the run API through `bindings.rs`.

D13. H closure policy. Wherever H applies a truncation closure (the MB95 free-streaming
form of `ModeSettings::closure`, background hierarchy truncation), non-FLRW runs must show
that the closure's effect vanishes under lmax refinement; the default for non-FLRW
backgrounds is whichever of {plain truncation, absorbing closure} passes NUM2 at lower
cost, recorded as a ruling.

## 4. Component specifications

### 4.1 Shared (`_rustcore/src/fullsky/`)

- `contract.rs`: `Contract::load()` reads the JSON from
  `env!("CARGO_MANIFEST_DIR")/../docs/full-boltzmann-contract.json`;
  `tolerance(key) -> Result<Tolerance, String>`; status enum FIXED/PROVISIONAL/TBD.
  `serde_json` may enter as a dev-dependency with a lockfile update (ruling).
- `coverage.rs`: `Sector {Background, MeanSky, Perturbation, Covariance}`,
  `Solver {H, Q}`, `check(sector, solver, class, tilt, mode) -> Result<Coverage, Unsupported>`;
  a test compares the table with the JSON rows.
- `problem.rs`: `Problem { cosmology, lie, tilt, species, ionization, solver,
  background_controls, perturbation_controls, sky: SkySettings, primordial, observer }`.
- `product.rs`: `Product` and a writer producing a directory with `product.json`
  (provenance: git SHA, contract version, problem hash, ionization SHA-256, REC/REI
  revisions, tolerance keys used, coverage verdicts, diagnostics, indicators) and `.npy`
  arrays (`mean_sky_{T,E,B}`, `cl`, `cov_band`, `biposh`, `mask`), readable by
  `numpy.load`.
- `initial.rs`, `ionization.rs`: D8, D9.
- `cross.rs`: comparison helpers used by tests only (`#[cfg(test)]` or a `cross`
  feature).
- `run.rs`: `run(&Problem) -> Result<Product, String>`; example
  `examples/fbc_run.rs PROBLEM.json OUT_DIR`; Python `bianchi.fullsky.run`.

### 4.2 H lane

- Truncation indicator I_H (H1.1): for each species and Stokes component, the fraction of
  the l >= 1 power in the top two multipoles, maximized over the stored points; on
  `Background` and `ModeDiagnostics`; report-only until IND-H is PROVISIONAL, then fail
  closed.
- Closure policy (H1.2): D13.
- Tilt (H2.1, H2.2): D7; the Codazzi check stays for untilted problems.
- Sector extraction (X6.2): D3, bit-identical.
- Basis and guard (X6.1): D6.
- Cost (H3.1): cubic Hermite interpolation of the background in the mode right-hand side
  (removes the 4e-4 VT7 residual from linear interpolation), cheaper stage forms,
  visibility-aware tolerance; no physics change.
- E6 (H4.1): explicit G_v for the spin-weighted variables, rearranged line-of-sight
  sources, gauge test, strong-shear Bianchi I rerun, comparison with Q direct evolution
  (XM2). Theory-gated (R161 T6 lists G_v as not derived).
- Polarized moving-electron term (H4.2): add the O(beta Sigma P_bg) polarized part of
  D[J_bg; dv_b] omitted in R160 (D5.3) (AP-T9).
- High-l FLRW (H5.1) and anisotropic covariance product with masks (H5.2).
- Tilted perturbations (H6.1): theory-gated.

### 4.3 Q lane

- Binding (Q1.1): `QState::evolve_imex` exposed to Python; `bianchi.q.adaptive.evolve`
  defaults to IMEX for Mode A with rest electrons; Strang stays as an explicit option.
- Residual transport (Q2.1): the residual-curvature advection becomes an explicit term
  of the IMEX right-hand side (direction-space transport of ln G on the grid with a
  differentiation operator of at least the Q interpolation order); the half-segment remap
  remains as a control. After this, no operator split remains in Q Mode A.
- Polarization (Q3.1): the grid state carries the transverse coherency tensor per
  direction; the polarized Thomson kernel is solved implicitly (Woodbury on its low rank);
  the screen basis is transported with the direction flow as in `bianchi/q/polarization.py`.
- Species (Q4.1): neutrino grid field (collisionless), baryon and CDM densities, Lambda;
  the Einstein closure uses the total stress; parity with `bianchi/q/species.py`.
- Moving electrons (Q5.1): exact boosted kernel in the implicit solve (Mode A,
  bolometric); tilted fluid dynamics from the D7 owner.
- Mode B (Q6.1): implicit collision per momentum shell on the common momentum grid
  (Woodbury on the band-limited kernel) plus the radial remap; moving electrons included.
- Mean sky (X5.1, `kinetic::qsky`): quadrature of the observed grid brightness and Stokes
  onto complex Y_lm and spin-2 harmonics at the observation event; exact boost (X5.2);
  witness comparison with `homogeneous_sky` rays.
- Perturbation engine (`perturb::qmode`, Q7.1-Q7.5):
  - state per label: the `perturb::sector` state (gamma, Z, delta_c, delta_b, v_b) and
    grid fields dJ_gamma (Stokes or coherency, polarized) and dJ_nu;
  - explicit part: background transport generator acting on dJ, streaming
    -(i kappa.e + A.e) dJ, L[dLie] J_bg with the grid gradient of J_bg, gravity and matter
    from `perturb::sector`, the delta_b-modulated isotropization delta_b (K - 1)[J_bg]
    (non-zero whenever J_bg is anisotropic);
  - implicit part: nu (K - 1) dJ and the drag coupling of v_b with the photon dipole,
    solved in closed form (Woodbury on the kernel rank, the 2 x 2 drag block as in H's
    `ModeImex`); the O(dv_b) term is the derivative at v = 0 of the exact moving-electron
    kernel acting on J_bg, polarized;
  - band limit: absorbing filter above l_f, indicator I_Q, fail closed above IND-Q;
  - output: a `ModeRecord` by quadrature, plus, for labels inside the direct domain, the
    observed dJ(n_obs) by direct evolution;
  - initial data: `Engine::initial_state` multipoles synthesized on the grid.
- Covariance (Q8.1): shared line of sight and assembly over Q records, masks from the Q
  k-domain and the guard.
- Tilted perturbations (Q9.1): theory-gated with H6.1.

### 4.4 Exact bases (B lane)

- B1.1 VII0: exact representation of d on the E(2) group (plane waves with the helical
  frame); retires the guard for VII0.
- B1.2 IX: SU(2) representations (Wigner D, finite 2j + 1 blocks), the asymmetric-top
  Laplacian of R161 P3 (`bianchi_ix_laplacian_is_an_asymmetric_top_with_second_order_flat_defect`),
  and P3-C (flat-symbol defect of the kinetic operator).
- Other curved families keep the guarded flat symbol (`QUESTIONS.md` Q3).
- B2.1 (optional): Q integral form for unlimited k (D4).

Every B node needs a derivation in a THEORY file before code; without it the controller
writes a to-research handoff and continues with independent nodes.

## 5. Indicators

| indicator | definition | use |
|---|---|---|
| I_H | per species and Stokes component, sum of |J_lm|^2 over l in {lmax - 1, lmax} divided by the sum over l >= 1; maximum over the run | H background and modes, IND-H |
| I_Q | per field, power of the grid SHT in the top two degrees below the grid band limit divided by the power at l >= 1; maximum over the run | Q background, mean sky and modes, IND-Q |
| r_FS | min over the run of |kappa| / ||c|| (existing `flat_symbol_ratio`) | flat-symbol guard, IND-FS |

Thresholds are TBD until NUM7 calibrates them against measured errors (estimated over
measured error within the NUM7 window).

## 6. Validation strategy

Three independent references bound every product: exact or analytic cases (B-P1, free
streaming, exact characteristics, exact boost, superhorizon conservation), an external
code in FLRW (CAMB), and the other family. The validation matrix lists every row; the
plan cites rows per task; milestone gates run them. A product cell becomes SUPPORTED only
in the commit where its rows pass.

## 7. Risks

| risk | mitigation |
|---|---|
| Q perturbation cost and resolution at higher k | band-limited Q products with masks; optional B2.1 |
| E6 derivation does not close | H anisotropic covariance stays fail-closed; Q direct evolution supplies low-k evidence; to-research handoff |
| tilted hierarchy collision operator | Python H5 oracle; exact Q kernel as cross-check |
| shared sector hides a common-mode error | CAMB, separate universe, constraints, superhorizon, gauge audit |
| cost of anisotropic covariance (three-dimensional k quadrature) | rayon over labels with fixed reduction order, FLRW control variate (R160 D9), visibility-aware tolerance |
| REC/REI interface gaps | stop at the repository boundary; labelled FLRW controls |
| scope drift (see `docs/development/BASS_DAG_REALIGNMENT_20260821.md`) | single owners, frozen witnesses, ledger rulings, coverage rows tied to tests |

## 8. Out of scope

Kompaneets, Klein-Nishina and Faraday terms; massive neutrinos (unless `QUESTIONS.md` Q4
says otherwise); perturbed ionization beyond n_e (1 + delta_b); lensing; nonlinear
structure; GPU kernels; edits to rec_bianchi, rei_bianchi or `legacy/`; merges to `main`.
