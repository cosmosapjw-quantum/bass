# Current co-development authority

Read `DEVELOPMENT-DAG.json` and `docs/THREE-REPOSITORY-EXCHANGE.md` for the2026-12-05 REC/REI interfaces and cross-repository task prerequisites. The design below remains the core solver specification.

# Full Boltzmann Completion (FBC) — Design

Current revision **FBC 2.0.0** applies section 19 of the numerical contract and `docs/native-compute-contract.json`. Previous integration revision **2026-12-05 / FBC 1.3.2**, source R166 `4d27a99516a4efb2f348742b874cd50907856e00`. D29–D34 and `docs/RKTE-BHIF-INTEGRATION.md` supply the integration requirements; historical starting-point facts remain dated.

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
an integral form carrying every retained source rank and the matter sector,
with streaming along background rays. The electron-frame Thomson gain has a
low-rank reduction; the full anisotropic source does not. (Since R162b,
section 9, B2.1 is required: the discrete-ordinates engine covers low k and is the
cross-check for the high-k path.)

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
(the PLAN-H5d boosted-quadrature route), validated with a native Rust H5 oracle and the original Python comparison data. The
perturbation sector of tilted backgrounds (H6.1, Q9.1) is theory-gated: R160 D3-D6 assume
an untilted background.

D8. Initial data. `fullsky::initial` solves the Gauss and Codazzi constraints once for
given free data (shear, N_ab, A_a, tilt, species fractions, z_ini) and emits the H state
(`InitialLie`, `Cosmology`) and the Q state (`QState` geometry and grid fields). It reuses
`homogeneous_sky::initial::InitialSpec::resolve` where possible. Perturbation initial data
come from `Engine::initial_state` (R160 D7) and, for Q, the same multipoles synthesized on
the grid.

D9. Ionization. `IonizationTable` gains provenance (source id, SHA-256, kind
`BASS_BACKGROUND` or `FLRW_CONTROL`). `fullsky::ionization` exports the BASS background and imports x_e and T_b computed
by rec_bianchi and rei_bianchi through D18, then checks the expansion-history handshake.
BASS does not integrate those histories. The2026-12-05 co-development request authorizes native REC/REI adapters under
the effective DAG. Missing provider capability is implemented by its owning repo;
FLRW supplied tables remain labelled controls and do not substitute for native evidence.

D10. Contract registry. Tests read tolerances from `docs/full-boltzmann-contract.json`
through `fullsky::contract` (Rust, test-time file read) and `bianchi.full_contract`
(Python). TBD keys gate ignored tests with `FBC TBD <key>`; a traceability test keeps the
matrix, the JSON, the plan and the test sources consistent.

D11. Legacy controls. The Strang paths (`Collisions { imex: None, .. }`,
`ModeSettings { imex: None, .. }`, Q `strang_step_at`, Python Strang trials) remain
selectable and bit-identical; no default returns to them.

D12. Native Rust executes production numerics and all final scientific oracles and scoring. Python exposes the run API through `bindings.rs`, validates input and presents native output. Historic oracle files provide frozen comparison records.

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
- All curved families require exact bases (answered Q3; D16); the flat symbol stays a labelled cross-check.
- B2.1 (required): Q integral form for the declared target range (D17).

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
| Q perturbation cost and resolution at higher k | resolved grid diagnostics and the required B2.1 route; incomplete ranges are reported gaps |
| E6 derivation does not close | H anisotropic covariance stays fail-closed; Q direct evolution supplies low-k evidence; to-research handoff |
| tilted hierarchy collision operator | Native Rust H5 oracle, archived Python H5 data and the exact Q kernel |
| shared sector hides a common-mode error | CAMB, separate universe, constraints, superhorizon, gauge audit |
| cost of anisotropic covariance (three-dimensional k quadrature) | rayon over labels with fixed reduction order, FLRW control variate (R160 D9), visibility-aware tolerance |
| REC/REI interface gaps | stop at the repository boundary; labelled FLRW controls |
| scope drift (see `docs/development/BASS_DAG_REALIGNMENT_20260821.md`) | single owners, frozen witnesses, ledger rulings, coverage rows tied to tests |

## 8. Out of scope

Kompaneets, Klein-Nishina and Faraday terms; massive neutrinos (unless `QUESTIONS.md` Q4
says otherwise); perturbed ionization beyond n_e (1 + delta_b); lensing; nonlinear
structure; GPU kernels; edits to rec_bianchi, rei_bianchi or `legacy/`; merges to `main`.

## 9. Addendum R162b — user decisions of 2026-12-02 15:15 KST

The user fixed six open points (contract section 14): l_max = 2500 for every product
(superseded by contract section 15: adaptive l_target, no hard-coded bound);
SCI11-high at 1e-3 against CAMB for l <= 2000; exact mode bases for every curved family;
high k required in every solver path; rec_bianchi and rei_bianchi own the ionization
histories; one complete product run within 10 times the CAMB reference run. The decisions
below extend D1-D13; where they conflict, these govern.

D14. Covariance representation to l_max. The full band C_lm,l'm' (`covariance::Band`)
stays the product for l <= l_full. Above l_full the product is the set of bipolar
coefficients A^{LM}_{ll'} with L <= L_max, which grows linearly in l_max instead of
cubically. The truncation in L is AP-T10, measured by I_L (share of bipolar power in the
top two L bands); l_full and L_max follow from IND-L.

D15. High-l anisotropic projection (theory gate T-HL; tasks H5.3, Q8.2). Brute-force
quadrature over the wave direction needs of order l_max^2 directions per |k|, out of
reach at multipoles of a few thousand and incompatible with PERF2. The derivation must give a projection
that is exact in the background anisotropy and whose cost per |k| scales with the number
of directions needed to resolve the smooth dependence of the k-frame response on the
wave direction, not with l_max. Non-binding starting point for the research session: in
the frame aligned with the wave vector the FLRW response has m = 0 only; an anisotropic
background makes the k-frame response a smooth function of the direction with small
azimuthal content |mu| <= mu_max (AP-T11) and low degree L_khat in the direction
(AP-T12); writing the sky response as rotation matrices acting on k-frame coefficients
turns the direction integral of the covariance into exact Wigner 3j sums; the ray
geometry enters through the phase k.x along exact background rays, which may be factored
into the FLRW phase and a smooth remainder whose harmonic content the same indicators
control. The derivation must deliver the decomposition, the projection kernels that
replace spherical Bessel functions on distorted rays, the indicators and a cost model.
Acceptance: XHL1 (overlap l <= 64 against brute force), the FLRW limit identical to H5.1,
calibrated I_L, I_mu, I_khat, and a PERF2 trajectory below the budget.

D16. Exact mode bases (theory gates; tasks B0.1, B1.1-B1.5). Modes are labelled by the
irreducible unitary representations of the simply connected group of each family; the
frame derivative d of R160 D1 acts through the representation of the Lie algebra, so the
R160 formulas carry over (they never reorder two derivatives); the covariance becomes a
Plancherel integral over the unitary dual; the line of sight uses representation matrix
elements along exact rays. Groups: VII0 and VI0 (unimodular semidirect products of R^2 by
R), IX (SU(2), finite blocks), II (Heisenberg, Schrodinger representations and abelian
characters), VIII (universal cover of SL(2, R)), class B (IV, V, VIh, VIIh:
non-unimodular semidirect products with the modular function entering the Plancherel
measure). Infinite-dimensional representation spaces are truncated with the indicator
I_rep (AP-T13). B0.1 builds the framework and proves on FLRW and type I that it reproduces
the flat symbol (SCI18); each group node adds its representations and shows the flat
symbol approaching it as |c|/|kappa| falls (XFS1). The guard of X6.1 stays as the
cross-check at high k.

D17. Q at high k (task B2.1, required, theory gate). The discrete-ordinates engine of
Q7 is band-limited by free streaming; B2.1 must reach every k that l_max needs, with one
representation for the whole history (a change of representation at a time or
visibility threshold would be an era switch, AP-F5). Non-binding candidates for the
research session: a phase-factored grid field dJ = exp(-i Phi) g with Phi the streaming
phase along the background characteristic; a two-component field (a collision-locked
smooth part plus a phase-factored free-streaming part) whose split the equations
themselves determine; the Volterra form for all retained sources and the matter sector.
The projections the collision and gravity terms need reduce to the same Wigner and Gaunt
sums as D15. Acceptance: XM1 against Q7 inside k_Q and against H above it, XC1 to l_max,
PERF2.

D18. Ionization exchange (tasks X3.2, X3.3). BASS writes a background history
(`bass.background_history/v1`: eta, z, H, Sigma_ab, N_ab, A_a, the Omega of every
species, the photon temperature, the photon anisotropy needed by the directional Sobolev
escape, the baryon tilt) and reads an ionization table (`bass.ionization_table/v1`: x_e,
T_b, helium fractions, provenance including the SHA-256 of the history it was computed
from). The loop background, history, REC/REI, table, background repeats until SCI17 and
SCI19 hold. The rec_bianchi and rei_bianchi work runs under their own plans; X3.2 writes
the handoffs for those repositories. The effective co-development DAG supplies
native adapters and C2 history qualification before X3.3.

D19. Performance budget (PERF2; tasks X9.0, H3.2, X9.1, X9.2). The budget is a ratio to a
CAMB run with the SCI11-high settings on the same host and thread count. Levers that
keep the physics exact: the k-aligned frame with azimuthal truncation (H3.2), adaptive k
sampling under error control, the high-l projection of D15, parallel scaling with fixed
reduction order (X9.1), profiling and the cost model (X9.2). X9.0 measures the projected
ratio at every gate from M3 on. If the projection after M4 exceeds twice the budget, the
controller reports the projection and CPU options; the user decides whether to change
PERF2 or scope. CPU only remains the recorded decision (D28).

D20. Mean sky to l_max (task X5.3). The observed homogeneous sky is the background
distribution at the observer; its high-l structure (focusing in the open families) comes
from the direction flow after the last epoch of strong scattering. The product pulls the
brightness at a resolved epoch back through the exact characteristic map, integrates
reionization scattering along each characteristic, and uses a family's representation
only where its indicator shows it resolved. The `homogeneous_sky` rays stay the witness.

New and changed tasks: X3.2, X3.3, X5.3, X9.0, H3.2, H5.3, Q8.2, X8.2, B0.1, B1.3, B1.4,
B1.5, X9.2 (new); X3.1, H5.1, X9.1, B1.1, B2.1 (changed). Theory gates after R162b: H4.1,
H5.3, H6.1, Q9.1, B0.1, B1.1-B1.5, B2.1; external gate: X3.3.

D21a. Theory source and gate status (15:22 KST request). Derivations live in dossier
Volume VIII (R162; `research/r162_full_boltzmann_completion/theory/volume_VIII.tex`, mirrored
in Dropbox `/dossier/`). Its gate table maps every theory-gated task to a section and a
status. Open after R162b: tilted perturbations (H6.1, Q9.1); the high-l projection and the
high-k characteristic kernels of IX and VIII (part of H5.3, Q8.2, B2.1, B1.2, B1.4); the
bandwidth bound of the semidirect covariance kernel; the transverse sector of the E6
rearrangement (VT9 decides). Volume VIII adds two tracked truncations, AP-T14 (I_Delta) and
AP-T15 (I_src), and two findings that change the design: (i) the Bianchi I ray map is not
linear in the observed direction, because the anisotropic redshift enters the coordinate
velocity, so even type I needs the remainder expansion at high l; (ii) the exact modes of
VI0, VIh with |h| < 1 and II are discrete along the group direction (pure point fibre
spectra), which the flat symbol cannot represent.

## 10. Addendum R164 — adaptive multipole range (contract section 15)

D21b. Adaptive multipole range. The user decided on 2026-12-02 at 20:40 KST that the
multipole range of this program is adaptive, as for the nonlinear route. No code,
configuration or test may hard-code an upper bound on l_target, L_max, N_dir or the bipolar
degree. Each run declares l_target; L_max follows I_HQ (IND-HQ), I_H (IND-H) and the
goal-oriented indicator I_goal (IND-GOAL); the declared outputs pass the doubling test;
budgets fail closed before allocation. I_goal is the adjoint-weighted truncation defect of
dossier Volume X Proposition 4.2: the line-of-sight weight, propagated back through the
truncated hierarchy, contracted with the coupling of the omitted ranks. I_HQ cannot see
errors that H and Q share; SCI11, the conservation laws and gauge invariance cover those.
Validation rows ADP1 to ADP4.

## 11. Addendum R166 — line of sight on every Bianchi type, VigilODE routes, CPU only (contract section 16)

D21a (theory source) and D21b (adaptive range) keep their distinct references. This addendum continues with D22.

D22. Shared line of sight with two evaluators (tasks L1.1, L1.3; dossier XII sections 2-4,
9). `fullsky::los` owns the observed a_lm of both families. It holds a RayMap (backward
characteristics from the observation event on a direction grid: position or group element,
direction, log transmission with the redshift weight -4 sigma(e,e) and the extinction, screen
angle; dense in time) and two evaluators: the ray quadrature (dossier XII (4.3)) followed by a
spherical-harmonic transform, and the adjoint solve (XII (4.2)) on the truncated hierarchy. The
RayMap depends on the background run, the observation event and the electron velocity field,
not on the label, so one RayMap serves every mode (XII Corollary 4.5). `perturb::los`
delegates to it; the FLRW path stays bit-identical (SW6). The ModeRecord comparison between H
and Q (XM1) does not test this component, so it carries its own agreement row LOS-HQ and the
direct-evolution oracles SCI16 and XM2. X5.3 builds the mean sky on the same RayMap (single
owner of characteristics).

D23. Sources of every rank (tasks H4.1, Q7.5, L1.3; dossier XII section 5). ModeRecord v2
stores source multipoles of every rank up to the record's order, the electron-frame scattering
gain (rank <= 2) and the polarized source. On a non-FLRW background the metric sources act on
the full angular structure of the background brightness; the FLRW source set l <= 2 is an
FLRW-only reduction (AP-F6). Row LOS-ALLRANK.

D24. Tilt and observer in the line of sight (tasks L1.4, L1.5; dossier XII sections 3, 6, 7).
Tilt enters through the extinction nu gamma (1 - v.e) and the source D^3 G'[D^-4 J](e') with
the aberration maps of the X5.2 boost module, exact in the background velocity; the RayMap is
unchanged. The observer map D_o^4 with aberration and spin phase is applied once at the end;
composed boosts differ by a Wigner rotation of the sky basis, which the product records. Rows
LOS-TILT, LOS-BOOST, LOS-P1, LOS-P2.

D25. Exact bases on the ray side (task L1.2; dossier XII Proposition 4.3). On non-abelian groups
the RayMap carries the group element g along each characteristic (Euler-Arnold for the compact
case, the group law for semidirect families) and the mode enters through u^+ pi(g); class B
needs the twist Delta^(1/2) (status I, row LOS-B: a failure is a to-research handoff).

D26. Spectral content (task L1.6; dossier XII section 8). Bolometric transport retains
its numerical error. The second-order y = Var(Theta)/2 is a Mode B diagnostic. The meaning of the reported
temperature waits for QUESTIONS Q16; until then the column is labelled bolometric.

D27. VigilODE (tasks V0.1-V1.4, V2.1; dossier XII section 10). An adapter
`_rustcore/src/ode/vigil.rs` behind the cargo feature `vigilode` exposes the fixed-method
routes: `Rodas5p::solve` with a banded Jacobian for H hierarchies (widths measured from the
operator pattern; R166 V1 measured 4L in the multipole index), dense or JVP for the tilted
Thomson block (banded transport plus rank 6 unpolarized) until VigilODE offers banded plus low
rank (VX4), sparse or JVP for Q grids, `Dopri5Ensemble` for the RayMap, `Solution::at` for
records. Complex systems are split into interleaved real and imaginary parts. The route is a run
parameter for these controls, recorded with tag, commit, Jacobian form and counters.
FBC 2.0.0 §19 permits same-equation numerical selection only after scope-qualified validation.
Automatic selection without this evidence remains diagnostic. Final numerical owners are native Rust. The VigilODE path is a twin of
the IMEX default on every PR that touches a solver path (VG1) and enters PERF2 only through the
route review of V2.1 (VG4). The repository is read only for this program; the pin is
PROVISIONAL (QUESTIONS Q15).

D28. CPU only and theory sources. The user's decision of 2026-12-02 19:06 KST (CPU only, with
classical optimization) replaces the GPU clause of D19: an excess PERF2 projection after M4 is
reported with the CPU levers and the user decides whether to relax PERF2 or the scope. Theory
sources are dossier Volumes VIII-XII. Gate changes: B1.4 uses the primary-source Plancherel density and derived metric Haar scaling
(revised XI Proposition 7.3); H6.1 and Q9.1 take the linearization about a tilted background
from dossier IX sections 8.1-8.3 (R163 proposal P1) and the collision part from XII section 3,
and return NEEDS_CONTEXT only where those variables do not map to the engine; the placement of
the nonlinear program is QUESTIONS Q17.

New tasks: V0.1, V1.1, V1.2, V1.3, V1.4, V2.1, L1.1, L1.2, L1.3, L1.4, L1.5, L1.6 (69 in
total). Changed: X5.3 (depends on L1.1), Q7.5 and H4.1 (ModeRecord v2, soft dependency on
L1.3), H6.1, Q9.1 and B1.4 (theory references), X9.0 (CPU-only report), X11.1
(dependencies).


## 12. RKTE–BHIF integration decisions (2026-12-05)

D29. B0.1/B1.x carry domain/cover, measure, operator and representation.
Keep local S2 separate from spatial Gram, modular and moving-basis terms.
Include the mixed-sign class-B confining counterexample; distinguish Plancherel
theorems from numerical sum rules.

D30. Native e-fold eta, proper time and conformal time have explicit conversions;
e-fold requires H!=0. Flat LOS phase is k integral c dt/a. Observer mass M_alpha
need not be G. Retain S^dagger M_alpha Sdot and
-d(M^dagger z)/dt+K^dagger z=ell.

D31. At the same screen/direction RKTE P_plus=native_minus and
P_minus=native_plus, without conjugation. The arrival antipode is separate.
Test signed polarization; d=4 bolometric and d=1 thermodynamic are distinct.

D32. I_H controls angular order, I_L bipolar degree. SkyResponse.tail is sampled
power, not a continuum bound. The flat single-rank control includes its remaining
infinite series and declares its floating evaluation status.

D33. PARTIAL is diagnostic-only; GUARDED needs its predicate. No theorem or shared
H-Q agreement alone changes coverage. All 69 IDs and protected numbers remain.

D34. Keep every source rank, initial boundary, detector measure and individual
weak-exchange leg. Separate geometry/screen and attenuation dependencies.
Track common-mode gauge, source, radial, angular and time errors.
