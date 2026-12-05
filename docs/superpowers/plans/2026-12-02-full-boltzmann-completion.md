# Full Boltzmann Completion (FBC) Implementation Plan

FBC 2.0.0 §19 governs numerical ownership for every task. Python scripts mentioned as historical oracles may supply frozen comparison data or launch Rust. New final numerical results and their scores must come from native Rust.

Previous integration revision: **2026-12-05 / FBC 1.3.2**, source R166 `4d27a99516a4efb2f348742b874cd50907856e00`. All **69** tasks remain. Read `PLAN-NEXT.md`, `DEVELOPMENT-DAG.json` and `docs/plans/2026-12-05-three-repository-co-development.md` before resuming a task. This file remains the 69-task core; the effective graph adds native REC/REI and joint prerequisites. This bounded revision does not complete M0–M6.

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Complete both BASS solver families, H (hierarchy decomposition) and Q (direction grid without decomposition), from the nonperturbative background through the mean sky and linear perturbations to the observed T/E/B covariance, for all eleven required Bianchi families, untilted and tilted, approximation-free, with H-Q consistency as defined in the contract.

**Architecture:** One `fullsky::Problem` feeds either family; both share initial data, ionization input, the IMEX core, the perturbation gravity and matter sector, the mode basis, the line of sight and the covariance assembly, and write one product schema. H keeps its Lie/PSTF hierarchy; Q evolves grid fields (background and perturbations) with the same transport operators. Every claim is a validation row with a tolerance in the contract JSON.

**Tech Stack:** Rust (`_rustcore`, nalgebra, rayon, pyo3 bindings), Python 3.11+ (`bianchi`, numpy, pytest; maturin 1.14.1 wheel), CAMB (FLRW reference), existing `ode::imex`.

**Spec:** `docs/superpowers/specs/2026-12-02-full-boltzmann-completion-design.md`

**Contract:** `docs/FULL-BOLTZMANN-CONTRACT.md` and `docs/full-boltzmann-contract.json`

**Effective DAG:** `DEVELOPMENT-DAG.json`; core69 edges below are imported unchanged.

**Core DAG, validation matrix, protocol:** `research/r162_full_boltzmann_completion/DAG.yaml`, `VALIDATION_MATRIX.md`, `SUBAGENT_PROTOCOL.md`

## Global Constraints

The controller passes this block verbatim to every implementer and reviewer.

- Conventions are those of the contract JSON `conventions` block: signature (-,+,+,+); e-fold time eta with d eta = H dt; Hubble-normalized Sigma, N, A, Omega; nu = n_e sigma_T c / H; n_ab order (n11, n22, n33, n12, n13, n23); rotation convention COMMUTATOR; eps_123 = +1; complex Y_lm with Condon-Shortley phase for outputs; POL_SIGN = -1; Thomson eigenvalues recomputed, never hardcoded.
- Approximation-free (contract section 6): no tight coupling or equation change at a coupling threshold, no UFA, no RSA, no free-streaming or fluid closure of a kinetic species, no integrator regime or era switch, no FLRW-only reduction on a non-FLRW background, no linearization of the background in the anisotropy, no expansion of the moving-electron kernel in the background velocity, no physics approximation for speed. Tracked approximations need their indicator and fail-closed threshold.
- Family-agnostic: type dependence enters only through Lie data (N_ab, A_a), shear, tilt and species data. No per-family branch in physics kernels.
- Fail closed: unsupported cells, constraint violations, indicator excess, guard violations, missing provenance and contract mismatches return an error naming the trigger and values; no partial product; caller state unchanged.
- Tolerances come only from `docs/full-boltzmann-contract.json` through the X0.2 loaders. A test gated on a TBD key is committed with the ignore marker `FBC TBD <key>`. Never invent a tolerance inline; never relax a FIXED value; a PROVISIONAL value is set only by a controller ruling naming a RESULTS file. Keys with a `question` field stay TBD until the user answers.
- Existing tests are never deleted or weakened. Legacy Strang paths stay selectable and bit-identical (SW6).
- Witnesses (`_rustcore/src/homogeneous_sky/`, `bianchi/matter/`, `scripts/p1_reference.py`) are read, not modified, unless the task says so.
- Do not edit `legacy/` or change the production pins in `_rustcore/Cargo.toml` without the existing decision. Scoped REC/REI development is authorized by the2026-12-05 co-development request; dispatch their owned tasks through DEVELOPMENT-DAG.json. Do not lift the transport core freeze (no Kompaneets, Klein-Nishina, Faraday).
- Environment: from `_rustcore`, `cargo test --release --locked` needs `rust/bass_integrated` in the checkout (the `receiver_probe` example embeds its data). The Python extension is built as in `bootstrap.sh` (maturin 1.14.1 wheel with `--release --locked`, then pip install with `requirements.lock`). Long runs go to the background with logs under `research/r162_full_boltzmann_completion/RESULTS/logs/`.
- Test hygiene: tests assert physics or contracts, not implementation details; diagnostics that print tables are `#[ignore]` tests named `debug_fbc_*`; asserting tests stay under one minute each in release mode unless marked `#[ignore]` with a reason and run at milestone gates.
- Commits: one or more commits per task, message prefix `FBC <task id>: `. Push the working branch after each task. Implementers never dispatch subagents.
- Results: every measured table lands in `research/r162_full_boltzmann_completion/RESULTS/` as JSON plus a short Markdown note with the exact command. Unrun checks are never reported as passed.
- A task that owns a validation row changes that row's Status cell in `VALIDATION_MATRIX.md` from NEW to EXISTS when its test lands; no other edits to the matrix without a ruling.
- Targets (user decisions of 2026-12-02, contract sections 14 and 15): every product of both families reaches the run's declared l_target (adaptive, no hard-coded bound, section 15; formerly l_max = 2500, CAMB level); SCI11-high is FIXED (1e-3 for TT, EE and normalized TE, l <= 2000, against CAMB with AccuracyBoost >= 3 and lAccuracyBoost >= 3); PERF2 is FIXED (one complete product run of either family at most 10 times the CAMB reference run on the same host and thread count); no product may be band-limited below l_max (Q reaches every k through B2.1); every curved family gets an exact mode basis (B0.1, B1.1-B1.5).
- Ionization histories belong to rec_bianchi and rei_bianchi. BASS exports its background history and imports their tables through the X3.2 exchange; BASS never integrates an ionization history itself.
- Theory source: derivations live in the BASS dossier (Dropbox `/dossier/`; repository copy `research/r162_full_boltzmann_completion/theory/volume_VIII.tex`), Volume VIII (R162) for the perturbation sector, exact bases, gauge, moving electrons, mean sky, characteristic form and high-l projection; Volumes I, II and VII for the homogeneous geometry, kinetic transport and observation. A theory-gated task checks the named Volume VIII section; a section marked [O] (open) there means the gate is still closed.
- R166 theory sources (contract section 16 item 4): dossier Volumes IX (`research/r163_fully_nonlinear_1p3/theory/volume_IX.tex`), X (`research/r164_generalized_harmonics_frg/theory/volume_X.tex`), XI (`research/r165_bianchi_covariant_harmonics/theory/volume_XI.tex`) and XII (`research/r166_bianchi_los_handoff/theory/volume_XII.tex`) extend Volume VIII with the same markers (D, R, R*, I, A, O). Read the `.tex` sources; the PDFs are not in the repository.
- R166 line of sight (contract section 16 item 1): every observed a_lm goes through the shared component of tasks L1.1-L1.6; ModeRecords carry sources of every rank (never truncated to l <= 2 on a non-FLRW background, AP-F6); tilt enters only through the extinction nu gamma (1 - v.e) and the boosted source; the observer map D^4 is applied once at the end; the ray and adjoint evaluators must agree (LOS-HQ).
- Fixed-method controls inherited from R166 (contract section 16 item 2): `Rodas5p::solve`, `solve_method` with one declared method per run, `solve_sparse` with a declared pattern, `Dopri5Ensemble` and `Solution::at`, through the adapter of task V0.1 behind the cargo feature `vigilode` (tag `v0.3.0-exp.1`, commit `63012de3`, PROVISIONAL until QUESTIONS Q15). These are the fixed-method controls. Under FBC 2.0.0 section 19, same-equation routing is eligible only after the controller passes its applicable qualification rows. VG2 rejects unqualified automatic routes; `low_rank_endpoint` is not used. The VigilODE repository is read only; adding the optional `vigilode` dependency line to `_rustcore/Cargo.toml` in V0.1 is allowed, the rec/rei pins stay untouched.
- R166 CPU only (user decision of 2026-12-02 19:06 KST): no GPU backend. Performance comes from classical optimization (structure-of-arrays layout, SIMD over cells or directions, cache tiling, kernel fusion, threads) and from route choices recorded per run.

---

### Task X0.1: Baseline receipt

**Milestone:** M0 · **Depends:** none · **Tier:** standard · **Reviewers:** task reviewer

**Files:**
- Create: `research/r162_full_boltzmann_completion/RESULTS/M0_baseline.json`
- Create: `research/r162_full_boltzmann_completion/RESULTS/M0_baseline.md`
- Create: `research/r162_full_boltzmann_completion/RESULTS/logs/M0_*.log`

**Interfaces:**
- Produces: the baseline test counts, timings and R161 diagnostic outputs every later gate compares against.

- [ ] Record HEAD, `rustc -V`, `cargo -V`, `python -V`, CPU model, physical and logical cores, RAM.
- [ ] Ensure `rust/bass_integrated` is in the checkout (`git sparse-checkout add rust/bass_integrated` in a sparse checkout).
- [ ] From `_rustcore`, run `cargo test --release --locked`; record suites, passed, failed, ignored and wall time. R161 C9 recorded 42 suites, 358 passed, 0 failed, 12 ignored; explain any difference.
- [ ] Build and install the Python extension as in `bootstrap.sh`, run `python -m pytest -q`, record counts and wall time.
- [ ] Run the R161 diagnostics with `-- --ignored --nocapture`: `kinetic::qevolve::tests::debug_bp1_q`, `perturb::background::tests::debug_bp1_h`, `perturb::background::tests::debug_hq_fixture`, `perturb::background::tests::debug_hq_vii0`, `perturb::mode::tests::debug_imex_modes`; save each output to `RESULTS/logs/M0_<name>.log`.
- [ ] Write `M0_baseline.json` with keys `head`, `env`, `cargo` (`suites`, `passed`, `failed`, `ignored`, `seconds`), `pytest` (same keys), `diagnostics` (name to log path).
- [ ] If a test fails, record it in `M0_baseline.md` and in the ledger; tasks touching the failing module wait for a controller ruling.
- [ ] Commit `FBC X0.1: baseline receipt`.

**Acceptance:** SW1, REP3, NUM1

### Task X0.2: Contract registry loaders

**Milestone:** M0 · **Depends:** X0.1 · **Tier:** standard · **Reviewers:** task reviewer

**Files:**
- Create: `_rustcore/src/fullsky/mod.rs`
- Create: `_rustcore/src/fullsky/contract.rs`
- Modify: `_rustcore/src/lib.rs` (`pub mod fullsky;`)
- Modify (if the ruling adds it): `_rustcore/Cargo.toml`, `_rustcore/Cargo.lock` (`serde_json` under `[dev-dependencies]`)
- Create: `bianchi/full_contract.py`
- Create: `tests/test_fbc_contract.py`

**Interfaces:**
- Produces (Rust): `pub const CONTRACT_VERSION: &str = "2.0"` (major.minor; patch bumps from PROVISIONAL rulings do not touch code); `pub enum Status { Fixed, Provisional, Tbd }`; `pub struct Tolerance { pub key: String, pub status: Status, /* value */ }`; `Contract::load() -> Result<Contract, String>` reading `env!("CARGO_MANIFEST_DIR")/../docs/full-boltzmann-contract.json` (test-time only); `Contract::tolerance(&self, key: &str) -> Result<&Tolerance, String>`; `Tolerance::scalar(&self) -> Result<f64, String>` (error for TBD or non-scalar values).
- Produces (Python): `bianchi.full_contract.CONTRACT_VERSION = "2.0"`, `load(path=None) -> dict`, `tolerance(key) -> dict`, `scalar(key) -> float`, `class ContractTBD(Exception)` raised for TBD keys.

- [ ] Write failing tests: Rust `fullsky::contract::tests::fbc_contract_loads_and_matches_version` (schema `bass.full_boltzmann_contract/v1`, the JSON version starts with `CONTRACT_VERSION` followed by a dot, every tolerance has a status in {FIXED, PROVISIONAL, TBD} and a `quantity`, FIXED and PROVISIONAL have non-null values, TBD has a null value); Python `tests/test_fbc_contract.py::test_schema_version_status`, `::test_tbd_raises`, `::test_fixed_values` (SCI1 = 1e-3, SCI9 = 1e-8, XB1 `strong_shear_nu2` = [1e-7, 1e-9, 1e-7, 1e-9]).
- [ ] Verify they fail because the modules do not exist.
- [ ] Implement both loaders. Record a ruling if `serde_json` is added.
- [ ] Verify they pass; run the full Rust suite and pytest.
- [ ] Commit `FBC X0.2: contract registry loaders`.

**RKTE–BHIF integration:** Use major.minor 2.0 with JSON 2.0.0. Preserve structured tolerances; TBD never passes as a number.

**Acceptance:** SW2, ADP4

### Task X0.3: Traceability check and family lint

**Milestone:** M0 · **Depends:** X0.2 · **Tier:** standard · **Reviewers:** task reviewer

**Files:**
- Create: `scripts/fbc_trace.py`
- Create: `scripts/fbc_trace_allow.txt`
- Create: `tests/test_fbc_traceability.py`

**Interfaces:**
- Produces: `python scripts/fbc_trace.py` exits 0 when every check holds and prints each violation otherwise.

- [ ] Write failing tests on small fixture files in a temporary directory, one per check, showing detection: (1) every row ID of `research/r162_full_boltzmann_completion/VALIDATION_MATRIX.md` is a tolerance key, a prefix of keys (`SCI3` for `SCI3-init`), or listed in `structural_rows`, and every tolerance key's base ID is a matrix row; (2) every `### Task` of the plan has an `**Acceptance:**` line citing at least one matrix ID, and every matrix ID is cited by at least one task; (3) every matrix row with Status EXISTS names a test that resolves (`fn <name>` in the Rust module file, `def <name>` in the Python file); (4) every source occurrence of `FBC TBD <key>` names a key whose status is TBD; (5) the family lint: outside `#[cfg(test)]` modules and comments, the files `_rustcore/src/perturb/{background,mode,algebra,los,covariance,sector,basis,qmode}.rs`, `_rustcore/src/kinetic/{qevolve,qsky}.rs` and `_rustcore/src/fullsky/*.rs` except `coverage.rs` contain no family-name string literal (Bianchi type names such as `"IX"`, `"VII0"`, `"VIIh"`), with allowlist entries in `scripts/fbc_trace_allow.txt`.
- [ ] Implement `scripts/fbc_trace.py`; run it on the repository; files that do not exist yet are skipped by the lint and reported as absent.
- [ ] Commit `FBC X0.3: traceability check and family lint`.

**RKTE–BHIF integration:** Run the bounded existing utility `python scripts/check_rkte_fbc_contract.py`. It checks data links and graph structure, not the full planned family lint or all scientific rows.

**Acceptance:** SW3, SW5, ADP1

### Task X1.1: Coverage table with fail-closed checks

**Milestone:** M0 · **Depends:** X0.2 · **Tier:** standard · **Reviewers:** task reviewer

**Files:**
- Create: `_rustcore/src/fullsky/coverage.rs`
- Modify: `_rustcore/src/fullsky/mod.rs`

**Interfaces:**
- Produces: `pub enum Sector { Background, MeanSky, Perturbation, Covariance }`; `pub enum Solver { H, Q }`; `pub enum CoverageStatus { Supported, Guarded, Partial, NotImplemented, UnsupportedFailClosed }`; `pub fn status(sector, solver, class: &Classification, tilt: bool, mode_b: bool) -> CoverageStatus`; `pub fn require(...) -> Result<CoverageStatus, String>` (error for Partial, NotImplemented and UnsupportedFailClosed; Guarded requires its domain/indicator predicate; errors name the cell, reason and task in `until`).
- Consumes: `geom::group::BianchiGroup::classify`.

- [ ] Write failing test `fullsky::coverage::tests::fbc_coverage_matches_contract_rows`: for each JSON `coverage` row and each family in it, `status(...)` equals the row status.
- [ ] Write failing test `fbc_coverage_require_fails_closed` for PARTIAL, NOT_IMPLEMENTED, UNSUPPORTED_FAIL_CLOSED and a GUARDED cell with a failing predicate (message contains the cell and `until` task).
- [ ] Implement; verify; commit `FBC X1.1: coverage table and fail-closed checks`.

**RKTE–BHIF integration:** PARTIAL is diagnostic-only. GUARDED requires its actual predicate and evidence; test a missing indicator as non-admission.

**Acceptance:** SW4

### Task X1.2: Problem, product and run skeleton

**Milestone:** M0 · **Depends:** X1.1 · **Tier:** standard · **Reviewers:** task reviewer

**Files:**
- Create: `_rustcore/src/fullsky/problem.rs`, `_rustcore/src/fullsky/product.rs`, `_rustcore/src/fullsky/run.rs`
- Create: `_rustcore/examples/fbc_run.rs`
- Create: `tests/golden/fbc_npy_golden.npy` (written by numpy) and `tests/test_fbc_product.py`
- Modify: `_rustcore/src/fullsky/mod.rs`

**Interfaces:**
- Produces: `Problem` (fields per spec section 4.1; JSON input), `Product { provenance, background_summary, mean_sky, covariance, cl, mask, diagnostics }`, `Product::write(dir)` producing `product.json` and `.npy` arrays (NPY v1.0, `<c16` complex, `<f8` float, `|b1` bool), `run(&Problem) -> Result<Product, String>` (a diagnostic driver may exercise the historical H paths; admitted Product construction still requires X1.1 and all indicator evidence; Q returns the coverage error until X5.1), example `fbc_run PROBLEM.json OUT_DIR`.
- Provenance fields: `git_sha` (runtime `git rev-parse HEAD`, `"unknown"` flagged when unavailable), `contract_version`, `problem_hash` (FNV-1a 64 of the canonical problem JSON), `ionization_sha256`, `rec_rev`, `rei_rev`, `tolerance_keys`, `coverage`.

- [ ] Write failing tests: Rust `fullsky::product::tests::fbc_npy_writer_matches_numpy_golden` (byte equality with `tests/golden/fbc_npy_golden.npy` for the same array); `fullsky::run::tests::fbc_run_flrw_and_bianchi_i_mean_sky` (FLRW gives a_lm = 0 for l >= 2 to 1e-14; Bianchi I equals `perturb::los::mean_sky` called directly, bitwise); Python `tests/test_fbc_product.py::test_npy_golden_roundtrip`.
- [ ] Implement; record rulings for any dependency added (serde, sha2).
- [ ] Commit `FBC X1.2: problem, product and run skeleton`.

**RKTE–BHIF integration:** Separate development diagnostics from admitted products. Record clock, screen/Doppler weight, source scope and error-evidence kind.

**Acceptance:** SW7, REP2

### Task X2.1: Shared constraint-satisfying initial data

**Milestone:** M0 · **Depends:** X1.2 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator

**Files:**
- Create: `_rustcore/src/fullsky/initial.rs`
- Modify: `_rustcore/src/perturb/background.rs` (constructor from `InitialData`, no change to existing constructors)
- Modify: `_rustcore/src/kinetic/qevolve.rs` (`QState::from_initial(&InitialData, &SphereGrid, ...)`)

**Interfaces:**
- Produces: `pub struct FreeData { shear: T3, n: T3, a: [f64; 3], species: SpeciesFractions, z_ini: f64, tilt: Option<TiltData> }`; `pub struct InitialData { ... gauss: f64, codazzi: f64 }`; `pub fn resolve(free: &FreeData, cosmology: &Cosmology) -> Result<InitialData, String>`.
- Consumes: `homogeneous_sky::initial::InitialSpec::resolve` where it applies (read-only reuse).

- [ ] Write failing tests over the eleven families with the `53f77b5d` mean-sky data (s = 1e-4, n = a = 3e-6, z_ini = 1e6) and a strong case (s = 0.25): Gauss and Codazzi residuals within SCI3-init; the H background built from `InitialData` and the Q state from the same data agree bitwise in Sigma, N, A and ln H at eta_ini; fail-closed messages for a Jacobi violation and for untilted class B data carrying a Codazzi flux.
- [ ] Implement; verify; commit `FBC X2.1: shared constraint-satisfying initial data`.

**Acceptance:** SCI3, SW4

### Task X3.1: Ionization provenance and expansion handshake

**Milestone:** M0 · **Depends:** X2.1 · **Tier:** standard · **Reviewers:** task reviewer, scientific validator

**Files:**
- Modify: `_rustcore/src/perturb/background.rs` (`IonizationTable` provenance: source id, SHA-256, kind `BassBackground`, `FlrwControl` or `Toy`; existing constructors keep their numbers bitwise)
- Create: `_rustcore/src/fullsky/ionization.rs`
- Create: `research/r162_full_boltzmann_completion/RESULTS/X3.1_ionization.md`

**Interfaces:**
- Produces: `handshake(table, background) -> Result<HandshakeReport, String>` (largest relative deviation of the table's stored H(eta) from the background over the visibility windows; FlrwControl tables pass with the control label). No `compute` here: rec_bianchi and rei_bianchi own the computation (user decision Q7; X3.2 defines the exchange).

- [ ] Write failing tests: provenance round trip; the handshake rejects a BassBackground table whose stored H(eta) is perturbed by 1e-3; FlrwControl tables carry the label into the product; legacy tables keep their numbers bitwise.
- [ ] Record in `X3.1_ionization.md` which background quantities the REC/REI side needs (input to X3.2) and keep FlrwControl as the labelled default until X3.3 closes.
- [ ] Commit `FBC X3.1: ionization provenance and expansion handshake`.

**Acceptance:** SCI17, REP2, SW4

### Task X3.2: Ionization exchange with rec_bianchi and rei_bianchi

**Milestone:** M0 · **Depends:** X3.1 · **Tier:** standard · **Reviewers:** task reviewer, scientific validator

**Files:**
- Create: `docs/schemas/bass_background_history_v1.json`, `docs/schemas/bass_ionization_table_v1.json`
- Modify: `_rustcore/src/fullsky/ionization.rs` (export and import)
- Create: `research/r162_full_boltzmann_completion/RESULTS/X3.2_handoff_rec_bianchi.md`, `research/r162_full_boltzmann_completion/RESULTS/X3.2_handoff_rei_bianchi.md`

**Interfaces:**
- Produces: `export_history(background, path) -> Result<String, String>` (returns the SHA-256 of the written history); `import_table(path, history_sha256) -> Result<IonizationTable, String>`.

- [ ] Write failing tests: schema round trip of both files; `import_table` rejects a table whose provenance SHA-256 differs from the history it claims, or that lacks provenance, with an error naming the field (SW4); the FlrwControl path is unchanged.
- [ ] Fields follow spec D18: the history carries eta, z, H, Sigma_ab, N_ab, A_a, the Omega of every species, the photon temperature, the photon anisotropy needed by the directional Sobolev escape and the baryon tilt; the table carries x_e, T_b, helium fractions and provenance.
- [ ] The two handoff notes state, for the owners of rec_bianchi and rei_bianchi, the schemas, the loop of SCI17 and SCI19 and the acceptance they need to meet. Native REC/REI workers implement their own sides under the current co-development plan; BASS remains the controller and history consumer.
- [ ] Commit `FBC X3.2: ionization exchange schemas and handoffs`.

**Acceptance:** SCI17, REP2, SW4

### Task Q1.1: Q Mode A IMEX in Python

**Milestone:** M1 · **Depends:** X0.2 · **Tier:** standard · **Reviewers:** task reviewer, numerical validator

**Files:**
- Modify: `_rustcore/src/bindings.rs` (new pyfunction `q_evolve_imex`)
- Modify: `bianchi/q/adaptive.py` (`evolve(..., integrator="imex" | "strang")`)
- Create: `tests/test_fbc_q1_imex_binding.py`

**Interfaces:**
- Produces: `q_evolve_imex(state, tau0, tau1, nu_spec, kernel, tableau, rtol, atol, h_init) -> (state, stats)` with `nu_spec` one of `("const", nu)`, `("power", nu0, p)` meaning nu0 exp(-p tau), `("sched", taus, values, h_anchor)` with the `Config.nu_sched`/`h_anchor` semantics; `bianchi.q.adaptive.evolve(..., integrator="imex")` default for Mode A with rest electrons; `integrator="imex"` with Mode B or moving electrons raises `ValueError` naming the coverage row; `"strang"` keeps the existing behaviour.
- Consumes: `kinetic::qevolve::QState::evolve_imex` (R161 C3).

- [ ] Write failing tests: parity (Python `evolve(integrator="imex")` equals the direct Rust call bitwise for one fixture); B-P1 through Python at nu_0 in {2, 1e3, 1e5} within SCI1; the P1 reference (unpolarized V = -3.469734e-1 at nu_0 = 1e2, three e-folds, s_0 = 0.02) within SCI2, plus nu_0 in {2, 1e3, 1e5} against the native Rust reference cross-checked against the frozen R161 `p1_reference.py` values; `integrator="strang"` bitwise equal to the pre-change output (SW6).
- [ ] Implement; rebuild the wheel; run the tests, the full Rust suite and pytest.
- [ ] Commit `FBC Q1.1: Q Mode A IMEX in Python`.

**Acceptance:** SW8, SW6, SCI1, SCI2

### Task H1.1: H background matrix and truncation indicator

**Milestone:** M1 · **Depends:** X2.1 · **Tier:** standard · **Reviewers:** task reviewer, numerical validator

**Files:**
- Modify: `_rustcore/src/perturb/background.rs` (indicator I_H per stored point, `Background::truncation_indicator()`; report-only)
- Modify: `_rustcore/src/perturb/mode.rs` (I_H field in `ModeDiagnostics`, report-only)
- Create: `_rustcore/tests/fbc_h_background_matrix.rs`
- Create: `research/r162_full_boltzmann_completion/RESULTS/M1_H_background.{json,md}`

**Interfaces:**
- Produces: I_H as defined in spec section 5 (top two multipoles over l >= 1, per species and Stokes component, maximum over the run).

- [ ] Write failing tests: I_H = 1 for power only in the top two multipoles, 0 for an isotropic field; I_H decreases from lmax = 4 to 8 to 12 for the Bianchi I strong-shear case (s_0 = 0.25, nu_0 = 0).
- [ ] Implement I_H.
- [ ] Add `debug_fbc_h_background_matrix` (ignored) over the eleven families (X2.1 data) x species {photons; photons + neutrinos; full} x nu_0 in {0, 2, 1e3} (prescribed rates through `Collisions::rate_law`) x lmax in {4, 8, 12, 16}: Gauss and Codazzi residuals, I_H, convergence of Sigma, Omega_gamma, Pi and ln H with lmax, observed rates; write `M1_H_background.json`.
- [ ] Ruling: set SCI3-bg PROVISIONAL from the matrix (3 x the largest residual at lmax = 16); add the asserting test `fbc_h_background_constraints_propagate` over a fast subset.
- [ ] Commit `FBC H1.1: H background matrix and truncation indicator`.

**RKTE–BHIF integration:** I_H is sampled angular power. Keep the accepted negative-carrier regression separate from carrier-3/4 historical results.

**Acceptance:** SCI3, NUM2, NUM7, IND-H

### Task H1.2: H closure policy on non-FLRW backgrounds

**Milestone:** M1 · **Depends:** H1.1 · **Tier:** standard · **Reviewers:** task reviewer, numerical validator

**Files:**
- Modify (only if the ruling changes a non-FLRW default): `_rustcore/src/perturb/mode.rs`, `_rustcore/src/perturb/background.rs`
- Create: `research/r162_full_boltzmann_completion/RESULTS/M1_H_closure.{json,md}`

- [ ] Inventory every truncation-boundary treatment in H (background top multipole, `ModeSettings::closure` MB95 absorbing form) in `M1_H_closure.md`.
- [ ] Measure, for Bianchi I strong shear, VII0, IX and VIIh fixtures, closure on and off at lmax in {8, 12, 16, 24}, background and modes at k in {1e-3, 1e-2, 5e-2}/Mpc; the closure effect must shrink with lmax; record rates.
- [ ] Ruling (D13): non-FLRW default = the variant meeting NUM2 with fewer multipoles. The switch criterion is a Lie-data predicate (vanishing Sigma, N and A), never a family name; FLRW defaults stay bitwise unchanged.
- [ ] Write the asserting test `fbc_h_closure_effect_vanishes_with_lmax`; commit `FBC H1.2: H closure policy`.

**RKTE–BHIF integration:** Angular I_H uses IND-H; bipolar I_L uses IND-L. Norm conservation alone is not retained-field accuracy.

**Acceptance:** NUM2, SW6, ADP2, IND-HQ, IND-GOAL

### Task Q2.1: Residual-curvature transport in the explicit right-hand side

**Milestone:** M1 · **Depends:** Q1.1 · **Tier:** most capable · **Reviewers:** task reviewer, numerical validator, scientific validator

**Files:**
- Modify: `_rustcore/src/kinetic/qevolve.rs` (`QImex::explicit` gains the residual transport; option `Residual::{Explicit, RemapSegments { seg }}`, `Explicit` default for new callers)
- Create: `research/r162_full_boltzmann_completion/RESULTS/M1_Q_residual.{json,md}`

- [ ] Write the derivation note in `M1_Q_residual.md`: the residual direction flow on the grid, the advection term of ln G including the solid-angle weight terms of the remap, the differentiation operator (spectral through the grid SHT, or finite differences of at least the Q interpolation order), and the discrete photon-number budget.
- [ ] Write failing tests: VII0 (`Sigma = diag(0, 0.1, -0.1)`, `N = diag(0, 0.3, 0.3)`) with `Explicit`: the H-Q difference falls with the grid alone (n in {16, 24, 32}); the transport conserves photon number to a level that falls with resolution; Bianchi I (no residual) unchanged bitwise.
- [ ] Implement; keep `RemapSegments` as the control so that `hierarchy_and_full_boltzmann_agree_on_homogeneous_backgrounds` runs unchanged.
- [ ] Ruling: set the XB2 target PROVISIONAL from the measured difference at L = 16, n = 32 (proposal 1e-6).
- [ ] Commit `FBC Q2.1: Q residual transport in the explicit right-hand side`.

**Acceptance:** XB2, NUM3, SW6

### Task Q3.1: Polarized Q Mode A on IMEX

**Milestone:** M1 · **Depends:** Q2.1 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator

**Files:**
- Create or modify (ruling): `_rustcore/src/kinetic/qpol.rs` or `_rustcore/src/kinetic/qevolve.rs`
- Modify: `_rustcore/src/bindings.rs`, `bianchi/q/adaptive.py`
- Create: `tests/test_fbc_q3_polarized.py`

**Interfaces:**
- Produces: a polarized Mode A state (transverse coherency tensor per grid direction), the polarized Thomson kernel solved implicitly (Woodbury on its rank), screen-basis transport under the direction flow, and a Stokes extraction helper for X5.1.
- Consumes: `bianchi/q/polarization.py` as the parity oracle.

- [ ] Write failing tests: collision parity with `bianchi.q.polarization.collide` on random grid states within 1e-12 relative; screen transport parity with `screen_vector_rate` and `tensor_rate` on a collisionless Bianchi I run within 1e-10; polarized B-P1 with f2 = 3/4 within SCI1; zero initial polarization with the unpolarized kernel reproduces the Q2.1 path within 1e-14.
- [ ] Implement; commit `FBC Q3.1: polarized Q Mode A on IMEX`.

**RKTE–BHIF integration:** Test second and fourth collision-quadrature moments; the helicity bridge uses independent complex amplitudes and nonzero U.

**Acceptance:** SCI1, SCI10, SW8

### Task Q4.1: Q species in Rust

**Milestone:** M1 · **Depends:** Q3.1 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator

**Files:**
- Create: `_rustcore/src/kinetic/qspecies.rs`
- Modify: `_rustcore/src/kinetic/qevolve.rs` (neutrino grid field, baryon and CDM densities, Lambda; Einstein closure with the total stress)
- Modify: `_rustcore/src/bindings.rs`, `bianchi/q/adaptive.py`

- [ ] Write failing tests: parity with `bianchi/q/species.py::total_sources` on fixtures within 1e-12; Gauss and Codazzi propagation within SCI3-bg; FLRW ln H(eta) equals the H background within 1e-9; collisionless neutrino stress in Bianchi I against H's `hierarchy_nu` (recorded for X4.1).
- [ ] Implement; commit `FBC Q4.1: Q species in Rust`.

**Acceptance:** SCI3, SW8

### Task X4.1: H-Q background matrix, untilted

**Milestone:** M1 · **Depends:** H1.2, Q4.1 · **Tier:** standard · **Reviewers:** task reviewer, numerical validator, scientific validator

**Files:**
- Create: `_rustcore/src/fullsky/cross.rs`
- Create: `_rustcore/tests/fbc_hq_background.rs`
- Create: `research/r162_full_boltzmann_completion/RESULTS/M1_HQ_background.{json,md}`
- Modify: `docs/full-boltzmann-contract.json` (XB3, IND-H to PROVISIONAL by ruling; patch version bump)

**Interfaces:**
- Produces: `cross::hq_background(problem, h_controls, q_controls) -> Diff` on X2.1 initial data with species and polarization; the R161 fixture `hq_fixture_general` and its test stay untouched.

- [ ] Matrix (ignored diagnostic `debug_fbc_hq_background_matrix`): eleven families, including non-diagonal shear (Bianchi I, VII0 and IX fixtures rotated by a fixed SO(3) rotation, checking rotation covariance), nu_0 in {0, 2, 1e3, 1e5}, polarization on; H at lmax in {8, 12, 16}, Q at n in {16, 24, 32}; differences in Sigma, Omega_gamma, Omega_nu, Pi, ln H; refinement error of each family from successive differences.
- [ ] Ruling: XB3 = 3 x max(H error, Q error) at lmax = 16, n = 32, per quantity; recorded PROVISIONAL with the evidence path.
- [ ] Asserting test `fbc_hq_background_matrix_fast` (FLRW, I, II, VII0, IX, V, VIIh at contract resolution, nu_0 in {2, 1e3}) within XB3; the R161 thresholds XB1 and XB2 keep passing.
- [ ] XNP1: one strong-anisotropy case (the PLAN-Q I2b mixmaster-wall setup or Bianchi IX with s_0 = 0.5): wherever H and Q differ beyond XB3, I_H exceeds IND-H; set IND-H PROVISIONAL from the NUM7 calibration on the matrix.
- [ ] Commit `FBC X4.1: H-Q background matrix, untilted`.

**Acceptance:** XB1, XB2, XB3, XNP1, NUM7, SCI9, IND-H

### Task X5.1: Mean sky in both families

**Milestone:** M1 · **Depends:** X4.1 · **Tier:** standard · **Reviewers:** task reviewer, scientific validator

**Files:**
- Create: `_rustcore/src/kinetic/qsky.rs`
- Modify: `_rustcore/src/fullsky/run.rs` (MeanSky for Q)
- Modify: `_rustcore/examples/bianchi_mean_sky.rs` (`--solver H|Q`; default output unchanged)
- Create: `research/r162_full_boltzmann_completion/RESULTS/M1_mean_sky.{json,md}`

**Interfaces:**
- Produces: `qsky::observed_alm(state, grid, lmax) -> [Vec<C64>; 3]` (T, E, B at the observation event, `spin_sht::index` order) with the band-limit report I_Q.

- [ ] Write failing tests: isotropic grid gives a_lm = 0 for l >= 1 within 1e-14; a pure Y_2m pattern and a pure spin-2 E pattern are recovered within 1e-12; collisionless Bianchi I Q mean sky against `homogeneous_sky` `Field::Rays` within XB5 (SCI6 for the exact characteristics); H against Q for the eleven families at the `53f77b5d` data and at ten times that anisotropy within XS1.
- [ ] Rulings: XB5 and XS1 PROVISIONAL from refinement errors.
- [ ] Upgrade the coverage row mean_sky/Q/untilted to SUPPORTED in the same commit.
- [ ] Commit `FBC X5.1: Q mean sky and H-Q mean-sky agreement`.

**Acceptance:** XS1, XB5, SCI6, SCI10, SW7

### Task H2.1: Tilted fluids and Codazzi balance

**Milestone:** M2 · **Depends:** X4.1 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator

**Files:**
- Create: `_rustcore/src/perturb/fluids.rs` (single owner of tilted baryon and CDM dynamics, used by H and later by Q)
- Modify: `_rustcore/src/perturb/background.rs`, `_rustcore/src/fullsky/initial.rs`
- Create: `research/r162_full_boltzmann_completion/RESULTS/M2_tilt_equations.md`

- [ ] Read `PLAN-H5-tilted.md` section 0 and `bianchi/matter/tilted_moments.py`, `tilted_terms.py`; write the equations being ported with source references in `M2_tilt_equations.md`; record which variable the initial-data solver determines (tilt from shear, or shear from tilt) as a ruling.
- [ ] Write failing tests: fluid momentum evolution against the native Rust H5 oracle cross-checked against archived Python values on class B fixtures (rest electrons, collisionless photons) within a tolerance set PROVISIONAL from the oracle's own precision; Codazzi propagation within SCI3-bg; untilted problems bitwise unchanged; tilted problems no longer stop at the Codazzi check; FLRW with zero tilt unchanged.
- [ ] Implement; keep the Codazzi fail-closed check for problems declared untilted.
- [ ] Commit `FBC H2.1: tilted fluids and Codazzi balance`.

**Acceptance:** SCI13, SCI3, SW6

### Task H2.2: Moving-electron Thomson in the H hierarchy

**Milestone:** M2 · **Depends:** H2.1 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator, numerical validator

**Files:**
- Modify: `_rustcore/src/perturb/background.rs`, `_rustcore/src/kinetic/lie_hierarchy.rs`
- Create: `research/r162_full_boltzmann_completion/RESULTS/M2_h_boost.md`

- [ ] Derive in `M2_h_boost.md` the moment-basis matrix of the exact boosted Thomson kernel (the PLAN-H5d boosted-quadrature route) and its truncation behaviour; the implicit stage solve stays closed form, or uses a dense solve per step whose residual is below 1e-3 rtol (ruling).
- [ ] Write failing tests: an electron-frame isotropic brightness boosted exactly (D^4) is a fixed point up to the I_H level; agreement with the exact Python Q7b kernel (`bianchi/q/electron*.py`) on tilted Bianchi I fixtures; v -> 0 reproduces the rest-electron path bitwise; the exact operator differs from its O(v) expansion by O(v^2).
- [ ] Implement; commit `FBC H2.2: moving-electron Thomson in the H hierarchy`.

**Acceptance:** SCI13, SCI1

### Task Q5.1: Q moving electrons on IMEX

**Milestone:** M2 · **Depends:** Q4.1, H2.1 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator

**Files:**
- Modify: `_rustcore/src/kinetic/qevolve.rs` (implicit solve with the boosted kernel for `v_b: Some`), `_rustcore/src/bindings.rs`, `bianchi/q/adaptive.py`
- Consumes: `perturb::fluids` (H2.1) for the tilted fluid dynamics

- [ ] Write failing tests: parity with the exact Strang-path kernel (`collide_mode_b` restricted to Mode A, or Python Q7b) at a fixed state within 1e-12; the electron-frame equilibrium is a fixed point within 1e-12; B-P1 in the electron frame within SCI1; `v_b: None` bitwise unchanged.
- [ ] Implement; commit `FBC Q5.1: Q moving electrons on IMEX`.

**Acceptance:** SCI13, SCI1, SW6

### Task X4.2: H-Q background matrix, tilted

**Milestone:** M2 · **Depends:** H2.2, Q5.1 · **Tier:** standard · **Reviewers:** task reviewer, numerical validator

**Files:**
- Modify: `_rustcore/src/fullsky/cross.rs`, `_rustcore/tests/fbc_hq_background.rs`
- Create: `research/r162_full_boltzmann_completion/RESULTS/M2_HQ_tilted.{json,md}`
- Modify: `docs/full-boltzmann-contract.json` (XB4 PROVISIONAL; coverage rows for tilted backgrounds)

- [ ] Repeat X4.1 for tilted class B (IV, V, VIh, VIIh) and tilted class A data; XB4 by the XB3 rule; XNP1 for one strongly tilted case.
- [ ] Upgrade the tilted background coverage rows in the same commit as passing XB4.
- [ ] Commit `FBC X4.2: H-Q background matrix, tilted`.

**Acceptance:** XB4, XNP1

### Task X5.2: Exact observer boost of the mean sky

**Milestone:** M2 · **Depends:** X5.1 · **Tier:** standard · **Reviewers:** task reviewer, scientific validator

**Files:**
- Create or move (single owner, ruling): `_rustcore/src/fullsky/boost.rs` (R160 D10 map shared by H and Q)
- Modify: `_rustcore/src/kinetic/qsky.rs`, `_rustcore/src/perturb/los.rs` (call the shared map)

- [ ] Write failing tests: a uniform sky boosted with beta = 1.23e-3 against the analytic D^4 series for l <= 8 within SCI14; the Stokes spin phase for a pure E pattern; H against Q boosted mean sky for a VIIh fixture within XS1; `boost = [0, 0, 0]` bitwise unchanged.
- [ ] Commit `FBC X5.2: exact observer boost of the mean sky`.

**RKTE–BHIF integration:** Naming conversion is distinct from the arrival antipode. Compare signed B/EB and state Doppler weight; d=1 and d=4 are different observables.

**Acceptance:** SCI14, XS1

### Task X5.3: Mean sky to l_max by exact characteristics

**Milestone:** M2 · **Depends:** X5.2, L1.1 (R166) · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator, numerical validator · **Gate:** theory (dossier VIII section 6, status D)

**Files:**
- Create: `_rustcore/src/fullsky/meansky_rays.rs`
- Modify: `_rustcore/src/fullsky/run.rs`, `_rustcore/src/fullsky/product.rs`

- [ ] Implement dossier VIII Proposition 6.1 per pixel: past characteristic, screen transport, the integral of kR - kappa D, and the gain from the nine-component rest-frame tensor M_{u,k}(s) supplied by the running family; start epoch in the opaque era with the e^{-tau} indicator; exact observer boost of X5.2 applied pointwise; spherical-harmonic transform to l_max.
- [ ] Write failing tests: Bianchi I free streaming reproduces T(e) = T_i / chi(e) (SCI6); agreement with the H and Q mean sky for l up to their native l (XS1); pixel agreement with the `homogeneous_sky` rays witness; convergence in N_side and in the ray-grid interpolation (NUM6).
- [ ] R166: build on the RayMap of Task L1.1 (single owner of the characteristics); `meansky_rays.rs` keeps the mean-sky gain, the start epoch and the transform.
- [ ] Commit `FBC X5.3: mean sky to l_max by exact characteristics`.

**Acceptance:** XS1, SCI6, NUM6

### Task X3.3: Self-consistent ionization from rec_bianchi and rei_bianchi

**Milestone:** M2 · **Depends:** X3.2, X4.1 (H2.1 for tilted backgrounds) · **Tier:** standard · **Reviewers:** task reviewer, scientific validator · **Gate:** external (tables from rec_bianchi and rei_bianchi in `bass.ionization_table/v1`)

**Files:**
- Create: `scripts/fbc_ionization_loop.py`, `research/r162_full_boltzmann_completion/RESULTS/M2_ionization_loop.{json,md}`

- [ ] Without tables from both external repositories, report BLOCKED (external) and keep FlrwControl as the labelled default.
- [ ] With them: iterate background, history, REC/REI table, background until SCI17 and SCI19 hold; record the iteration count per family; FLRW against the CAMB x_e table of R160 (difference reported, not asserted).
- [ ] Commit `FBC X3.3: self-consistent ionization loop`.

**Acceptance:** SCI17, SCI19, REP2

### Task X6.2: Shared perturbation sector

**Milestone:** M3 · **Depends:** X4.1 · **Tier:** most capable · **Reviewers:** task reviewer

**Files:**
- Create: `_rustcore/src/perturb/sector.rs`
- Modify: `_rustcore/src/perturb/mode.rs`, `_rustcore/src/perturb/mod.rs`
- Create: `_rustcore/tests/golden/fbc_sector_*.bin`

**Interfaces:**
- Produces: `SectorState { gamma: CT3, z: CT3, dc: C64, db: C64, vb: [C64; 3] }`; `RadiationMoments { drho: C64, dq: [C64; 3], dstress: CT3, momentum_transfer: [C64; 3] }`; `sector_rhs(point, label, state, moments, out)`, `project_constraints(...)`, `constraints(...)`. The H engine composes hierarchy, moments and sector.

- [ ] Before the refactor, write the goldens: `ModeRecord` and `ModeDiagnostics` for FLRW k = 0.01, Bianchi I strong shear k = 0.02 along (1, 2, 3)/sqrt(14), VII0 k = 0.01 and IX k = 0.05 (per Mpc), IMEX defaults and legacy Strang.
- [ ] Refactor; the test `fbc_sector_extraction_is_bit_identical` compares bitwise; an unavoidable reassociation is allowed up to 4 ulp per value with a ruling naming the expression.
- [ ] Full regression; commit `FBC X6.2: shared perturbation sector (no behaviour change)`.

**Acceptance:** SW6, SW1

### Task X6.1: Mode basis and guard enforcement

**Milestone:** M3 · **Depends:** X6.2 · **Tier:** standard · **Reviewers:** task reviewer, numerical validator

**Files:**
- Create: `_rustcore/src/perturb/basis.rs`
- Modify: `_rustcore/src/perturb/mode.rs`, `_rustcore/src/perturb/covariance.rs`, `_rustcore/src/fullsky/product.rs`
- Modify: `docs/full-boltzmann-contract.json` (IND-FS and IND-MASK PROVISIONAL by ruling; coverage rows)

**Interfaces:**
- Produces: `ModeBasis` (flat symbol wrapping `Engine::kappa` and `flat_symbol_ratio`; room for exact bases); covariance assembly calls the guard for every label, accounts excluded labels and emits a per-multipole mask from the FLRW control-variate share of the excluded k-range.

- [ ] Write failing tests: FLRW and Bianchi I never exclude a label; for an IX fixture, labels with r below IND-FS are excluded, low multipoles are masked, unmasked contributions are bitwise those of the unguarded assembly; the masked share of FLRW-equivalent power per multipole respects IND-MASK.
- [ ] Ruling: IND-FS from the E7 data (R160 Phase 8c) and a measurement of the momentum residual and antisymmetric Ricci against r (NUM7); IND-MASK from the FLRW share.
- [ ] Commit `FBC X6.1: mode basis and guard enforcement`.

**Acceptance:** SW4, NUM7, SCI3, IND-FS, IND-MASK

### Task H3.1: Mode cost and cubic background interpolation

**Milestone:** M3 · **Depends:** X6.2 · **Tier:** standard · **Reviewers:** task reviewer, numerical validator

**Files:**
- Modify: `_rustcore/src/perturb/mode.rs` (cubic Hermite background interpolation in the IMEX right-hand side; stage reuse; optional `rtol_outside_visibility`)
- Create: `research/r162_full_boltzmann_completion/RESULTS/M3_cost.{json,md}`

- [ ] Write failing tests: `kappa_zero_mode_is_the_homogeneous_shear_response` (R161 VT7 settings) below the SCI7 target (proposal 1e-5; PROVISIONAL from the measurement); `debug_imex_modes` accuracy no worse; FLRW V8 (l <= 30) within SCI11-low.
- [ ] Measure steps, right-hand-side evaluations and wall time against legacy Strang at equal accuracy (PERF1 regression ceiling 4.6; target by ruling); tolerance independence NUM4.
- [ ] Commit `FBC H3.1: mode cost and cubic background interpolation`.

**Acceptance:** SCI7, PERF1, NUM4, SCI11

### Task X9.0: PERF2 tracking from M3 on

**Milestone:** M3 · **Depends:** H3.1 · **Tier:** standard · **Reviewers:** task reviewer, numerical validator

**Files:**
- Create: `scripts/fbc_perf_track.py`, `research/r162_full_boltzmann_completion/RESULTS/perf_tracking.{json,md}`

- [ ] Measure the CAMB reference run once per host (SCI11-high settings, CAMB set_for_lmax at the product run's l_target, unlensed scalar C_l, same thread count as the product run).
- [ ] At every milestone gate from M3 on, measure the cost components of the current product and project the full-run ratio with the cost model of dossier VIII section 7.4; append a row (date, commit, host, threads, projected ratio per family).
- [ ] If the projection after M4 exceeds twice the PERF2 budget, the controller stops, reports the projection with the CPU levers (layout, SIMD, cache tiling, kernel fusion, threads, the route review of V2.1) and asks the user whether to relax PERF2 or the scope. A GPU backend is out of scope (CPU only, contract section 16 item 3, spec D28; this replaces the former GPU question of D19).
- [ ] Commit `FBC X9.0: PERF2 tracking`.

**Acceptance:** PERF1, PERF2

### Task H3.2: Wave-aligned frame with azimuthal truncation for H modes

**Milestone:** M3 · **Depends:** H3.1, X6.1 · **Tier:** most capable · **Reviewers:** task reviewer, numerical validator, scientific validator

**Files:**
- Modify: `_rustcore/src/perturb/mode.rs`, `_rustcore/src/perturb/los.rs`

- [ ] Evolve each H mode hierarchy in the frame aligned with its wave covector (the frame rotation adds exact coupling terms within each l); keep |mu| <= mu_max with indicator I_mu (dossier VIII Proposition 7.5).
- [ ] Write failing tests: FLRW identical to H3.1 with mu = 0 only (SCI5); anisotropic Bianchi I converges in mu_max (NUM2) and calibrates I_mu (IND-MU); the cost reduction is recorded for X9.0 (PERF1).
- [ ] Commit `FBC H3.2: wave-aligned frame with azimuthal truncation`.

**RKTE–BHIF integration:** Keep the connection of a moving wave frame; test a nonzero rotation rate, not only a static rotation.

**Acceptance:** SCI5, NUM2, IND-MU, PERF1

### Task H4.1: E6 gauge-safe sources on an anisotropic background brightness

**Milestone:** M3 · **Depends:** X6.2 (soft: L1.3, R166) · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator · **Gate:** theory (dossier VIII section 4: D; the transverse-sector bound is O and the pure-gauge test VT9 decides it)

**Files:**
- Modify: `_rustcore/src/perturb/los.rs` (source assembly), `_rustcore/src/perturb/mode.rs` (records the sources need)
- Read: dossier VIII section 4 (`research/r162_full_boltzmann_completion/theory/volume_VIII.tex`), `research/r160_cloud_perturbed_lie_sky/THEORY.md` Phase 8c (E6), `research/r161_cloud_approxfree_dual/THEORY.md` T6

- [ ] The derivation is dossier VIII section 4 (R162): G_t and G_v of Proposition 4.2, the spin-harmonic boost kernel of Proposition 4.1, the collision covariance of Proposition 4.3 and the rearranged line of sight of Proposition 4.4 (form S_N term by term from N-frame variables; never subtract numerically). Only if a step there does not match the engine variables, report NEEDS_CONTEXT; the controller writes `RESULTS/H4.1_to_research.md` (what is needed: G_t, G_v in the engine variables, the integrated-by-parts form of -4 (J_bg(e) - J0) Z_kk (khat.e)^2, the field redefinition) and continues with independent tasks.
- [ ] With the derivation: write failing tests: the spatial-gauge audit and the separate-universe gauge test within SCI8; FLRW unchanged within SCI11-low; the strong-shear Bianchi I response compared with a perturbative-in-Sigma calculation (recorded); XM2 after Q7.5.
- [ ] R166: write the E6 sources of every rank into ModeRecord v2 (Task L1.3) once it lands; on a non-FLRW background a source truncated to l <= 2 is an AP-F6 violation (dossier XII section 5, row LOS-ALLRANK).
- [ ] Implement; commit `FBC H4.1: E6 gauge-safe sources`.

**RKTE–BHIF integration:** A spatial-gauge cancellation does not close general temporal E6. Preserve all-rank sources and the initial polarized boundary.

**Acceptance:** SCI8, SCI11, XM2

### Task H4.2: Polarized moving-electron term on an anisotropic background

**Milestone:** M3 · **Depends:** H4.1, Q3.1 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator

**Files:**
- Modify: `_rustcore/src/perturb/mode.rs` (collision term), `_rustcore/src/perturb/los.rs` (source)
- Modify: `docs/full-boltzmann-contract.json` (retire AP-T9 when the test passes)

- [ ] Use dossier VIII Proposition 5.1: delta C_v[F] = kappa{[S, K^(k)_v] + (v.e)(1 - S)} F with the spin-harmonic kernel of Proposition 4.1 (numerically checked against the exact boosted operator there).
- [ ] Write failing tests: FLRW bitwise unchanged (isotropic J_bg); Bianchi I: the linearized term against a finite difference of the exact kernel (Q3.1, Q5.1) at small dv within 1e-8 relative; total momentum transfer consistent with the drag (SCI4).
- [ ] Commit `FBC H4.2: polarized moving-electron term`.

**RKTE–BHIF integration:** Check individual physical exchange legs and their sum; a balanced duplicated pair can pass total-only conservation.

**Acceptance:** SCI4, XM1

### Task Q7.1: Q-perturbation transport

**Milestone:** M3 · **Depends:** X6.2, Q3.1 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator, numerical validator

**Files:**
- Create: `_rustcore/src/perturb/qmode.rs`
- Modify: `_rustcore/src/perturb/mod.rs`

**Interfaces:**
- Produces: `QModeEngine::new(background_q, grid, settings)`, state per label (sector state plus grid fields), explicit right-hand side with the background transport generator on dJ, streaming -(i kappa.e + A.e) dJ, and L[dLie] J_bg with the grid gradient of J_bg; I_Q tracking.

- [ ] Write failing tests: FLRW collisionless, gravity-free free streaming against dJ0(e) exp(-i kappa.e delta eta) within SCI12; Bianchi I collisionless with dLie = 0 against the H hierarchy synthesized on the grid at high lmax, k = 1e-3/Mpc (recorded for XM1); L[dLie] J_bg for isotropic J_bg equals -4 Z:ee J0 within 1e-13.
- [ ] Implement with the IMEX core and a zero implicit part.
- [ ] Commit `FBC Q7.1: Q-perturbation transport`.

**Acceptance:** SCI12, NUM3

### Task Q7.2: Gravity, matter and Thomson in the Q-perturbation engine

**Milestone:** M3 · **Depends:** Q7.1, X6.1 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator, numerical validator

**Files:**
- Modify: `_rustcore/src/perturb/qmode.rs`

**Interfaces:**
- Consumes: `perturb::sector` (X6.2), `perturb::basis` (X6.1), `Engine::initial_state` (R160 D7) synthesized on the grid.
- Produces: implicit nu (K - 1) dJ (Woodbury) and the closed-form drag block; explicit delta_b (K - 1)[J_bg] and D[J_bg; dv_b] from the exact kernel linearized at v = 0; radiation moments by grid quadrature into the sector.

- [ ] Write failing tests: FLRW superhorizon k = 1e-6/Mpc with the SCI15 thresholds; FLRW k in {1e-3, 5e-3}/Mpc: radiation moments and sector state against the H engine at common eta nodes (recorded for XM1); stiffness sweep nu_0 in {0, 2, 1e3, 1e5, 1e8} continuous with bounded steps (NUM5); collision conservation SCI4 on the grid; delta_b (K - 1)[J_bg] is exactly zero for isotropic J_bg.
- [ ] Commit `FBC Q7.2: gravity, matter and Thomson in the Q-perturbation engine`.

**RKTE–BHIF integration:** Use the mass-shell measure and each source/reservoir exchange once. Kernel conservation alone is not complete Einstein-source closure.

**Acceptance:** SCI15, SCI3, SCI4, NUM5, XM1

### Task Q7.3: Polarization and neutrinos in the Q-perturbation engine

**Milestone:** M3 · **Depends:** Q7.2 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator

**Files:**
- Modify: `_rustcore/src/perturb/qmode.rs`

- [ ] Write failing tests: FLRW scalar modes give B power within SCI10; E sources against H (recorded for XM1); neutrino anisotropic stress against H; the polarized velocity term against H4.2 when H4.2 has landed.
- [ ] Commit `FBC Q7.3: polarization and neutrinos in the Q-perturbation engine`.

**Acceptance:** SCI10, XM1

### Task Q7.4: Band-limit filter, indicator and k-domain

**Milestone:** M3 · **Depends:** Q7.3 · **Tier:** standard · **Reviewers:** task reviewer, numerical validator

**Files:**
- Modify: `_rustcore/src/perturb/qmode.rs`
- Modify: `docs/full-boltzmann-contract.json` (IND-Q PROVISIONAL by ruling)

**Interfaces:**
- Produces: an absorbing spectral filter above l_f (ruling: diagonal damping in harmonic space inside the implicit part, or an exponential filter per accepted step), `I_Q` tracking, fail-closed error above IND-Q, `qmode::k_domain(grid, background) -> f64`.

- [ ] Write failing tests: filtered fields at grid n against unfiltered fields at grid 2n agree within XM1 while I_Q stays below IND-Q (NUM7 calibration sets IND-Q); beyond the domain the engine returns an error naming I_Q and k; fields band-limited below l_f are unchanged within 1e-15.
- [ ] Commit `FBC Q7.4: band-limit filter, indicator and k-domain`.

**RKTE–BHIF integration:** A sampled top-band indicator and a flat source-free analytic bound are separate evidence types.

**Acceptance:** NUM7, SW4, IND-Q

### Task Q7.5: Q ModeRecord, line of sight and direct evolution

**Milestone:** M3 · **Depends:** Q7.4 (soft: L1.3, R166) · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator

**Files:**
- Modify: `_rustcore/src/perturb/qmode.rs`, `_rustcore/src/perturb/los.rs` (accept a Q record through the same interface)

**Interfaces:**
- Produces: `QModeEngine::record(...) -> ModeRecord` (fields `scatter`, `metric`, `ibp` with the H meanings, up to `source_lmax`, by SHT quadrature); `QModeEngine::observed(...)` the directly evolved dJ(n_obs) on exact background rays for labels in the direct domain.

- [ ] Write failing tests: projection of a band-limited synthetic grid field within 1e-13; `LineOfSight::respond` on a Q record against Q direct evolution for FLRW low k within SCI16; the same check for H through `direct_intensity` and `direct_stokes`; strong-shear Bianchi I Q direct evolution against the H line of sight (XM2; asserted once H4.1 lands).
- [ ] R166: the line of sight is the shared component of Task L1.3; this task fills the Q side of ModeRecord v2 (sources of every rank by SHT quadrature) and keeps the direct-evolution oracle.
- [ ] Commit `FBC Q7.5: Q ModeRecord, line of sight and direct evolution`.

**Acceptance:** SCI16, XM1, XM2

### Task X7.1: H-Q mode agreement matrix

**Milestone:** M3 · **Depends:** Q7.5, H3.1 · **Tier:** standard · **Reviewers:** task reviewer, numerical validator, scientific validator

**Files:**
- Modify: `_rustcore/src/fullsky/cross.rs`
- Create: `_rustcore/tests/fbc_hq_modes.rs`
- Create: `research/r162_full_boltzmann_completion/RESULTS/M3_HQ_modes.{json,md}`
- Modify: `docs/full-boltzmann-contract.json` (XM1 PROVISIONAL; coverage rows)

- [ ] Matrix: FLRW, I (s_0 in {0.05, 0.25}), VII0, IX (guarded), V; k in {1e-4, 3e-4, 1e-3, 3e-3}/Mpc inside k_Q; three directions; H lmax in {12, 16, 24}, Q n in {24, 32, 48}; `ModeRecord` fields over eta; refinement errors; XM1 = 3 x max refinement error.
- [ ] NUM8: move eta_ini one e-fold earlier for FLRW and Bianchi I and record the change of the sources.
- [ ] XNP1 for modes: differences beyond XM1 occur only where I_H exceeds IND-H.
- [ ] Upgrade perturbation/Q/untilted to SUPPORTED inside k_Q in the same commit.
- [ ] Commit `FBC X7.1: H-Q mode agreement matrix`.

**RKTE–BHIF integration:** I_HQ misses common-mode errors. Preserve independent source, gauge, collision-moment and external FLRW controls.

**Acceptance:** XM1, XNP1, NUM2, NUM3, NUM8, ADP2, IND-HQ, IND-GOAL

### Task H5.1: High-l FLRW validation against CAMB

**Milestone:** M4 · **Depends:** H3.1 · **Tier:** standard · **Reviewers:** task reviewer, numerical validator

**Files:**
- Create: `research/r162_full_boltzmann_completion/scripts/camb_reference.py` (CAMB settings recorded, cosmology identical, x_e table `research/r160_cloud_perturbed_lie_sky/RESULTS/camb_xe_tb.txt`)
- Create: `research/r162_full_boltzmann_completion/RESULTS/M4_flrw_cl.{json,md}`

- [ ] Reproduce R161 V8 (l <= 30) within SCI11-low with the R161 command (`R160_LMAX=20 R160_KMAX=0.05 R160_KLIN=1e-3 R160_NLOG=120 R160_DK=3.6e-5`, `debug_flrw_cl`).
- [ ] Run l_out = 60 with `R160_LOUT=60 R160_KMAX=0.1`, then extend to the declared l_target (contract section 15; 2500 as the reference setting) with k-grid and line-of-sight settings chosen by convergence (NUM6).
- [ ] Assert SCI11-high (FIXED: 1e-3 for TT, EE and normalized TE, l = 2-2000) against CAMB with AccuracyBoost 3 and lAccuracyBoost 3; report l = 2001 to l_target per band.
- [ ] Commit `FBC H5.1: high-l FLRW validation against CAMB`.

**Acceptance:** SCI11, NUM6

### Task H5.2: Anisotropic covariance product in H

**Milestone:** M4 · **Depends:** X6.1, H5.1 (H4.1 and H4.2 only for the anisotropic coverage upgrade) · **Tier:** most capable · **Reviewers:** task reviewer, numerical validator, scientific validator

**Files:**
- Modify: `_rustcore/src/perturb/covariance.rs` (guard masks; fixed reduction order under rayon), `_rustcore/src/fullsky/run.rs`, `_rustcore/src/fullsky/product.rs`
- Create: `research/r162_full_boltzmann_completion/RESULTS/M4_H_covariance.{json,md}`

- [ ] Write failing tests: FLRW block diagonal in (l, m) with C_l equal to `flrw_spectra` within NUM6; small-shear Bianchi I bipolar A^{2M}_{ll'} linear in the shear (SCI5); radial and hemisphere quadrature convergence (NUM6); two runs bitwise equal at the same thread count (REP1); the observer boost acting on the covariance against the O(beta) aberration kernel in FLRW (SCI14).
- [ ] Upgrade covariance/H/anisotropic rows to GUARDED in the same commit as passing rows, only if H4.1 has landed.
- [ ] Commit `FBC H5.2: anisotropic covariance product in H`.

**Acceptance:** NUM6, REP1, SCI5, SCI14, SW7, IND-MASK

### Task Q8.1: Q covariance product

**Milestone:** M4 · **Depends:** Q7.5, H5.2 · **Tier:** standard · **Reviewers:** task reviewer, numerical validator

**Files:**
- Modify: `_rustcore/src/fullsky/run.rs`, `_rustcore/src/fullsky/product.rs`

- [ ] Write failing tests: the Q covariance uses only labels inside k_Q and the guard; masks reflect both; FLRW C_l for l <= l_Q against the H result within NUM6; REP1.
- [ ] Commit `FBC Q8.1: Q covariance product`.

**Acceptance:** NUM6, SW7, REP1

### Task X8.1: H-Q covariance agreement

**Milestone:** M4 · **Depends:** Q8.1 · **Tier:** standard · **Reviewers:** task reviewer, numerical validator, scientific validator

**Files:**
- Create: `_rustcore/tests/fbc_hq_covariance.rs`
- Create: `research/r162_full_boltzmann_completion/RESULTS/M4_HQ_covariance.{json,md}`
- Modify: `docs/full-boltzmann-contract.json` (XC1 PROVISIONAL)

- [ ] Matrix: FLRW, I, VII0, V, IX for l <= l_Q; XC1 = 3 x max refinement error; XNP1 at the covariance level for strong-shear Bianchi I.
- [ ] Commit `FBC X8.1: H-Q covariance agreement`.

**Acceptance:** XC1, XNP1

### Task B2.1: Q characteristic form for every k

**Milestone:** M4 · **Depends:** Q7.5 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator, numerical validator · **Gate:** theory (dossier VIII section 8: D for Bianchi I and the semidirect formulation; O for IX and VIII)

**Files:**
- Create: `_rustcore/src/perturb/qintegral.rs`

- [ ] Implement the Volterra integro-differential system of dossier VIII Proposition 8.1 for (delta M, Y) with one representation for the whole history (no switch at any time or opacity threshold, AP-F5); implicit collocation in s for the opaque era; Bianchi I kernels by the Bessel-Gaunt sums of Proposition 7.3 with the remainder bound (I_Delta).
- [ ] Write failing tests: XM1 against Q7 inside k_Q and against H above it; FLRW transfer functions against H3.1; IND-DELTA calibrated.
- [ ] Commit `FBC B2.1: Q characteristic form`.

**RKTE–BHIF integration:** All anisotropic source ranks remain. The flat single-rank bound applies only to its stated source-free control.

**Acceptance:** XM1, IND-DELTA

### Task H5.3: High-l anisotropic covariance in H

**Milestone:** M4 · **Depends:** H5.2, H3.2 · **Tier:** most capable · **Reviewers:** task reviewer, numerical validator, scientific validator · **Gate:** theory (dossier VIII section 7: D for Bianchi I and the semidirect formulation; O for IX and VIII)

**Files:**
- Create: `_rustcore/src/perturb/highl.rs`
- Modify: `_rustcore/src/perturb/covariance.rs`, `_rustcore/src/fullsky/product.rs`

- [ ] Implement dossier VIII Propositions 7.1-7.5: ray map in canonical coordinates, the split X = A n + Delta, the Bessel factor of exact argument with the Taylor remainder bound (I_Delta), the source factor (I_src), the wave-frame decomposition (I_mu, I_khat) and the bipolar assembly (I_L). Above l_full the product holds bipolar coefficients (spec D14).
- [ ] Curved families use the guarded flat symbol here as a cross-check; their exact-basis projection arrives with B1.1-B1.5. IX and VIII stop at the multipole where the block sum is affordable and the product says so (dossier VIII section 7.6).
- [ ] Write failing tests: XHL1 (l <= 64 against brute-force direction quadrature); FLRW identical to H5.1; small-shear Bianchi I bipolar coefficients linear in the shear (SCI5); indicator calibration (IND-L, IND-KHAT, IND-DELTA, IND-SRC); REP1.
- [ ] Commit `FBC H5.3: high-l anisotropic covariance in H`.

**Acceptance:** XHL1, SCI5, REP1, IND-L, IND-KHAT, IND-DELTA, IND-SRC

### Task Q8.2: High-l covariance in Q

**Milestone:** M4 · **Depends:** B2.1, H5.3, Q8.1 · **Tier:** most capable · **Reviewers:** task reviewer, numerical validator

**Files:**
- Modify: `_rustcore/src/fullsky/run.rs`, `_rustcore/src/fullsky/product.rs`

- [ ] Feed the Q sources from B2.1 into the projection of H5.3; no product of Q stops below l_max.
- [ ] Write failing tests: FLRW C_l of Q against H up to l_max (NUM6); XHL1; REP1.
- [ ] Commit `FBC Q8.2: high-l covariance in Q`.

**Acceptance:** XHL1, NUM6, REP1

### Task X8.2: H-Q covariance agreement up to l_max

**Milestone:** M4 · **Depends:** Q8.2, X8.1 · **Tier:** standard · **Reviewers:** task reviewer, numerical validator, scientific validator

**Files:**
- Create: `research/r162_full_boltzmann_completion/RESULTS/M4_HQ_covariance_lmax.{json,md}`
- Modify: `_rustcore/tests/fbc_hq_covariance.rs`

- [ ] Matrix: FLRW and Bianchi I up to l_max; VII0, V and IX with the guarded flat symbol up to the multipole each family reaches; XC1 = 3 x max refinement error; XNP1 at the covariance level for strong-shear Bianchi I.
- [ ] Commit `FBC X8.2: H-Q covariance agreement up to l_max`.

**RKTE–BHIF integration:** Separate angular, radial, time, source and goal errors; dossier checks alone do not promote coverage.

**Acceptance:** XC1, XNP1, ADP3

### Task Q6.1: Q Mode B on IMEX

**Milestone:** M5 · **Depends:** Q5.1 · **Tier:** most capable · **Reviewers:** task reviewer, numerical validator, scientific validator

**Files:**
- Modify: `_rustcore/src/kinetic/qevolve.rs` (Mode B implicit collision per momentum shell, Woodbury on the band-limited kernel, radial remap; moving electrons), `_rustcore/src/bindings.rs`, `bianchi/q/adaptive.py`

- [ ] Write failing tests: the bolometric integral of Mode B equals Mode A within a tolerance PROVISIONAL from the radial convergence; B-P1 in Mode B within SCI1; the Strang Mode B path bitwise unchanged; radial convergence order of at least 6 (Q-CONTRACT section 4).
- [ ] Commit `FBC Q6.1: Q Mode B on IMEX`.

**Acceptance:** SCI1, NUM3, SW6

### Task H6.1: Tilted perturbations in H

**Milestone:** M5 · **Depends:** H2.2, H5.2 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator · **Gate:** theory (dossier VIII section 9: O; collision part D in section 5.2)

**Files:**
- Modify: `_rustcore/src/perturb/sector.rs`, `_rustcore/src/perturb/mode.rs`, `_rustcore/src/perturb/los.rs`

- [ ] Read the R166 references below and revised VIII/IX/XII. Map tilted variables, gauge and clock to the engine; report NEEDS_CONTEXT only for a concrete unmapped step. Preserve the R162 open-items list as historical context.
- [ ] With it: tests for constraint propagation (SCI3), superhorizon conservation in the zero-tilt limit (SCI15), FLRW continuity (SCI5).
- [ ] R166 (R163 proposal P1, spec D28): the linearization about a tilted background is now in dossier IX sections 8.1-8.3 (Jacobian of the generated right-hand side, CMC slicing) and the collision part in XII section 3. Map those variables to the engine variables and proceed; return NEEDS_CONTEXT only for a step that does not map. Whether the generator of the nonlinear program may be shared is QUESTIONS Q17.
- [ ] Commit `FBC H6.1: tilted perturbations in H`.

**RKTE–BHIF integration:** Clock factors apply to transport, collision and source together. Normal-slice harmonics are not automatically a vortical observer rest-space transform.

**Acceptance:** SCI3, SCI15, SCI5

### Task Q9.1: Tilted perturbations in Q

**Milestone:** M5 · **Depends:** Q7.5, Q5.1, H6.1 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator · **Gate:** theory (dossier VIII section 9: O)

**Files:**
- Modify: `_rustcore/src/perturb/qmode.rs`

- [ ] Use the H6.1 linearization and the exact boosted kernel of Q5.1 linearized in the perturbed velocity by dossier VIII Proposition 5.2; tests: XM1 and XC1 against H on tilted fixtures.
- [ ] R166: same theory references as H6.1 (dossier IX sections 8.1-8.3, XII section 3); the tilted line of sight is Task L1.4.
- [ ] Commit `FBC Q9.1: tilted perturbations in Q`.

**RKTE–BHIF integration:** Compare physical fields at the same observer/domain, not raw coefficients expressed in different bases.

**Acceptance:** XM1, XC1

### Task B0.1: Exact-basis framework

**Milestone:** M5 · **Depends:** X6.1 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator, numerical validator · **Gate:** theory (dossier VIII sections 1 and 3, status D)

**Files:**
- Create: `_rustcore/src/perturb/repbasis.rs` (representation models: frame operators, fibre discretization over the causal window, sum rule, I_rep)
- Modify: `_rustcore/src/perturb/basis.rs`, `_rustcore/src/perturb/algebra.rs`

- [ ] Implement the frame operators of dossier VIII Proposition 1.2 and the substitution of Proposition 1.3 for any model; the semidirect p-picture of Proposition 2.2 with M obtained from (N, A) through Lemma 2.1, not from a family switch (SW5).
- [ ] Write failing tests: frame-operator commutators equal C^k_ij D_k to roundoff (SCI3); type I and FLRW reproduce the flat-symbol results to roundoff and pass the heat-kernel sum rule of Proposition 3.3 (SCI18); I_rep defined and reported (IND-REP).
- [ ] Commit `FBC B0.1: exact-basis framework`.

**RKTE–BHIF integration:** Declare domain/cover, measure, operator, spatial and local angular indices. Test a nonidentity Gram and observer mass with a real consumer; preserve fixed local S2.

**Acceptance:** SCI3, SCI18, SW5, IND-REP

### Task B1.1: Exact mode bases for VII0 and VI0

**Milestone:** M5 · **Depends:** B0.1 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator · **Gate:** theory (dossier VIII section 2.1, status D)

**Files:**
- Modify: `_rustcore/src/perturb/basis.rs`, `_rustcore/src/perturb/repbasis.rs`

- [ ] Fibre operators of dossier VIII Propositions 2.2 and 2.3 for tr M = 0: VII0 (Hill operator, Floquet parameter) and VI0 (confining, pure point spectrum).
- [ ] Write failing tests: VII0 labels no longer guarded; commutators to roundoff (SCI3); continuity at N -> 0 (SCI5); sum rule (SCI18); the flat symbol approaching the exact basis as |c|/|kappa| (XFS1, NUM7); the high-l projection of H5.3 extended to these families.
- [ ] Commit `FBC B1.1: exact mode bases for VII0 and VI0`.

**Acceptance:** SCI3, SCI5, SCI18, XFS1, NUM7

### Task B1.2: Exact mode basis for IX on SU(2)

**Milestone:** M5 · **Depends:** B0.1 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator · **Gate:** theory (dossier VIII section 2.2, status D)

**Files:**
- Modify: `_rustcore/src/perturb/basis.rs`, `_rustcore/src/perturb/algebra.rs`, `_rustcore/src/perturb/repbasis.rs`

- [ ] Peter-Weyl blocks of dossier VIII Proposition 2.4 (frame operators -i E c J^(j), asymmetric-top Laplacian, volume 16 pi^2/(c1 c2 c3), half-integer j included).
- [ ] Write failing tests: the existing test `bianchi_ix_laplacian_is_an_asymmetric_top_with_second_order_flat_defect` keeps passing; mode constraints within SCI3-mode for every j used (SCI3); sum rule (SCI18); XFS1; the IX low-l mask retires (NUM7). High l stops at the affordable block sum (dossier VIII section 7.6, open) and the product says so.
- [ ] Commit `FBC B1.2: exact mode basis for IX`.

**Acceptance:** SCI3, SCI18, XFS1, NUM7

### Task B1.3: Exact mode basis for II (Heisenberg)

**Milestone:** M5 · **Depends:** B0.1 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator · **Gate:** theory (dossier VIII section 2.1, status D)

**Files:**
- Modify: `_rustcore/src/perturb/basis.rs`, `_rustcore/src/perturb/repbasis.rs`

- [ ] Fibre operators of type II (oscillator, Landau levels |n_1 p_1|(2n+1) + p_1^2; Schrodinger representations).
- [ ] Write failing tests: commutators (SCI3); sum rule (SCI18); flat symbol against the exact basis falls as |c|/|kappa| (XFS1); continuity at n_1 -> 0 (SCI5); the high-l projection of H5.3 extended to type II (NUM7).
- [ ] Commit `FBC B1.3: exact mode basis for II`.

**Acceptance:** SCI3, SCI5, SCI18, XFS1, NUM7

### Task B1.4: Exact mode basis for VIII

**Milestone:** M5 · **Depends:** B0.1, B1.2 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator · **Gate:** theory (dossier VIII section 2.3: K-type model D; Plancherel measure R with normalization fixed by the sum rule)

**Files:**
- Modify: `_rustcore/src/perturb/basis.rs`, `_rustcore/src/perturb/repbasis.rs`

- [ ] K-type models with the actual universal-cover occurrence and Plancherel support. Import the cited principal/discrete density with its Haar normalization. Existence of a unitary representation does not imply nonzero Plancherel weight. Check metric rescaling and the heat-kernel sum rule before reporting covariance.
- [ ] Write failing tests: commutators (SCI3); sum rule including the curvature term (SCI18); XFS1. High l stops at the affordable block sum (dossier VIII section 7.6, open) and the product says so.
- [ ] Revised XI Proposition 7.3 and VIII Addendum A import the universal-cover density from the primary theorem and derive the metric Haar factor. Keep principal/discrete parameter ranges explicit. SCI18 checks normalization and implementation, not the theorem itself.
- [ ] Commit `FBC B1.4: exact mode basis for VIII`.

**RKTE–BHIF integration:** Keep the actual cover, Plancherel support and primary normalization. A finite K-type truncation is not the entire representation.

**Acceptance:** SCI3, SCI18, XFS1

### Task B1.5: Exact mode bases for IV, V, VIh and VIIh

**Milestone:** M5 · **Depends:** B0.1, B1.1 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator · **Gate:** theory (dossier VIII section 2.1, status D)

**Files:**
- Modify: `_rustcore/src/perturb/basis.rs`, `_rustcore/src/perturb/repbasis.rs`

- [ ] Class-B fibre operators with signed c_M = tr M / 2 and the declared domain (revised VIII/XI). Classify by M and nonzero momentum components. Include M=diag(2,-1), q=(1,1): the potential 1/4+exp(4z)+exp(-2z) confines at both ends. A global direct integral is not an individual fibre.
- [ ] Write failing tests: commutators (SCI3); sum rule with the class-B curvature term (SCI18); XFS1; continuity at small structure constants (SCI5); the high-l projection of H5.3 extended to these families (NUM7).
- [ ] Commit `FBC B1.5: exact mode bases for IV, V, VIh and VIIh`.

**RKTE–BHIF integration:** Test both scattering and two-sided confining fibre potentials with actual domains and the explicit mixed-sign class-B counterexample.

**Acceptance:** SCI3, SCI5, SCI18, XFS1, NUM7

### Task X9.1: Parallel performance and deterministic reductions

**Milestone:** M6 · **Depends:** X8.2 · **Tier:** standard · **Reviewers:** task reviewer, numerical validator

**Files:**
- Modify: `_rustcore/src/perturb/covariance.rs`, `_rustcore/src/fullsky/run.rs`
- Create: `research/r162_full_boltzmann_completion/RESULTS/M6_perf.{json,md}`

- [ ] Rayon over labels with a fixed reduction order; thread-count control; a benchmark following the performance protocol of `docs/rust_first_runtime/SPEC.json` (strict single-thread and physical-12-thread strata).
- [ ] Tests: REP1 bitwise at fixed thread count; PERF1 within its ceiling; PERF2 measured against its FIXED ratio 10 (the campaign that closes any gap is X9.2).
- [ ] Commit `FBC X9.1: parallel performance and deterministic reductions`.

**Acceptance:** PERF1, PERF2, REP1

### Task X9.2: Profiling campaign and cost model for PERF2

**Milestone:** M6 · **Depends:** X9.1 · **Tier:** most capable · **Reviewers:** task reviewer, numerical validator

**Files:**
- Create: `research/r162_full_boltzmann_completion/RESULTS/M6_perf2.{json,md}`

- [ ] Profile complete product runs; apply only levers that keep the physics exact (wave-aligned frame, adaptive k sampling under error control, the projection of H5.3, parallel scaling with fixed reduction order); record the PERF2 ratio for FLRW and every required family, untilted and tilted, against the X9.0 CAMB reference.
- [ ] A ratio above 10 is reported as a failed row, never hidden by a physics approximation.
- [ ] Commit `FBC X9.2: PERF2 campaign`.

**Acceptance:** PERF2

### Task X10.1: Run API, coverage document and usage notes

**Milestone:** M6 · **Depends:** X9.2 · **Tier:** standard · **Reviewers:** task reviewer

**Files:**
- Create: `bianchi/fullsky.py`; Modify: `_rustcore/src/bindings.rs`
- Create: `scripts/fbc_coverage_doc.py`, generated `docs/FBC-COVERAGE.md`
- Create: `research/r162_full_boltzmann_completion/USAGE.md`

- [ ] Python `bianchi.fullsky.run(problem_dict, out_dir)` through the binding; the coverage document generated from the JSON and the latest RESULTS; usage notes with copyable commands.
- [ ] Tests: the binding product equals the example product bitwise (SW8); the generated document matches the JSON (SW7); every RESULTS file names its command (REP4).
- [ ] Commit `FBC X10.1: run API, coverage document and usage notes`.

**RKTE–BHIF integration:** One-sky harmonic power, ensemble covariance and a likelihood are distinct products.

**Acceptance:** SW7, SW8, REP4

### Task X11.1: Final review, closeout and pull request

**Milestone:** M6 · **Depends:** every task that is not blocked by a theory or external gate (blocked nodes are recorded with their handoff) · **Tier:** most capable · **Reviewers:** final whole-branch review (superpowers final review and physmath-coding-harness:scientific-diff-reviewer)

**Files:**
- Create: `research/r162_full_boltzmann_completion/RESULTS/FBC_CLOSEOUT.md`

- [ ] Full regression; run every validation row and the traceability check; confirm the coverage JSON against the results.
- [ ] Write the closeout as a to-research handoff: commits and branch, changed behaviour, commands and environment, results per row, deltas against M0, numerical uncertainties, failed approaches, validity range, open theory gates, follow-up questions; facts, interpretations and inferences separated; unrun checks not claimed.
- [ ] Update the draft PR; clean finished worktrees.
- [ ] R166: the closeout covers the L and V lanes (LOS and VG rows, VigilODE tag and toolchain, routes used per product) and lists the VigilODE requests still open.
- [ ] Commit `FBC X11.1: final review and closeout`.

**RKTE–BHIF integration:** Use revised sources and exact execution identities. Retain failures and SKIP records; distinguish bounded repairs from 69-task completion.

**Acceptance:** SW1, SW3, REP4

---

## R166 addendum: tasks of the V lane (VigilODE) and the L lane (line of sight)

Contract section 16, spec D22-D28, dossier Volume XII. `DAG.yaml` places these tasks in the
execution order; the plan now has 69 tasks. R166 reference scripts (retain committed originals as baseline; the 2026-12-05 portable/exit-code repairs are the current runners):
`research/r166_bianchi_los_handoff/theory/checks/` (L1-L2, L3, L4, L6, V1; README there).

### Task V0.1: VigilODE adapter with fixed-method routes

**Milestone:** M0 · **Depends:** X0.2 · **Tier:** standard · **Reviewers:** task reviewer, numerical validator

**Files:**
- Modify: `_rustcore/Cargo.toml` (optional dependency `vigilode = { git = "https://github.com/cosmosapjw-quantum/vigilode", tag = "v0.3.0-exp.1", optional = true }`, feature `vigilode = ["dep:vigilode"]`; rec/rei pins untouched), `_rustcore/Cargo.lock` (commit `63012de3`), `_rustcore/src/ode/mod.rs` (module behind the feature)
- Create: `_rustcore/src/ode/vigil.rs`, `research/r162_full_boltzmann_completion/RESULTS/V0.1_vigil_build.md`

**Interfaces:**
- Produces: `VigilRoute` (`Rodas5pBanded { lower, upper }`, `Rodas5pDense`, `Rodas5pJvp`, `Rodas5pSparse(pattern)`, `FixedMethod(method)`), `vigil::solve(problem, route, opts) -> Result<VigilRun, FbcError>`, `VigilRun { states, dense, record: RunRecord }` with `RunRecord { tag, commit, toolchain, route, jacobian, accepted, rejected, factorizations, rhs_calls, stop }`.

- [ ] Complex systems are split and interleaved (y[2a] = Re, y[2a+1] = Im; a complex entry x + iy becomes the real block [[x, -y], [y, x]]); banded widths are measured from the operator pattern (real-split width 2w + 1); the analytic time derivative is passed where the operator is explicit in time; dense output is on.
- [ ] A non-success stop or an exhausted step budget returns the contract error with trigger `vigilode_stop` and the stop reason; no partial product (VG3).
- [ ] Lint and integration tests: reject unqualified automatic product routes and any `low_rank_endpoint` (VG2). A scope-qualified controller requires per-attempt provenance, immutable retry state and common full equations (section 19).
- [ ] Tests: real-split round trip; band-width measurement on a known operator; the R166 twin problem (sheared Bianchi I, L = 24; `check_vigil_twin.py`) through the adapter against the IMEX path, ignored with `FBC TBD VG1` until VG1 is PROVISIONAL.
- [ ] Record the toolchain in the RESULTS note (VigilODE pins Rust 1.94.1; R166 built with stable 1.97.0).
- [ ] Commit `FBC V0.1: VigilODE adapter with fixed-method routes`.

**Acceptance:** VG2, VG3

### Task V1.1: H hierarchies on VigilODE RODAS5P

**Milestone:** M1 · **Depends:** V0.1, H1.1 · **Tier:** standard · **Reviewers:** task reviewer, numerical validator

**Files:**
- Modify: `_rustcore/src/fullsky/problem.rs` (route as a declared run parameter, default IMEX), `_rustcore/src/perturb/background.rs`, `_rustcore/src/perturb/mode.rs`

- [ ] H background and mode hierarchies through `Rodas5p::solve` with the banded Jacobian; the route is chosen per run and never changes inside a run.
- [ ] Tests: FLRW, Bianchi I strong shear, VII0 and IX backgrounds and FLRW and Bianchi I modes against IMEX within VG1; the run record lands in RESULTS with the VG4 numbers; a forced failure (step budget 1) fails closed (VG3).
- [ ] Commit `FBC V1.1: H hierarchies on VigilODE RODAS5P`.

**Acceptance:** VG1, VG3, VG4

### Task V1.3: Q direction grids on VigilODE

**Milestone:** M1 · **Depends:** V0.1, Q4.1 · **Tier:** standard · **Reviewers:** task reviewer, numerical validator

**Files:**
- Modify: `_rustcore/src/kinetic/qevolve.rs` (route parameter)

- [ ] Q Mode A through the JVP route (matrix-free GMRES) with the Thomson projection applied as a low-rank product, or through `solve_sparse` with a declared pattern that contains every nonzero, the dense direction coupling of the Thomson block included (the Jacobian::SparseJvp caveat: the pattern must cover all entries over the whole run).
- [ ] Tests: the SCI2 benchmark (unpolarized V = -3.469734e-1) and a sheared case against IMEX within VG1; VG4 numbers recorded.
- [ ] Commit `FBC V1.3: Q direction grids on VigilODE`.

**Acceptance:** VG1, VG4, SCI2

### Task V1.4: Ray families on Dopri5Ensemble

**Milestone:** M1 · **Depends:** V0.1 · **Tier:** standard · **Reviewers:** task reviewer, numerical validator

**Files:**
- Create: `_rustcore/src/fullsky/los/rays.rs` (integrator only; Task L1.1 owns the RayMap)

- [ ] Batched backward characteristics (one small problem per direction) on `Dopri5Ensemble` with dense output; right-hand side of dossier XII (3.1): direction drift of Volume X (3.5), position or group element, log transmission, screen angle; deterministic order of reductions.
- [ ] Tests: FLRW rays are straight with transmission e^(-tau); collisionless Bianchi I rays match the closed form e_i proportional to (P_i/A_i) with conserved P_i; RayMap halving changes the transmission by less than the IND-RAY proposal (recorded until PROVISIONAL).
- [ ] Commit `FBC V1.4: ray families on Dopri5Ensemble`.

**Acceptance:** LOS-RAY

### Task V1.2: Tilted hierarchies on VigilODE

**Milestone:** M2 · **Depends:** V1.1, H2.2 · **Tier:** most capable · **Reviewers:** task reviewer, numerical validator, scientific validator

**Files:**
- Modify: `_rustcore/src/ode/vigil.rs`, `_rustcore/src/perturb/background.rs`

- [ ] The tilted Thomson block is banded transport plus a low-rank collision part (rank 6 unpolarized, R166 V1). Route by measured size: dense Jacobian below the measured crossover, JVP with a preconditioner above it (request VX1 for a user preconditioner; until then the available kinds). When VigilODE offers banded plus low rank (VX4), a ledger ruling adopts it for new runs; never inside a run.
- [ ] Tests: tilted H background against IMEX within VG1; the boosted equilibrium D^4 stays collision-free along the run (LOS-TILT, equilibrium part); VG4 numbers.
- [ ] Commit `FBC V1.2: tilted hierarchies on VigilODE`.

**Acceptance:** VG1, VG4, LOS-TILT

### Task L1.1: RayMap from the observation event

**Milestone:** M2 · **Depends:** X4.1, V1.4 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator, numerical validator · **Gate:** theory (dossier XII sections 3 and 4: D for FLRW, Bianchi I and static IX; I for class B and rotating frames)

**Files:**
- Create: `_rustcore/src/fullsky/los/raymap.rs`, `_rustcore/src/fullsky/los/mod.rs`
- Read: dossier XII sections 2-4 and 9; `research/r166_bianchi_los_handoff/theory/checks/check_los_bianchi_I.py` (functions `rays`, `adjoint`)

- [ ] RayMap per (background run, observation event, electron velocity field): Gauss-Legendre in cos(theta) times uniform phi, N_dir adaptive by I_ray (AP-T16, IND-RAY; no hard-coded cap, contract section 15); backward characteristics with the drift of Volume X (3.5), the redshift weight -4 sigma(e,e), the extinction nu gamma (1 - v.e), the screen angle; dense time interpolation; memory estimate checked before allocation.
- [ ] Tests: reproduce R166 L1-L2 (b) and (d): rays against the hierarchy within LOS-HQ on sheared Bianchi I, untilted and tilted; collisionless Bianchi I brightness against the exact solution (SCI6); flat-FLRW radial functions sqrt(2l+1)(-i)^l j_l(k chi), chi=integral c dt/a=integral c dN/(a H), through quadrature to 1e-12 in the declared fixture; curved FLRW uses its corresponding radial functions.
- [ ] Commit `FBC L1.1: RayMap from the observation event`.

**RKTE–BHIF integration:** Native eta is e-fold. Flat phase uses conformal distance. Geometry/screen and electron-dependent attenuation have distinct cache dependencies.

**Acceptance:** LOS-RAY, LOS-HQ, SCI6, IND-RAY

### Task L1.3: Shared line of sight: two evaluators and sources of every rank

**Milestone:** M3 · **Depends:** L1.1, X6.2 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator, numerical validator · **Gate:** theory (dossier XII sections 4, 5 and 9: D)

**Files:**
- Create: `_rustcore/src/fullsky/los/{record.rs, quadrature.rs, adjoint.rs}`
- Modify: `_rustcore/src/perturb/los.rs` (delegate; FLRW path bit-identical)

**Interfaces:**
- Produces: `ModeRecord` v2 (source multipoles of every rank up to `source_lmax`, electron-frame scattering gain of rank <= 2, polarized source, time grid; schema version bump), `los::observe_rays(record, raymap, l_target)`, `los::observe_adjoint(record, hierarchy, lm_set)`.

- [ ] Ray evaluator: dossier XII (4.3) over the RayMap, then a spherical-harmonic transform to l_target. Adjoint evaluator: XII (4.2) on the truncated hierarchy for the requested (l, m) (internal second evaluator at moderate l).
- [ ] Tests: LOS-HQ (FLRW and sheared Bianchi I, untilted); LOS-ALLRANK (separate-universe response through the line of sight against a central finite difference of the background; the miss of the l <= 2 truncated source reported, R166 1.5e-1); SCI16 direct-evolution closure; FLRW products bit-identical to the existing `perturb::los` path (SW6).
- [ ] Commit `FBC L1.3: shared line of sight with two evaluators`.

**RKTE–BHIF integration:** Use corrected Duhamel sign, all ranks and initial boundary. For moving M use -d(M^dagger z)/dt+K^dagger z=ell, or its covector form without duplicate Mdot.

**Acceptance:** LOS-HQ, LOS-ALLRANK, SCI16, SW6

### Task L1.4: Tilted line of sight

**Milestone:** M3 · **Depends:** L1.3, H2.2, Q5.1 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator, numerical validator · **Gate:** theory (dossier XII section 3: D; section 7: I for the polarized part)

**Files:**
- Modify: `_rustcore/src/fullsky/los/{record.rs, quadrature.rs}`, `_rustcore/src/fullsky/boost.rs` (aberration maps shared with X5.2)

- [ ] Extinction nu gamma (1 - v.e) and source D^3 G'[D^-4 J](e') with the exact aberration maps, exact in the background velocity (AP-F8); the polarized source with the polarized G' of dossier VIII section 5 and the screen angle.
- [ ] Tests: LOS-TILT (equilibrium D^4 residual; rays against the tilted hierarchy, R166 L1-L2 (d)); LOS-HQ tilted; LOS-P2 (theory I: a failure goes to `RESULTS/L1.4_to_research.md`, no guessed physics).
- [ ] Commit `FBC L1.4: tilted line of sight`.

**RKTE–BHIF integration:** Tilt changes geodesics only indirectly through a changed self-consistent geometry; at fixed geometry it changes collision weighting. Transport the actual screen.

**Acceptance:** LOS-TILT, LOS-HQ, LOS-P2

### Task L1.5: Observer boost of the perturbation sky

**Milestone:** M4 · **Depends:** X5.2, L1.3 · **Tier:** standard · **Reviewers:** task reviewer, scientific validator

**Files:**
- Modify: `_rustcore/src/fullsky/boost.rs`, `_rustcore/src/fullsky/los/quadrature.rs`, `_rustcore/src/perturb/covariance.rs`

- [ ] Apply the exact observer map (dossier XII Proposition 6.1) once at the end of the line of sight; composed boosts carry the Wigner rotation of the sky basis (Proposition 6.3), recorded in the product; spin phase for E and B.
- [ ] Tests: LOS-BOOST (first-order kernel, monopole, flux, composition; R166 L3); LOS-P1 (spin-2 covariance); SCI14 unchanged; `beta = 0` bitwise unchanged.
- [ ] Commit `FBC L1.5: observer boost of the perturbation sky`.

**RKTE–BHIF integration:** Use separate d=1 and d=4 controls. Exchange independent complex helicities for the convention adapter; do not conjugate.

**Acceptance:** LOS-BOOST, LOS-P1, SCI14

### Task L1.2: RayMap on exact bases

**Milestone:** M5 · **Depends:** L1.1, B0.1 · **Tier:** most capable · **Reviewers:** task reviewer, scientific validator, numerical validator · **Gate:** theory (dossier XII Proposition 4.3: D for static IX; I for the class B twist and rotating frames)

**Files:**
- Modify: `_rustcore/src/fullsky/los/raymap.rs`, `_rustcore/src/perturb/repbasis.rs` (representation transport u^+ pi(g))

- [ ] Group element along each characteristic (Euler-Arnold for the compact case, the group law for semidirect families); per block, u^+ pi(g) transport; for class B the twist factor Delta^(1/2) of dossier XI section 2.
- [ ] Tests: R166 L4 reproduced (static IX, round and anisotropic, j = 2, H against Q within LOS-HQ, round selection rule); LOS-B for V and VII_h (theory I: a failure goes to `RESULTS/L1.2_to_research.md`).
- [ ] Commit `FBC L1.2: RayMap on exact bases`.

**RKTE–BHIF integration:** Apply the spatial half-density/twist once, including the detector measure. It is distinct from local angular Class B drift.

**Acceptance:** LOS-HQ, LOS-B

### Task L1.6: Spectral diagnostic and the reported temperature

**Milestone:** M5 · **Depends:** Q6.1 · **Tier:** standard · **Reviewers:** task reviewer, scientific validator · **Gate:** user:Q16

**Files:**
- Modify: `_rustcore/src/fullsky/product.rs` (temperature column definition), `_rustcore/src/kinetic/qsky.rs` (Mode B report)

- [ ] Mode B report of the y-type distortion of the background sky against dossier XII Proposition 8.1; the temperature column follows the answer to Q16 (until then labelled bolometric, T_bol = T_cmb (J/J_0)^(1/4)).
- [ ] Tests: LOS-SPEC (ignored with `FBC TBD LOS-SPEC` until Q16 is answered).
- [ ] Commit `FBC L1.6: spectral diagnostic and reported temperature`.

**RKTE–BHIF integration:** Second-order mixed-temperature y is Var(Theta)/2. The centered fixture gives <Theta^2>/2. Q16 remains unanswered.

**Acceptance:** LOS-SPEC

### Task V2.1: VigilODE route review for PERF2

**Milestone:** M6 · **Depends:** V1.1, V1.3, X9.0 · **Tier:** standard · **Reviewers:** task reviewer, numerical validator

**Files:**
- Create: `research/r162_full_boltzmann_completion/RESULTS/V2.1_route_review.{json,md}`

- [ ] VG4 table over the PERF2 cases (accepted steps, factorizations, right-hand sides, wall time; IMEX against the VigilODE routes at equal accuracy); a ledger ruling names the declared route per case for X9.2 (declared per run, never switched inside a run).
- [ ] Commit `FBC V2.1: VigilODE route review`.

**Acceptance:** VG4, PERF1
