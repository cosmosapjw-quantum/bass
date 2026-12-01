# R160-CLOUD handoff to the local session: the perturbation engine for C_lm^XY

State of 2026-12-02. Read `README_KO.md` first, then `THEORY.md` Phases 7b-10
(errata E1-E7 and the decision). Results are in `RESULTS/`.

## 0. Position

BASS now carries a universal Lie-generated perturbation engine
(`_rustcore/src/perturb`): linear primordial perturbations on an exactly integrated
Bianchi background, one flat-symbol Fourier label at a time, a line of sight on the
exact background rays and the covariance C^{XY}_{lm,l'm'} by a radial x hemisphere
quadrature. In FLRW it reproduces CAMB 2.0.5 at l = 2-30 (TT 0.8 %, EE 0.33 %, TE 0.09 %
of sqrt(TT EE)) with the same ionization history. The anisotropic covariance is on HOLD:
the synchronous-gauge terms that act on the anisotropic background brightness are not
yet in gauge-safe form (E6), and the flat symbol needs a super-curvature guard for
curvature families (E7).

Rules for this round.

- No new node or edge in the htt_base DAG; change no canonical state.
- Write local results to a new directory `R161_LOCAL_R160_EXECUTION_YYYYMMDD/` next to
  this file; do not edit `RESULTS/`. A replication that disagrees is recorded with both
  values.
- Separate facts, interpretation and open points. A run that was not made is `NOT_RUN`.
- The strong-shear run `RESULTS/runs/bianchi_I` is the failure record of E6, never a
  prediction. No statement about an anisotropic covariance before E6 and V7.

## 1. Fetch and verify

| Repository | Branch | Head |
|---|---|---|
| bass | `research/r160-cloud-perturbed-lie-sky-20261202` | see `git log -1` after fetch (base `986ab395` = C4BD `75c51120` + R155 `c8034749`) |
| rec_bianchi | `research/r160-cloud-perturbed-lie-sky-20261202` | `f8edced9` (base `b4e5017f`) |
| rei_bianchi, htt_base | unchanged | - |

```sh
cd /home/cosmosapjw/Dropbox/bianchi/bass/_rustcore
cargo test --release --locked --lib perturb::          # 17 passed, 4 ignored (diagnostics)
cargo test --release --locked                          # full suite
cd ../../rec_bianchi/rust/rec_microphysics && cargo build --release --locked --bin rec_early_history
```

## 2. Jobs, in order of value

### L1. V8 replication and convergence in FLRW (facts only)

Rerun the V8 comparison (`README_KO.md` section 6) on the local machine with all cores,
then with `R160_STEP=0.0025`, `R160_CFL=0.1` and `R160_LMAX=24`, and with l_out = 60
(`R160_LOUT=60`, `R160_KMAX=0.1`). Record the ratio tables against
`RESULTS/camb_cls_boost2.txt` (regenerate CAMB with `RESULTS/camb_reference.py` for
l_out > 30). Expected: l <= 30 unchanged within 0.2 %; at l up to 60 the Strang
tight-coupling viscosity (V4') may appear as a deficit in TT growing with l. Overturn:
any change above 0.5 % at l <= 30.

### L2. REC/REI ionization history through the engine

Build a z, x_e, T_b table from REC (`rec_early_history --columns z`, HyRec history plus
Saha) merged with an REI reionization history (x_e(z) below z ~ 15; T_b may stay REC's).
Run V8 with this table instead of `camb_xe_tb.txt` and report the l = 2-30 differences
against the CAMB-table run. This measures the recombination and reionization codes,
not the engine.

### L3. Timing for production grids

Time `perturbed_sky` on FLRW with `--control none` at l_out = 12, 16, 20
(`--n-mu l_out+2 --n-phi 2 l_out+4`, radial `--k-max 0.02 --dk 1e-4`) with all cores.
Record modes per second and memory. These numbers size the anisotropic production runs
that follow E6.

### L4. After E6 only

Small-shear Bianchi I, VII_h and IX covariance at l_out = 20 with the FLRW control
variate, start-time (`--z-ini 1e5, 3e5`) and step convergence (V10). Not before the
cloud closes E6 and V7.

## 3. Return

Commit the local directory with a `RESULTS_KO.md`, the commands and environment, the
tables, and a list of NOT_RUN items. Do not push unless the owner asks.
