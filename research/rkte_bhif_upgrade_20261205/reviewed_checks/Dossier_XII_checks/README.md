# R166 checks — generalized line of sight (dossier Volume XII)

Each script prints its measured numbers and ends with `<ID> PASS` or `<ID> FAIL`.
Run from this directory with Python 3 (numpy, scipy). Times are wall times on the
R166 cloud host (one process, 2026-12-03).

| ID | script | claim (Volume XII) | time |
|---|---|---|---|
| L1-L2 | `check_los_bianchi_I.py` | FLRW radial functions; H (adjoint) and Q (rays) evaluators against the hierarchy on sheared Bianchi I; all-rank sources of the separate universe; tilted electrons with the exact boosted kernel (Sections 2-5) | 183 s |
| L3 | `check_observer_boost.py` | first-order boost kernel (k = 4 case of Volume X), exact monopole and flux, boost composition with Wigner rotation (Section 6) | 1.3 s |
| L4 | `check_ix_block_rays.py` | block propagator against Euler-Arnold characteristics on round and anisotropic IX (Section 4) | 26 s |
| L6 | `check_spectral_superposition.py` | y-type distortion of a superposition of blackbodies; bolometric moments exact (Section 8) | 1.0 s |
| V1 | `check_vigil_twin.py` | VigilODE RODAS5P twin (banded and dense Jacobian) against DOP853; line of sight fed by VigilODE dense output (Section 10) | 65 s |

`r166_common.py` holds the shared sphere tools (normalized Y_lm recurrence with the
Condon-Shortley phase, Gauss-Legendre grids, Galerkin multiplication and drift operators,
aberration, Lorentz matrices) and imports the Lie-algebra helpers of
`research/r165_bianchi_covariant_harmonics/theory/checks/r165_common.py` by relative path.
It has no self-test entry point; its functions were checked interactively when written
(orthonormality 1.5e-14, agreement with scipy `sph_harm_y` 1.4e-15, theta derivative against
finite differences 9e-10, rotation drift equal to diag(i m) to 3e-14, aberration inverse
1e-15, Lorentz consistency 7e-16), and L1-L6 exercise all of them.

L5 (spin-2 covariance of the boost: Wigner D against the pointwise Lorentz map of the
coherency tensor) was planned and not run in R166; the FBC matrix carries it as row LOS-P1.

## VigilODE twin

`vigil_twin/` is a Rust crate that depends on VigilODE by git tag (`v0.3.0-exp.1`, commit
`63012de3`) and integrates the hierarchy dF/dt = M(t) F through `Rodas5p::solve` (protected
RODAS5P, fixed method) with a banded or dense user Jacobian, the analytic time derivative
and dense output. The state is real-split and interleaved. Build once:

```bash
cd vigil_twin
CARGO_TARGET_DIR=/tmp/r166_vigil_target RUSTUP_TOOLCHAIN=stable cargo build --release
```

VigilODE pins Rust 1.94.1 in its own `rust-toolchain.toml`; R166 built with stable 1.97.0
(first build 4 min 8 s, rebuild 3 s). `check_vigil_twin.py` finds the binary through
`R166_VIGIL_BIN` (default `/tmp/r166_vigil_target/release/r166_vigil_twin`) and prints
`V1 SKIP` if it is missing. It writes `vigil_twin_stats.json` (route, Jacobian form,
counters, errors).

V1 results (R166): untilted, banded Jacobian with measured widths (193, 193) in real-split
units: 160 accepted steps, 0 rejected, 160 factorizations, 1440 right-hand sides; VigilODE
against DOP853 3.3e-10 at T1 and 3.1e-10 over the trajectory (rtol 1e-9). Tilted (v = 0.3),
dense Jacobian (transport banded plus a rank-6 boosted Thomson block): 152 steps, 0
rejected; 4.3e-10 at T1, 5.1e-10 over the trajectory. Line of sight fed by cubic splines of
the VigilODE dense output (1201 samples) against the VigilODE state at T1: 3.3e-10 and
4.5e-10. The wall times (13.4 s and 20.1 s) are dominated by the twin's own dense n^2
right-hand side and are not a VigilODE performance measurement.
