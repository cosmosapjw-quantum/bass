# Full Thomson block in Rust

The active X0.1 finite block uses the native Thomson multipole damping coefficient from `kinetic::collision`. The four dimensionless coordinates are the monopole, two dipole components, and axial quadrupole. The three prescribed segments use the same initial state and rates as the archived C7 experiment. Each candidate integrates the entire operator, including the skew dipole drift, at every stage. The input rates and drift do not assume an FLRW background.

## Reproduce

From the repository root, using the pinned Rust 1.94.1 toolchain:

```sh
cargo build --release --locked --manifest-path _rustcore/Cargo.toml --example x01_thomson
cargo test --release --locked --manifest-path _rustcore/Cargo.toml --example x01_thomson -- --test-threads=1
x01_bin="${CARGO_TARGET_DIR:-_rustcore/target}/release/examples/x01_thomson"
RAYON_NUM_THREADS=4 "$x01_bin" physics
RAYON_NUM_THREADS=4 "$x01_bin" sampling
"$x01_bin" metric
"$x01_bin" bench
"$x01_bin" cold
```

The Python entry points in the parent research directory only launch this executable. They use `BASS_X01_BIN` if set and otherwise resolve `CARGO_TARGET_DIR` or the crate's default target directory. A missing executable exits with its expected path. Both the native CLI and the Python output option write native records; use a fresh output path for new experiments.

## Numerical method and evidence

RK4 uses four explicit stages. SDIRK2 uses two diagonally implicit stages, with the analytic inverse of the full dipole rotation/damping block at each stage. Both routes use step doubling and Richardson correction for the accepted state. The local controller measures the coarse/fine gap and the midpoint defect of the cubic Hermite reconstruction. Rejected trials retain the previous accepted state. A hysteresis rule based on the dimensionless opacity of the prescribed interval selects the numerical method, switching at 3 and 8. Analytic exponential evolution supplies an independent physical reference. Each segment starts from the previous numerical endpoint, while the reference starts from the previous exact endpoint.

`collision_results.json` contains nine fixed-method/adaptive runs. All measured samples satisfy the original Euclidean error budget of 15 times the requested tolerance and the monopole is exactly constant. At 25 samples per interval the automatic method selected RK4, SDIRK2 and RK4. The historical and current schemes use different tableaux and work units.

| Relative tolerance | Archived SciPy auto max error | Rust auto max error | Rust integration RHS evaluations | Rust two-component block solves and remaining diagonal solves (complete stage count) |
|---|---:|---:|---:|---:|
| 1e-5 | 4.0711e-7 | 2.0612e-6 | 674 | 624 |
| 1e-7 | 1.0364e-8 | 4.1489e-8 | 2,702 | 2,856 |
| 1e-9 | 4.3276e-10 | 4.2379e-10 | 11,896 | 13,200 |

In `sampling_results.json`, increasing samples per segment from 13 to 97 reduces the integrated piecewise-linear residual envelope from 0.51573 to 0.056067. All four sample resolutions share the same endpoint, 1,054 accepted steps, six rejections, 5,642 integration RHS calls and 6,132 implicit block solves. Diagnostic RHS calls for the interpolation-residual bound are reported separately. The sampling error and bound have different meanings; the bound covers the sampled linear reconstruction.

The symbolic metric congruence in the R7 note becomes an integral-coefficient polynomial identity in time and the auxiliary variable E with E′=E. Degrees are bounded by two and one. Rust checks the full Cartesian grid of three distinct integer times and two independent integer E values, which determines every coefficient exactly. Tests also verify the generator and symmetric-part spectra by integer trace/determinant and the exact instantaneous norm derivative.

The native test compares full scalar/serial and packed-lane/parallel records exactly, checks the angular-integral Thomson eigenvalues, both hysteresis hold states, invalid inputs, collisionless rotation, and equilibrium. A thread-local counting allocator observed zero allocations inside each complete numerical segment, covering both methods. Result collection and the worker pool allocate outside this segment.

## Local performance

`performance.tsv` records one first call and the minimum and median of seven warm calls on a Ryzen 9 5900X. The nine actual cases took 0.629 ms in serial using the packed kernel and 0.285 ms on four Rayon workers. For 162 solves from 18 repetitions of the physical grid, medians were 11.25 ms and 3.07 ms respectively. The compiler-optimized serial scalar baseline measured 0.594 ms and 11.12 ms. These measurements justify independent-case parallelism on this host. A separate single-thread SIMD throughput benefit was not observed. The packed step uses x86-64 SSE2 with scalar source fallback on other targets. `machine.txt` records the CPU, toolchain, binary hash and assembly check.

`fresh_process.tsv` records five invocations per thread setting, including fresh child-process startup, worker initialization and JSON serialization for the nine-case CLI. OS caches were not flushed. These timings and within-process warm timings are separate. No measured speed ratio against SciPy is claimed.

The original SciPy programs and records are reproducible from commit `49024aa43182efae44f9f86dcfbf55d98c18f943`, for example `git show 49024aa4:research/bass_x01_20261205/collision_probe.py`. `PHYSICS_CHECK.json` and `SAMPLING.json` in the parent directory preserve the earlier observations. The separate `x01_native_poly` example covers native Bianchi I QState transport. The historical high-rank controls stored under `source_build/high_l` document the original regression and do not participate in either executable.
