# Tilted rank-4 integration and quadrature

At the original test commit dc546a07c5d05cd68b6d43c9ca4c41a57d8d5c81, tilted_integrate.integrate constructed the initial moments before choosing native or Python propagation. Its trajectory_error used the same J_moment_tilted call without a backend override to compute the exact endpoint and the density denominator for both routes. The “1e-12 relative” assertion was therefore an integrator comparison on identical represented initial conditions and exact-reference inputs. RF-00 (4073f5a66910142545167b2987bfe350239fd7c9 and 8101fc47c4bccdcb2bfb0b17c5d27a9231f33a91) intentionally separated the backend selection all the way through the quadrature. This altered the parity experiment while keeping its assertion text.

At e95b6bea, the complete native and Python paths both passed the original physical test that rank 4 does not degrade the errors of rank 3. Their separately initialized endpoint residuals nevertheless differ on all three monitored quantities. The metric is the maximum component error divided by the exact endpoint density. Its final relative comparison scales with this already small residual.

| Quantity | Native residual | Python residual | Difference / original 1e-12 relative budget | Shared IC and reference: difference / same budget |
|---|---:|---:|---:|---:|
| rho | 1.5116820495418673e-4 | 1.5116820495485983e-4 | 4.45 | 0 |
| q | 4.117490679173471e-5 | 4.117490679426101e-5 | 61.36 | 0 |
| pi | 3.327097168826869e-5 | 3.327097169001603e-5 | 52.52 | 0.422 |

Replacing only the terminal reference fails to recover integrator parity: the native and Python initial densities already differ by 3.13e-13. With shared initial data the measured native/Python endpoint state gaps were 0, 0 and 4.44e-16. The corrected harness tests the historical integrator question at the original inequality after checking each independent route's own rank-3/rank-4 physical nondegradation. The original end-to-end parity in the table remains a recorded failure; no native release qualification follows from this comparison.

The independent quadrature audit computes the Lorentz-transformed density, flux and trace-free stress using a higher-precision Gauss-Legendre rule and angular/radial refinement. The maximum observed component discrepancies of the separately evaluated endpoint stress against the fine reference were 3.40e-14 (native) and 9.10e-14 (Python). The reference itself changes on refinement and is reported with that change. See high_l/high_l_reference.log. A separate kernel audit in high_l/high_l_grid.py isolates Gauss-Legendre weight construction from summation and evolution. These are finite controls with their input/output values retained.

The following archival commands reproduce the 2026-12-05 historical Python test fixtures with its recorded source-built environment. For the current native quadrature result run the Rust replay below.

```bash
export PYTHONPATH="$PWD"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=2
export BASS_ALLOW_UNVERIFIED_NATIVE_DEV=1
d=research/bass_x01_20261205/source_build/high_l
python "$d/high_l_conditioning.py"
python "$d/high_l_grid.py"
python "$d/high_l_control.py"
python "$d/high_l_reference.py"
python -m pytest -q tests/test_v1_high_l_signs.py
```

The raw end-to-end variant can also be reproduced without any local editing via the original test file at e95b6bea and the unmodified source-built extension. The common-input theory and numeric results concern the integrator. Independent current production dispatch and absolute quadrature accuracy have separate evidence.

The native kernel in _rustcore/src/thermo/fd.rs used the previous Newton point's derivative in the weight for the final abscissa. The isolated repair recomputes the derivative at the accepted point and handles the odd central node explicitly. Against the same existing unit tests plus a normalization, symmetry and polynomial witness, old Rust fails one test and corrected Rust passes all five. Using the patched native quadrature to supply all initial/endpoint moments to the existing native RK4 gives final density, axial flux and axial stress of 31.6394222457251, −4.657927170841506 and −1.9001950118996866 at the reference endpoint. Independent extended-precision values are 31.639422245725100891, −4.6579271708415062076 and −1.9001950118996875066. The paired endpoint residual gaps relative to the full independent Python route are still 6.73e−16, 2.39e−15 and 1.67e−15. All three exceed the original end-to-end bounds. The candidate and its results are preserved for native numerical development. The frozen M0 wheel retains its measured baseline source.

The archival trajectory comparison reconstructs the original and corrected Rust kernels from the pinned commit, compiles with Rust 1.94.1, exercises the native moment paths and calls the original integration fixture with the captured initial and terminal moments. The Python comparison and geometry loader reproduce this historical test only.

```bash
export BASS_ALLOW_UNVERIFIED_NATIVE_DEV=1
d=research/bass_x01_20261205/source_build/high_l
bash "$d/high_l_gl_reproduce.sh" "$PWD" "$(command -v python)" > /tmp/high_l_gl_replay.json
cmp /tmp/high_l_gl_replay.json "$d/high_l_gl_replay.json"
```

For the active final quadrature calculation, run the native rule and physical endpoint comparison. The probe checks runtime-dispatched AVX2 against a scalar reduction and compares one and four Rayon workers byte for byte. It uses the locked dependencies and exact geometry inputs in high_l. The wider external reference and independently initialized end-to-end mismatch above retain their original provenance.

```bash
d=research/bass_x01_20261205/source_build/high_l
bash "$d/high_l_gl_native_replay.sh" "$PWD" > /tmp/high_l_gl_native.txt
cmp /tmp/high_l_gl_native.txt "$d/high_l_gl_native_results.txt"
```
