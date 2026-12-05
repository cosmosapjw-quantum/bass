# BASS flat streaming control: recorded values

Source: `FINAL_FLAT_BENCHMARK.log`.

Source SHA-256: `b8ef45d94a3b4ce1009674107a8225f00a0207aeac741c90da023be59526ae05`.

Every numeric string below is copied from the captured log; no model, eigenproblem, quadrature, or bound is recomputed.

The CSV includes all 13 original columns, including tail and whole-state bound estimates.

| s | m | l0 | L | x | projected_l2 | tail_l2 | whole_l2 | finite_norm | projected_bound_estimate | evaluation |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2 | 2 | 2 | 6 | 10.0 | 6.003188835242e-1 | 7.120079409687e-1 | 9.313098678304e-1 | 1.000000000000000e0 | 2.000000000000e0 | UnitaryFallback |
| 2 | 2 | 2 | 14 | 10.0 | 3.830917490584e-3 | 1.005483345695e-2 | 1.075990727965e-2 | 1.000000000000000e0 | 2.000000000000e0 | UnitaryFallback |
| 2 | 2 | 2 | 20 | 10.0 | 2.859439675120e-6 | 1.102092144590e-5 | 1.138582912114e-5 | 9.999999999999996e-1 | 5.425223212284e-2 | SeriesEstimate |
| 2 | 2 | 2 | 28 | 10.0 | 1.108746392440e-11 | 6.081438168064e-11 | 6.181703276408e-11 | 9.999999999999991e-1 | 1.845540921695e-7 | SeriesEstimate |
| 2 | 2 | 2 | 40 | 10.0 | 1.413768029146e-14 | 5.584991408954e-15 | 1.287123869932e-14 | 9.999999999999997e-1 | 2.096371778558e-17 | SeriesEstimate |
| 2 | 2 | 2 | 6 | 14.0 | 8.054317816364e-1 | 8.549442999001e-1 | 1.174585080274e0 | 1.000000000000001e0 | 2.000000000000e0 | UnitaryFallback |
| 0 | 0 | 0 | 14 | 6.0 | 1.544582889113e-6 | 7.987644635952e-6 | 8.135613260923e-6 | 1.000000000000000e0 | 9.650976927405e-4 | SeriesEstimate |
| -2 | 1 | 2 | 14 | 6.0 | 1.346907848698e-5 | 6.170903966994e-5 | 6.316186865723e-5 | 9.999999999999998e-1 | 2.334047401619e-2 | SeriesEstimate |

## Interpretation

The bound concerns the exact projected flat operator for a unit-norm initial section at a single angular rank. It excludes finite-solver, eigendecomposition, and quadrature errors. Its f64 evaluation is not an interval certificate.

`UnitaryFallback` records the valid unitary norm bound when the positive majorant is not evaluated usefully. It is distinct from `SeriesEstimate` and must not be presented as a computed positive-series value.

At L=40 and x=10, the observed projected error exceeds the tiny operator-bound estimate. This is a numerical-precision limitation of the comparison; this plot does not rigorously separate the individual solver and quadrature errors.

At L=6 and x=14, finite norm is approximately one while the projected L2 error is approximately 0.8054. Norm conservation alone therefore does not establish angular accuracy.

## Reproduction

```bash
python BASS_Flat_Streaming_Control_20261205.py
```

The script uses the adjacent byte-identical source log by default. Requirements: Python 3 and matplotlib.

Recorded log scope:

```text
# scope=unit_initial_single_rank_source_free_flat; x=c|k|Delta_eta_conf; d_eta_conf=dt/a; Fourier=exp(+ik.x)
# exact_operator_bounds; floating_evaluation=not_interval_certified; quadrature_n_theta=192
```
