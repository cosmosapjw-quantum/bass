# Baseline execution and independent temporal probe

1. Materialize the complete original tree at e95b6bea and verify the two crate trees and Python tests exist.
2. Run the native bootstrap and full pytest from that immutable checkout and record wall time and exit status. Build the complete locked release Rust suite in parallel; run each named diagnostic with exact name and capture, using the library test binary.
3. Separately run the signed collision-block experiments with the built native extension available. Compare against a closed-form propagator and report matrix-free integer work counters. The oscillator rotation commutes with dipole collision damping.

Observed before scientific runs finished, on the baseline checkout:

~~~
e95b6bea7d5debe16087a0b3cbdbb139edfee6a7
49585d9d4eb2241d0f483da5a2cb5a8a4e7a6d78
_rustcore present
rust/bass_integrated present
tests present
Pristine tracked baseline and required directories verified.
~~~

R161 prior logs and references are at research/r161_cloud_approxfree_dual. Build duration and current suite counters are recorded separately from the R161 comparison.
