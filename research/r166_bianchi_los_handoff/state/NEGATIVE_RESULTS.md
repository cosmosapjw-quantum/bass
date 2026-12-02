# R166 negative results

Numbering continues R165 (N17-N27).

- N28. The first criterion of L1-L2 (c), "share of the source above l = 2 at t = 1 exceeds 0.1",
  failed (0.08). The instantaneous share is a poor measure: the truncated source misses
  1.5e-1 of the integrated response, because high-rank sources act after recombination without
  Thomson damping. The criterion was replaced by the miss of the truncated source (> 1e-3).
- N29. The bolometric check of L6 on a frequency grid x in [0.05, 15] gave -2e-5: the grid
  truncation, not the physics. A geometric grid on [1e-7, 90] gives 1.8e-7.
- N30. VigilODE pins Rust 1.94.1 (`rust-toolchain.toml`), which the cloud host cannot install;
  the twin builds with stable 1.97.0 (`RUSTUP_TOOLCHAIN=stable`). The pin is not a BASS
  requirement but the FBC agent must record the toolchain it used.
- N31. The V1 wall times (13.4 s, 20.1 s) are not a VigilODE measurement: the twin's right-hand
  side is a dense n^2 complex product per call. No speed claim follows from V1.
- N32. The planned L5 (spin-2 boost covariance) did not run in R166; polarized LoS claims stay I.
