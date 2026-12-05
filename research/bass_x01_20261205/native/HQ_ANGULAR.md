# Angular control at high opacity

At the coefficient point Σ=(0.25,0.25,−0.5), a=n=0, ν(η)=10^5 exp(−η), the original H/Q diagnostic compares signed quadrupole stress after one e-fold, relative to the directional Q solution. It integrates the same unpolarized Thomson physics in both representations. We held the H cutoff and numerical method fixed to vary Q angular resolution, then held Q fixed to vary the H cutoff, and independently varied the output segments. The patch adds measurements only to an isolated copy of the original test module. In Bianchi I the curvature remap branch is inactive throughout.

| H ℓmax | Q θ×φ | segment | H Πzz | Q Πzz | absolute H/Q difference | relative |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 16×32 | 1 | 9.05731073e-6 | 9.08048211e-6 | 2.31714e-8 | 2.55178e-3 |
| 8 | 16×32 | .1 | 9.05731073e-6 | 9.08047965e-6 | 2.31689e-8 | 2.55151e-3 |
| 8 | 16×32 | .025 | 9.05731073e-6 | 9.08049057e-6 | 2.31798e-8 | 2.55271e-3 |
| 8 | 24×48 | 1 | 9.05731073e-6 | 9.05715278e-6 | 1.57942e-10 | 1.74383e-5 |
| 12 | 16×32 | 1 | 9.05731029e-6 | 9.08048211e-6 | 2.31718e-8 | 2.55183e-3 |

The only single-axis refinement that substantially reduced the measured discrepancy was the Q angle grid (146.7-fold). Its mapped constant-mode defect max|K1−1| dropped from 4.57237e-9 to 9.08162e-14. For the synthetic constant input the instantaneous full collision residual is ν(K1−1); at the endpoint ν=10^5/e per e-fold. Higher angular resolution thus reduces one measurable leakage channel. Equality of H and Q with the continuum, and sufficiency of this single indicator to control general anisotropic states, remain open.

## Replay

Use a separate worktree at e95b6bea7d5debe16087a0b3cbdbb139edfee6a7. Apply hq_segment_measurement.patch at its root. From _rustcore run cargo test --offline --release --locked --lib perturb::background::tests::x01_hq_segmentation -- --ignored --exact --nocapture. The stock product files require no changes to use the recorded evidence.
