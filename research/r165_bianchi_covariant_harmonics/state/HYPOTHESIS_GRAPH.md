# R165 hypothesis graph

Decisions: PROMOTE, HOLD, REJECT, REOPEN. Review was by the author with numerical checks; no
independent reviewer ran (no subagents without a user request).

| node | statement | depends on | decision | kill criterion |
|---|---|---|---|---|
| K1 | the generalized harmonic is the twisted matrix coefficient Delta^(-1/2) <pi(g) psi, u>; D^2 Q = -k^2 Q becomes H_pi psi = k^2 psi | E16, S6 | PROMOTE | coordinate Laplacian differs from the block Laplacian (VN23) |
| K1-alt | untwisted coefficient, or the twist Delta^(+1/2) | - | REJECT | H1: O(1) residual in class B |
| K2 | tensor harmonics on V_pi (x) (R^3)^l with the frame connection; curvature terms R_ab, S_ab | E18 | PROMOTE | identity residual above round-off (VN24) |
| K3 | comoving harmonics exist iff the H_pi(s) commute | E19 | PROMOTE | an LRS case with non-commuting H_pi(s) |
| L1 | block streaming skew-adjoint only with the twist | E20 | PROMOTE | non-skew block (VN25) |
| L2 | Lanczos kappa_l generalize the FLRW hierarchy; selection rule from S_ab | E21 | PROMOTE (closed and anisotropic IX); HOLD open-FLRW higher ranks (R*) | FLRW mismatch; impurity at l <= 2 |
| Y1 | V and round IX sky projections reproduce FLRW radial functions | E22 | PROMOTE | isotropic misfit above 1e-8 (VN30) |
| Y2 | anisotropic sky content linear in eps at small radius | E23 | HOLD (I) | ratio far from 2 at small chi |
| P1 | semidirect Plancherel in the p-picture; orbit form = Duflo-Moore | E24 | PROMOTE (formula); HOLD (identification R*) | A0 != 1 or A1 != R/6 (VN26) |
| P2 | IX normalization | E25 | PROMOTE | heat coefficients off |
| P3 | VIII constants c1c2c3/4pi^2 for both series | E26, E27 | PROMOTE (shape and constants by sum rules; densities R*) | A0, A1 or A2 off; (kappa_P, kappa_D) != (1, 1) (VN27) |
| P3-alt1 | tau-blind density nu tanh(pi nu) | - | REJECT | H5(c): A1 -0.516 vs -0.464 |
| P3-alt2 | one series only, or separate constants | - | REJECT | H5(c), (d) |
| C1 | Gauss and Gauss-Radau brackets replace Berezin-Lieb, also for VIII | E28 | PROMOTE | a bracket excludes the exact value (VN28) |
| C2 | interlacing bracket for infinite VIII block traces | E28 | PROMOTE | bracket excludes the exact trace |
| S1 | VI_h strip for normal M, items (i)-(iii); VI_0 closed form | E29 | PROMOTE | a zero inside the proven strip (VN29) |
| S2 | opposite-sign transition; windowed rates at the local strip | E30 | HOLD (I) | rate outside 5 % of the local strip |
| S3 | non-normal M with D < 0 | - | OPEN | - |

Alternatives considered and set aside

- Berezin-Lieb for VIII: needs coherent states with a resolution of the identity; the principal
  series is not square integrable. Replaced by C1.
- Fixing the VIII constants by A0 alone: cannot separate the two series (E27).
- Plancherel via an explicit Duflo-Moore operator for covariances: not needed in the p-picture
  (as Volume X Section 6.3 argued); the orbit form is kept as a check.
