# R164 hypothesis graph

Decisions: PROMOTE, HOLD, REJECT, REOPEN. Review was by the author with numerical checks; no
independent reviewer ran (no subagents without a user request).

| node | statement | depends on | decision | kill criterion |
|---|---|---|---|---|
| G1 | the generalized harmonics of RKTE Ch. 4 are a change of representation for Vols VIII-IX with no change of physics | S1, E1, E2 | PROMOTE | any coefficient of Vol IX (5.9) not reproduced (VN16) |
| G2 | polarization in weight form: drift V.D - i s omega_s, band \|dj\| <= 2 | E3 | PROMOTE | generated operator differs from the formulas (VN16) |
| G3 | observer change by explicit rank mixing, parameter v l | E4 | PROMOTE | stress tensor not covariant; amplitudes off (VN17) |
| P1 | positivity of reconstructions and covariances by Fejer/Abel-Poisson filters and Schur tapers | E5, E9 | PROMOTE | negative filtered values (VN18) |
| A1 | goal-oriented indicator I_goal controls the output change under L_max -> L_max + 1 | E6 | HOLD (identity D, estimator A) | I_goal small while the output changes (VN21) |
| B1 | class B observables depend only on data on K_obs; global completion is an unobservable witness | S4, geometric uniqueness | HOLD (R*/I) | window dependence of the sky that does not fall with width (VN22) |
| B2 | fibre-covariance bandwidth set by the analytic strip pi/(2\|a\|), independent of k | E7, E8 | PROMOTE for V and VII_h with n2 = n3; HOLD for the exact-symbol bound; OPEN for VI_h | rate depends on mean k or decays slower (VN19) |
| IX1 | IX sky projection has one multipole rank per block | E10 | PROMOTE | off-rank content above roundoff |
| IX2 | IX covariance banded with 6j coefficients, odd offsets allowed | E11 | PROMOTE (radial ray map) | multipole route differs from the full block sum (VN20) |
| IX3 | Berezin-Lieb brackets bound SCI18 block traces | E13 | PROMOTE (symbols D, theorem R*) | bracket violated |
| IX4 | semiclassical normalization (Weyl law, genus-one level curves) | E14 | HOLD (I) | Weyl error growing with j |
| V1 | VIII compact quotients inside the Bianchi group exist | E15, S4 | PROMOTE | none (elementary construction) |
| V2 | VIII dictionary covariance banded by an analytic-symbol argument in 3D | B2 analogy | HOLD (I, 3D check open) | 3D windowed covariance decays slower than predicted |
| F1 | FRG constructs map onto BASS objects (Vol X Section 5 table) | S2, S3 | organizing only, not a physics claim | - |

Alternatives considered and set aside

- Hard banding of covariances: breaks positivity (C5), replaced by the Schur taper.
- A Plancherel formula with Duflo-Moore operators for class B: not needed for covariances defined by functional calculus (Vol X Section 6.3).
- Twisted-periodic VIII domains as default: possible after the correction, impractical for weakly curved models; causal windows stay the default.
- Full (2j+1)^2 block sums for IX at high l: replaced by the multipole route for the radial part.
