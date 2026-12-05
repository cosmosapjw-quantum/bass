# R165 checks (dossier Volume XI)

Each script prints its residuals and ends with `H<n> PASS` or `H<n> FAIL`. Run from this
directory with Python 3 (numpy, scipy, mpmath):

```
for f in check_*.py; do python "$f"; done
```

`r165_common.py` holds the shared machinery (frame conventions, structure constants, Koszul
connection, Ricci tensor, heat coefficients, spin matrices, the VIII K-type chains, sphere
quadrature). Every script below loads it.

| id | script | claim (Volume XI) | result (2026-12-03) | time |
|---|---|---|---|---|
| H1 | `check_harmonic_equation.py` | Prop. 3.1: twisted matrix coefficients solve the harmonic equation, `-Delta_LB Q = Q[H_pi psi]`; VIII K-type model | coordinate Laplace-Beltrami residual 5.5e-11 to 2.5e-10 for ten semidirect types; untwisted 1.3 to 1.8 in class B; VIII algebra, Casimir and chains <= 4.5e-13 | 0.5 s |
| H2 | `check_tensor_harmonics.py` | Prop. 3.2: rank-l harmonic equation, Ricci intertwining, PSTF divergence, FLRW 6K shift | IX <= 2.3e-16 (6K shift 1.1e-15 round, 1.1 anisotropic, as it must); class B P3 <= 6.7e-10; Laplacian symmetry 1e-16 twisted against 0.38 to 0.79 untwisted; `<H> - abs(a)^2` 2.2 to 3.0 | 0.6 s |
| H3 | `check_block_streaming.py` | Props. 4.1, 4.2: block streaming skew-adjoint only with the twist; generalized kappa_l | skew to 1.9e-15 twisted, 0.61 to 0.83 untwisted (class B); round IX beta_l equal the closed-FLRW kappa values to 3.2e-13, stop at l = 2j+1; anisotropic: ranks 1, 2 pure, impurity ratio 2.75 and 2.04 at l = 3, 4, beta_(2j+1) ratio 1.97 for eps 0.1 to 0.05 | 3.4 s |
| H4 | `check_plancherel_ix.py` | Prop. 7.2: IX Plancherel normalization | A0 = 1, A1, A2 exact (round, LRS), A1 6e-8 and A2 4e-6 (anisotropic, fit truncation); symmetric-top spectrum 2.8e-14; SU(2) and SO(3) agree to 1e-15 for s <= 0.095 | 0.8 s |
| H5 | `check_plancherel_viii.py` | Prop. 7.3: VIII Plancherel constants | 2D hyperbolic Landau a1, a2 to 2.8e-6; 3D A0 to 9e-9, A1 to 1.3e-6, A2 to 7.6e-5 (LRS and anisotropic); principal alone 0.62 / 0.58 of A0; tau-blind density misses A1 (-0.516 against -0.464); (kappa_P, kappa_D) = (1, 1) to 4e-6 | 34.3 s |
| H6 | `check_plancherel_semidirect.py` | Prop. 7.1: semidirect p-picture and orbit (Duflo-Moore) form | A0 = 1 and A1, A2 for ten types; V exact 4.1e-11; II Landau 3.5e-10; orbit form 4.1e-11 | 64.7 s |
| H7 | `check_certified_traces.py` | Section 8: Gauss and Gauss-Radau brackets, interlacing trace bracket | IX relative width 3.8e-7, 1.6e-7, 4.9e-8 at depth 3 (Berezin-Lieb 0.115, 0.050, 0.023); VIII depth 8: 5.0e-9 and 9.4e-8 (heat), 8.0e-4 and 3.3e-5 (H^-3/2); trace bracket width 4.4e-5, 4.3e-11, round-off for windows 12, 20, 32 | 0.1 s |
| H8 | `check_vih_strip.py` | Section 9: VI_h strip | same sign: minimum 1.57108 >= 1.57080 and 1.20836 >= 1.20830; opposite sign: minima inside [pi/(2(l1+abs(l2))), pi/(2 max)], non-decreasing in (xi^2+c^2)/W_min; windowed decay rates 1.5434 and 2.5660 against local strips 1.5708 and 2.6180 | 9.1 s |
| H9 | `check_isotropic_sky_projection.py` | Section 6: sky projection on geodesic spheres | Euler-Arnold vs Koszul 8.9e-16; V against open-FLRW Phi^nu_l 3.0e-10 (Legendre form 3.3e-15); round IX against closed Phi^nu_l 4.5e-10, l >= 2j+1 content 7.5e-15; anisotropic IX termination breaking ratio 2.13, 1.91 (small radii); VI_h near V misfit ratio 2.00 | 9.2 s |

Timings: one core of the cloud container, Python 3 with numpy and scipy; total 123 s.

Notes
- H5 and H4 fit the heat-kernel diagonal by a degree-5 polynomial in s on a short-time grid;
  their A2 tolerances (5e-4 relative) reflect the truncation of that fit, not the formula.
- H7(c) compares against a reference trace from a separate eigensolver call; agreement at the
  widest window is at round-off (the printed width is -2.4e-15).
- H8 Newton starts that leave the strip are discarded silently (`np.errstate`).
- H9(c) measures the linear regime at the two smallest radii; at x = chi/2 = 2 the geodesic
  drift from one-parameter subgroups is of order one and the ratio falls to 1.58.
