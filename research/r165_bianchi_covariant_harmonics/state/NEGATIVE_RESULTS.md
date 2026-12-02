# R165 negative results

Numbering continues R164 (N11-N16).

- N17. Untwisted matrix coefficients exp(i q.x) phi(t) fail the harmonic equation in class B
  by 1.3 to 1.8 (relative) and pass in class A (H1(a)). The twist Delta^(-1/2) is required.
- N18. A first H2 design expected the gradient-intertwining and PSTF identities to fail without
  the twist. They hold for any representation of the frame algebra because C^k_ij a_k = 0. The
  discriminating test is self-adjointness of the block Laplacian (0.38-0.79 untwisted) and the
  bound <H> >= |a|^2.
- N19. VIII: the tau-blind principal density nu tanh(pi nu) reproduces A0 but gives
  A1 = -0.516 against -0.464 (LRS) and -0.745 against -0.683 (anisotropic) (H5(c)).
- N20. VIII: the principal series alone carries 62 % (LRS) or 58 % (anisotropic) of A0; neither
  series alone satisfies the sum rule (H5(c)).
- N21. SU(2) and SO(3) normalizations agree to 1e-15 in the heat expansion; sum rules cannot fix
  the global group (H4(c)).
- N22. H7(c) first flagged a bracket violation of 5e-12 relative: the reference trace came from
  a separate eigensolver call; agreement is at round-off. The comparison now allows 1e-12.
- N23. H1(b) first compared the VIII chains with truncated matrices including the window edges
  and failed by 2.7e2; the edge K-types miss intermediate states of E_+ E_-. Interior rows agree
  to 1e-13.
- N24. The rank impurity at l = 3 in anisotropic IX falls by 2.75 (not 2) from eps = 0.1 to 0.05:
  the second-order term is large there (H3(c)). The l = 4 ratio is 2.04, beta_(2j+1) 1.97.
- N25. The termination-breaking ratio in the sky projection is 1.58 at chi/2 = 2, not 2: the
  geodesic drift is of order eps chi^2 and is not small there. A first test over all radii
  failed; the linear regime is tested at the two smallest radii (H9(c)).
- N26. For non-normal VI_h with a negative cross term the half-plane argument gives no strip;
  no bound is claimed (Volume XI Remark 9.3).
- N27. The semidirect sum rule with an expm per grid point took 367 s; precomputing exp(t M^T) on
  the grid once per type gives the same numbers in 65 s (H6). Numerical note for code.
