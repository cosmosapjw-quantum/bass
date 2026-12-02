# R164 negative results

Numbering continues R163 (N1-N10).

- N11. Hard banding of a positive semidefinite covariance is not positive: on the windowed
  Bianchi V fibre covariance, bands of 2, 4 and 8 grid steps give smallest eigenvalues
  -9.0e-2, -1.0e-1 and -7.5e-2 of the norm (C5). Use the Schur taper (D17).
- N12. Partial harmonic sums of a positive intensity are not positive: a narrow beam truncated
  at l <= 12 reaches -12 % of its maximum (C4). Truncated H reconstructions need a filter or a
  realizability check.
- N13. The Racah-formula Clebsch-Gordan routine overflows double precision at j = 20 (products
  of factorials) and silently corrupted rank contents in a first run of C7; tensor operators
  built from the ladder operators are stable to j = 80. Numerical note for code generation.
- N14. The minimum level spacing of the IX block does not locate the separatrix: near the
  stable axes the levels pair into tunnelling doublets with exponentially small splittings.
  The smoothed density does locate it (C7(d)).
- N15. Volume IX Section 11 claimed that VIII has no compact quotient with the Bianchi group;
  wrong (Volume IX Addendum B, Volume X Proposition 8.1).
- N16. A first form of the rank-mixing test assumed amplitude growth exactly linear in l; the
  exact first-order amplitude is v (l+1)(l+k)/(2l+1), which is linear only asymptotically. The
  test now compares with the exact coefficient (C3).
