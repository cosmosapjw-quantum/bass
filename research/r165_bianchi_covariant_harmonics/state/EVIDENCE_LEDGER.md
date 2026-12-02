# R165 evidence ledger

Status: SUPPORTED (source read and the claim matches), DERIVED (derived here with a check),
INFERENCE_ONLY (argued, no check), RECALLED (not re-read in R165). Numbering of derived results
continues R164 (E1-E15).

## Sources

| id | source | claims used | status |
|---|---|---|---|
| S6 | Dossier Vol. VIII (repository copy): Lemma 1.1, Props 1.2, 1.3, Remark 1.4, Props 2.2, 2.4, 2.5 and the Plancherel paragraph, Prop. 3.3 (SCI18), plan table B1.4 | modular character, frame operators, Laplacian, p-picture, IX and VIII K-type models, sum rule | SUPPORTED (re-read) |
| S7 | Dossier Vol. X (repository copy): Props 3.1, 6.2, 7.1, 7.4, Sections 6.3, 8.4, 9 | drift, strip pi/(2\|a\|), IX single-rank projection, Berezin-Lieb, open items | SUPPORTED (re-read) |
| S1, S2 | RKTE Ch. 4; FRG Vol. I Thms XII.1, XVI.3 (read for R164) | rest-space tensors; truncated moment problem and completion interval; kernel criterion | SUPPORTED in R164; used through Volume X |
| S8 | A. Comtet, Ann. Phys. 173 (1987) 185, doi:10.1016/0003-4916(87)90098-4 | hyperbolic Landau levels, density of states | RECALLED (not read in full) |
| S9 | L. Pukanszky, Math. Ann. 156 (1964) 96, doi:10.1007/BF01359927 | Plancherel densities of the universal cover of SL(2,R) | RECALLED (not read in full; also quoted in Vol. VIII) |
| S10 | Duflo and Moore 1976; Golub and Meurant 2010; Krein and Nudelman 1977; Gilkey 1995; DLMF 10.32.9, 14.3 | Duflo-Moore operator; Gauss-Radau errors; Markov-Krein extremality; heat coefficients; Bessel and Legendre forms | RECALLED |

## Derived results (Volume XI)

| id | claim | status | evidence |
|---|---|---|---|
| E16 | -Delta_LB Q_psi = Q_(H_pi psi), H_pi = \|a\|^2 - sum dpi(e_a)^2 on every type; untwisted fails in class B | DERIVED | H1(a) <= 2.5e-10 (ten types); untwisted 1.3-1.8 |
| E17 | VIII K-type matrices and chains | DERIVED | H1(b) <= 4.5e-13 |
| E18 | rank-l equation, Y_b skew; Ricci intertwining; PSTF divergence with S_ab; FLRW 6K | DERIVED | H2 <= 6.7e-10; symmetry 1e-16 vs 0.38-0.79 untwisted |
| E19 | comoving harmonics iff the H_pi(s) commute; I, LRS IX, LRS VIII, isotropic | DERIVED | H4(b) 2.8e-14 |
| E20 | div_S V = 2 a.e; block streaming skew only with the twist | DERIVED | H3(a) 1.9e-15 vs 0.61-0.83 |
| E21 | Lanczos kappa_l: closed FLRW values and termination at 2j+1; ranks 1, 2 pure; admixture from l = 3 via S_ab | DERIVED (closed) / RECALLED (open-FLRW higher ranks) | H3(b) 3.2e-13; H3(c) |
| E22 | sky projection: V gives open hyperspherical Bessel; round IX closed ones, zero for l >= 2j+1 | DERIVED | H9(a) 3.0e-10, Legendre form 3.3e-15; H9(b) 4.5e-10, 7.5e-15 |
| E23 | anisotropic sky content O(eps) (IX at small chi; VI_h near V) | INFERENCE_ONLY (structure DERIVED) + numerical | H9(c) ratios 2.13, 1.91; H9(d) 2.00 |
| E24 | semidirect Plancherel in the p-picture, ten types; orbit form for V | DERIVED; Duflo-Moore identification RECALLED | H6 |
| E25 | IX normalization c1c2c3/16pi^2; SU(2) vs SO(3) local | DERIVED | H4 |
| E26 | VIII constants c1c2c3/4pi^2 for both series; tau-dependence needed | DERIVED (reduction, constants) / RECALLED (densities S8, S9) | H5(a)-(e) |
| E27 | (kappa_P, kappa_D) identifiable from (A0, A1); A2 independent | DERIVED | H5(d): det -0.133, -0.183 |
| E28 | Gauss <= <u\|f(H)\|u> <= Gauss-Radau; interlacing trace bracket | DERIVED (application) / RECALLED (error formulas) | H7 |
| E29 | VI_h strip: same sign pi/(2 lambda_1) sharp; opposite sign >= pi/(2(lambda_1+\|lambda_2\|)); VI_0 closed form | DERIVED | H8(a), (b) |
| E30 | opposite-sign transition and windowed rates at the local strip | INFERENCE_ONLY + numerical | H8(b), (c): -1.7 %, -2.0 % |

## Recalled, not re-read in R165 (may not serve as premises until checked)

S8, S9, S10 above; Abbott and Schaefer 1986; Ellis and MacCallum 1969; Milnor 1976; Arnold 1966.
