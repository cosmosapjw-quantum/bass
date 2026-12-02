# R164 evidence ledger

Status: SUPPORTED (source read and the claim matches), DERIVED (derived here with a check),
INFERENCE_ONLY (argued, no check), RECALLED (not re-read in R164).

## Sources read

| id | source | claims used | status |
|---|---|---|---|
| S1 | RKTE report, Ch. 4 (pp. 55-77): (4.1)-(4.2), Thm 4.1, (4.8), (4.14)-(4.23) incl. Thm 4.2, (4.26)-(4.29), (4.31)-(4.37), Prop 4.3, (4.39), Prop 4.4 (4.45)-(4.52), Sec. 4.9, (4.67)-(4.72) | isotypic decomposition with multiplicity spaces; matrix-unit kernels; positive generating operator and tail bound; bipolar basis; weighted Gaunt and axial streaming; Wang eth and Bochner block; gradient recoupling; all-rank raw-moment transport; observer change mixes ranks; interface observability test | SUPPORTED (report's own derivations); (4.34), (4.36), (4.46), Thm 4.2 re-derived numerically (C1, C2, C4) |
| S2 | FRG Vol. I: Thm II.1, II.2, Prop II.3, Thm IV.6, Sec. VI (lim^1, Milnor, Prop VI.3), Thm XII.1-XII.3, Thm XVI.1 and eq. (239), Thm XVI.3, Sec. XXI | common-witness completion; coherent composition; lifting complex; derived inverse limits; matrix Hausdorff realizability and completion interval; defect composition; kernel criterion and least gain | SUPPORTED (read) |
| S3 | FRG Vol. II: introduction, Sec. II (Props II.1, II.2), Sec. VIII.F, Sec. IX intro | common-witness completion; witnessed composition under closed limits; image-source bookkeeping by group words | SUPPORTED (read) |
| S4 | H. Kodama, arXiv:gr-qc/0109064 (via fetched summary of the ar5iv page) | IV and VI_h (h != 0, -1) cannot be compactified; compact III-symmetric systems always have larger symmetry; compact V and VII_h are always isotropic (H^3 quotients, no moduli); the fundamental group of compact SL2R~ models can be embedded in the smallest group VIII_L, correcting an earlier claim; with fluid generic VIII_L metrics; vacuum forces P13 = P23 = 0 | SUPPORTED (summary of the source; exact wording not quoted beyond short phrases) |
| S5 | Tanimoto, Koike, Hosoya, gr-qc/9604056, 9705052 (search snippets) | Teichmuller deformations of compact homogeneous universes | SUPPORTED (snippets) |
| S6 | Dossier Vols VIII and IX (repository copies) | p-picture, fibre operator, sky covariance formulas, plane-wave dictionary, open items; normal-frame system, photon drift, PSTF hierarchy, Addendum A | SUPPORTED (read) |

## Derived results (Volume X)

| id | claim | status | evidence |
|---|---|---|---|
| E1 | Vol IX drift V = RKTE xi + Omega x e - Gamma(e,e) | DERIVED | C1(b) 8.9e-16 |
| E2 | RKTE (4.46) all-rank raw moments | DERIVED | C1(a) 2.7e-14, l <= 4 |
| E3 | polarization drift in weight form, -i s omega_s, band \|dj\| <= 2, Omega part j-diagonal, isotropic n -> i s nu/2, L=1 diagonal -sm/(j(j+1)) | DERIVED | C2 <= 7.9e-13 |
| E4 | observer change: stress tensor covariance; mixing amplitudes -v(l+1)(l+k)/(2l+1), v l(l+1-k)/(2l+1) | DERIVED | C3 6.8e-15; 2.1e-4 (second order) |
| E5 | Fejer-type SO(3) kernel: band-limited multipliers in [0,1]; Abel-Poisson integer multipliers z^{2l} | DERIVED | C4 <= 9.3e-13 |
| E6 | goal-oriented identity (FRG eq. 239 instance) | DERIVED (algebra) | none numeric |
| E7 | analytic strip pi/(2\|a\|) of the leading symbol for W_p = p^2 e^{2at} | DERIVED | proof in Vol X Prop 6.2 |
| E8 | off-diagonal decay rate of the windowed fibre covariance equals the strip | INFERENCE_ONLY + numerical support | C5: 1.546/1.539/1.548 vs 1.571 |
| E9 | hard banding breaks PSD; Schur taper keeps it | DERIVED | C5 -9.0e-2 vs +4.8e-4 |
| E10 | IX single-rank sky projection; hyperspherical radial factor | DERIVED | C6 2.2e-11, 4.5e-14 |
| E11 | IX banded covariance with 6j symbols; odd offsets | DERIVED | C6 6.6e-16; band ratios 1.96, 3.85 |
| E12 | IX block: even ranks; eps^{L/2} decay; propagated rank-2 ~ tau j eps | DERIVED (selection) / INFERENCE_ONLY (scaling) | C7(a), (b) |
| E13 | Berezin-Lieb brackets with verified symbols; width ~ 1/j | DERIVED (symbols), RECALLED (theorem) | C7(c) |
| E14 | level curves genus one; Morse saddle at c_2^2; Weyl law O(1) | DERIVED (geometry) / INFERENCE_ONLY (Weyl) | C7(d) |
| E15 | VIII compact quotients inside the Bianchi group | DERIVED (elementary) + SUPPORTED (S4) | Vol X Prop 8.1 |

## Recalled, not re-read in R164 (may not serve as premises until checked)

Berezin 1972 and Lieb 1973 (inequality); Varshalovich et al. (tensor operators); Goldberg et al.
1967; Hajian and Souradeep 2003; Abbott and Schaefer 1986; Paley and Wiener; Schur 1911; Becker
and Rannacher 2001; Chernoff 1973; Choquet-Bruhat and Geroch 1969; Corvino 2000; Chrusciel and
Delay 2003; Selberg 1956; Thurston 1997; Barrow and Kodama gr-qc/0012075.
