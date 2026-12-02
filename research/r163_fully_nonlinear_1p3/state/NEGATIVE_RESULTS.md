# R163 Negative Results

Kept so that later rounds do not repeat them.

N1. Least-squares identification of the a and n evolution equations with a basis of products
of kinematic and commutation variables failed (residual 1e-3 against a left side of 1e-2).
Cause: the basis lacked the frame-derivative terms of Omega and of H. The equations were then
derived from the Jacobi identity (Vol IX (3.14)) and checked to 4e-28 and 1.3e-27. Lesson: fit
only over a basis that contains every admissible derivative term; prefer derivation plus check.

N2. The first PSTF coupling check reported mismatches of 1e286 for the acceleration (l-1) and
shear (l-2) couplings. Cause: those coefficients vanish for particular (k, l) pairs (for example
the acceleration l-1 coupling at k = l+1), and the relative error was normalized by a zero. Fix:
normalize by the size of the full operator. Lesson: a coefficient test must handle exact zeros.

N3. Omega sign: the R163 scripts define Omega_chk with the opposite sign to the dossier's Omega
(Vol II (2.25)-(2.26), W = [Omega x]). Stating equations in the script convention would have
contradicted Vol II. Resolved by the map Omega = -Omega_chk.

N4. A screen-transport test that subtracted (b.V) e separately from g x b reported a mismatch of
0.125. Cause: double counting; g x b already contains the component -(b.V) e. The rigid-rotation
statement db = g x b holds to 4e-41.

N5. Matter-frame (F1) evolution is not a usable primary scheme: vortical congruences have no
orthogonal slicing and dust congruences cross.

N6. Direct 3+1 nonlinear evolution at l = 2500 is out of reach on the target hardware and on any
single node: about 5600^3 cells (Vol IX section 12).

N7. Not resolved: why the Koike–Tanimoto–Hosoya statement excludes compact quotients of general
Bianchi VIII with the Bianchi group although the universal cover of SL(2,R) has cocompact
lattices. The operative decision (causal-window domains for VIII) does not depend on the answer,
but the statement should be re-read in the original before it is cited as a premise elsewhere.

N8. The number-current equation (Vol IX (4.2)) has no script of its own in R163; it is marked I
and checked at run time (VN11).

N9. Design exclusion (R163b): a VigilODE local collision substep inside an exact-collision Strang
split is not used as a default, because R161 Proposition 2 gives that split a numerical viscosity
h/2 in the stiff limit. VigilODE enters unsplit (V1) or as the implicit-stage solver of IMEX (V2).

N10. Withdrawn (R163b): the Section 12 table of configurations for an 8 GB accelerator with fixed
L_max and fixed multipole reach, superseded by the user's CPU-only, no-hard-coded-bound decision.
The scaling relation (Vol IX (12.1)) replaces it.
