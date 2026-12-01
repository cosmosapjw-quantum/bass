# R155-CLOUD theory loop: the quadrupole tensor of regular Bianchi skies

Ten phases of the research harness (contract, evidence, claim audit, hypothesis space,
adversarial review, mathematical checks, verification design, decision, formalization,
closeout). Base: BASS `4f429764` (R154 F0-1 on top of R153), REC `bd301edd`, REI
`38fa3f39`, htt_base `3a21b92c` (R154). Numbers quoted as measured come from
`RESULTS/*.json` of this directory and, for the Planck vector, from htt_base
`R155_CLOUD_CONVERGENT_CLOSURE_20261201/COMMANDER_TENSOR.json`. Statements are marked
Derived, Measured, Assumed or Open.

Conventions. eta = ln a. Hubble-normalized structure constants N_ab, A_a, shear
Sigma_ab = sigma_ab / H, trace-free 3-curvature S_ab, deceleration q. Sky functions use
the outward direction n; tensors act as T(n) = T_ab n_a n_b. Polarization follows HEALPix
(COSMO): Q + iU = -sum (E + iB)_lm 2Y_lm with the basis (e_theta, e_phi).

## Phase 1 - Contract

Question. After R153 and R154 the producer delivers the nonperturbative background sky
of every Bianchi type from a defined (regular) initial state. Which observable content
of that sky can the existing Planck reduction of htt_base constrain, for which types, and
what does the answer imply for the six papers and the seven cross routes of the R78
science graph (60 nodes), without adding nodes?

In scope. (i) The structure of the regular sky at leading order in the spatial curvature
and its corrections. (ii) The classification of Bianchi types under that observable.
(iii) An estimator on the committed R105 Commander coefficients and its limits.
(iv) The four R154 audit items that need derivation or experiment (A3, A5, A6, A7) and the
dispositions of Q1 to Q4. (v) Ceilings implied for the other probes.

Out of scope. Decaying (irregular) shear and vorticity modes as a fitted family; any
inhomogeneity; a new likelihood on maps; new nodes in the science graph.

Completion bar. Each claim has a derivation and an independent numerical check or is
marked Open; the estimator returns numbers on the real committed vector; every survivor
has a kill criterion (Phase 8).

## Phase 2 - Evidence

E1 (R153, Measured). Regular mode Sigma = -c_Sigma(y, f) S(N, A) on any algebra;
divergence identity L(S) = 0; z = 1e5 -> 0 histories with Gauss residual at second order.

E2 (R154, Measured by the local session). R153 reproduced with deviation 0; independent
checks of the Codazzi sign, the regular coefficients and the Saha constants; atlas of 12
types; C_EE(2) / (tau^2 C_TT(2)) equal to 4.552e-3 - 4.554e-3 in ten types; drift of the
stream momentum of 1.2e-4 in VII_h; l = 1 gap of 1.6e-4 relative; first-order
convergence of the shear closure.

E3 (htt_base R105/R149, Measured). The Commander estimator: masked least squares at
Nside 2048 of monopole, dipole and five real l = 2 harmonics in T and five complex
spin-2 l = 2 harmonics (E + iB), beam and pixel window in the design. Committed
reductions: the observed 15-vector and 300 paired FFP10 CMB + noise vectors
(`COMMANDER_INPUTS.npz`).

E4 (literature). Pontzen and Challinor (2011) express nearly isotropic Bianchi dynamics
as non-interacting linear modes on FLRW and note arbitrarily long near-isotropic epochs
in types without an exact isotropic limit. Saadeh et al. (2016) fit Planck 2015
temperature and polarization with the general VII_h freedom (including VII_0, V, I);
their weakest limit is the regular tensor mode, (sigma_T,reg / H)_0 < 1.0e-6 (95 %), and
they do not fit the closed case, which they describe as inducing only a quadrupole. The
Planck 2018 isotropy paper states that the HFI end-to-end simulations add noise and
residual systematics computed on one fixed fiducial sky to the CMB realizations, that
they assume tau = 0.060, and that the largest scales of Q and U need caution.

E5 (science graph, R78/R149/R152). 42 science nodes (18 completed in scope), 11 source
qualifiers, 7 cross routes; no new acceptance since R78. P5 waits for a qualified
T/E/B atlas (B02, SQ-NATIVE) and its confrontation with Planck (B03, B04); the cross
routes wait for physical data at the level of the theory.

## Phase 3 - Claim audit

| Claim used below | Source | Status |
|---|---|---|
| S(N, A) and K as functions of the algebra | BASS `geom`, `initial.rs`; refit here on 10 final states to 4e-16 | supported |
| Regular coefficients, limits 1/(3 + 4f/5), 1/2 | R153 D2; R154 F0 (b) by an independent integrator | supported |
| Thomson quadrupole source and damping rates | Hu and White (1997) total-angular-momentum form | supported; re-derived for one scattering in D2 |
| R105 real basis and E + iB convention | `scripts/r105/commander_transfer.py` lines 18-36 | supported; checked with healpy in V3 |
| "1.0e-6" regular tensor limit | Saadeh et al. (2016) abstract | supported as quoted; their mode has a free twist parameter, so the number is not a limit on the quadrupole regime |
| FFP10 polarization null is adequate at l = 2 | none | unsupported; the B block is tested in V9 |
| R153 handoff: "old templates start near z = 1100" | R154 F0-5: they start at z = 1600 | misattributed in the handoff; corrected here |
| R153 handoff C5: "stream velocity x a constant to 1e-6" | D6 below | wrong as a criterion in a sheared background |

## Phase 4 - Hypothesis space

H1 (reduction). At leading order in the curvature the regular sky of every type is the
quadrupole of one trace-free tensor, with type-independent T and E transfer and no B.
H2 (classification). Types differ, at that order, only through the set of shapes that
S(N, A) can take; a next-order observable exists but is below cosmic variance at the
allowed amplitudes.
H3 (twist). Only the types with an isotropic geometry at finite structure constants
(VII_0, VII_h, and VIII as their neighbour) can carry a regular signal outside l = 2.
H4 (cross probes). The CMB limit on the tensor bounds the regular signal in every
low-redshift probe far below its sensitivity.

Alternatives considered. A1: class B terms linear in A enter the photon transport at the
same order and break H1. A2: the E convention of the solver differs from the estimator
by a sign or a factor. A3: the 8 % gap of a first z = 1e5 run is a failure of start
independence. A4: the B outlier of R149 is a cosmological signal. A5: the l = 1 gap and
the momentum drift of R154 are solver defects. Each is addressed in Phase 6.

## Phase 5 - Derivations

### D1 Leading-order reduction

Let s = |N| + |A| on the slice and suppose the history is regular, so that the only
anisotropy is the one driven by S = O(s^2). The structure constants obey N' = q N +
O(Sigma N), A' = q A + O(Sigma A); hence, with kappa(eta) = (aH)_0^2 / (aH)^2,

    S(eta) = kappa(eta) S_0 (1 + O(s^2)).                                       (D1.1)

The shear equation Sigma' = (q - 2) Sigma - S + 3 sum_i Omega_i Pi_i is linear with the
source S. A collisionless species obeys Theta(e)' = -Sigma_ab e_a e_b + (rotation of e),
and the rotation of e relative to the frame is of order N acting on a quantity of order
s^2. Thomson scattering maps a temperature quadrupole and an E quadrupole to the same
pair. Therefore, up to relative corrections of order s,

    Sigma = sigma(eta) S_0,  Theta_nu = th_nu(eta) S_0:ee,
    Theta_gamma = th_ga(eta) S_0:ee,  E tensor = p(eta) S_0,  B = 0,            (D1.2)

and no multipole above l = 2 is excited (Derived). The corrections are: l = 3 and B at
relative order s (transport by N and A), l = 2 and l = 4 at relative order s^2.

### D2 The scalar system and the transfer coefficients

    sigma' = (q - 2) sigma - kappa + (8/5) (Om_nu th_nu + Om_ga th_ga)
    th_nu' = -sigma
    th_ga' = -sigma - R [ (9/10) th_ga - (sqrt6/10) p ]                          (D2.1)
    p'     =        - R [ (4/10) p     - (sqrt6/10) th_ga ]

with R = x_e n_H sigma_T c / H per e-fold. The stress term follows from pi/E = (8/15)
times the temperature tensor. The collision matrix has eigenvalues 1 and 3/10. Regular
data deep in the radiation era: sigma = -kappa / (3 + 4 Om_nu / 5), th_nu = -sigma / 2,
photons in the quasi-static state (th_ga, p) = -(4/3, sqrt6/3) sigma / R.

The sky today is

    Delta T / T (n) = g_T Sigma0_ab n_a n_b,   g_T = th_ga(0) / sigma(0),
    E tensor        = g_E Sigma0_ab,           g_E = p(0) / sigma(0),            (D2.2)
    Sigma0 = -c_Sigma S_0,                     c_Sigma = -sigma(0).

One scattering, checked independently of (D2.1): unpolarized radiation with
temperature quadrupole Theta_ab scattered through depth d tau leaves
Q + iU = -(d tau / 10) Theta_ab m_a m_b in temperature units, m = e_theta + i e_phi,
i.e. an E tensor +(sqrt6 / 10) d tau Theta_ab in the HEALPix convention. So g_E / g_T is
positive and of order (sqrt6 / 10) tau times the ratio of the quadrupole at scattering
to the quadrupole today.

Closed forms (Derived). Einstein-de Sitter without scattering: c_Sigma = 2/5,
g_T = -1, so Delta T / T = (2/5) S_0:nn. In the reference flat LambdaCDM model the shear
passes a maximum of 1.11 times its present value near z = 0.5.

### D3 Classification under the leading-order observable

    b_ab = 2 N_ac N_cb - (tr N) N_ab,
    S_ab = b_<ab> - 2 eps_cd(a N_b)c A_d,   K = (tr N^2 - (tr N)^2 / 2) / 6 + A^2. (D3.1)

For N = diag(n1, n2, n3), A = 0: b = diag(n_i (n_i - n_j - n_k)). For N = diag(0, n2, n3),
A = (a, 0, 0), with d = n2 - n3 and r = sqrt((n2 + n3)^2 / 4 + a^2) / |d|,

    eig S = d^2 (-1/3, 1/6 + r, 1/6 - r),                                        (D3.2)

and the shape chi = sqrt6 tr S^3 / (tr S^2)^(3/2) is
chi(r) = sqrt6 (r^2 - 1/36) / (1/6 + 2 r^2)^(3/2): -1 at r = 0, 0 at r = 1/6, +1 at
r = 1/2, decreasing to 0 as r grows (Derived).

Isotropic set. S vanishes exactly on I = {N = n (e2 e2 + e3 e3), A = a e1} (flat and
open FLRW in a twisted frame; types I, V, VII_0, VII_h) and on {N = n 1, A = 0} (closed
FLRW; IX), and nowhere else (Derived for the two canonical families above).

Shapes reachable by each type (closure of the set of chi of S):

| Type | r | chi of S |
|---|---|---|
| I, V | - | S = 0 |
| II, III | 1/2 | +1 |
| VII_0, VII_h, IV | (1/2, inf) | (0, 1) |
| VI_0 | [0, 1/2) | [-1, 1) |
| VI_h | between sqrt(-h)/2 and 1/2 | [chi(sqrt(-h)/2), 1) |
| VI*_{-1/9} | [1/6, 1/2) | [0, 1) |
| VIII, IX | - | [-1, 1] |

Since g_T c_Sigma < 0 twice, the temperature tensor g_T Sigma0 = (-g_T c_Sigma) S_0 has
the shape of S: types II and III predict a prolate temperature quadrupole.

Regimes. (Q) All structure constants small: every type; the sky is (D2.2). (T) A finite
isotropic background from I with a small anisotropic part d: N = diag(0, n(1 + d),
n(1 - d)), A = sqrt(h) n; only VII_0 and VII_h, and VIII with a small third constant.
There S ~ sqrt2 |n2 - n3| sqrt(n^2 + a^2), the rotation of e is of order n, and the
signal moves to l ~ 3 n. Types IV and VI_h meet I only at N -> 0 (type V), and IX only
at n^2 = 4 |Omega_k|, so they stay in (Q) for |Omega_k| at the percent level.

Next-order observable. The l = 3 term is the trace-free part of a rank-3 tensor built
from one power of (N, A) and S; it vanishes for the locally rotationally symmetric cases
(II, III) and carries the type information in (Q). Its amplitude is of order
0.55 s |Delta T / T|_2.

### D4 Estimation on the R105 coefficients

The five real quadrupoles of the estimator are R_k(n) = M_k:nn with M_k:M_l =
15/(8 pi) delta_kl. With q_k = (8 pi / 15) Sigma0:M_k (so |Sigma0|_F = sqrt(15/(8 pi))
|q|) the model for the 15 coefficients is

    y = T_CMB [ g_T q ; g_E q ; 0 ] + CMB + noise,                               (D4.1)

exact on the cut sky because the template lies in the span of the fitted design. With
the sample covariance of n simulations the marginal likelihood (Sellentin and Heavens
2016) is a multivariate t; for the linear model the posterior of q under a flat prior is
t with n - 5 degrees of freedom around the generalized least-squares estimate. Limits on
|Sigma0| are posterior quantiles of the norm; type-conditional limits restrict the
tensor to the shapes of D3 (minus sign for Sigma), with the induced measure r^4 dr on
open shape sets and r^2 dr on the axisymmetric family of II and III. The improvement of
the fit has an exchangeable rank in the pooled bank, from leave-one-out Mahalanobis
distances of each row and of its projection on the complement of the template space.

### D5 Dipole seen by a moving observer

An observer with velocity beta in the normal frame sees T'(n') = T(n) / (gamma (1 -
beta.n')), n = n' - beta + (beta.n') n'. For the log-temperature Theta = ln(T / T_0) =
d0.n + Q:nn, to first order in beta,

    d' = d0 + beta - (6/5) Q beta,                                               (D5.1)

from -2 Q beta (aberration of the quadrupole) and +(4/5) Q beta (the l = 1 part of
2 (beta.n) Q:nn). The photon energy flux of the primed sky is proportional to
d' + (6/5) Q d', so the photon energy frame (zero flux) is the frame with d' = 0. With b
the velocity of the observer relative to that frame, the dipole of each sky variable is

    ln T:            d = b - (6/5) Q b,
    T / T_0 - 1:     d = b - (4/5) Q b,                                          (D5.2)
    (I / I_0 - 1)/4: d = b + (2/5) Q b,

the three differing by the l = 1 part of (1/2) Theta^2 and 2 Theta^2 (Derived; each
coefficient confirmed to 1e-3 by an exact Lorentz transformation of a sky with a
dipole and a quadrupole, 1.2000, 0.8005, -0.3956). Solver and maps report the linear
contrast T / T_0 - 1.

Consequence. A relative velocity between matter and radiation in a regular Bianchi
background is, at leading order, a kinematic dipole; the geometry enters only through
(4/5) Q b, of relative size |Q| <= 3.4e-5 at the limit of D4.

### D6 Drift of a cold stream

The particle law of R153 D4 gives, for momentum per mass P = a p of a cold stream,

    P' = -Sigma P + R x P,                                                       (D6.1)

so a |P| is conserved only without shear along the direction of motion:
(ln |P|)' = -e.Sigma.e. With (D1.2) and th_nu' = -sigma,

    P(0) - P(eta_i) = (th_nu(0) - th_nu(eta_i)) S_0 P(eta_i) + O(s^4),           (D6.2)

a prediction that uses the present curvature tensor and the scalar system only.

### D7 Order of the shear closure (hypothesis and test)

`codazzi shear` puts a shear of order momentum / |N| on the slice (0.035 to 0.34 in the
R154 runs). R153 (c) showed that the split Thomson cell leaves a photon stress with a
relative error of 0.024 d_eta in the shear source while R d_eta >~ 1. With a shear of
order one that error is no longer small in absolute terms. Hypothesis: the first-order
convergence of Gauss and Codazzi in those runs is this residual; test: the same slice
without Thomson scattering must return to second order, and the backward-Euler cell must
not.

### D8 Ceilings for other probes

At z -> 0 the expansion rate in direction n is H (1 + Sigma:nn) (Kristian and Sachs
1966) and comoving sources drift across the sky at -(Sigma n)_perp H. With |Sigma(z)| <=
1.11 |Sigma0| for z <= 3, a limit L on |Sigma0|_F bounds the Hubble quadrupole
eigenvalue by sqrt(2/3) 1.11 L and the drift by H_0 L / sqrt2. The finite-redshift
kernels T_C(z), T_G(z) of htt_base R100 turn these into window-level numbers.

## Phase 6 - Adversarial review

A1 (class B). The terms linear in A in the particle law multiply v A x e and act on a
perturbation of order s^2; they are of the same order as the N terms and enter at
relative order s, not at leading order. Test: the class B types must share g_T, g_E.
Outcome in Phase 10: they do, to 2e-4, with the spread explained by the s^2 term.

A2 (convention). A sign error in E would flip g_E / g_T. Three independent routes agree:
the single-scattering derivation of D2, the scalar system, and a healpy synthesis of the
solver's a_lm fitted with the R105 design.

A3 (start independence). The first z = 1e5 control gave g_T = -2.014 instead of -1.861.
Cause: the driver scaled the structure constants by the inverse growth ratio, so that
run had s = 0.37 today; the s^2 coefficient then predicts +8 %. The driver was corrected.
The run stays in the record as a point of the s^2 law, not as a start test.

A4 (B outlier). The R149 rank 1/301 of the B block is taken against a bank whose mean is
far from zero in B (39 standard errors in one coefficient). That mean is the response of
the pipeline to one fixed fiducial sky. The observation does not share it: uncentred,
chi^2 falls from 40.8 to 17.9. The block is therefore not exchangeable with the bank,
and no cosmological reading follows. A regular Bianchi sky cannot produce it either,
since B = 0 at this order.

A5 (dipole and drift as defects). Both are predicted by D5 and D6 from quantities the
solver does not use for them; see Phase 10.

Overformalization risk. D3 classifies shapes, which the data cannot resolve at present
(Phase 10). It is kept because it decides which types a limit applies to, not because a
shape measurement is claimed.

## Phase 7 - Checks of the mathematics

- Dimensions: every quantity in (D2.1) is dimensionless; R is a rate per e-fold.
- Limits: radiation era, sigma = -kappa / (3 + 4 Om_nu / 5) solves (D2.1) with
  kappa' = 2 kappa and th_nu = -sigma / 2; matter era without stress, sigma = -(2/5) kappa.
- Signs: Sigma0 opposes S; g_T < 0; the temperature tensor has the sign of S; g_E / g_T > 0.
- Symmetry: S(R N R^T, R A) = R S R^T; chi is invariant; the estimator is equivariant.
- Parity: a constant tensor quadrupole has no B; B appears only with transport by N or A.
- Regime of validity: s << 1 for (Q); the measured coefficient of the s^2 term fixes the
  error of g_T at 0.58 s^2.

## Phase 8 - Verification design

| ID | Test | Pass | Kill |
|---|---|---|---|
| V1 | Ten types, same scale: fit a_2m to the present shear tensor | g_T, g_E equal within the s^2 term; residual O(s^2) | a type-dependent g at O(1) |
| V2 | Scalar system against the solver, time step extrapolated, smallest scale | relative gap <= 1e-4 | gap that does not shrink with s and d_eta |
| V3 | healpy synthesis of solver a_lm fitted with the R105 design | c^T, c^E equal to the tensor prediction; B/E of order s | sign or factor mismatch |
| V4 | Structure-scale ladder | l = 3 and B linear in s, l = 4 and residual quadratic | other powers |
| V5 | Start z = 1e5 against 1e4 at equal structure constants today | g_T, g_E equal at the step error | difference above 1e-4 |
| V6 | Stream momentum against (D6.2) | error small against the change itself | change unrelated to the prediction |
| V7 | Dipole against (D5.2) | gap reduced by the coupling term to the next order | no reduction |
| V8 | Closure order with scattering removed | second order returns | first order persists |
| V9 | Null blocks of the bank | T mean consistent with zero; polarization means reported | - |
| V10 | Injection and recovery on the bank, leave one out | coverage of the 95 % limit >= 0.95; no bias | undercoverage |
| V11 | Restart pair at larger structure scale, per l | relative gaps at l >= 4 fall with amplitude | gaps that scale with the signal |
| V12 | Twist ladder | quadrupole fraction -> 1 as n -> 0; sky linear in d | nonlinearity at small d |

## Phase 9 - Decision before measurement

Candidates H1 to H4 go to measurement with the kill criteria above. No candidate is
promoted on derivation alone. The measured outcome and the decisions are in Phase 10.

## Phase 10 - Closeout

### Measured outcome

| ID | Measured | Verdict |
|---|---|---|
| V1 | Ten types (II, III, IV, VI_0, VI_h, VI*, VII_0, VII_h, VIII, IX) at s = 0.011 to 0.020: g_T in [-1.861711, -1.861357], spread 1.9e-4; g_E spread 2.5e-4 | pass |
| V2 | Scalar system g_T = -1.861416, g_E = -6.843134e-3; solver, step-extrapolated, -1.861440 and -6.843139e-3; relative gaps 1.3e-5 and 7.7e-7 | pass |
| V3 | healpy synthesis of the solver a_lm fitted with the R105 design: T 4e-9, E 2e-8, B at the level of the s term | pass |
| V4 | VII_0: T3/T2 = 0.547 s, B2/E2 = 1.295 s, T4/T2 = 0.301 s^2, residual 0.172 s^2, over s = 0.005 to 0.16. VI_h: 0.542 s, 0.595 s, 0.497 s^2, 0.369 s^2. Shift of g_T: 0.55 to 0.58 s^2 (VII_0), 0.32 to 0.35 s^2 (VI_h) for s >= 0.016; at s = 0.005 the shift is at the step error | pass |
| V5 | Start at z = 1e5 against 1e4, equal constants today: g_T -1.8614548 against -1.8614544 | pass |
| V6 | Cold stream: relative change of a p 3.9059e-5, predicted 3.9020e-5; error over change 1.6e-3 | pass |
| V7 | Dipole: fitted coupling 0.80020 against 4/5; gap 4.38e-5 before, 1.56e-7 after | pass |
| V8 | Codazzi residual under the shear closure: order 1.17 to 1.41 (sdirk2), 1.25 to 1.42 (backward Euler); 2.02 with scattering removed; balance closure at 3e-15 to 8e-16 | pass |
| V9 | Bank mean, chi^2 on 5: T 7.8 (largest 1.7 standard errors), E 210 (11.6), B 2277 (38.6) | T usable; E, B not exchangeable |
| V10 | Coverage of the 95 % limit under injection: 1.0, 1.0, 0.987 | pass |
| V11 | Type IX restart pair: at scale 1e-3 the relative gaps are 3e-9 (T4), 3e-7 (T6), 4e-7 (E4), 6e-7 (B4); at 1e-4 they are 1e-5, 0.23, 3e-4, 4e-3; the absolute gaps stay at 1e-14 | pass |
| V12 | Twist ladder n = 0.05 to 3: quadrupole fraction 0.998, 0.993, 0.972, 0.880, 0.426, 0.008, 1e-4; mean l 2.00 to 15.15; power above l = 40 below 3e-16; linear in d to 4e-6 at d = 1e-5 and to 1 % at d = 0.05 | pass |

### D9 First-order optics of the regular history (added at closeout)

At first order in the shear and zeroth order in s the spatial metric is
a^2 (delta + 2 beta(t)), beta trace-free, d beta / d ln a = phi(z) Sigma0 with phi(0) = 1.
Translations are symmetries, so the covariant photon momentum p_i is conserved and
E = (|p| / a)(1 - beta:pp). With I(z) = int_0^z phi dz' / (1 + z') and
d_C(z) = int_0^z dz' / E(z'):

    1 + z = (1 + zbar)(1 + I Sigma0:nn).                                        (D9.1)

The source position is X(n) = (chi - B:nn) n - 2 P B n with B = int beta dt / a (gauge
beta = 0 at the observer). The transverse displacement is a gradient on the sphere,
P M n = grad(M:nn) / 2, whose divergence is -3 M:nn. Area distance at fixed emission
time, then at fixed observed redshift by (D9.1), with D_L = (1 + z)^2 D_A:

    d ln D_L = K_L(z) Sigma0:nn,
    K_L = (3/2) I - (1 + z) I / (E d_C) - (2 / d_C) int_0^z I dz' / E.          (D9.2)

A comoving source keeps X. Differentiating X(n; t_0) = const with respect to the time of
observation, with d t_e / d t_0 = a_e / a_0:

    dn/dt = H_0 K_D(z) P Sigma0 n,     K_D = 2 I / d_C - 1.                      (D9.3)

Limits: K_L -> -1 and K_D -> 1 as z -> 0, the Hubble law H(n) = H (1 + Sigma:nn) and
its transverse flow. Near today K_L = -1 + (z / 2)(1 + q_0 - phi_1) and
K_D = 1 + z (phi_1 + q_0), phi = 1 + phi_1 z. Both observables carry the same tensor.

Check (htt_base tests/r155/test_r155_regular_optics.py): exact null rays of the metric
-dt^2 + a^2 sum exp(2 beta_i) dx_i^2 with a prescribed history, no expansion in the
shear: redshift, area distance through the Jacobian of the ray map projected on the
screen, drift by solving for the direction of a fixed comoving source at two observation
times. Agreement 2e-4 (distance, four redshifts to 2.4, four directions) and 2e-3
(drift, limited by the finite shear of the exact side).

On the regular history: K_L runs from -1.002 (z = 0.06) to -0.31 (z = 2.46), K_D from
1.010 to 0.813. With the limit of D4, at any z <= 2.46: distance-modulus quadrupole
below 3.3e-5 mag, drift below 1.86e-4 micro-arcsec per year.

### Decisions

| Candidate | Decision | Basis and scope |
|---|---|---|
| H1 reduction | promote | V1 to V5. Regular class, s << 1; error of g_T at most 0.58 s^2 |
| H2 classification | promote | Shape sets are algebraic and were checked on ten solver states. The next order is 0.55 s at l = 3; at the limits s < 6e-3, so it is below 0.4 % of a signal that is itself below cosmic variance. No shape is measured |
| H3 twist | promote for VII_0 and VII_h; hold for exclusivity | V12 measures the two families. That no other type leaves l = 2 rests on the isotropy set of D3; VIII was not run as a ladder, and IX stays in the quadrupole regime inside the curvature bound |
| H4 cross probes | promote | D8 with the kernels of D9, checked against exact rays |
| A1 to A5 | rejected as stated | Phase 6; A3 and A5 by V5, V6, V7 |

What is not claimed: validity outside the regular class (tilt, vorticity, decaying modes,
inhomogeneity); a detection; a shape; any statement from the l = 2 polarization of the
FFP10 bank; novelty, which the owner judges against Saadeh et al. 2016 and Pontzen and
Challinor 2011.

### Replies to the R154 audit list

| Item | Reply |
|---|---|
| A1 | Partly. The scalar system shares no code with the solver and reproduces the transfer to 1.3e-5 and 7.7e-7, which tests the regular start and the shear-photon coupling end to end; the curvature formula was fixed against ten final states at 4e-16. The Saha constants were not audited: the scalar system reads the same ionization table |
| A2 | Not examined in R155 |
| A3 | The l >= 4 gap is the absolute replay floor (V11): the criterion should be read on absolute gaps |
| A4 | Not examined. See Q1 |
| A5 | Yes. The drift follows (a p)' = -Sigma (a p) with the shear of the scalar system; error over change 1.6e-3 (V6) |
| A6 | The time stepping of the split Thomson cell. Closure and start are not the cause (V8) |
| A7 | Yes: d = b - (4/5) Q b for T / T_0 - 1, with b the observer velocity relative to the photon energy frame (V7) |
| A8 | Not examined in R155 |
| Q1 | Proposal: keep the 118 decaying-mode slices as a separate, labelled family; the regular results do not use them. Owner decides |
| Q2 | Proposal: a limit of use. The residual is 4e-9 to 2e-8 at 512 to 2048 steps and falls with the step; a second-order cell is needed only if a large-shear family becomes a target |
| Q3 | Proposal: apply the criterion after removing the predicted drift |
| Q4 | Proposal: no extension of the species reference is needed for the six results |

### Code changes of the round

- `_rustcore/src/homogeneous_sky/initial.rs`: the initial-state parser accepts the rows
  `n=`, `a=`, `shear=` as written in final_state.txt, so that a final state can be pasted
  into a start file; other keys with `=` are still rejected.
- `_rustcore/examples/homogeneous_sky.rs`: run.txt of a massive-species run states where
  the species enter (`massive_scope`, R154 F0-4).
- Tests: 41 suites, 327 passed, 0 failed. Legacy identity against the parent binary:
  14 of 14 cases identical. A massive run replayed with the new binary: eight data files
  byte-identical, run.txt gains the one key.
