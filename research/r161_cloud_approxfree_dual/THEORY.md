# R161-CLOUD theory loop: approximation-free adaptive integration and two-solver consistency

Append-only. Each phase T1-T10 adds one section and is pushed separately.
Claim status tags: D derived here, I imported from a cited source, A assumed,
T tested numerically in this repository, N negative result, O open.

## T1 · Research contract

### Question

BASS carries two solver families for the CMB on homogeneous anisotropic
(Bianchi) backgrounds. H is the decomposition hierarchy: the Lie/PSTF multipole
hierarchy for the homogeneous background and the Fourier-mode perturbation
hierarchy with line of sight (R160). Q is the nonperturbative full Boltzmann
solver: brightness on a comoving direction grid (Mode A) or the full
occupation f(p, n) (Mode B). The question of this round is: how can both
families be advanced from deep tight coupling through recombination to the
observer with one integrator that adapts to the local stiffness, without any
model-dependent approximation (no tight-coupling approximation, no
free-streaming or radiation-streaming approximation, no ultra-relativistic
fluid approximation, no era switch), and how do we certify that H and Q agree
wherever the hierarchy truncation and the linearization are valid?

The second clause needs care. Q is nonperturbative in the background
anisotropy, so it may legitimately differ from H where the H truncation or
the linear response stops converging. Agreement is therefore required on a
stated domain and must improve under H refinement there; outside it, the
difference is a measurement of the H truncation error, not a failure.

### Conventions (A, inherited from R160 and the local Q contract)

Metric signature (-,+,+,+); c = 1. Time is the e-fold variable eta = ln a.
Background quantities are Hubble normalized: Sigma_ab = sigma_ab/H,
N_ab = n_ab/H, A_a = a_a/H, q the deceleration parameter. The Thomson rate per
e-fold is nu = n_e sigma_T/H (Q notation) or tau' (H notation); both denote the
same number. Photon brightness J = a^4 I with spin slots (I, Q+iU, Q-iU);
POL_SIGN = -1 and E = -(a_+ + a_-)/2, B = i(a_+ - a_-)/2 as fixed in R160.
Unpolarized Thomson keeps the l = 2 fraction 1/10 of the scattered intensity,
so the unpolarized quadrupole relaxes at 0.9 nu; with polarization the
(Theta_2, E_2) block relaxes with eigenvalues -nu and -0.3 nu (R160, T).

### Blockers

B1 (integrator). Every evolution path in both families advances collisions by
an exact collision substep in a Strang split around an explicit RK4 transport
step. The R160 test V4' measured a shear violation that scales linearly with
the step (ratio 4 for 4x substeps), which signals first-order behaviour where
second order was intended. Subquestions:

- S1: what is the stiff-limit error structure of the exact-collision Strang
  split, and what replaces the physical first-order Chapman-Enskog (viscous)
  correction in that limit?
- S2: which integrator class is asymptotic preserving for the Thomson
  relaxation with the viscous correction correct, has an error estimate for
  step control, and costs no more than a closed-form solve per stage?
- S3: how are steps controlled through tight coupling, recombination and free
  streaming without era switches, and how is dense output supplied to the line
  of sight?

B2 (two-solver consistency). Subquestions:

- S4: on the homogeneous level, which observables must H and Q share, on what
  common physical model (same matter content, same collision model, same
  initial data), and with which tolerance as a function of H truncation?
- S5: on the perturbative level, Q has no spatial inhomogeneity. What is the
  exact bridge? Candidate: the separate-universe limit, in which the k -> 0
  synchronous-gauge mode of H equals the derivative of the homogeneous
  solution with respect to its initial data.

B3 (E6, R160 erratum). The synchronous-gauge sources acting on an anisotropic
background brightness carry kappa^2-growing terms; the local session named the
next task as the mixed time/observer gauge transformation.

- S6: derive the transformation and a gauge-safe source set; state what
  cancels exactly and what remains physical.

B4 (E7). The flat symbol D/H = i kappa + A fails for k of order |c| H.

- S7: give a quantitative fail-closed criterion with an error estimate.

### Pure theory track (one topic at a time, beside the blockers)

- P1: Chapman-Enskog isotropization. First-order viscous closure of the
  polarized Thomson hierarchy in a general class A Bianchi background: the
  photon shear viscosity with polarization, the resulting shear damping law,
  and an analytic benchmark for the integrators of both families.
- P2: separate-universe theorem for class A Bianchi backgrounds with a
  collisional radiation hierarchy: the k -> 0 limit of the perturbation
  system, its residual gauge modes and the homogeneous-parameter map.
- P3: exact harmonic analysis on the Bianchi IX group SU(2) for scalar
  perturbations and the error of the flat symbol, quantifying E7.

P1 starts now; P2 and P3 follow only after P1 has a derivation and a numerical
check.

### Scope

In scope: the integrator of the H background, H perturbation modes and Q
Mode A; the comparison harnesses; E6 theory and, if the theory closes, its
implementation; the E7 guard. Out of scope: tilted backgrounds (Codazzi guard
stays), REC/REI physics (consumed as exported histories), production
anisotropic C_l admission unless E6 closes, changes to `legacy/`, merges to
`main`.

### Evidence standards

Every derivation states its conventions and is checked by an independent
numerical computation before a decision. Literature claims carry the source
and an audit status. A numerical claim names its test or stored run. An
unexecuted check is recorded as open.

### Completion bar of the theory loop

Each of S1-S7 ends with promote, hold, reject or reopen, a kill criterion and
a test specification for the coding loop. P1 is derived and numerically
checked; P2 and P3 are at least formulated with a stated check.

### Approval boundary

Push to the round branch after every phase (granted in the request). No force
push, no merge into `main`, no hook bypass, no modification of REC/REI.

## T2 · Evidence acquisition

Sources were read at abstract or table level on 2026-12-02 through web search
and fetch. Audit status per item: I (imported, abstract or table level), A
(recalled, to be verified by a test), T (verified here).

### Source map

E1. H. Sletmoen, SymBoltz.jl, arXiv:2509.24740 (v3, Feb 2026). The solver
avoids the approximation schemes CLASS-type codes use to remove stiffness
(tight coupling, ultrarelativistic fluid, radiation streaming, non-cold dark
matter fluid, Saha); implicit solvers integrate the full stiff equations at
all times; performance stays comparable through high-order implicit methods;
agreement with established codes is quoted at 0.1% for standard precision.
The paper credits PyCosmo with the first full-stiff implicit integration.
Status I. Role: design target. BASS does not adopt symbolic Jacobians; it
uses the known structure of the stiff part instead (T4).

E2. L. Pareschi, G. Russo, J. Sci. Comput. (2005), arXiv:1009.2757. Strang
splitting applied to hyperbolic systems with relaxation reduces to first order
when the problem becomes stiff; IMEX Runge-Kutta schemes with an L-stable DIRK
implicit part are asymptotic preserving in the zero-relaxation limit. Status
I. The R160 measurement V4' (violation ratio 4 for 4x substeps) is consistent
with the first-order statement (T, R160).

E3. S. Boscarino, L. Pareschi, G. Russo, SIAM J. Sci. Comput. (2013),
arXiv:1110.4375. ARS(2,2,2) and ARS(4,4,3) are globally stiffly accurate
(last rows of both tableaux equal their weights) and satisfy the additional
diffusion-limit conditions. Status I.

E4. J. Hu, R. Shu, arXiv:2306.08742 (2023). For linear hyperbolic relaxation
systems, type CK, implicitly stiffly accurate IMEX-RK schemes that admit a
matrix M with their conditions (M1), (M2) are uniformly stable and uniformly
accurate: the error bound holds for every relaxation parameter, without order
reduction, given consistent initial data. ARS(2,2,2) and ARS(4,4,3) are
uniformly second order; ARS(4,4,3) is not uniformly third order in the
intermediate regime; their BHR(5,5,3)* variant is uniformly third order.
Status I.

E5. C. A. Kennedy, M. H. Carpenter, Appl. Numer. Math. 44 (2003) 139,
ARK3(2)4L[2]SA. Coefficients taken from the SUNDIALS/ARKODE Butcher-table
appendix (ARKODE_ARK324L2SA_ERK_4_2_3 and _DIRK_4_2_3): c = (0,
1767732205903/2027836641118, 3/5, 1), diagonal gamma =
1767732205903/4055673282236, shared weights b and embedding b-tilde. Status I
(table). From the tables (D): the implicit part is stiffly accurate (its last
row equals b) but the explicit last row differs from b, so the pair is not
globally stiffly accurate, and the first implicit column is nonzero
(a_21 = gamma), i.e. type CK-ESDIRK with an explicit first stage that still
receives an implicit increment in later stages.

E6. U. Ascher, S. Ruuth, R. Spiteri, Appl. Numer. Math. 25 (1997) 151.
ARS(2,2,2): gamma = 1 - sqrt(2)/2, delta = 1 - 1/(2 gamma) (I via E4).
ARS(4,4,3) coefficients are recalled (A): implicit c = (0, 1/2, 2/3, 1/2, 1)
with rows (0), (0,1/2), (0,1/6,1/2), (0,-1/2,1/2,1/2), (0,3/2,-3/2,1/2,1/2);
explicit rows (1/2), (11/18,1/18), (5/6,-5/6,1/2), (1/4,7/4,3/4,-7/4); both
weight vectors equal the last rows. A hand check of the classical order
conditions to third order passes for both tableaux (D); coupling conditions
and the convergence order are left to the C2 unit test.

E7. Photon viscosity. Hu and Sugiyama, astro-ph/9510117, and the 1996 review
astro-ph/9511130: Kaiser (1983) showed the quadrupole generation factor
f_2 = 9/10 from the angular dependence of Thomson scattering and f_2 = 3/4
with polarization; the tight-coupled quadrupole is Theta_2 =
tau'^{-1} f_2^{-1} (2/3) k Theta_1 in their conventions. The damping
coefficient is 8/9 without and 16/15 with polarization (Weinberg 1971, Kaiser
1983, as quoted in arXiv:2505.22242). Bertschinger, astro-ph/0202215: the
slaved photon shear is tau_c (16/45) u_gamma. Status I; P1 rederives the
coefficient in BASS conventions. The local Q dual tests use the unpolarized
factor 0.9 deliberately.

E8. Bianchi I perturbation theory. T. S. Pereira, C. Pitrou, J.-P. Uzan,
JCAP 0709 (2007) 006: gauge-invariant (generalised Bardeen) variables on a
Bianchi I background with a decomposition relative to the wave vector and its
time dependence. A. E. Gumrukcuoglu, C. R. Contaldi, M. Peloso, JCAP 0711
(2007) 005: axisymmetric Bianchi I with removal of gauge and non-dynamical
modes. Status I. Role: E6 and P2.

E9. R. W. Scholtens, M. Seri, H. Waalkens, R. van de Weygaert,
arXiv:2604.19706 (part II of a series; part I arXiv:2408.04938). Linear
perturbations of general Bianchi models in a symmetry-adapted frame, 1+3
language, Newtonian gauge, fluids only; no kinetic matter and no mode
decomposition on non-abelian groups; computations specialise to Bianchi I.
Status I. Role: confirms gaps G2 and G3; offers a Newtonian-gauge comparison
point for E6.

E10. Separate universe. L. Dai, E. Pajer, F. Schmidt, JCAP 1510 (2015) 059:
the separate-universe picture holds on scales larger than the sound horizons
of all components and relates to the synchronous-comoving gauge. W. Hu,
A. Joyce, arXiv:1612.02454: the local expansion and curvature match a
separate universe when the lapse perturbation vanishes (synchronous
observers). Anisotropic (tidal) separate universes: A. S. Schmidt et al.,
arXiv:1803.03274; S. Masaki, T. Nishimichi, M. Takada, arXiv:2003.10052;
K. Akitsu, Y. Li, T. Okumura, arXiv:2011.06584. A long tidal mode is absorbed
in an anisotropic (Bianchi I type) local expansion. Status I. Role: P2, S5.

### Lineages

L1 (stiff kinetic integration): Strang with exact relaxation (E2, first
order when stiff) -> IMEX-RK, AP (E2, E3) -> uniform accuracy for linear
relaxation (E4) -> cosmology: implicit full-stiff integration (E1, PyCosmo).
L2 (photon viscosity): Weinberg 1971 -> Kaiser 1983 polarization factor ->
tight-coupling expansions in Boltzmann codes (E7).
L3 (anisotropic perturbations): Bianchi I gauge-invariant theory (E8) ->
general-Bianchi Newtonian gauge, fluids (E9); kinetic matter on non-abelian
groups absent.
L4 (separate universe): isotropic synchronous-comoving matching (E10) ->
tidal separate universe as Bianchi I (E10).

### Conflict matrix

| id | tension | resolution or test |
|---|---|---|
| X1 | Strang is formally second order; E2 and V4' show first order when stiff | regime dependence; derived in T6, measured in C1 |
| X2 | Q dual tests use f_2 = 0.9 (unpolarized); H uses polarized Thomson (f_2 = 3/4) | not a contradiction; comparisons must fix one collision model (S4) |
| X3 | ARS(4,4,3) is classically third order but only uniformly second order (E4) | step control must not assume third order in the intermediate regime |
| X4 | ARK3(2)4L[2]SA is a standard stiff integrator (E5), yet it is not globally stiffly accurate | slow-mode amplification factor computed in T6 decides |
| X5 | separate universe limited to super-sound-horizon scales (E10) | S5 test uses the exact k = 0 limit plus O(k^2) scaling, not finite k |

### Gaps

G1: no published analysis of IMEX schemes for the polarized Thomson block of
an expanding anisotropic background (derived in T6).
G2: no separate-universe statement for class A Bianchi backgrounds with a
collisional radiation hierarchy (P2).
G3: no harmonic analysis of the kinetic CMB problem on SU(2) quantifying the
flat-symbol error (P3); E9 explicitly leaves wavemodes open.
G4: the ARS(4,4,3) tableau is recalled, not fetched; the C2 order test is the
verification.

## T3 · Claim audit and P1 derivation, part 1

### Claim audit

| id | claim used later | audit | consequence |
|---|---|---|---|
| A1 | exact-collision Strang drops to first order when stiff | SUPPORTED (E2), consistent with R160 V4' (T) | premise for S1, derived in our setting in T6 |
| A2 | IMEX-RK with L-stable DIRK implicit part is AP in the relaxation limit | SUPPORTED (E2) | premise for S2 |
| A3 | ARS(2,2,2), ARS(4,4,3) uniformly second-order accurate on linear relaxation systems | SUPPORTED (E4) for linear constant-coefficient systems; INFERENCE_ONLY for the BASS systems (time-dependent rates, nonlinear geometry coupling) | must be measured (T6 model, C3 to C5) |
| A4 | recalled ARS(4,4,3) coefficients | UNVERIFIED (G4); classical conditions hand-checked (D) | C2 convergence test is the gate |
| A5 | ARK3(2)4L[2]SA is not globally stiffly accurate | SUPPORTED by the fetched tables (D) | candidate only if T6 shows no stiff order reduction |
| A6 | SymBoltz removes approximation switching by implicit integration | SUPPORTED (E1) | design target; its performance claim is the authors' |
| A7 | f_2 = 3/4 with polarization, 9/10 without | SUPPORTED (E7), rederived below (D, sympy check) | P1 |
| A8 | eta_gamma = (16/45) rho_gamma tau_c | SUPPORTED (E7), rederived below (D) | P1 |
| A9 | separate universe = synchronous comoving observers | SUPPORTED for FLRW (E10); INFERENCE_ONLY for class A Bianchi with a collisional hierarchy | P2 |
| A10 | tidal separate universe is a Bianchi I expansion | SUPPORTED (E10) | P2 motivation |
| A11 | Pereira-Pitrou-Uzan variables fix E6 | PARTIAL: Bianchi I, fluids and fields; an anisotropic background brightness is not covered | E6 derived in T6 |

### P1 · Chapman-Enskog isotropization, part 1 (D)

Setting. Class A, non-tilted Bianchi background in an orthonormal frame,
Hubble-normalized, e-fold time. Photons scatter on cold electrons at rest in
the frame with rate nu(eta) per e-fold. Write the bolometric brightness as
J(n) = J0 [1 + Q_ab n^a n^b + ...] with Q traceless, and the E-mode quadrupole
in the R160 spin-2 basis (POL_SIGN = -1).

Transport of an isotropic brightness. Along a ray the anisotropic redshift
gives d ln J/d eta = -4 Sigma_ab n^a n^b at fixed direction label. The
direction drift (shear aberration, frame rotation, the N-dependent rotation of
the spatial connection) maps an isotropic function to itself. Hence the
transport of J0 is exactly the pure quadrupole -4 J0 Sigma_ab n^a n^b, linear
in Sigma to all orders, and it sources only the intensity quadrupole
(anisotropic redshift is polarization blind).

Collision block. In the R160 convention, with P = (T2 + sqrt(6) E2)/10,
T2' = -nu T2 + nu P and E2' = -nu E2 + nu sqrt(6) P, i.e. nu C with
C = [[-9/10, sqrt(6)/10], [sqrt(6)/10, -2/5]], eigenvalues -1 and -3/10 (as in
R160), and C^{-1} = [[-4/3, -sqrt(6)/3], [-sqrt(6)/3, -3]] (sympy check).

First Chapman-Enskog order. The quasi-static balance 0 = S + nu C x for the
source S = (S_T, 0) gives T2 = (4/3) S_T/nu and E2 = (sqrt(6)/3) S_T/nu, so the
intensity quadrupole relaxes with the effective rate f_2 nu, f_2 = 3/4. With
unpolarized Thomson f_2 = 9/10; for isotropic scattering f_2 = 1. Applied to
the source above:

  Q_ab = -4 Sigma_ab / (f_2 nu) + O(nu^-2).

Stress and heating. With rho = 4 pi J0 and pi_ab = (8 pi/15) J0 Q_ab for a
traceless Q, pi_ab/rho = (2/15) Q_ab. The Hubble-normalized stress entering the
shear equation, Pi_ab = pi_ab/H^2 = 3 Omega_gamma pi_ab/rho (the Q-code
normalization, 8 pi G = 1), is

  Pi_ab = -Gamma Sigma_ab,   Gamma = (8/5) Omega_gamma / (f_2 nu) + O(nu^-2).

Dimensionally pi_ab = -2 eta_gamma sigma_ab with eta_gamma =
(4/15) rho_gamma tau_c / f_2, tau_c = 1/(n_e sigma_T): (16/45) rho tau_c with
polarization (matches E7), (8/27) rho tau_c unpolarized, (4/15) rho tau_c for
isotropic scattering (Weinberg's value). The radiation energy gains the viscous
heating d ln(a^4 rho_gamma)/d eta = (16/5) Sigma^2/(f_2 nu) + O(nu^-2), with
Sigma^2 = Sigma_ab Sigma^ab/6.

Order counting. First order in 1/nu requires only the transport of J0, which
is exact in Sigma, so Gamma has no Sigma^2 correction at this order. The
second order collects d/d eta of the slaved quadrupole (terms in Sigma'/nu^2
and nu'/nu^3), the rotation of the quadrupole by the frame and by N (N Sigma /
nu^2), the shear acting on the quadrupole (Sigma^2/nu^2, which also feeds the
l = 4 moment), and the l = 3 moment generated by N-rotation.

Shear law. The class A shear equation Sigma' = -(2-q) Sigma - S + Pi becomes

  Sigma' = -(2 - q + Gamma) Sigma - S + O(nu^-2)

for photons as the only stressed component (free-streaming neutrinos add their
own collisionless stress, which is not of Chapman-Enskog type).

Benchmark B-P1 (axisymmetric Bianchi I, photons only, flat). For
Sigma = diag(s, s, -2s), Sigma^2 = s^2, Omega = 1 - s^2, q = 1 + s^2, and with
nu = nu_0 exp(-(eta - eta_0)) (n_e ~ a^-3, H ~ a^-2), the Chapman-Enskog
prediction is

  ln(s a) - ln(s_0 a_0) = int s^2 d eta - (8/(5 f_2 nu_0)) (e^{Delta eta} - 1)
                          + O(s^2/nu, nu^-2).

For nu_0 = 1e4, f_2 = 3/4 and Delta eta = 3 the viscous term is -4.07e-3. The
numerical check of this law with an independent stiff reference solver is
scheduled for T4 (P1 part 2).

## T4 · Hypothesis space and P1 part 2

### P1 part 2: numerical check of the Chapman-Enskog law (T)

`scripts/p1_reference.py reference` integrates an independent model (no BASS
import): axisymmetric flat Bianchi I, photons only, intensity and Stokes Q in
Legendre coefficients up to l = 16, Thomson in the Ma-Bertschinger form
(polarized, unpolarized, isotropic), shear coupled through the stress, scipy
Radau with rtol 1e-11. Initial data isotropic, s_0 = 0.02, nu = nu_0 e^-eta,
Delta eta = 3. Diagnostic V = ln(s a) - ln s_0 - int s^2 d eta against
V_CE = -(8/(5 f_2)) int Omega/nu d eta (RESULTS/p1_reference.json):

| model | nu_0 = 1e2 | 1e3 | 1e4 | 1e5 |
|---|---|---|---|---|
| polarized, f_2 = 3/4 | 1.038393 | 1.000444 | 0.999998 | 0.999999 |
| unpolarized, f_2 = 9/10 | 1.022639 | 1.000244 | 1.000000 | 1.000000 |
| isotropic, f_2 = 1 | 1.018519 | 1.000196 | 1.000000 | 1.000000 |

The table lists V/V_CE. The coefficient 8/(5 f_2) holds to 2e-6 for all three
scattering models. The deviation falls by about 90 per decade, not 10: in this
benchmark the slaved quadrupole -4 Sigma/(f_2 nu) is constant in time
(s ~ a^-1, nu ~ a^-1), so the second-order term d/d eta(Q_slaved)/nu vanishes
and the leading remainder is O(nu^-2) from the late, weakly coupled end
(nu = nu_0 e^-3). P1 status: D and T; the benchmark is promoted to a test
fixture for both solver families (T7).

### Hypothesis families

Integrator (S1-S3).

- H1, IMEX-ARK, globally stiffly accurate (ARS(2,2,2), ARS(4,4,3)).
  Explicit part: transport, geometry, gravity, free streaming. Implicit part:
  the Thomson operator (linear in the radiation variables, closed-form
  block solves: the (T2, E2) 2x2 block, the dipole drag with baryons, pure
  damping elsewhere). Mechanism: the last stage lies on the collision slow
  manifold, so the step map is asymptotic preserving and, for linear
  relaxation, uniformly second-order accurate (E4). Prediction: the viscous
  coefficient of B-P1 is reproduced for every nu h with an error O(h^2)
  uniformly. Discriminator: the slow-mode error as a function of nu h at fixed
  h. Fatal vulnerability: order reduction from the nonlinear geometry coupling
  or the time dependence of nu, not covered by E4.
- H2, exponential Runge-Kutta with phi-functions of the frozen collision
  generator (stiff-order conditions). Mechanism: the linear stiff part is
  integrated exactly; the time dependence of nu is moved into the remainder,
  which stays bounded on well-prepared data. Prediction: same as H1 with
  higher attainable stiff order. Discriminator: cost and the remainder bound
  through recombination, where d ln nu/d eta is large. Vulnerability:
  phi-functions for the drag block with time-dependent R; more code paths.
- H3, fully implicit Rosenbrock or ESDIRK on the whole system with a
  Jacobian (SymBoltz-like). Mechanism: L-stable integration of everything.
  Vulnerability: the Q Mode A Jacobian is dense in the direction grid, and an
  L-stable treatment of streaming damps unresolved oscillations unless the
  error control is tight; the stiffness is already localized in the collision
  operator, so this pays for generality BASS does not need.
- H4, Strang with Richardson extrapolation. Vulnerability: both legs carry
  the same stiff first-order defect; extrapolation assumes an order that is
  not there. Rejected at proposal (kept as a control).
- H5, Strang plus an analytic tight-coupling correction. Rejected by contract
  (model-dependent approximation).
- H6, IMEX with streaming also implicit after recombination (banded solve in
  l). Holds as an efficiency extension; accuracy is still controlled by the
  error estimate.
- Error control and output: H7a step doubling with Richardson error estimate
  (scheme-agnostic, also valid in the intermediate regime where the classical
  order is not attained, X3); H7b an embedded globally stiffly accurate
  companion (first-order IMEX Euler on shared stages). Dense output for the
  line of sight: cubic Hermite on accepted steps (values and derivatives).

Homogeneous consistency (S4).

- H8, common model fixture: non-tilted class A, zero Codazzi flux, photons
  only, cold electrons at rest, one collision model flag (unpolarized for the
  present Q Mode A; polarized where both support it), identical initial data
  and observer. Shared observables: Sigma_ab(eta), ln H, Omega, Pi_ab and the
  observed sky multipoles a_lm at the end. Agreement criterion:
  |H_L - Q| <= eps_Q + eps_H(L) with eps_H(L) from the L, L+2 sequence, and
  monotone decrease of |H_L - Q| until the Q floor. Vulnerability: a shared
  defect (both solvers wrong in the same way); mitigated by B-P1 and the exact
  collisionless tracer solution, which neither solver produced.

Perturbative bridge (S5).

- H9, separate universe: the k -> 0 synchronous-gauge mode of the H
  perturbation engine equals the derivative of the homogeneous class A
  solution (H background or Q) with respect to its initial data, after the
  residual gauge modes (time shift, frame rotation) are matched. Prediction:
  agreement at k = 0 to integrator tolerance and O(kappa^2) departure at
  small kappa. Vulnerability: the frame components of N change under the
  metric perturbation, and the engine may hold some background quantities
  fixed; P2 must derive the exact map before the test is meaningful.
- H10, a nonperturbative Q response to inhomogeneity. Rejected: Q has no
  spatial dependence.

E6 (S6).

- H11, mixed time/observer gauge: time slicing fixed by a condition that
  keeps the metric perturbation bounded at large kappa (uniform expansion or
  zero-shear type), spatial coordinates comoving with the CDM, the photon
  perturbation referred to the transformed observer; the kappa^2-growing
  synchronous pieces acting on the anisotropic J_bg are then pure gauge and
  cancel identically.
- H12, gauge-invariant Bianchi I variables (E8) extended by the anisotropic
  background brightness.
- H13, stay synchronous and subtract the pure-gauge part analytically.

E7 (S7).

- H14, guard kappa_min >= c_E7 max(|N|, |A|) along the evolution with c_E7
  from an error estimate of the flat symbol; P3 supplies the estimate.

### Pure theory schedule

P1 closed at D+T level. P2 (separate-universe theorem) starts in T5 and must
deliver the homogeneous-parameter map that H9 needs. P3 starts after P2.

## T5 · Adversarial review and P2 formulation

### Evidence produced for the review (T)

`scripts/p1_reference.py schemes` runs the B-P1 model (polarized Thomson,
s_0 = 0.02, Delta eta = 3) with fixed steps for four integrator classes and
compares the viscous diagnostic V with the Radau reference of T4. Relative
error of V (V itself is O(1/nu)); RESULTS/t6_schemes.json:

| scheme | nu_0 | h = 0.1 | 0.05 | 0.025 | 0.0125 |
|---|---|---|---|---|---|
| Strang, exact collision + RK4 | 1e2 | -2.2e-1 | -6.5e-2 | -1.7e-2 | -4.5e-3 |
| | 1e3 | -5.2 | -2.2 | -8.5e-1 | -3.0e-1 |
| | 1e4 | -6.0e1 | -2.9e1 | -1.4e1 | -6.4 |
| ARS(2,2,2) | 1e2 | 5.2e-3 | 1.1e-3 | 2.5e-4 | 5.6e-5 |
| | 1e3 | 8.3e-2 | 1.6e-2 | 2.9e-3 | 5.0e-4 |
| | 1e4 | 1.2 | 2.8e-1 | 6.2e-2 | 1.3e-2 |
| ARS(4,4,3) (recalled tableau) | 1e2 | -2.9e-5 | -7.4e-5 | -2.1e-5 | -3.6e-6 |
| | 1e3 | -3.4e-3 | -1.0e-3 | -4.1e-4 | -1.4e-4 |
| | 1e4 | -4.5e-2 | -4.6e-3 | -5.9e-4 | -2.2e-4 |
| ARK3(2)4L[2]SA (Kennedy-Carpenter) | 1e2 | 7.2e-4 | 1.4e-4 | 2.3e-5 | 3.4e-6 |
| | 1e3 | 2.0e-3 | 2.1e-4 | 4.2e-5 | 9.1e-6 |
| | 1e4 | 3.7e-2 | 3.3e-3 | 2.9e-4 | 2.7e-5 |

### Findings

R1 (Strang, confirms A1 in BASS form). For nu_0 >= 1e3 the error halves with
h: first order. Its size is set by nu h, not by the physics: at nu_0 = 1e4 and
h = 0.1 the Strang value V = -0.249 equals (8/5)(h/2) Delta eta = 0.24, i.e.
the step replaces the physical relaxation time 1/(f_2 nu) by h/2 (derived in
T6). Every BASS evolution path that advances collisions this way inherits a
numerical viscosity of this size in tight coupling.

R2 (shared-defect risk for B2). The local dual tests compare H and Q at
nu = 2, where Strang is accurate. Both families use exact-collision Strang, so
in the stiff regime they would agree with each other while both carry the
h/2 viscosity (at nu_0 = 1e4, h = 0.0125 the viscous effect is overestimated
by a factor 7.4). Agreement between H and Q is therefore not evidence of
correctness there; B-P1 breaks the tie and is mandatory in every
consistency test.

R3 (ARS(2,2,2) demoted). Second order in h at every nu, as E4 states for the
absolute error, but the relative error of the viscous term grows roughly
linearly with nu (1.3e-2 at nu_0 = 1e4, h = 0.0125). Mechanism (D): the
implicit part has stage order 1; in the stiff limit its final stage slaves the
quadrupole to the source at t_n + h/(2 gamma) = t_n + 1.71 h instead of
t_n + h, so the viscous term carries a relative O(h) defect that a uniform
O(h^2) absolute bound tolerates because the term itself is O(1/nu). Kept as a
control.

R4 (ARS(4,4,3) held). Irregular convergence, about order 1.5 at nu_0 = 1e3,
consistent with E4 (not uniformly third order) and with the unverified
recalled tableau (A4). Kept as a control until the C2 classical-order test.

R5 (ARK3(2)4L[2]SA promoted to front-runner, H1'). The pair is not globally
stiffly accurate (A5), which suggested a stiff defect. The table shows the
opposite: the smallest error in every regime, roughly third order, and only
about a factor 3 growth per decade of nu. Mechanism (D): the update differs
from the stiffly accurate last stage by h sum_j (b_j - a^E_{4j}) S_j, and
sum_j (b_j - a^E_{4j}) = 0, so the fast-variable excursion is O(h^2 S'), not
O(h S); the ESDIRK part has stage order 2 (a_21 = a_22 = gamma), so stage
quadrupoles are slaved at the right times to O(h^2). The embedded weights
b-tilde supply an error estimate at no extra cost. Open: its behaviour for
nu_0 >= 1e5, for non-well-prepared data, and of the embedded estimate in the
stiff regime (T6, C2).

R6 (H2 held). The Thomson generator is nu(eta) C with a fixed matrix C, so
its propagator exp(C int nu) is exact and commuting; the drag block with
time-dependent R(eta) is not. Given R5 the additional complexity is not
needed now.

R7 (H8 needs a model switch). Q Mode A scatters unpolarized; H is polarized.
H needs an unpolarized Thomson option (or Q its polarized kernel) before a
like-for-like comparison.

R8 (H9 pitfalls). The background solvers use their own ln a as clock; the
perturbation engine uses the unperturbed ln a with synchronous proper time.
J = a^4 I uses the background a in the engine and the perturbed a in a
perturbed homogeneous run. The orthonormal frames differ by a rotation.
Comparisons must be made at equal proper time, with one normalization of J,
and in frame-invariant quantities (eigenvalues or traces of Sigma, Omega,
H, the brightness multipole powers sum_m |a_lm|^2).

R9 (E6 framing). R160 already identified the remedy as a field redefinition
of dJ that removes the displacement and strain of the CDM-comoving frame
acting on J_bg, plus integration by parts of the remaining kappa^2 term. The
local "mixed time/observer gauge" is the same idea stated as a gauge
transformation. A Newtonian-type gauge alone is not enough: at O(Sigma)
scalar, vector and tensor sectors mix, so the residual freedom may not reach
a zero-shear slicing.

### P2 · separate-universe theorem, formulation (D, statement only)

Setting: class A group G with constant structure constants n^{ij} in a
left-invariant basis X_i; orthonormal background frame e_a = E_a^i(t) X_i;
synchronous gauge with the background frame, spatial metric
delta_ab + gamma_ab in that frame; matter: CDM, baryons, photons with
polarized Thomson, free-streaming neutrinos, all non-tilted in the background.

Claim P2. (i) At kappa = 0 the R160 perturbation system for
(gamma, Z, delta_c, delta_b, v_b, dJ) is the linearization, at fixed proper
time, of the homogeneous class A Einstein-Boltzmann system with respect to
its initial data inside the same group: delta(left-invariant metric),
delta(extrinsic curvature), delta(densities) and delta(homogeneous
brightness). (ii) The k = 0 solution space splits into physical homogeneous
deformations and the k = 0 limits of residual synchronous gauge modes: the
time shift (proportional to the background flow) and the automorphisms of the
Lie algebra acting on the frame (all of GL(3) for type I, smaller for the
other types; isotropic rescaling is physical whenever N != 0, where it changes
the normalized curvature). (iii) For kappa -> 0 the departure of
frame-invariant scalars from the homogeneous derivative is O(kappa^2) for
class A, where the flat symbol has no A term.

T6 will derive the explicit variable map, check (ii) by counting the
automorphism dimension per type, and identify which engine quantities must be
recomputed from gamma (the frame components N_ab change with the metric).

## T6 · Physics and mathematics validation

### V-S1 · Strang transfer function (D, T)

Model: slow v and fast u with v' = -sigma u, u' = sigma v - lambda u, the
exact slow rate mu = -sigma^2/lambda + O(sigma^4/lambda^3) (Chapman-Enskog).
One Strang step (exact half collisions e^{-lambda h/2}, exact transport) has,
at O(sigma^2) and on its slow fixed point
u* = e^{-lambda h/2} sigma v h/(1 - e^{-lambda h}),

  Delta v / v = -sigma^2 h^2 (1/2) coth(lambda h / 2),

so the scheme's slow rate is mu_S = mu R_S(z), z = lambda h, with

  R_S(z) = (z/2) coth(z/2) = 1 + z^2/12 + ...   (z -> 0),   ~ z/2   (z -> oo).

Strang therefore replaces the relaxation time 1/lambda by (h/2) coth(z/2):
second order when z << 1, and the numerical viscosity h/2 when z >> 1. A
numerical eigenvalue computation of the one-step map at sigma h = 1e-3
reproduces R_S to 1e-5 for z = 0.01 ... 1e3 (z = 1e4, 1e5 are limited by the
1e-16 resolution of a rate of order sigma^2/lambda). In B-P1 the prediction
V -> -(8/5)(h/2) Delta eta = -0.24, -0.12, -0.06, -0.03 for h = 0.1 ... 0.0125
matches the measured Strang values -0.249, -0.122, -0.061, -0.030 at
nu_0 = 1e4. This is the BASS form of A1: every exact-collision Strang path
(H background, H modes, Q) has the transfer function R_S.

### V-S2 · IMEX transfer function and correction to T5-R3 (D, T, N)

The same eigenvalue computation for ARS(2,2,2), ARS(4,4,3) and
ARK3(2)4L[2]SA gives R(z) = 1 to 1e-5 for z = 0.01 ... 1e3 in the autonomous
model: all three reproduce the Chapman-Enskog slow rate at O(sigma^2) for any
nu h. The differences in the T5 table therefore do not come from the viscous
coupling. Absolute errors |V - V_ref| at h = 0.0125:

| scheme | nu_0 = 1e2 | 1e3 | 1e4 |
|---|---|---|---|
| Strang | 1.9e-3 | 1.2e-2 | 2.6e-2 |
| ARS(2,2,2) | 2.4e-5 | 2.0e-5 | 5.4e-5 |
| ARS(4,4,3) | 1.5e-6 | 5.6e-6 | 9.1e-7 |
| ARK3(2)4L[2]SA | 1.4e-6 | 3.7e-7 | 1.1e-7 |

ARS(2,2,2) has an absolute error independent of nu_0 and of the size of the
explicit second-order truncation error of the e-fold decay s ~ e^-eta
(7.9e-5 over three e-folds for y' = -y at h = 0.0125): uniform second order,
exactly as E4 states. Its relative error grows with nu_0 only because V ~ 1/nu
shrinks. The stage-order mechanism proposed in T5-R3 was an inference and is
withdrawn (N). Consequence: all three IMEX schemes are asymptotic preserving
with the correct viscous transfer; the choice between them is about truncation
constants and error estimation, where ARK3(2)4L[2]SA leads (third order,
embedded estimate, smallest constants).

### V-P2 · separate-universe map (D)

The engine builds the perturbed commutation functions dc~(gamma, d)
(`perturb::algebra::perturbed_commutators`) from the background c and the
frame strain gamma, and the linear Ricci from (dc~, dGamma) with
d = i kappa + A. For class A, A = 0, so at kappa = 0 every derivative term
drops and what remains is the change of the frame components of the
structure constants under e~_a = (delta_ab - gamma_ab/2) e_b: the linearized
homogeneous curvature. Hence P2(i) holds structurally; the test of C7 checks
it numerically. The map to a perturbed homogeneous solution at equal proper
time t, for Fermi-propagated frames (de_a/dt = -K_ab e_b):

- metric: gamma_ab = E_a^i delta h_ij E_b^j, so delta ln a = tr(gamma)/6;
- extrinsic curvature in the perturbed frame: K~ = K + (1/2) d gamma/dt,
  i.e. delta K~_ab = H Z_ab (the engine's Z with gamma' = 2Z);
- expansion and shear: delta H/H = tr Z/3,
  delta Sigma = Z^TF - Sigma tr Z/3,
  delta tr(Sigma^2) = 2 tr(Sigma Z) - (2/3) tr(Sigma^2) tr Z;
- densities: delta_i = delta rho_i/rho_i at fixed t,
  delta Omega_i/Omega_i = delta_i - (2/3) tr Z;
- brightness: the engine perturbs a_bg^4 I, so from a perturbed run
  dJ = J_pert (a_bg/a_pert)^4 - J_bg at equal t and equal frame direction;
  frame rotations drop out of the multipole powers C_l = sum_m |a_lm|^2 at
  first order (delta C_l = 2 Re a^dagger (i theta.L) a = 0);
- clock: both homogeneous solvers integrate t = int d eta/H from the common
  initial instant; the perturbed run starts at eta_pert = eta + tr(gamma)/6.

Gauge content at kappa = 0 (P2(ii)): constant frame strains gamma = L + L^T
with L a derivation of the Lie algebra are pure gauge. dim der(g) = 9 (type I,
all six symmetric strains are gauge), 6 (II), 4 (VI_0, VII_0), 3 (VIII, IX,
all inner; their symmetric parts vanish for IX, so every homogeneous strain of
IX is physical: the isotropic strain is the closed-universe curvature
perturbation of the separate-universe picture). The time shift is the second
gauge direction. Test quantities are therefore invariants: delta ln H,
delta tr(Sigma^2), delta tr(Sigma^3), delta Omega_i, delta C_l of the
brightness.

### V-E6 · structure of the synchronous-gauge defect (D, partly I)

In synchronous gauge the CDM defines both the time slicing and the observer.
Relative to normal observers of a slicing in which the metric perturbation
stays O(g) (g the potential amplitude), the CDM frame is shifted in time by
xi^0 = O(g/H) and boosted by v = O(kappa g). Decompose

  dJ_sync = dJ_N + G_t + G_v,   G_t = -xi^0 d_eta J_bg|_transport,
  G_v = -(aberration + Doppler of J_bg by v).

For isotropic J_bg, G_v reduces to the dipole Doppler term and G_t to the
monopole shift, which is the FLRW content of the windowed integration by parts
E3. For anisotropic J_bg both act on every multipole of J_bg - J0 with weight
O(Sigma J0). The transport operator along the ray, L = d/d eta +
i kappa (kappahat.n) + (shear transport), acting on G_v produces
O(kappa^2 g Sigma J0) terms; the R160 synchronous sources (Z terms, dN ~ kappa
gamma, w ~ [Sigma, gamma]) contain exactly these as L(G_t + G_v) plus O(g)
remainders, which must cancel numerically along the ray if integrated
directly. The rearrangement

  int e^{-tau} S_sync d eta = int e^{-tau} S_N d eta + [e^{-tau}(G_t + G_v)] + collision terms

moves the cancellation into closed form; the observer term is the physical
aberration of the anisotropic mean sky by the observer velocity (finite,
v_rms ~ 1e-3) and the time shift at the observer. A Newtonian gauge alone is
not available because scalar, vector and tensor sectors mix at O(Sigma);
the defining condition must be chosen for the longitudinal part only
(xi^0 = Z_kk/kappa^2 in Hubble units, which reduces to the MB95 alpha in
FLRW). Status: mechanism derived; the explicit G_v for the spin-weighted
engine variables and the collision terms acting on G are not derived in this
loop (O). Gauge test: adding a pure-gauge synchronous solution must leave the
line-of-sight result unchanged; the rearranged form must pass it at strong
shear where the direct form fails.

### V-E7 · flat-symbol error scale (D from R160 data)

R160 measured a relative momentum-constraint residual of 6e-2 (VII_h) and
2e-2 (IX) at kappa_0 = 0.044 with |N| = 3e-3, against 2e-3 for Bianchi I.
The ratio residual/(|N|/kappa) is 0.9 (VII_h) and 0.3 (IX), consistent with a
first-order error |c|/kappa of the dropped commutator. A fail-closed guard
|c|/kappa_min <= eps_E7 with eps_E7 = 1e-3 requires kappa_min >= 1e3 |c|; P3
must replace this crude bound by the exact SU(2) spectrum.

## T7 · Verification design

Each survivor gets the smallest test that can kill it. Tolerances not fixed by
a derivation are marked as design choices (DC) and may be tightened, not
loosened, after C1 baselines.

| id | survivor | test | pass | kill | ambiguity |
|---|---|---|---|---|---|
| VT1 | IMEX tableaux (ARK3(2)4L[2]SA, ARS(2,2,2), ARS(4,4,3)) | classical convergence on a non-stiff nonlinear ODE with known solution, h halved 5 times | observed order 3, 2, 3 within 0.2; embedded ARK order 2 | order deficit (tableau error) | pre-asymptotic noise: repeat on a second ODE |
| VT2 | asymptotic preservation | autonomous relaxation model, z = lambda h = 1e-2 ... 1e8 | slow-rate ratio R(z) within 1e-6 of 1 where resolvable; no growth | R departs from 1 or blows up | precision floor at large z (report the floor) |
| VT3 | Chapman-Enskog in both families (B-P1) | axisymmetric Bianchi I, photons only, nu = nu_0 e^-eta, nu_0 = 1e4, polarized and unpolarized | V/V_CE within 1e-3 (DC) at rtol 1e-8; the old Strang path off by more than a factor 2 at its default step | IMEX path off by more than 1e-2 | Q angular resolution floor: refine grid |
| VT4 | error control | B-P1 and a mode at tolerances 1e-4 ... 1e-8 | true error within a factor 10 of the tolerance scale; step counts monotone | error insensitive to tolerance | stiff transients at start: well-prepared data |
| VT5 | H versus Q (homogeneous) | common model: Bianchi I axisymmetric s_0 = 0.05 and 0.25; nu_0 = 0, 2, 1e3, 1e5 | (Sigma_zz, ln H, Omega, Pi_zz) agree within max(1e-6, 2|H_L - H_{L+2}|) and the difference decreases with L | no decrease with L in the stiff cases | strong shear where H_L itself does not converge: report as H truncation, not failure |
| VT6 | IMEX in perturbation modes | single high-kappa mode (kappa_rec ~ 40) through recombination; low-l FLRW spectra | transfer function within 1e-4 (DC) of a fine fixed-step reference; Strang at default dmax shows the predicted overdamping; FLRW C_l at l <= 30 unchanged within 0.1% | IMEX differs from the fine reference above 1e-3 | reference not converged: halve its step |
| VT7 | separate universe (P2) | kappa = 0 mode with custom data against a symmetric finite difference of two homogeneous runs at equal proper time; kappa = 1e-3, 1e-2 | invariants agree within 1e-6 relative at kappa = 0; departure slope 2 +- 0.2 in kappa | mismatch at kappa = 0 after the map | the finite-difference error dominates: use Richardson in epsilon |
| VT8 | E7 guard | VII_h and IX modes with kappa < 1e3 |c| | refused with an error; Bianchi I unaffected | guard silent | none |
| VT9 | E6 rearranged sources (only if implemented) | add a synchronous pure-gauge solution | line-of-sight result unchanged within 1e-6 | changes | not implemented this round: recorded as open |

Global regression gate for every coding phase: the full `cargo test` suite of
`_rustcore` (R160 recorded 41 suites, 344 passed, 4 ignored) stays green, and
the R160 validation tests V1-V12 that exercise the changed paths keep their
tolerances.

## T8 · Decision gate

Separate dimensions, no aggregate score.

| candidate | evidence | validity | testability | risk | decision |
|---|---|---|---|---|---|
| H1' ARK3(2)4L[2]SA IMEX, implicit Thomson, embedded error control, all three paths | T5 table, V-S2 | AP, R = 1, third order | VT1-VT4, VT6 | the drag block with time-dependent R is outside the measured model | PROMOTE |
| ARS(2,2,2) as fallback and control | T5, V-S2 | AP, uniform second order (E4) | VT1-VT3 | larger truncation constant | PROMOTE (control) |
| ARS(4,4,3) | recalled tableau | classical third order only if VT1 passes | VT1 | unverified coefficients | HOLD |
| H2 exponential RK | none measured | plausible | - | complexity | HOLD |
| H3 fully implicit with Jacobian | E1 | valid but dense Jacobians for Q | - | cost | REJECT for this round |
| H4 Strang + Richardson, H5 Strang + tight-coupling correction | V-S1, contract | H4 invalid (no order to extrapolate), H5 violates the contract | - | - | REJECT |
| H6 implicit streaming after recombination | none | plausible | - | phase error under L-stable damping | HOLD |
| H7a/b error control | E5 tables | embedded weights exist for ARK; step doubling for ARS | VT4 | stiff-regime validity of the embedded estimate | PROMOTE (embedded for ARK, doubling for ARS) |
| H8 H-Q homogeneous fixture | T5-R2, R7 | requires an unpolarized option in H | VT5 | shared defect, broken by B-P1 | PROMOTE |
| H9 separate-universe bridge, P2 map | V-P2 | structural at kappa = 0 | VT7 | engine projection at kappa = 0 may divide by kappa | PROMOTE (test), P2 claim HOLD until VT7 |
| H10 inhomogeneous Q | - | Q is homogeneous | - | - | REJECT |
| H11/H13 E6 rearrangement | V-E6 mechanism | explicit G_v not derived | VT9 | large derivation | HOLD (mechanism recorded) |
| H14 E7 guard | V-E7 | crude bound | VT8 | over-restrictive cut | PROMOTE (guard), refine with P3 |
| P1 Chapman-Enskog isotropization | T3, T4 | D + T to 2e-6 | fixture | none found | PROMOTE |
| Strang transfer theorem (V-S1) | D + T | exact closed form | - | none found | PROMOTE |

## T9 · Formalization of the promoted results and P3 part 1

### Proposition 1 (Chapman-Enskog isotropization; D, T)

Let a class A, non-tilted Bianchi background with vanishing Codazzi flux carry
photons that scatter on cold electrons at rest in the frame with rate
nu(eta) per e-fold, nu >> max(1, |Sigma|, |N|, |d ln nu/d eta|), with data on
the collisional slow manifold. Then, to first order in 1/nu and to all orders
in Sigma,

  J = J0 [1 - (4/(f_2 nu)) Sigma_ab n^a n^b],   E_2 = (sqrt(6)/4) T_2,
  Pi^gamma_ab = -(8/5) (Omega_gamma/(f_2 nu)) Sigma_ab,
  d ln(a^4 rho_gamma)/d eta = (16/5) Sigma^2/(f_2 nu),

f_2 = 3/4 (polarized Thomson), 9/10 (unpolarized), 1 (isotropic scattering).
Proof: T3 (transport of an isotropic brightness is the exact quadrupole
-4 J0 Sigma_nn; inversion of the collision block). Numerical confirmation to
2e-6: T4.

### Proposition 2 (Strang transfer function; D, T)

For the relaxation pair v' = -sigma u, u' = sigma v - lambda u with constant
coefficients, the Strang map with exact half-step collisions and exact
transport has the slow rate mu_S = mu R_S(lambda h) + O(sigma^4),
R_S(z) = (z/2) coth(z/2). Proof: V-S1. Corollary: an exact-collision Strang
integrator of a kinetic equation reproduces a Chapman-Enskog transport
coefficient only for lambda h << 1; for lambda h >> 1 it replaces the
relaxation time by h/2.

### Proposition 3 (slaved fixed point of IMEX stages; D, T)

Let an IMEX Runge-Kutta pair (A^E, b^E; A^I, b^I) satisfy sum b^E = sum b^I = 1
and equal abscissae c^E = c^I. Apply it to the same pair with the coupling
explicit and the relaxation implicit, from u_n = u* = sigma v/lambda. To
O(sigma^2), every stage value equals u* and u_{n+1} = u*, and
v_{n+1} = v_n (1 - h sigma^2/lambda); the slow rate is exact at O(sigma^2) for
every z = lambda h, R(z) = 1.
Proof: with V_j = v + O(sigma^2) and U_j = u* for j < i, stage i reads
U_i (1 + z a^I_ii) = u* + h sigma v c^E_i - z u* (c^I_i - a^I_ii)
= u* (1 + z a^I_ii) + z u* (c^E_i - c^I_i); the last term vanishes. The update
gives u_{n+1} = u* + h sigma v - z u* = u* and the stated v_{n+1}.
ARS(2,2,2), ARS(4,4,3) and ARK3(2)4L[2]SA all have c^E = c^I (V-S2 check:
R = 1 to 1e-5 for z <= 1e3). For non-autonomous coefficients the remaining
error is the ordinary truncation error of the pair (T6 table), not a
transport-coefficient defect.

### Proposition 4 (separate universe, class A; D, test pending)

At kappa = 0 the R160 perturbation system equals the linearization, at fixed
synchronous proper time, of the homogeneous class A Einstein-Boltzmann system
with respect to its initial data within the same group; its pure-gauge
directions are the symmetric parts of the derivations of the Lie algebra and
the time shift; the map of V-P2 relates the variables. Status: structural
argument; VT7 decides.

### P3 part 1 · Bianchi IX harmonics as an asymmetric top (D, T)

On Bianchi IX the spatial sections are SU(2) and the left-invariant frame
fields X_a act on the Wigner functions D^j_{m m'} through the right-regular
representation, X_a ~ -i J_a on the m' index, with [J_a, J_b] = i eps_abc J_c
(structure constants normalized to n = 1). For a diagonal left-invariant
metric with scale factors a_a, the scalar Laplacian in the spin-j block is

  Delta_j = -sum_a J_a^2 / a_a^2,

the Hamiltonian of a quantum asymmetric rigid rotor with moments of inertia
a_a^2/2. The flat symbol replaces J_a by a commuting vector kappa_a with
|kappa|^2 = j(j+1), i.e. it is the classical rotor. Exact result: with
w_a = 1/a_a^2 and E = sum_a w_a J_a^2,

  tr_j E / (2j+1) = (j(j+1)/3) sum_a w_a                     (flat: identical),
  Var_j(E) / Var_flat(E) = 1 - 3 / (4 j (j+1))               (any w_a),

where Var_flat is the variance of sum_a w_a kappa_a^2 for kappa uniform on the
sphere of radius sqrt(j(j+1)). Proof: tr J_a^4/(2j+1) = s(3s-1)/15 and, for
a != b, tr J_a^2 J_b^2/(2j+1) = s(2s+1)/30 with s = j(j+1), against the
classical s^2/5 and s^2/15; the difference of second moments is
-(s/30)(3 sum w^2 - (sum w)^2) while Var_flat = (2 s^2/45)(3 sum w^2 -
(sum w)^2). Numerical diagonalization confirms -3/4 for j = 1 ... 64,
half-integer j, and three anisotropies (scripted check in this phase's log).

Consequence for E7: spectral (trace) quantities of the scalar problem carry a
flat-symbol defect of second order, (3/4)(|c|/kappa)^2 with j ~ kappa/|c|,
whereas mode-level quantities carry the first-order defect seen in R160
(V-E7). Conjecture P3-C: covariance-level CMB quantities, which are traces
over modes, inherit the second-order defect; this requires the same analysis
for the kinetic operator (streaming along n couples the spin-j block to the
direction sphere), which is the next step of P3.

## T10 · Theory closeout and handoff to the coding loop

### Outcome

| item | status |
|---|---|
| S1 stiff error of exact-collision Strang | closed: R_S(z) = (z/2) coth(z/2) (Proposition 2), numerical viscosity h/2 when stiff |
| S2 integrator class | closed: IMEX pairs with equal abscissae have R = 1 (Proposition 3); ARK3(2)4L[2]SA promoted, ARS(2,2,2) control |
| S3 step control, dense output | designed: embedded ARK estimate, PI control, Hermite output; validated in C2 (VT4) |
| S4 homogeneous H-Q consistency | designed (VT5); needs an unpolarized option in H |
| S5 perturbative bridge | map derived (V-P2, Proposition 4); VT7 decides |
| S6 E6 | mechanism derived (V-E6); explicit G_v open; HOLD |
| S7 E7 | crude guard; P3 part 1 shows a second-order trace defect |
| P1 | closed: Proposition 1, D + T (2e-6) |
| P2 | formulated, map derived, test pending (C7) |
| P3 | part 1 closed (asymmetric top, exact variance defect); kinetic operator open |

Negative results kept: the stage-order mechanism of T5-R3 (withdrawn, N);
H4 and H5 rejected; Strang-based agreement between H and Q in the stiff regime
is not evidence (T5-R2).

### Coding plan (C1-C10)

C1 baseline and contract; C2 Rust IMEX core with order and AP tests; C3 Q
Mode A IMEX path; C4 H background IMEX path with polarization option; C5 H-Q
homogeneous consistency harness; C6 IMEX in the perturbation modes; C7
separate-universe test; C8 E7 guard and E6 status; C9 regression and
performance; C10 closeout. The coding contract is in CODING.md.

## Post-coding addendum (from C3-C9, append only)

- Proposition 1 is now reproduced by both solver families on their native
  code paths: H background and Q Mode A agree with the independent reference
  to seven digits at nu_0 = 1e2 and with the Chapman-Enskog law to 1e-5 at
  nu_0 = 1e4 (C3, C4).
- Proposition 2 is the measured behaviour of all three legacy paths; H and Q
  carried the identical numerical viscosity (unpolarized ratio 7.106966 in
  both, C4), which confirms T5-R2.
- Refinement of V-S2 (C9): global stiff accuracy is irrelevant for the slow
  transfer (Proposition 3) but matters for stiffly slaved components that are
  small in absolute terms (photon dipole and baryon velocity of super-horizon
  modes, order kappa): ARK3(2)4L[2]SA leaves them 19% off in relative terms at
  its large steps, ARS(2,2,2) 4.7e-4. Physical outputs are unaffected (they
  sit far below the absolute tolerance), but relative diagnostics of those
  components need the stiffly accurate pair.
- Proposition 4 (i) holds numerically for the shear sector from an FLRW base
  through recombination (C7).
