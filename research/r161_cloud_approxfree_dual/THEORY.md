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
