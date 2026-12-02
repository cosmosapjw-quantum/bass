# R163 Hypothesis Graph

Central question. Which formulation lets BASS evolve inhomogeneous departures from a Bianchi
background without truncating in perturbation order, inside the 1+3 covariant orthonormal-frame
(tetrad) PSTF formalism, and reduce exactly to the existing homogeneous (Vols I, II) and linear
(R160, Vol VIII, FBC families H and Q) solvers?

Deep-run limits: six families, two serious candidates.

## Families

### F1 — matter-frame covariant (MGE 1999 / ETM 1983 frame comoving with a fluid)
- Assumptions: one preferred fluid 4-velocity; 1+3 split along it; vorticity allowed.
- Mechanism: covariant nonlinear equations along the fluid congruence; photon multipoles in the
  fluid frame.
- Predictions: exact nonlinear equations; Thomson simple in the baryon frame.
- Discriminator: needs a global time and a grid. A vortical congruence has no orthogonal
  slicing; dust congruences cross (shell crossing); several fluids have several frames.
- Fatal vulnerability: no hypersurface-orthogonal time once vorticity appears; caustics.
- Status: REJECT as primary evolution frame; keep for diagnostics (rest-frame quantities are
  obtained from the normal frame by exact boosts).

### F2 — normal-frame 1+3 ONF, fixed background lapse (synchronous type), Delta-form
- Assumptions: omega = 0 normal congruence; zero shift; lapse N = N̄(t); triad rotation
  Omega = Omega̅(t); variables (E, H, sigma, a, n, matter, F).
- Mechanism: the evolution equations are polynomial of degree two in the geometric and photon
  variables, so U = Ū + Delta obeys dDelta/dt = N̄ [J Delta + Q2(Delta, Delta)] exactly
  (plus a smooth remainder from fluid primitive recovery).
- Predictions: Q2 = 0 reproduces linear theory on the Bianchi background; one Picard step gives
  second order; direct evolution is all orders.
- Discriminator: linear-limit epsilon^2 scaling; homogeneous recovery bit-exact.
- Fatal vulnerability: synchronous slicing; geodesic normals focus nonlinearly; kappa^2 growth
  of frame quantities at subhorizon scales (the Vol VIII E6 problem reappears).
- Status: serious candidate 1 (verification twin).

### F2b — normal-frame 1+3 ONF, CMC (uniform-expansion) slicing, Delta-form
- Assumptions: as F2 but H = H̄(t) on every slice; the lapse solves
  -D^2 N + V N = N̄ V̄ with V = 3 sigma^2 + (3/2)(mu_m + p_m) - (1/2) 3R.
- Mechanism: geometric slicing, homogeneous for every Bianchi background including tilted
  matter; no time-gauge residual; Newtonian-like power counting (Delta N ~ Delta V / k^2).
- Predictions: tilted perturbations (Vol VIII section 9 items 1–2) handled without new
  derivations; the E6 rearrangement unnecessary; elliptic solve per step.
- Discriminator: CMC and fixed-lapse runs give the same invariant observables; kappa growth of
  frame quantities absent in CMC runs, present in F2 runs.
- Fatal vulnerability: elliptic operator not invertible where V < 0 (possible in IX with
  positive 3R); elliptic cost; well-posedness of the coupled elliptic–hyperbolic system with
  photons not proven.
- Status: serious candidate 2 (primary).

### F3 — BSSN (or Z4c) metric formulation + conservative 3+1 Boltzmann (Cardall 2013, Shibata 2014)
- Mechanism: standard numerical-relativity route; tetrad built from BSSN variables for the
  momentum-space coordinates.
- Discriminator: mature codes (Einstein Toolkit, CosmoGRaPH); robust long-term stability.
- Fatal vulnerability (for this project): loses the ONF/PSTF structure, the Bianchi
  representation link and the exact reduction to Vols I, II, VIII.
- Status: HOLD as baseline contrast and fallback if F2b fails its stability gate.

### F4 — order-by-order perturbation series to fixed n (SONG/CMBquick/CosmoLib2nd type)
- Mechanism: expand in epsilon; second order sources are products of first-order solutions.
- Discriminator: does not meet the requirement (truncates at order n).
- Status: HOLD as a verification device only (each order is one Picard step of the F2/F2b
  Delta-form).

### F5 — nonlinear gradient variables (Langlois–Vernizzi zeta_a)
- Mechanism: covariant nonlinear curvature perturbation, conserved on large scales for
  adiabatic fluids.
- Status: PROMOTE as diagnostic and test (VN6), not as an evolution scheme.

### F6 — observational (null-cone) coordinates
- Mechanism: past light cone of the observer as coordinate surface.
- Status: HOLD as auxiliary; its content enters the ray-tracing observable module, not the
  evolution.

## Edges

- F2 and F2b share every equation except the lapse condition; F2 is the fixed-gauge twin used
  to test F2b.
- F4 = Picard iteration of F2/F2b truncated at n steps.
- F1 quantities = exact boosts of F2/F2b quantities.
- F5 is a function of F2/F2b variables (zeta_a built from the volume expansion and density).
- F3 is independent; agreement F2b vs F3 on a shared problem is an external cross-check.

## Inline adversarial review (not independent)

Standing instruction: no subagents unless the user asks. This review was written by the same
author as the candidates and therefore does not count as an independent gate.

| id | objection | response | residual risk |
|---|---|---|---|
| A1 | Physics payoff: at recombination perturbations are small, so nonlinear corrections to the CMB are small; the large nonlinear CMB effect is late-time lensing (L17) | tiered scope: low-l and superhorizon FLRW departure, strong inhomogeneity models, validation of perturbative pipelines; lensing through exact ray tracing | scope decision is the user's (QUESTIONS Q1) |
| A2 | Cost: nonlinear coupling destroys mode separability; 3+1 at l = 2500 needs about 5600^3 cells | G2 (1+1) first; 3+1 at 96^3–128^3 for l up to about 50–100 on 8 GB; high l via linear families plus Picard corrections | the l = 2500 nonlinear target is unattainable directly |
| A3 | Novelty versus relabeling: ONF equations are vEU 1997; PSTF hierarchy is ETM/MGE; polynomial structure of frame equations is known | Vol IX claims the verified synthesis in dossier conventions, the Bianchi Delta-form, CMC gauge closure of Vol VIII items and the solver design, not new field equations | low |
| A4 | Well-posedness of CMC + ONF + photons not established | free-evolution stability gate VN5 with kill criterion; F3 fallback | medium |
| A5 | Zero shift lets coordinates shear with the flow | the field equations are coordinate-free (only E depends on coordinates); indicator on cond(E); optional shift later | low–medium |
| A6 | CDM as a fluid fails at shell crossing | detector and stop; Vlasov or particles are a scope decision (Q4) | depends on Q1 |
| A7 | Multipole truncation L_max is still a truncation | it is a discretization with indicator I_L, not perturbation order; Q family and exact line of sight avoid it for the sky | low |
| A8 | Polarization PSTF couplings missing | Q family has polarization transport (verified g); H family E/B couplings are R164 | medium for the H–Q cross-check |
| A9 | CMC lapse operator may be singular in IX (positive 3R) | invertibility indicator; fall back to fixed lapse locally in time | low–medium |

## Physics and mathematics validation (summary)

All field equations used by F2/F2b were checked on a generic inhomogeneous metric
(`theory/checks/`), including signs, index placement and the Omega convention. The PSTF
hierarchy reproduces the verified energy and momentum conservation equations at L = 0, 1
(algebraic identity, Vol IX Proposition 5.3). Dimensions: geometrized units with kappa_G = 1;
H, sigma, a, n, u̇, Omega have dimension 1/length; mu, p, q, pi have 1/length^2.

## R163b note (user decisions of 2 December 2026)

Review item A2 is updated: the solver targets CPUs only, and no multipole range is imposed;
L_max follows the adaptive rule of Vol IX Addendum A.1 (difference from the direction-grid family),
and memory limits act through a fail-closed estimate. The cost argument of A2 still holds as a
scaling statement (Vol IX (12.1)), not as a bound. New risk A10: VigilODE is a research platform
whose own documentation lists active method switching as a research target; mitigation: declared
paths only and the cross-integrator gate VN13.
