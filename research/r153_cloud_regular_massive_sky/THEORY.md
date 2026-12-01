# R153-CLOUD theory loop: regular-mode initial data, constrained initial states and massive collisionless species for the Lie-generated native sky

Scope: BASS native solver (`_rustcore/src/homogeneous_sky`), with the REC and REI
inputs it consumes. Goal of the round: nonperturbative background-level
`C_lm^XY` for every Bianchi family from the Lie-algebra type constants alone,
with every cosmological component carried by its own kinetic or stream equation.
Base commits: BASS `3382562b` (R118-C4AS), REC `237721a7`, REI `974d4306`,
htt_base `a92114c2` (R152). Claim status tags: **D** derived here, **I** inherited
from tested code or earlier rounds, **N** numerically checked in this round,
**A** assumption, **O** open. This file is the theory half; `README_KO.md`
records the measured outcome of the coding half.

## Phase 1 - Contract

Question. Which missing pieces keep the native producer from generating a
physically determined `C_lm^XY` template for an arbitrary Bianchi algebra, and
what are their universal (type-independent) equations?

State of the three codes at the base commits (I):

* BASS has one solver for all families: Lie data (Sigma, N, A, R) on the e-fold
  clock, Lagrangian-ray and Lie spin-harmonic photon routes, grid and grid-free
  Thomson cells with recoil, massless collisionless neutrinos, two cold streams,
  Lambda, REC-matched hydrogen and species/thermal chemistry (BE and
  stage-coupled SDIRK), cold spectral moments and frequency replay, live REI
  bridges, line-of-sight replay to arbitrary multipole (R113-R118).
* REC owns the hydrogen/helium/thermal reference and matched steps; its committed
  HYREC history starts at z = 8000.
* REI owns the z = 20..4 H/He history and the BASS ionization merge.
* The consumer rounds R119-R152 (htt_base) repeatedly record the same producer
  obligations: no producer initial-data contract, no arbitrary radiation initial
  state, no regular-mode start, table-only early history, and no massive
  collisionless species outside a research-only Bianchi I driver (R121-R127,
  R145, R150; BASS `kinetic/owned_vlasov.rs`, `kinetic/massive_memory.rs`).

Sub-questions.

* Q1 What is the regular (non-singular) early-time solution of the full
  Lie-generated system, and does it remove the free initial shear?
* Q2 What is the algebra of the momentum constraint on a general algebra, and
  which closures are admissible for multi-species tilt?
* Q3 What are the universal equations of a massive collisionless species
  (characteristics, weights, moments, limits)?
* Q4 Which ionization history covers a start far before z = 8000?
* Q5 How are Q1-Q4 verified without an external oracle?

Out of scope: k-dependent perturbations, ensemble covariance, family attribution,
observational likelihood, polarized initial photon states, a physical z < 4
source model, helium/thermal chemistry beyond what REC already provides.

## Phase 2 - Evidence

* Orthonormal-frame Bianchi equations: Ellis and MacCallum, Commun. Math. Phys.
  12, 108 (1969); Wainwright and Ellis (eds.), Dynamical Systems in Cosmology
  (CUP, 1997). The implemented system is `kinetic/radiation_feedback.rs` (I).
* Near-isotropic Bianchi modes as homogeneous limits of FLRW perturbations and the
  regular/irregular distinction: Pontzen and Challinor, MNRAS 380, 1387 (2007);
  Class. Quantum Grav. 28, 185007 (2011). Classical vorticity templates: Collins
  and Hawking, MNRAS 162, 307 (1973); Barrow, Juszkiewicz and Sonoda, MNRAS 213,
  917 (1985).
* Free-streaming anisotropic stress and momentum sampling of massive relics: Ma
  and Bertschinger, ApJ 455, 7 (1995); Lesgourgues and Tram, JCAP 09 (2011) 032.
  Regular velocity isocurvature modes: Bucher, Moodley and Turok, Phys. Rev. D 62,
  083508 (2000).
* Recombination reference: Ali-Haimoud and Hirata, Phys. Rev. D 83, 043513 (2011)
  (HyRec); the committed REC history
  `research/rec_r3o_grid_frontiers_20261019/.../independent_integer_z_history.csv`.
* Massive characteristic kernel already validated against coordinate geodesics
  (types V and II, m = 0 and 0.5, <= 2.1e-14): `kinetic/characteristics.rs` (Q2 of
  PLAN-Q) (I). Cold-stream law: `kinetic/tilted_dust.rs` (I).
* R113 results used here: photon potentials and the collisionless Bianchi I law
  Sigma' = -Sigma - (8/5) Omega_coll Psi, Psi' = Sigma (R113 THEORY D7, V9) (I).

## Phase 3 - Definitions

Clock eta = ln(a/a_emit), ' = d/d eta, H' = -(1+q) H. Hubble-normalized frame
data: Sigma_ab = sigma_ab/H (symmetric, trace-free), N_ab = n_ab/H, A_a = a_a/H,
R_a = frame rotation/H (zero in the Fermi frame used by every run), structure
constants C^c_ab = eps_abd N^dc + A_a delta^c_b - A_b delta^c_a, Jacobi N A = 0.
K = -(3R)/(6H^2) and S_ab = (3S_ab)/H^2 are the scalar and trace-free 3-curvature
(`BianchiGroup::curvature`); both are homogeneous quadratic forms in (N, A).

Implemented system (I), with Omega the total matter density parameter, P/E the
normal-frame pressure tensor over energy, F = q/E the energy-flux fraction:

    Sigma' = (q-2) Sigma - S + Pi + [W, Sigma],    Pi = 3 Omega (P/E - tr(P/E)/3)
    N'     = q N + Sigma N + N Sigma + [W, N]
    A'     = q A - Sigma A + W A
    q      = Sigma:Sigma/3 + Omega (1 + tr(P/E))/2 - Omega_Lambda
    Gauss  : Sigma:Sigma/6 + K + Omega + Omega_Lambda = 1
    Codazzi: L(Sigma) = 3 Omega F,   L(T)_a := 3 T_ab A_b + eps_abc N_bd T_dc.

A temperature screen Theta(e) on propagation directions e multiplies momenta by
exp(Theta); for a massless species the bolometric intensity is exp(4 Theta).

## Phase 4 - Alternatives

* H1 Initial shear: (a) free input (R109-R152 practice); (b) leading-order
  algebraic regular value; (c) regular value with the exact matter/radiation
  background from a scalar ODE; (d) tensor series to higher order in the
  curvature. Chosen: (c), with (a) kept as an explicit irregular addition.
* H2 Massive species: (a) Lagrangian particles on a momentum quadrature; (b)
  harmonic hierarchy per momentum node with radial advection; (c) fluid closure.
  Chosen: (a). (b) needs a radial derivative that (a) avoids; (c) contradicts the
  no-closure rule of PLAN-Q.
* H3 Momentum constraint: (a) verify only; (b) minimal-norm shear correction;
  (c) common stream velocity (R112 coflow). Chosen: (a) and (b) for the new
  contract; (c) stays for the legacy `--lie-ic` path.
* H4 History before z = 8000: (a) Saha equilibrium prefix joined to the committed
  HYREC history; (b) kinetic helium from the REC species solver. Chosen: (a);
  helium is in equilibrium there, and (b) has no HeIII kinetic authority (R116-B).

## Phase 5 - Derivations

### D1 Divergence identity and the momentum-constraint operator

For a homogeneous symmetric trace-free tensor T the frame divergence is
D^b T_ab = -L(T)_a (the same operator that appears in Codazzi; R109 test
`minus_divergence` uses all 27 Koszul coefficients) (I). The contracted Bianchi
identity of the 3-metric gives D^b(3R_ab) = D_a(3R)/2 = 0 on a homogeneous slice,
hence

    L(S(N, A)) = 0     for every Jacobi-consistent (N, A).            (D1.1) (D, N)

Numerical check (N): 2000 random rotated algebras of classes A and B,
max |L(S)|/(|N|+|A|)^3 = 1.5e-15.

L maps the five shear components to three flux components. Its rank is a type
invariant (N): 0 for I and for isotropic IX; 2 for II, VIII (two equal n) and
isotropic VII_0; 3 for VI_0, IV, V, VI_h, VII_h and for VII_0/IX with unequal n.
A net momentum outside the range of L cannot be carried by any shear; in type I
the total momentum must vanish.

### D2 Regular mode

Early-time ordering (A): |N|, |A| = O(eps) << 1, so S, K = O(eps^2). Radiation
plus cold matter with y = rho_m/rho_r = a/a_eq; photons and baryons tightly
coupled (isotropic photon gas in the baryon frame); a fraction f_nu of the
radiation free-streams. To leading order in eps

    N, A proportional to exp(int q0),   q0 = 1 - y/(2(1+y)),
    S = k(eta) S0,   k = y^2/(1+y)  (k' = 2 q0 k),
    Theta_nu(e) = -Psi_ab e_a e_b,  Psi' = Sigma,
    Pi = -(8/5) (f_nu/(1+y)) Psi                                      (I: R113 D7).

Everything is proportional to the fixed tensor S0 = S(N, A)/k, so with
Sigma = sigma(eta) S0 and Psi = psi(eta) S0

    sigma' = (q0 - 2) sigma - k - (8/5) f_nu psi/(1+y),   psi' = sigma.   (D2.1) (D)

The regular solution is the one that vanishes with k as y -> 0:

    sigma = -c_Sigma k,  psi = r_Psi sigma,
    y -> 0:        c_Sigma = 1/(3 + 4 f_nu/5),  r_Psi = 1/2,
    y -> infinity: c_Sigma = 2/5,               r_Psi = 1.            (D2.2) (D)

Between the limits c_Sigma(y; f_nu) and r_Psi(y; f_nu) follow from integrating
(D2.1) from y0 << y (prototype: c_Sigma(0.034; 0.4089) = 0.3022628,
r_Psi = 0.5046272). The regular initial state on a slice is therefore

    Sigma = -c_Sigma S(N, A),   Theta_nu = -r_Psi Sigma_ab e_a e_b,
    photons, baryons and cold dark matter isotropic and at rest in the normal frame.

Consequences.

* (D2.3) By (D1.1) L(Sigma_regular) = 0: the regular state satisfies Codazzi with
  zero flux for every algebra. No tilt is generated at this order; the neutrino
  flux source 3 A_b pi_ab + eps_abc N_bd pi_dc is proportional to L(Sigma) and
  vanishes as well (D).
* (D2.4, corrected by R118-C4AT) The homogeneous difference of (D2.1) has
  radiation roots lambda = (-1 +/- sqrt(1 - 32 f_nu/5))/2. For f_nu > 5/32,
  shear has an exp(-eta/2) oscillatory envelope, hence a relative exp(-5 eta/2)
  envelope. At f_nu = 5/32 the repeated root adds an eta factor. For
  0 < f_nu < 5/32 the generic slow relative exponent is
  (5 - sqrt(1 - 32 f_nu/5))/2. At f_nu = 0 the constant-Psi mode carries no
  shear and the nonzero shear exponent is 3 relative to the regular mode.
  In the matter limit a generic residual Psi_infinity gives
  delta_sigma = -(16/5) f_nu Psi_infinity/y + O(y^(-3/2)), relatively y^(-2);
  the special zero-memory shear branch is relatively y^(-5/2). Thus a single
  5/2 law is not a uniform start-error bound across the transition. Propagate
  both (delta_Psi, delta_sigma), or distinguish the branches. See
  ../r118c4at_wing_budget/THEORY.md and its exact hypergeometric transfer/checks.
  The empirical R153 start-sensitivity results are unchanged.
* (D2.5) The regular template has no free shear: its data are the type constants
  (N, A) on the initial slice (modulo rotation), the composition and f_nu. Types
  whose S vanishes (I, V, isotropic VII_0, VII_h, IX) have the FLRW solution as
  their regular mode; their anisotropic regular templates need unequal n
  (the homogeneous limit of a long tensor mode) (D).
* Neglected terms (A): relative O(eps^2) (Sigma N in N', K in Omega, Sigma^2 in
  q, neutrino multipoles above 2), the photon quadrupole of tight coupling,
  Theta_gamma ~ -(4/3) Sigma:ee/kappa' with kappa' the Thomson rate per e-fold
  (about 2e4 at z = 1e5, 2e3 at 1e4, 160 at 1600), Lambda, and neutrino masses.
  They are not used by the code: the nonlinear solver starts early enough that
  (D2.4) removes their trace. A finite start at z_i ~ 1600 is not a regular-mode
  calculation (suppression only 0.39 at z = 1100 for zero initial shear).

### D3 Constrained initial data

Free data: (N, A) with N A = 0; shear either regular plus an explicit irregular
part or explicit; screens Theta_gamma, Theta_nu (quadrupole, boost
-ln(gamma(1 - beta.e)), real multipoles); stream velocities of baryons and cold
dark matter; composition. Derived: Omega_total from Gauss; momentum
m = 3 Omega sum_i (E_i/E) F_i from the species moments.

Closures of L(Sigma) = m (D):

* check: reject if |L(Sigma) - m| exceeds the tolerance;
* shear: Sigma <- Sigma + L^+ (m - L(Sigma)), the minimal Frobenius-norm
  correction, admissible only if the residual lies in the range of L (D1); Gauss
  changes Omega at second order, so the correction is iterated to a fixed point.

Relative-velocity states with zero net momentum (neutrinos against the
photon-baryon plasma, or baryons against cold dark matter) satisfy the constraint
with any shear and exist in every type including I; the neutrino-plasma mode is
regular, the cold-stream mode decays as 1/a (D).

### D4 Massive collisionless species

For a particle of mass m with frame momentum p_a, energy E, v = |p|/E and
direction e (I: `characteristics.rs`, `tilted_dust.rs`):

    p'_a = -p_a - Sigma_ab p_b + ((R + v A x e + v N e) x p)_a ,
    (ln p)' = -1 - e.Sigma.e                      (independent of mass and class),
    e'      = -(Sigma e - (e.Sigma.e) e) + (R + v A x e + v N e) x e.   (D4.1)

Liouville: f is constant along (D4.1). The momentum-space divergence of the flow
is -3 + 2 v A.e, so a Lagrangian particle of weight W = f d^3p obeys

    (ln W)' = -3 + 2 v A.e.                                          (D4.2) (D)

Moments rho = sum W E, q_a = sum W p_a, P_ab = sum W p_a p_b/E, number n = sum W,
number flux J = sum W v e. Taking moments of the Vlasov equation gives, for any
mass and any (Sigma, N, A, R),

    n'   = -3 n + 2 A.J
    rho' = -3 rho - tr P - Sigma:P + 2 A.q
    q'_a = -4 q_a - Sigma_ab q_b + (R x q)_a + 3 A_b P_ab - A_a tr P
           + eps_abc N_bd P_dc.                                      (D4.3) (D, N)

(N: single-particle residuals of all three <= 3e-15 for random data.) With
P_ab = P delta_ab + pi_ab the last line reads 3 A_b pi_ab + eps_abc N_bd pi_dc.

Limits: m -> 0 gives v = 1 and the photon law (weight times energy obeys
-(e.Sigma.e) + 2 A.e beyond the isotropic -4, matching `advance_ray`); a single
momentum reproduces a cold stream; in FLRW p proportional to 1/a exactly.

Representation: momenta y = p/T_i on generalized Gauss-Laguerre nodes (alpha = 2)
for the weight y^2/(e^y + 1), mass parameter mu = m/T_i, directions on the
Gauss-Legendre/uniform grid. Initial state f0(p e^{-Theta(e)}/T_i): initial
ln p offset Theta(e), initial weight factor exp(3 Theta). The isotropic parts
(-1 and -3) are carried exactly by the clock; only the anisotropic increments
are integrated, so a weak anisotropy is not lost against the monopole.

In the mixture the species adds (rho, q, P) to the Einstein source; tr(P/E) < 1
enters q through the existing general formula.

### D5 Ionization before z = 8000

Saha equilibrium of H, He I, He II with n_e = n_H x_e:

    x_HII x_e/x_HI      = s(T, chi_H)/n_H,        s = (2 pi m_e k T/h^2)^(3/2) e^(-chi/kT)
    x_HeII x_e/x_HeI    = 4 s(T, chi_HeI)/n_H,
    x_HeIII x_e/x_HeII  = s(T, chi_HeII)/n_H,
    x_e = x_HII + x_HeII + 2 x_HeIII  (fractions per H nucleus).

The right-hand side of the last line decreases with x_e, so the root is unique
and bracketed in (0, 1 + 2 f_He). HyRec itself uses He III Saha above its helium
switch, so the prefix joins the committed history at z = 8000 up to the
difference of physical constants (to be measured, V9).

## Phase 6 - Adversarial review

1. "The regular mode is an artifact of dropping the photon stress." The photon
   quadrupole is O(Sigma/kappa') and the solver keeps it; the claim under test is
   start-time independence, which fails if a relevant term were missing (V5).
2. "Slaving to S0 assumes the tensor structure is frozen." True at leading order
   only; the nonlinear solver evolves N, A and Sigma freely afterwards. The O(eps^2)
   error is bounded by comparing starts at different z_i.
3. "Zero net flux excludes tilted templates." Tilt enters through explicit
   irregular shear, stream velocities or radiation boosts under the D3 closures;
   those states are labeled irregular or relative-velocity, not regular.
4. "Lagrangian weights degrade under strong direction mixing." The quadrature is
   exact in the initial coordinates as long as the flow map is smooth; it is tested
   by the massless limit against the photon route and by refinement.
5. "Strang splitting is not accurate in the stiff tight-coupling era." Correct for
   the photon quadrupole itself (order reduction), irrelevant for late-time
   observables because of (D2.4); checked by time refinement, not assumed.
6. "Saha is wrong for He II -> He I." It is not used there: the prefix ends at
   z = 8000 where helium is doubly ionized.

## Phase 7 - Checks of the mathematics

* Scaling: S, k homogeneous of degree 2 (N); c_Sigma dimensionless; (D2.2) limits
  reproduced by the numerical integration to 1e-6 at y = 1e-6 and 1e6 (N).
* (D1.1) and the rank table (N); (D4.3) (N); (D4.1) split against the full
  momentum equation, residual 2e-16 (N).
* Units: weights carry energy/(3 H_emit^2) so that Omega_i = sum W E / h^2.
* Positivity: weights stay positive by construction (exponentials); the mixture
  realizability check P/E - F F^T >= 0 of the Einstein step remains valid.

## Phase 8 - Verification design

| ID | Test | Gate |
|---|---|---|
| V1 | Default CLI outputs before/after the round | TSV byte identity |
| V2 | L(S) = 0, rank table, pseudo-inverse closure | <= 1e-13 |
| V3 | c_Sigma, r_Psi limits and ODE refinement | 1e-9 |
| V4 | Regular state: Gauss/Codazzi at start; growth exponent d ln|Sigma|/d eta -> 2 q0 | residual <= 1e-13; exponent within O(y) |
| V5 | Start-time independence of a_lm and Lie data at a common late slice for z_i in a ladder; zero-shear control | differences fall with z_i at the (D2.4) rate until the floor; control visibly worse |
| V6 | Massive species: m -> 0 against the photon route; cold limit against a stream; legacy kernel oracle; (D4.3) balances; FLRW energy against quadrature; radial convergence | 1e-12 / 1e-12 / 1e-14 / second order / 1e-10 |
| V7 | Einstein coupling with a massive species: Gauss and Codazzi drift, time refinement; H(z) against an independent Friedmann quadrature | second order; 1e-6 |
| V8 | Rays against the harmonic route with regular data and massive species | as R113 V7 |
| V9 | Saha: limits, charge neutrality, agreement with the HYREC history at 6000 <= z <= 8000 | report |
| V10 | Regular atlas of all families, z_i -> 0, with early history, reionization merge and massive neutrinos; refinement in time, angle and start | report with errors |
| V11 | REI merge with an early emission redshift | unit test |

## Phase 9 - Decision and implementation contract

Promote H1(c), H2(a), H3(a,b), H4(a).

1. BASS `homogeneous_sky::initial`: `InitialSpec` (parser of the text contract),
   `regular_coefficients(y, f_nu)`, Codazzi operator, pseudo-inverse closure,
   screens; resolved `InitialData` consumed by the solver.
2. BASS `homogeneous_sky::massive`: `MassiveSpecies` (nodes, weights, advance,
   moments), Gauss-Laguerre rule.
3. BASS solver: `Extensions {initial, massive}` threaded through one new entry
   point; existing entry points and their floating-point order unchanged.
4. BASS CLI: `--initial FILE`, `--massive-species`, outputs of the resolved
   initial state and massive moments.
5. REC `saha` and a table builder joined to the committed HYREC history.
6. REI: merge accepts and reports early emission tables; composition check.
7. Research drivers and RESULTS for V5-V10.

## Phase 10 - Closeout

Written after the coding loop. Numbers are from the tests of `_rustcore` and from
`RESULTS/*.json` of this directory; the Korean summary is `README_KO.md`.

### 10.1 Verification design against measurement

| ID | Measured | Status |
|---|---|---|
| V1 | 14 pre-R153 command lines (tracer, active, both dust initializations, three routes, table, matched, species-thermal, species-SDIRK uniform and on a grid, LoS and spectral/frequency/temperature replays): every output file byte identical to the parent-commit binary (`LEGACY_IDENTITY.json`); explicit `--initial` data against the legacy `--lie-ic` path: difference 0 | pass |
| V2 | max abs(L(S))/(abs(N)+abs(A))^3 = 9.3e-16 on 27 rotated algebras; rank 0 (I, isotropic IX), 2 (II, isotropic VII_0, VIII with two equal n, exceptional VI*_{-1/9}), 3 otherwise; shear closure residual <= 2e-13 and correction in the row space of L | pass |
| V3 | c_Sigma(0.034; 0.4089) = 0.302262756, r_Psi = 0.504627170 against the independent prototype to 1e-9; limits to 2e-8 (y = 1e-7) and 1e-6 (y = 1e7) | pass |
| V4 | Gauss 0 and Codazzi <= 1e-13 at the start on every algebra. Tight-coupling tracking of the regular state by the evolved state: 3.8e-4 (64 steps) and 1.95e-4 (128 steps) over one e-fold at rate 4000 per e-fold, extrapolating to 1e-5; identical within 0.5 % on VII_0, VIII, IX, IV, VII_h. z = 1e5 history: 9e-5 to 1.5e-3 between z = 3e4 and z = 1100 | pass, see 10.2 (c) |
| V5 | `START_INDEPENDENCE.json`, section 10.2 (b) | pass, with a stated domain |
| V6 | Fermi-Dirac rule 2.1e-5 / 5.8e-8 / 1.8e-11 (n = 8 / 16 / 32); particle law against the legacy geodesic kernel 4e-16; FLRW redshift 1e-14; cold limit against a stream and the moment balances at second order; massless particles against the neutrino field 1.6e-10 (shear), 4e-14 (H); cold species against dust 1.6e-9 | pass |
| V7 | H against the Friedmann quadrature: 1.3e-5 -> 3.3e-6 (order 2.00, Gauss-reduced) and 3.5e-3 -> 9.0e-4 (order 1.96, Raychaudhuri) on a 3 e-fold test; z = 1e4 -> 0: 5.8e-6 -> 1.5e-6 (order 2.0); Omega of a 0.06 eV state today against an independent Simpson quadrature: -2.6e-6 | second order confirmed; the 1e-6 design gate needs one more halving (1.5e-6 at 2048 steps) |
| V8 | Screened data (boosts, quadrupole, octupole, shear closure) on rays against the harmonic route: resolved shear 7e-14, final shear 1.4e-8; regular atlas: T 1e-10 to 1e-9 for l = 2..16 | pass |
| V9 | Saha minus HyRec: -8.6e-9 (z = 8000), -5.6e-8, -4.8e-7, -5.5e-6, -4.3e-5 (z = 6000) | reported |
| V10 | `REGULAR_ATLAS.json` (12 types, z = 1e4 -> 0, both routes), `LONG_DEMO.json` (z = 1e5 -> 0) | reported |
| V11 | REI unit test and CLI on the z_emit = 1e5 table | pass |

### 10.2 What the coding loop added to the theory

(a) Momentum closures (addendum to D3). The minimal shear that carries a momentum
m has norm of order abs(m)/sigma_max(L) ~ abs(m)/(abs(N) + 3 abs(A)). On an early
slice the Hubble-normalized structure constants are small (2e-5 at z = 1e5 for
percent-level curvature today), so a CDM velocity of 3.7e-4 (m = 2e-5) requires
abs(Sigma) = 1.06 and leaves Omega_matter = 0.81 (`CONTROLS.json`): a legitimate but strongly
anisotropic slice, not a perturbation of the regular one. Conversely no species
flux is generated in the regular state at the order of the curvature: the flux
source of a collisionless species is L(pi) with pi proportional to S, and
L(S) = 0. Tilt on an early slice is therefore an independent relative-velocity
mode at the net flux the geometry allows, F = L(Sigma)/(3 Omega), which is zero on
a regular or type-I slice. `Closure::Balance(carrier)` implements it: the shear is
kept and one carrier velocity (photons, the free-streaming screen, baryons, CDM, or
photons and baryons together) is solved. Measured on VII_h at z = 1e5: a CDM stream
at 3.7e-4 against the plasma at 1.4e-5; Codazzi <= 2.6e-15 down to z = 0; the stream
redshifts as 1/a (3.7e-9 today, beta a = 1 + 6e-8 over one e-fold), the baryons stay
with the photons until decoupling and the photons keep the dipole 7.6e-6 they had
then.

(b) Sensitivity of the sky to the initial slice (V5). One regular history from
z = 1e5 is compared with fresh starts at z1 on its own evolved algebra, on the same
step grid (max over l = 2..32 and m of the a_lm difference, relative to the largest
mode of the same component; VII_0 and VII_h agree to the digits shown):

| z1 | T, regular | E, regular | T, zero shear | E, zero shear | ((1+z_dec)/(1+z1))^{5/2} |
|---|---|---|---|---|---|
| 29961 | 4.6e-10 | 2.5e-6 | 4.8e-7 | 4.5e-4 | 2.5e-4 |
| 9999 | 1.4e-9 | 1.2e-6 | 4.3e-6 | 2.9e-3 | 3.9e-3 |
| 5002 | 1.2e-9 | 1.7e-6 | 1.1e-5 | 8.6e-4 | 2.2e-2 |
| 2995 | 2.9e-9 | 1.1e-5 | 7.3e-6 | 2.9e-2 | 8.0e-2 |
| 1998 | 2.5e-8 | 6.8e-5 | 3.2e-5 | 0.13 | 0.22 |
| 1498 | 9.9e-8 | 9.7e-5 | 1.2e-4 | 0.32 | 0.45 |
| 1196 | 2.0e-6 | 0.14 | 2.8e-4 | 0.59 | 0.79 |
| 1103 | 1.3e-5 | 0.37 | 3.6e-4 | 0.68 | 0.97 |

B follows E. Three statements follow. The temperature modes are set late (the
regular shear grows as a in the matter era) and are insensitive to the start at the
1e-4 level in every row. The polarization modes are set at decoupling and inherit
the initial state: a zero-shear start loses the irregular admixture only at the
(D2.4) rate, modulated by the oscillation of the decaying pair in the radiation
era, and is wrong by 68 % when placed at z = 1100. A regular start reproduces
polarization to 1e-4 or better for z1 >= 1500 and fails below, because the regular
state assumes isotropic unpolarized photons and the photons leave tight coupling
during recombination.

(c) Residual photon stress of the stiff Thomson cells. A cell applies half the
depth, free transport, half the depth. Transport over d_eta creates a quadrupole
g ~ -Sigma d_eta; the SDIRK2 half cell multiplies it by its stability function
R(z), z = -(9/10) tau/2, which tends to zero only as 4.83/z. The Einstein step
therefore sees a photon stress of order (8/5) Omega_gamma R Sigma d_eta/2 instead
of the physical O(Sigma/tau'): a relative error of the shear source of about
0.03 d_eta while tau' d_eta is of order 10, and of order 17/tau' beyond. Measured:
0.024 d_eta. It is first order in the step, about 2e-4 at d_eta = 0.009, and
does not accumulate because the regular state is an attractor.

(d) The Gauss mode of free evolution. With the Raychaudhuri equation an error of
the expansion rate behaves as a spurious curvature, growing as a in the matter
era: from z = 1e4 with 1024 steps the Gauss residual reaches 3.8e-2 and gives
Omega_m = 0.324 today. The Gauss-reduced equation (R112) keeps it at 1.2e-5 and gives
Omega_m = 0.31500, the value of the reference model (`CONTROLS.json`). Long
histories must use it.

(e) Scale of the type label. The classifier used absolute tolerances and labelled
VII_h data of norm 2e-5 as VI*_{-1/9}. The Bianchi type is invariant under a common
rescale of (N, A); the tolerances now act on (N, A)/max(abs(N), abs(A)).

### 10.3 Decision

Promote: the initial-data contract `bass.initial/1` with the regular mode; the
balance closure as the tilt of early slices; massive collisionless species; the
REC early history and the REI merge with the REC helium fraction; Gauss-reduced
expansion for long histories; the scale-free classifier.

Operating domain of the regular start: z_i >= 3000 (polarization to 1e-5), with
z_i = 1e4 to 1e5 as the default; not below z = 1500.

Hold (not done in this round):

1. First order in 1/tau' of the regular state (photon quadrupole and polarization
   of tight coupling), which would admit starts inside recombination.
2. A stiffly accurate Thomson cell (exponential or Radau), removing (c).
3. Second order in the curvature of the regular state, and the regular
   (non-decaying) tilt that appears at that order in class B.
4. Massive species in the matched-recombination reference expansion and in the
   radiation-frame report; momentum-dependent initial perturbations beyond a
   temperature screen.
5. One helium convention for REC (He/H mass ratio 3.97153) and the REI cases (4).
6. The z < 4 reionization tail remains the R110 conditional placeholder.

Reject: zero-shear or ad hoc shear starts at z = 1100 for polarization work;
the shear closure as a way to add tilt to an early near-FLRW slice.
