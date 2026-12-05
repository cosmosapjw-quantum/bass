# RKTE–BHIF integration contract for BASS

Revision: 5 December 2026. Source baseline: BASS R166,
`4d27a99516a4efb2f348742b874cd50907856e00`, on
`research/r166-bianchi-los-fbc-handoff-20261203`. This supplement belongs to
FBC 1.3.1 and refines the existing 69 tasks. It does not start a second completion
program or change the scientific acceptance numbers.

## 1. Authority and the meaning of completion

The source of physical conventions and numeric acceptance remains
`docs/full-boltzmann-contract.json`. Its physical conventions, required families, forbidden approximations, coverage rows,
all tolerances and approval boundary are preserved. One structure-constant shorthand
transcription is corrected to the explicit expansion already used by the code. The contract is a development specification with status
`HANDOFF_DRAFT_NOT_IMPLEMENTED`. A derivation, a successful dossier check, a working
specialized solver and an admitted FBC product are distinct achievements.

The research donor is the final RKTE–BHIF REVTeX edition dated 5 December 2026
(872 pages; PDF SHA-256
`c27921611236c10444b1df956643af1a16df671232e0273ca8a83f132ecadf62`).
Its common implementation equations are in Sections 6 and 11; the scoped spin-streaming
controls are in Section 11.21. The accompanying `THEORY_TRANSFER_REQUIREMENTS.json`
records exact equation labels, pages and source hashes. Revised BASS Volumes
VIII–XII retain their distinct derivations and the R165 addenda in VIII and X.
Volume XIII connects these theories to the current source and this plan.

The full research report is not a certificate for a complete nonlinear cosmological
solver. Conversely, an unresolved statement in an older RKTE ledger does not nullify
a later BASS derivation with a more specific domain and independent evidence.
Each result is evaluated at its actual assumptions.

Use these evidence states in development records: `derived`,
`literature-supported`, `numerically_checked`, `implementation_verified`,
`conjectural`, `unresolved` and `blocked`. A proof status describes a mathematical
claim; coverage describes a product cell. Neither is inferred from the other.

## 2. Two harmonic spaces, one physical distribution

The current `SpinSht` and `LieHierarchy` discretize the local direction sphere in a
fixed orthonormal basis. Their Gram matrix is the identity. Their Class B direction
drift is already part of the kinetic generator. Keep this specialization.

The spatial transform introduced by B0.1 and B1.1–B1.5 is a separate operator.
Its input must identify the structure constants, metric, orthonormal frame, global
group or quotient, operator, measure, representation and domain. The Lie algebra
alone does not select a quotient or a self-adjoint extension. A scalar Laplacian,
a connection-rough Laplacian and a Hodge Laplacian are different operators.

For a spatial metric q and orthonormal frame B, require B q B^T = I, q positive
definite and the Jacobi identity. If the group coordinates are dimensionless, q has
units of length squared and B of inverse length. Retain a separate index for the
local angular spin/rank and the spatial representation label and multiplicity.
A harmonic index is not a particle momentum.

For a nonunimodular semidirect group R² ⋊_M R, write tau = tr M,
chi_i = C^j_ij and V = sqrt(det q). In the convention used by the final report,

    dmu_L = exp(-tau z) dz d²y,
    dV_q = V dmu_L,
    div_muL X_i = -chi_i,
    X_i^dagger = -X_i + chi_i.

The adjoint identity uses compact support or a vanishing boundary pairing.
The half-density representation has d pi(X_i) + chi_i/2. This is a spatial measure
term, not an additional force or an additional term in the existing local S² RHS.
If boundary flux is physical, retain it rather than invoking the zero-boundary identity.

For class B, do not infer the spectrum of every fibre from the modular shift alone.
The admissible example M = diag(2,-1), q = (1,1) gives

    H_q = -d²/dz² + 1/4 + exp(4z) + exp(-2z).

Its potential grows at both ends, and its minimum is
1/4 + 3·2^(-2/3). The fibre is confining, with discrete spectrum; it is not a
universal continuous branch starting at 1/4. The global direct integral and the
spectrum of an individual fibre are also distinct. B1.5 must select the fibre
domain and classify the potential from the actual M and momentum components.

The universal-cover VIII Plancherel density is a literature-supported input with
a specified Haar normalization. Its conversion to the chosen metric scale is
derived; heat-kernel checks test normalization and implementation. A finite heat
fit does not prove the full Plancherel theorem or determine every spectral weight.
Finite-cover and universal-cover representation ranges must remain distinct.

The native structure constants expand as C^c_ab=eps_abd n^dc+a_a delta^c_b-a_b delta^c_a.
The old JSON shorthand 2 delta^c_[a a_b] reversed the a term under standard
antisymmetrization. With n=0 and a=(1,0,0), the existing native code has C^2_12=+1.
FBC 1.3.1 corrects that transcription and records the old text; it does not change
the implemented convention or request a convention migration.

## 3. Clocks, mass matrices and a moving basis

BASS's existing kinetic clock is the e-fold variable N (called eta or tau in code),
dN = H dt, on H != 0 (normally H > 0). The final report also uses conformal time eta_conf, d eta_conf = dt/a.
They are not interchangeable. In a flat FLRW streaming test the phase is

    x = k chi,       chi = integral c dt/a
                        = integral c dN/(a H).

A phase k Δt requires a static unit-scale fixture or a corresponding physical wave
number and clock definition. The factor c is restored here to expose dimensions;
native BASS kernels retain the contract's natural units. Neither the metric
signature nor the native time convention changes.

For a nonorthogonal spatial trial basis the generalized eigenproblem is

    K U = G U Lambda,       U^dagger G U = I,
    P_I = U_I U_I^dagger G.

Coefficient analysis is U^dagger G. A physical detector is its actual integration
row; for a test Bv in the same trial space it is v^dagger G a.
Form stiffness from the full derivative before projecting away components outside
the retained trial range.

Changing the observer clock generally gives a different positive mass matrix,

    M_alpha adot + K a = c_u[a] + s_u,
    (M_alpha)_ij = <B_i, alpha B_j>,
    alpha = p_N^0 / p_u^0 > 0.

M_alpha is not the comparison Gram G. Apply the same clock factor to transport,
connection, collision and source. If a = S(t)b,

    S^dagger M_alpha S bdot
      + (S^dagger K S + S^dagger M_alpha Sdot)b
      = S^dagger (c_u[Sb] + s_u).

For a complete G(t)-orthonormal U(t), define C = U^dagger G Udot. Then

    C + C^dagger = -U^dagger Gdot U.

A time-dependent eigenvalue list is not the propagator. Gap closing needs an
appropriate larger spectral cluster or a fixed representation; the arbitrary
unbounded-domain case remains a separate theoretical obligation.

A finite algebraic witness uses
S(t) = [[exp(t),t],[0,exp(-t)]], G = S^T S,
C = S^(-1) Sdot and A = -C. Direct symbolic evaluation gives
Gdot + A^T G + G A = 0, whereas omission of A gives at t=0 the nonzero
matrix [[2,1],[1,-2]]. For a clock weight diag(2,3), M_alpha(0)=diag(2,3)
while G(0)=I. This is a finite witness for the interface requirements, not an
implementation of a general Bianchi spatial transform.

## 4. Screen conventions and observable weights

The native BASS convention is preserved:

    native_plus = Q + i U,   native_minus = Q - i U,
    E = -(a_plus + a_minus)/2,
    B = i(a_plus - a_minus)/2.

The RKTE ordered-screen naming is

    J = 1/2 [[I+Q, U-iV], [U+iV, I-Q]],
    P_plus = Q - iU,    P_minus = Q + iU.

At the same direction and with the same ordered screen, the adapter is the
linear exchange

    RKTE_plus = native_minus,
    RKTE_minus = native_plus.

It is not complex conjugation: Fourier amplitudes Q and U may themselves be
complex, and the two helicities are independent. The existing propagation-to-arrival
antipode in `perturb::los` already exchanges helicities and changes the screen
orientation. That geometric operation must not be applied again as part of a naming
conversion. Tests require nonzero U, independent complex pairs, round trip and a
nonzero screen rotation. Power BB alone cannot detect the sign of B; include signed
B or EB where that observable is available.

Use D_o=E_obs/E_N for the observer map I_obs=D_o^4 I_N. In the inherited scattering
expression D_e^3 G_e[D_e^(-4)J_N], D_e=E_N/E_e; the electron-frame boost
Doppler factor E_e/E_N is its reciprocal. These symbols must not be conflated.

A thermodynamic-temperature polarization field with Doppler weight d=1 and
bolometric brightness with d=4 are different observables. For bolometric intensity,
I' = D^4 I and dOmega' = D^(-2)dOmega, so angular L² is generally not invariant.
Full-sky d=1 pure-boost E/B controls do not impose B=0 for a bolometric boost or
for anisotropic Bianchi propagation. Specify weight, frequency or spectral moment,
screen, direction convention and physical momentum window in each comparison.

The current ruling for Q16 remains bolometric temperature,
T_bol = T_CMB (J/J_0)^(1/4). No answer to Q16 is inferred from this integration.
A temperature-mixture y expression must state the small-fluctuation order and
centering convention; bolometric transport does not identify a thermodynamic
temperature at every observing frequency.

## 5. Sources, weak balance and line of sight

The source generated by an anisotropic background contains every retained angular
rank. Electron-frame cold Thomson gain at low rank does not justify replacing the
full metric or boosted source by l <= 2. The R166 all-rank comparison remains a
specific manufactured case, not a universal percentage error.

For ydot + A(t)y = s(t), the forward propagator satisfies
partial_t U(t,t') = -A(t)U(t,t'), U(t',t')=I. Hence

    y(t_o) = U(t_o,t_i)y_i + integral U(t_o,t)s(t) dt.

The initial boundary and the source integral are both required. For scalar attenuation alpha and optical depth tau(t)=integral_t^to alpha,
taudot=-alpha and the integrating factor is exp(-tau), while the forward
attenuation from t to t_o is also exp(-tau). This endpoint convention fixes
the proof sign without changing physical attenuation. In the
time-dependent-mass form, the adjoint equation is

    -d(M^dagger z)/dt + K^dagger z = ell.

With q = M^dagger z this becomes
qdot = K^dagger M^(-dagger)q - ell. Omitting Mdot from the first form or adding it
again to the second form changes the equation.

Keep geometric characteristics separate from collision weighting. On a prescribed
background, electron tilt changes extinction and source, not the null geodesic.
A cache of geometry and screen transport is keyed by the background and observation
event; a transmission cache also depends on the electron history. Tilting the matter
in a self-consistent run can change the background and therefore the geodesics
indirectly. A Class B half-density factor belongs to the declared spatial
representation and must appear exactly once.

For moment exchange distinguish mass-shell tangency from preservation of the
integration measure. Include divergence terms for compressible force, the actual
window and boundary flux, and the opposite stress of every dynamical reservoir.
Count each physical exchange leg once. A total Ward residual can miss a duplicated
balanced pair, so compare leg identities and individual transfers as well.
The cold Thomson quadrature must reproduce the fourth angular moment as well as
the second; an apparent invariant from a deficient quadrature is not a physical
collision invariant.

## 6. Error indicators and the one certified mathematical control

The existing `SkyResponse.tail` is the largest resolved high-band power fraction
inside (remainder_lmax, ray_lmax]. It does not inspect modes beyond ray_lmax,
nor bound time interpolation, radial integration, source error or gauge error.
Its API is retained with its precise diagnostic meaning.

Use distinct names for:

| quantity | meaning |
|---|---|
| I_H | top angular-rank power indicator for H |
| I_Q | resolved top-band indicator for Q |
| I_L | top bipolar-degree power indicator |
| I_HQ | difference between converged H and Q evaluations |
| I_goal | adjoint-weighted defect of a declared observable |
| an error bound | an inequality with stated domain, norm and remainder control |

The old adaptive-order prose used I_L > IND-H. That mixed the bipolar and angular
indicators. FBC 1.3.1 writes I_H > IND-H for angular order; I_L retains IND-L for
bipolar order. This corrects the existing definitions without changing a threshold.
Small I_HQ cannot reveal errors shared by both solvers.

One analytic control is available for a flat, source-free, fixed-spin field of
unit norm initially supported at angular rank l0. Set x = c k Δeta_conf and
L >= l0. With spherical Bessel j_n,

    T_L(x) = sum_{n>L-l0} (2n+1)|j_n(x)|,
    barT_L(x) = sum_{n>L-l0}
        |x|^n/(2n-1)!! exp[x²/(2(2n+3))].

The unresolved L² norm is at most T_L <= barT_L. The difference between the
projected full solution and the finite projected-generator solution is at most
integral_0^|x| T_L(u) du <= |x| barT_L(|x|). Unitarity additionally provides
bounds 1 and 2 for these two errors. A finite evaluation of barT must also bound
the uncomputed positive series; a bare truncated sum is a lower estimate of barT.

This statement bounds exact operators under its listed hypotheses. A floating-point
implementation must declare its evaluation and rounding status. It is not a
general Bianchi, collision or self-consistent gravity certificate. At L=6, x=14,
spin s=m=2, l0=2, a norm near one can coexist with a state error about 0.8054;
norm preservation alone is not an accuracy test.

## 7. Attachments to the existing development tasks

| existing tasks | added obligation |
|---|---|
| X0.2, X0.3 | contract major.minor 1.3; unique 69 IDs; well-formed DAG titles; semantic protection comparison |
| X1.1, X1.2 | PARTIAL never satisfies product admission; GUARDED requires its predicate; keep development diagnostics distinct |
| H1.1, H1.2, Q7.4, X7.1 | angular versus bipolar indicator names; negative-carrier regression; norm/error distinction |
| B0.1, B1.1–B1.5 | global/domain/measure identity; Gram dual; Class B fibre classification; actual cover and Plancherel normalization |
| H3.2, B0.1, L1.2 | moving-basis connection and observer-clock mass with an actual caller |
| X5.2, Q3.1, L1.4, L1.5 | native/RKTE adapter; signed screen controls; d=1 versus d=4 |
| H4.1, H6.1, Q9.1 | keep the E6 temporal-gauge obligation and map the tilted variables explicitly |
| H4.2, Q4.1, Q7.2 | measure-aware weak exchange and fourth-moment collision quadrature |
| L1.1, L1.3, B2.1 | correct clocks; all-rank sources; initial boundary; ray/adjoint equality |
| L1.2, L1.3, X8.2 | mass-matrix adjoint and detector normalization; separate sampled indicators from certified controls |
| X11.1 | source identity, actual commands, failures and SKIP records; scope of each completed claim |

The accompanying JSON maps the requirements to exact equations and existing task IDs.
It is a checklist of implementation conditions, not a new task-completion registry.
A dossier-only pass does not change a `NEW` product row to `EXISTS`.

## 8. Source references

- RKTE–BHIF final edition: Sections 6, 11.8–11.21 and 22.4; exact identities in the
  source/requirement manifests.
- BASS R166: contract 1.3.0 and Volumes VIII–XII at
  [4d27a995](https://github.com/cosmosapjw-quantum/bass/commit/4d27a99516a4efb2f348742b874cd50907856e00).
- Dai and Chluba, *Doppler boosting the CMB: A unitary operator approach*,
  [arXiv:1403.6117](https://arxiv.org/abs/1403.6117).
- Pitrou and Pereira, *Beyond scalar, vector, and tensor harmonics in maximally
  symmetric three-dimensional spaces*,
  [arXiv:1909.13687](https://arxiv.org/abs/1909.13687). This is not a theorem for
  arbitrary Bianchi global harmonics.
- Kitaev, *Notes on SL(2,R) representations*,
  [arXiv:1711.08169](https://arxiv.org/abs/1711.08169), Section 4.4, for the specified
  universal-cover Plancherel convention.

For current implementation changes and actual runs, read
`research/rkte_bhif_upgrade_20261205/IMPLEMENTATION_REPORT.md`. For the inherited
complete FBC program, use `PLAN-NEXT.md` and the 69-task plan.
