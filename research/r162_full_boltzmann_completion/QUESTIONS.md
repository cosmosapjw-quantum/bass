# FBC open questions for the user

Each question carries the ruling the local agent follows until the user answers. An
answer is written under the question with a date; the controller then updates the
contract (if a key depends on it) through the approval path of contract section 0.

## Q1. Multipole targets

How far in l must the products go: the anisotropic covariance C_lm,l'm' (and the bipolar
L), and the isotropic C_l?

Ruling until answered: H5.1 runs l_out = 60 (R161 handoff settings), then extends by
convergence; the anisotropic covariance targets l_out = 60 with L <= 4. Products report
their l range.

## Q2. Agreement with CAMB (SCI11-high)

What tolerance and which CAMB accuracy settings define the FLRW acceptance at high l?

Proposal: 1e-3 for TT and EE, 1e-3 for TE normalized by sqrt(TT EE), l <= 2000, CAMB
`AccuracyBoost >= 3` and `lAccuracyBoost >= 3`, identical x_e table and cosmology.
Ruling until answered: measure and report; SCI11-high stays TBD.

## Q3. Exact mode bases

Which curved families get an exact mode basis instead of the guarded flat symbol?

Ruling until answered: VII0 (B1.1) and IX (B1.2), both theory-gated; all other curved
families stay GUARDED with masks. Candidate additions: V (an earlier BASS line reported
full-mode coverage for FLRW, I, V and IX), II, VI0, VIII, class B.

## Q4. Massive neutrinos

Are massive neutrinos part of "complete"? The witness `homogeneous_sky` carries massive
species; the canonical engines do not.

Ruling until answered: out of scope.

## Q5. Q at high k

Is a band-limited Q (k <= k_Q, l <= l_Q, set by the direction grid) acceptable as "Q
complete", or must Q reach every l through the integral (characteristic) form of B2.1?

Ruling until answered: band-limited Q; B2.1 is skipped.

## Q6. Mode B

Is the spectral Mode B part of the deliverable products, or a witness?

Ruling until answered: Q6.1 puts Mode B on IMEX; products use Mode A.

## Q7. Ionization history on the Bianchi background

Who produces x_e and T_b for a given Bianchi background: BASS assembling the admitted
REC/REI functions, or rec_bianchi and rei_bianchi exporting tables for a supplied H(eta)?

Ruling until answered: X3.1 tries the BASS-side assembly without editing the pinned
crates; otherwise FLRW tables stay labelled controls and X3.1 writes a handoff.

## Q8. Performance budget (PERF2)

What wall time is acceptable for one anisotropic covariance run on the reference host
(12 physical cores)?

Ruling until answered: measure and report; PERF2 stays TBD.

## Q9. Pull request target

Draft PR from `agent/fbc/full-boltzmann-completion-<date>` into
`research/r162-full-boltzmann-dag-20261202`, or into another integration branch?

Ruling until answered: the R162 docs branch; never `main`.

## Q10. Legacy Strang paths

Keep the Strang paths as permanent controls, or retire them after M6?

Ruling until answered: keep, bit-identical, never default.

## Q11. The `homogeneous_sky` witness

Stay a frozen witness, or merge its features (live chemistry, massive species, frequency
transport) into the canonical engines later?

Ruling until answered: frozen witness; no merge in this program.

## Answers of 2026-12-02 15:15 KST

The user answered in one message (verbatim): "질문에 대한 답 1. \ell_max는 camb 수준
2. 제안 수용 3. 모든 경우 4. high-k는 모든 모드에서 필수 5. rec_bianchi와 rei_bianchi 저장소
6. camb의 10배 미만". The six items map to the questions as follows; the contract records
them in section 14.

- Q1 (multipole targets): "l_max는 camb 수준". l_max = 2500 for every product of both
  families (CAMB `set_for_lmax(2500)`); the covariance is full-band up to l_full and
  bipolar above (spec D14).
- Q2 (SCI11-high): "제안 수용". The proposal is FIXED: 1e-3 for TT, EE and normalized TE,
  l <= 2000, CAMB AccuracyBoost >= 3 and lAccuracyBoost >= 3, identical x_e and cosmology.
- Q3 (exact bases): "모든 경우". Exact mode bases for every curved family (B0.1, B1.1-B1.5).
- Q5 (Q at high k): "high-k는 모든 모드에서 필수". No band-limited product in any solver
  path; B2.1 is required. Recorded interpretation: "every mode" means every path that
  produces perturbation products (H and Q Mode A); Q Mode B carries no perturbation product
  in this program. If the user meant Mode B as well, B2.1 extends to it.
- Q7 (ionization): "rec_bianchi와 rei_bianchi 저장소". Those repositories own x_e and T_b;
  BASS exports its background history and imports their tables (X3.2, X3.3).
- Q8 (performance): "camb의 10배 미만". PERF2 is FIXED at a ratio of 10 against the CAMB
  reference run on the same host and thread count with the SCI11-high settings.

Q4, Q6, Q9, Q10 and Q11 are unanswered; their rulings stand.

## Q12. Primordial operator on an anisotropic initial slice (new, R162b)

Dossier VIII section 3.2: the initial field is taken with covariance
P_zeta(-Laplacian of the initial slice). This reproduces P_zeta(k^2) in FLRW and Bianchi I,
but it is a modelling choice: an anisotropic early phase may imprint a different operator.

Ruling until answered: use P_zeta(-Laplacian(s_in)) and record the operator and the slice in
the product provenance.

## Q13. High l for IX and VIII (new, R162b)

Dossier VIII section 7.6: the exact IX and VIII modes are representation blocks whose size
grows like j^2 with j ~ l R_curv / r_*. For weakly curved models a block-by-block sum to
l = 2500 is out of reach, and the observer-ball plane-wave dictionary that would replace it
is not yet derived (status O).

Ruling until answered: IX and VIII products stop at the multipole where the block sum is
affordable and state that limit in the product; the guarded flat symbol stays as the
high-l cross-check. The theory item stays open for a research round.

## Q1b. Multipole range of the Full Boltzmann contract (R164, answered)

After the 19:06 KST decision for the nonlinear route (adaptive order, no hard-coded bound on
l), the research session asked whether the Full Boltzmann contract should follow. The user
answered on 2026-12-02 at 20:40 KST (verbatim): "그곳도 adaptive로 바꾸어줘." Effect: contract
v1.2, section 15. l_max = 2500 of Q1 is replaced by the run's declared l_target with no
hard-coded bound; L_max follows I_HQ, I_L and I_goal; PERF2 and SCI11-high are compared at
the same l_target; budgets fail closed. New keys IND-HQ and IND-GOAL (TBD).

## Q13 note (R164)

Dossier Volume X gives, for IX, the single-rank multipole projection and the banded
covariance with 6j coefficients for the radial part of the ray map, plus two-sided
Berezin-Lieb bounds for the SCI18 sum rule; for the semidirect families of types V and
VII_h with n2 = n3, the bandwidth of the fibre covariance (rate pi/(2|a|)); for VIII, a
correction (compact quotients inside the VIII group exist) and an analytic-symbol bandwidth
argument without a numerical check. The Q13 ruling stays in force for VIII and for the
anisotropic ray remainder until the implementation tasks measure them.

## Questions added in R166 (2026-12-03; contract section 16)

## Q14. VigilODE automatic method selection and AP-F5

`VigilODE::solve` (Auto) chooses DOPRI5 or RODAS5P from its own diagnostics, and
`ProductionSolver` may change method during a run. AP-F5 forbids an integrator regime or era
switch. Options: (a) Auto stays a labelled diagnostic, never in a product path; (b) Auto may
choose once at run start, after which the method is fixed and recorded; (c) switching inside a
run is allowed, which changes the forbidden list (major version, your approval).

Historical R166 interim ruling: (a). On 2026-12-05 the user authorized numerical polyalgorithms on the complete represented equations. FBC 2.0.0 §19 supersedes that interim ruling with scope-qualified option (c). VG2 rejects an unqualified switch. Q15 remains separate.

## Q15. VigilODE pin and approval

The R166 twin used tag `v0.3.0-exp.1` (commit `63012de3`, preview of 2 December; the
package-wide release is on HOLD). The rollback is `v0.2.0-scoped-rc2`. Which revision should
the FBC pin, and should a change of the pinned VigilODE revision join the approval boundary,
as for rec_bianchi and rei_bianchi?

Ruling until answered: `v0.3.0-exp.1`, PROVISIONAL; a change needs a ledger ruling with V1 and
VG1 evidence. The approval-boundary entry is a proposal only (changing the boundary needs your
approval).

## Q16. Meaning of the reported temperature

H and Q Mode A evolve the bolometric brightness J, which is exact. On a strongly anisotropic
background Thomson scattering mixes temperatures, and the spectrum carries a y-type
distortion y = <Theta^2>/2 (dossier XII section 8; about 5e-3 for Theta of order 0.1). Should
the products report the bolometric temperature T_bol = T_cmb (J/J_0)^(1/4), or the
thermodynamic temperature at a stated frequency, which needs Mode B?

Ruling until answered: bolometric, labelled as such in the product; key LOS-SPEC stays TBD and
task L1.6 waits.

## Q17. Placement of the nonlinear program (R163 Q7, restated for the FBC)

H6.1 and Q9.1 can now take the linearization about a tilted background from dossier IX
sections 8.1-8.3 (R163 proposal P1). Should the FBC share the nonlinear program's generator
(a third family N inside the FBC), or keep a separate nonlinear contract and implement the
linearization inside the FBC from the dossier equations?

Ruling until answered: separate contract (R163 default). H6.1 and Q9.1 implement the
linearization in the FBC perturbation sector from the dossier equations and do not depend on
the nonlinear generator.

## Q18. VigilODE requests

VX4 (banded plus low-rank Jacobian with a Woodbury solve) and VX5 (dense output on the JVP
route), with VX1-VX3 from R163, belong to the VigilODE repository, which this program does not
edit. Do you want them scheduled in the VigilODE program?

Ruling until answered: the FBC uses the fallbacks (dense or JVP route for the tilted Thomson
block; an explicit or finite-difference Jacobian where dense output is needed) and records the
cost in VG4.
