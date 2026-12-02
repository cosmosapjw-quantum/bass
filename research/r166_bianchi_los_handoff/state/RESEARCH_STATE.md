# R166 research state (version R166-v1, 2026-12-03)

Round: R166, branch `research/r166-bianchi-los-fbc-handoff-20261203`, base `12893e59`
(R165). Continues R165 (`research/r165_bianchi_covariant_harmonics/state/`), whose state files
stay authoritative for the R165 items not listed here.

## Requests (verbatim)

2026-12-03 04:03 KST: "4. bianchi type(tilt/boost 여부 무관)에 일반화된 line-of-sight integral을
연구해줘. 5. 최종 full boltzmann solver를 완성하기 위한 작업을 local coding agent에게 위임하고 싶은데
상세한 계약/DAG 및 spec/subagent-driven development 방식의 개발문서/handoff prompt를 개정해줘."

2026-12-03 04:14 KST (mid-round): "업그레이드된 vigilode를 보다 더 적극적으로 이용해줘."

Reading of the last request (DECISION_LOG D29): a VigilODE twin inside this round's checks, and
VigilODE roles, tasks and validation rows in the revised FBC package.

## Done in this round (item 4)

1. Dossier Volume XII (`theory/volume_XII.tex`, 10 pp.): invariant Duhamel LoS on any spacetime;
   normal-frame bolometric form on every Bianchi type with tilted electrons (direction-dependent
   extinction, source D^3 G'[D^-4 J], equilibrium D^4); generalized radial functions as the
   adjoint propagator on the source subspace, FLRW limit sqrt(2l+1)(-i)^l j_l; equality of the
   H (adjoint) and Q (ray) evaluators; one ray map for all perturbation labels; all-rank sources
   on anisotropic backgrounds; exact observer boost, first-order kernel (k = 4 case of Volume X
   Prop. 3.4) and composition with Wigner rotation; polarization screen angle; spectral limit
   y = <Theta^2>/2 of the bolometric LoS; shared LoS component; VigilODE roles.
2. Checks L1-L2, L3, L4, L6 and V1 (`theory/checks/`), all PASS, about 276 s in total; the
   VigilODE twin crate `theory/checks/vigil_twin/` (VigilODE tag v0.3.0-exp.1, commit 63012de3,
   built with stable Rust 1.97.0).

## Done in this round (item 5)

3. FBC package revised (append-style): contract v1.3 (MD section 16; JSON 1.3.0 with theory
   paths, `hardware` CPU only, `line_of_sight`, AP-T16, VigilODE fixed-method routes in the
   allowed numerics, `external_dependencies.vigilode`, 70 keys, invariants I11 and I12, two
   failure triggers); spec D22-D28 (section 11); plan 69 tasks (new L1.1-L1.6, V0.1-V1.4,
   V2.1; R166 bullets in X5.3, X9.0, H4.1, Q7.5, H6.1, Q9.1, B1.4, X11.1); DAG.yaml 69 nodes
   (acyclic, serial order consistent) and DAG.md R166 section; VALIDATION_MATRIX 83 rows;
   SUBAGENT_PROTOCOL section 13; CODE_TASK R166 addendum; QUESTIONS Q14-Q18; HANDOFF_PROMPT
   with the R166 prompt on top and the R162 prompt kept as superseded; R162 README and
   README_KO updates. A throwaway script confirmed that plan, DAG, matrix and JSON pass the
   X0.3 registry rules as written (after the repair of D36).
4. R163 proposals: P1 applied (theory references of H6.1 and Q9.1), P5 applied (VigilODE as
   fixed-method routes); P2 and P3 held; P4 restated as FBC question Q17.

## Active assumptions

- References of Volume XII are R* (recalled, not re-read in R166); the checks test the claims
  that are used (L3 composition, L6 superposition).
- Polarization in LoS form (screen angle, spin phase under boosts) rests on Volume X Props 3.3
  and 3.4 (re-read) and on Challinor and van Leeuwen (R*); no polarized check ran (L5 planned,
  not run).
- The frame-rotation term of the drift follows Volume X (3.5); the checks have Omega = 0.
- VigilODE 0.3.0-exp.1 is an experimental preview (package-wide release HOLD; RC2
  v0.2.0-scoped-rc2 is the rollback). V1 tests only the protected RODAS5P route with dense and
  banded user Jacobians.

## Open items and blockers

- Class B: the ray side must carry the twist Delta^(1/2) (I; FBC row LOS-B).
- Time-dependent anisotropic IX with frame rotation (I).
- Polarized LoS with tilted electrons; spin-2 boost covariance (I; rows LOS-P1, LOS-P2).
- High-l projection for IX and VIII (O, Volume VIII Section 7).
- Definition of the reported temperature: bolometric or thermodynamic at a frequency (user
  question Q16 of the FBC package).
- VigilODE: Auto selection is a regime switch under AP-F5 (user question Q14); requests VX4
  (banded plus low-rank Jacobian) and VX5 (dense output on the JVP route) are for the VigilODE
  owner.
- Independent review of R166 not run (no subagents without a user request); author
  self-review with checks only (DECISION_LOG D35).

## Next minimal actions

See `../ROADMAP.md`. Upload of Volume XII waits for the user's confirmation of the Dropbox
mutation plan in the R166 report.
