# R164 research state (version R164-v1, 2026-12-02)

Round: R164, branch `research/r164-generalized-harmonics-frg-20261202`, base `eac66292`
(R163b). Continues R163 (`research/r163_fully_nonlinear_1p3/state/`), whose state files stay
authoritative for the nonlinear 1+3 route (Volume IX).

## Request (2026-12-02 20:40 KST, verbatim)

"그곳도 adaptive로 바꾸어줘. 기존 harmnonic spherical부터 첨부한 RKTE 텍스트의(특히 4장) 1+3
covariant PSTF tetrad-based generalized harmonics을 도입하여 상대론적 서술에 적합한 형식으로
바꾸고 class B, IX,  VIII 등의 문제는 앞선 generalized harmonics와 함수해석/대수기하/미분위상
지식들을 FRG와 연결해서 우회책을 시도해줘."

Attachments: RKTE report (906 pp., Chapter 4 read in full, pp. 55-77) and FRG Volumes I and II
(194 pp.; introduction, Sections II, IV.D, VI, XII, XVI, XXI and the Volume II introduction and
synthesis read).

## Done in this round

1. Full Boltzmann contract v1.2: multipole range adaptive with no hard-coded bound (section 15;
   JSON `targets.l_max` null and `targets.multipole_policy`; keys IND-HQ, IND-GOAL); R162 docs,
   plan and spec updated where they stated l_max = 2500; validation rows ADP1-ADP4.
2. Dossier Volume X (`theory/volume_X.tex`, 15 pp.): generalized harmonics in the normal frame
   (Part I) and FRG-based routes for class B, IX and VIII (Part II); checks C1-C7 all PASS.
3. Dossier Volume IX Addendum B: correction of the VIII compact-quotient statement of Section 11;
   pointers to Volume X.

## Active assumptions

- Volume IX equations unchanged; Volume X is a change of representation plus new results.
- RKTE and FRG statements are used with the reports' own status (the user's working documents).
- Kodama (arXiv:gr-qc/0109064) read through a fetched summary; quoted statements recorded in
  EVIDENCE_LEDGER.

## Open items and blockers

- VIII: three-dimensional numerical check of the windowed analytic-symbol bandwidth (O);
  Plancherel constants (O, Volume VIII sum rule).
- VI_h: analytic strip of W_p not computed (O).
- Exact-symbol Paley-Wiener step in Volume X Proposition 6.2(ii) (I).
- IX: anisotropic ray-map remainder with the multipole route (I; VN20).
- I_goal estimator for the omitted ranks (A; VN21); thresholds IND-HQ, IND-GOAL (TBD).
- Realizability test of the H closure away from FLRW (I; VN18).
- Global gluing for class B ensembles (O).
- Independent review of R164 not run (no subagents without a user request); self-checks only.

## Next minimal actions

See `../ROADMAP.md` (R165 proposals P1-P7). Dropbox mirroring of Volume X and its checks waits
for the user's confirmation of the mutation plan.
