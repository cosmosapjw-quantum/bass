# R166 decision log

Numbering continues R165 (D21-D27).

- D28 (user, 2026-12-03 04:03 KST): item 4, the LoS integral for every Bianchi type independent
  of tilt and boost; item 5, revise the FBC contract, DAG, spec, subagent-driven development
  documents and handoff prompt for a local coding agent.
- D29 (user, 04:14 KST; reading by the author): "use the upgraded VigilODE more actively" is read
  as (a) a VigilODE twin in this round's checks (V1) and (b) VigilODE roles, tasks (V lane) and
  rows (VG1-VG4) in the FBC package.
- D30 (research): the FBC gets one shared LoS component with two internal evaluators (rays and
  adjoint), a RayMap per background and observer, and ModeRecords with sources of every rank
  (Volume XII Sections 4, 5, 9).
- D31 (research): VigilODE enters products only through fixed-method entry points
  (`Rodas5p::solve`, `solve_method` with a declared method, `Dopri5Ensemble` for rays).
  Automatic selection (`VigilODE::solve`, `ProductionSolver` Auto) stays diagnostic under AP-F5
  until the user answers Q14. `low_rank_endpoint` stays research only.
- D32 (research): the GPU stop condition of the R162 handoff is replaced by a CPU-only budget
  stop, following the user's R163 decision (R163 QUESTIONS Q6: "CPU only, with classical
  optimization").
- D33 (research): contract v1.3 is a minor version: new section 16, allowed numerics extended
  with VigilODE fixed-method routes, new TBD rows (LOS-*, VG*). No convention, FIXED value,
  forbidden item, coverage row or approval boundary changes.
- D34 (research): the definition of the reported temperature is a convention; it goes to the user
  as Q16 with the bolometric temperature as default proposal; no contract convention changes.
- D35 (process): independent review not run (no subagents without a user request). Author
  self-review: every claim of Volume XII marked D cites a passing check; numbers in the dossier
  copied from the script output.
- D36 (research): registry repair found while checking the revised package against the X0.3
  rules: the R164 rows ADP1-ADP4 were owned but cited by no acceptance line and had no JSON
  registration; the R164 keys IND-HQ and IND-GOAL had no matrix row. Fixed by citations in
  X0.2, X0.3, H1.2, X7.1 and X8.2, `structural_rows` ADP1 and ADP4, keys ADP2 and ADP3, rows
  IND-HQ and IND-GOAL; the R166 key IND-RAY got its row and LOS-RAY its key. The spec carries
  two decisions numbered D21 (sections 9 and 10); recorded in spec section 11, not renumbered.
- D37 (research): R163 proposals P1 and P5 applied in the FBC package; P2 and P3 held for the
  nonlinear program; P4 restated as Q17.
