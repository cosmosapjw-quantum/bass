# R166 evidence ledger

Status: SUPPORTED (source read and the claim matches), DERIVED (derived here with a check),
INFERENCE_ONLY (argued, no check), RECALLED (not re-read in R166). Numbering continues R165
(S1-S10, E16-E30).

## Sources

| id | source | claims used | status |
|---|---|---|---|
| S11 | Dossier Vol. X (repository copy): Props 3.1, 3.3 (drift, screen rotation, (3.5)), 3.4 (observer change, (3.6)) | drift field, sign -is omega_s, rank-mixing amplitude with k | SUPPORTED (re-read) |
| S12 | Dossier Vol. XI: Sections 2 (twist), 4 (block operator (4.1), Props 4.1, 4.2), 6 (sky projection, H9), status table | block streaming operator, kappa_l termination on round IX, open item on LoS radial functions | SUPPORTED (re-read) |
| S13 | VigilODE repository at tag v0.3.0-exp.1 (63012de3): `crates/vigilode/src/problem.rs` (Jacobian enum, dense row-major and band layouts), entry points used by `vigil_twin/src/main.rs` | API of the twin; layouts | SUPPORTED (read and compiled against) |
| S14 | FBC package at 12893e59: contract v1.2 (MD, JSON 1.2.0), spec sections 1-10, plan task list, DAG.yaml, R163 QUESTIONS Q6 (CPU only) | revision targets; CPU-only decision | SUPPORTED (re-read) |
| S15 | Seljak-Zaldarriaga 1996; Hu-White 1997; Ma-Bertschinger 1995; Lindquist 1966; Challinor-van Leeuwen 2002; Zel'dovich-Sunyaev 1969; Chluba-Sunyaev 2004; Steinebach 2023; SymBoltz | LoS tradition, covariant transport, boost of polarization, y distortion of mixed blackbodies, Rodas5P | RECALLED |

## Derived results

| id | claim (Volume XII) | check | status |
|---|---|---|---|
| E31 | invariant Duhamel LoS, frames only at scatterer and observer (Prop. 2.1, Cor. 2.2) | L1-L2 (b), (d) | DERIVED |
| E32 | normal-frame bolometric form with tilted electrons (Prop. 3.1) | L1-L2 (b) rays 1.6e-12, (d) 3.0e-11 | DERIVED |
| E33 | boosted equilibrium D^4 collision-free (Prop. 3.2) | L1-L2 (d) 7.8e-15 | DERIVED |
| E34 | FLRW radial functions sqrt(2l+1)(-i)^l j_l (Prop. 4.2) | L1-L2 (a) <= 1.1e-14 | DERIVED |
| E35 | H (adjoint) and Q (rays) evaluators equal (Prop. 4.3) | L1-L2 (b) 2.1e-13 / 1.6e-12, (d) 1.0e-13 / 3.0e-11; L4 <= 2.5e-9 | DERIVED (Bianchi I, static IX) |
| E36 | one ray map for all labels (Cor. 4.5) | follows from E35 | DERIVED |
| E37 | all-rank sources; truncation to l <= 2 misses 1.5e-1 (Prop. 5.1) | L1-L2 (c) FD 2.1e-10, rays 7.0e-12 | DERIVED |
| E38 | exact observer map, monopole and flux (Prop. 6.1); first-order kernel (Prop. 6.2) | L3 (b) <= 9.1e-14; (a) 1.3e-8 | DERIVED |
| E39 | boost composition with Wigner rotation (Prop. 6.3) | L3 (c) <= 1.8e-15; angles 10.21, 13.10 deg | RECALLED, checked |
| E40 | mixture of blackbodies: y = <Theta^2>/2, bolometric exact (Prop. 8.1) | L6 | RECALLED, checked |
| E41 | round IX selection rule: sources of rank <= 2 reach at most l = 2j + 2 (Remark 4.4) | L4 <= 4.4e-15 | DERIVED (j = 2) |
| E42 | VigilODE RODAS5P twin agrees with DOP853; LoS fed by its dense output (Section 10.1) | V1 3.1e-10 to 5.1e-10 | DERIVED |
| E43 | class B ray side carries Delta^(1/2); polarized tilted LoS | none | INFERENCE_ONLY |
