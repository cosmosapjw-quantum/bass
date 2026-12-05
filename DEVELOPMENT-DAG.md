# BASS–REC–REI effective development DAG

2026-12-05 ·90 nodes =69 BASS core +8 REC +7 REI +6 joint. All scientific work is pending unless a separate actual completion attestation exists. `DEVELOPMENT-DAG.json` is authoritative; core edges are imported unchanged.

## Default dispatch

First wave: **X0.1 / REC.R1 / REI.R1**. C1 and REC.R3 are also ready alternatives; one writing task per repo. Physical feedback runs inside an integration node.

## All tasks

| ID | Owner | Task | Effective hard prerequisites |
|---|---|---|---|
| X0.1 | bass | Baseline receipt | independent |
| X0.2 | bass | Contract registry loaders | X0.1 |
| X0.3 | bass | Traceability check and family lint | X0.2 |
| X1.1 | bass | Coverage table with fail-closed checks | X0.2 |
| X1.2 | bass | Problem, product and run skeleton | X1.1 |
| X2.1 | bass | Shared constraint-satisfying initial data | X1.2 |
| X3.1 | bass | Ionization provenance and expansion handshake | X2.1 |
| X3.2 | bass | Ionization exchange with rec_bianchi and rei_bianchi | X3.1, JOINT.C1, REC.R2, REI.R2 |
| Q1.1 | bass | Q Mode A IMEX in Python | X0.2 |
| H1.1 | bass | H background matrix and truncation indicator | X2.1 |
| H1.2 | bass | H closure policy on non-FLRW backgrounds | H1.1 |
| Q2.1 | bass | Residual-curvature transport in the explicit right-hand side | Q1.1 |
| Q3.1 | bass | Polarized Q Mode A on IMEX | Q2.1 |
| Q4.1 | bass | Q species in Rust | Q3.1 |
| X4.1 | bass | H-Q background matrix, untilted | H1.2, Q4.1 |
| X5.1 | bass | Mean sky in both families | X4.1 |
| H2.1 | bass | Tilted fluids and Codazzi balance | X4.1 |
| H2.2 | bass | Moving-electron Thomson in the H hierarchy | H2.1 |
| Q5.1 | bass | Q moving electrons on IMEX | Q4.1, H2.1 |
| X4.2 | bass | H-Q background matrix, tilted | H2.2, Q5.1 |
| X5.2 | bass | Exact observer boost of the mean sky | X5.1 |
| X5.3 | bass | Mean sky to l_max by exact characteristics | X5.2, L1.1 |
| X3.3 | bass | Self-consistent ionization from rec_bianchi and rei_bianchi | X3.2, X4.1, JOINT.C2 |
| X6.2 | bass | Shared perturbation sector | X4.1 |
| X6.1 | bass | Mode basis and guard enforcement | X6.2 |
| H3.1 | bass | Mode cost and cubic background interpolation | X6.2 |
| X9.0 | bass | PERF2 tracking from M3 on | H3.1 |
| H3.2 | bass | Wave-aligned frame with azimuthal truncation for H modes | H3.1, X6.1 |
| H4.1 | bass | E6 gauge-safe sources on an anisotropic background brightness | X6.2 |
| H4.2 | bass | Polarized moving-electron term on an anisotropic background | H4.1, Q3.1 |
| Q7.1 | bass | Q-perturbation transport | X6.2, Q3.1 |
| Q7.2 | bass | Gravity, matter and Thomson in the Q-perturbation engine | Q7.1, X6.1 |
| Q7.3 | bass | Polarization and neutrinos in the Q-perturbation engine | Q7.2 |
| Q7.4 | bass | Band-limit filter, indicator and k-domain | Q7.3 |
| Q7.5 | bass | Q ModeRecord, line of sight and direct evolution | Q7.4 |
| X7.1 | bass | H-Q mode agreement matrix | Q7.5, H3.1 |
| H5.1 | bass | High-l FLRW validation against CAMB | H3.1 |
| H5.2 | bass | Anisotropic covariance product in H | X6.1, H5.1 |
| Q8.1 | bass | Q covariance product | Q7.5, H5.2 |
| X8.1 | bass | H-Q covariance agreement | Q8.1 |
| B2.1 | bass | Q characteristic form for every k | Q7.5 |
| H5.3 | bass | High-l anisotropic covariance in H | H5.2, H3.2 |
| Q8.2 | bass | High-l covariance in Q | B2.1, H5.3, Q8.1 |
| X8.2 | bass | H-Q covariance agreement up to l_max | Q8.2, X8.1 |
| Q6.1 | bass | Q Mode B on IMEX | Q5.1 |
| H6.1 | bass | Tilted perturbations in H | H2.2, H5.2 |
| Q9.1 | bass | Tilted perturbations in Q | Q7.5, Q5.1, H6.1 |
| B0.1 | bass | Exact-basis framework | X6.1 |
| B1.1 | bass | Exact mode bases for VII0 and VI0 | B0.1 |
| B1.2 | bass | Exact mode basis for IX on SU(2) | B0.1 |
| B1.3 | bass | Exact mode basis for II (Heisenberg) | B0.1 |
| B1.4 | bass | Exact mode basis for VIII | B0.1, B1.2 |
| B1.5 | bass | Exact mode bases for IV, V, VIh and VIIh | B0.1, B1.1 |
| X9.1 | bass | Parallel performance and deterministic reductions | X8.2 |
| X9.2 | bass | Profiling campaign and cost model for PERF2 | X9.1 |
| X10.1 | bass | Run API, coverage document and usage notes | X9.2 |
| X11.1 | bass | Final review, closeout and pull request | X10.1, X0.3, X3.2, X4.2, X5.3, X7.1, X8.2, Q6.1, V0.1, L1.3, L1.4, L1.5, JOINT.C5 |
| V0.1 | bass | VigilODE adapter with fixed-method routes | X0.2 |
| V1.1 | bass | H hierarchies on VigilODE RODAS5P | V0.1, H1.1 |
| V1.3 | bass | Q direction grids on VigilODE | V0.1, Q4.1 |
| V1.4 | bass | Ray families on Dopri5Ensemble | V0.1 |
| V1.2 | bass | Tilted hierarchies on VigilODE | V1.1, H2.2 |
| L1.1 | bass | RayMap from the observation event | X4.1, V1.4 |
| L1.3 | bass | Shared line of sight: two evaluators and sources of every rank | L1.1, X6.2 |
| L1.4 | bass | Tilted line of sight | L1.3, H2.2, Q5.1 |
| L1.5 | bass | Observer boost of the perturbation sky | X5.2, L1.3 |
| L1.2 | bass | RayMap on exact bases | L1.1, B0.1 |
| L1.6 | bass | Spectral diagnostic and the reported temperature | Q6.1 |
| V2.1 | bass | VigilODE route review for PERF2 | V1.1, V1.3, X9.0 |
| REC.R1 | rec_bianchi | 최신 REC 권위와 history provider/export 계보 고정 | independent |
| REC.R2 | rec_bianchi | 물질 고유시계·조성·배경 및 삼중 repo 교환 계약 구현 | REC.R1, JOINT.C1 |
| REC.R3 | rec_bianchi | 원자 포획·열원 source matching과 split-domain 소유권 대조 | independent |
| REC.R4 | rec_bianchi | 주파수 문턱과 유한 tilt를 보존하는 각도 closure | REC.R2, REC.R3 |
| REC.R5 | rec_bianchi | 인과적 accepted history와 완전 JVP·restart 연결 | REC.R2, REC.R3 |
| REC.R6 | rec_bianchi | 관측량별 유한 궤적 adjoint와 오차 예산 | REC.R4, REC.R5 |
| REC.R7 | rec_bianchi | 비중복 owner swap 및 BASS·REI 유한 결합 실증 | REC.R3, REC.R4, REC.R5 |
| REC.R8 | rec_bianchi | H/He 시간진화와 Bianchi별 생산 범위 확장 | REC.R6, REC.R7 |
| REI.R1 | rei_bianchi | 출판 threshold/IMEX/thermal 패치 재현과 native opt-in 통합 | independent |
| REI.R2 | rei_bianchi | 기존 gas/history API에 typed clock·inventory 교환 계약 연결 | JOINT.C1 |
| REI.R3 | rei_bianchi | REC 실제 초기상태를 REI 독립 진화에 handoff | REI.R2, REC.R2 |
| REI.R4 | rei_bianchi | 반응별 photon·thermal ledger와 spectral feedback 확장 | REI.R1 |
| REI.R5 | rei_bianchi | REI 지원 구간의 BASS history·광학 관측량 연결 | REI.R3 |
| REI.R6 | rei_bianchi | memory·signed receiver를 실제 결합 tangent/adjoint로 확장 | REI.R1, REI.R4 |
| REI.R7 | rei_bianchi | 기존 AX11–AX16 목표의 근거 갱신과 범위별 마감 | REI.R1 |
| JOINT.C1 | bass | 시계·조성·이력·스펙트럼 교환 계약과 공통 fixture 구현 | independent |
| JOINT.C2 | bass | REC→REI 초기 경계와 BASS history 소비의 유한 결합 검증 | X3.2, REC.R2, REI.R3 |
| JOINT.C3 | bass | 주파수·각도 복사와 이온화·가열 수신율 결합 | JOINT.C2, Q6.1, REC.R4, REI.R4 |
| JOINT.C4 | bass | 물질·복사·배경의 비중복 동역학 피드백 | JOINT.C3, X3.3, REC.R7, REI.R5 |
| JOINT.C5 | bass | history 경로의 제품 검증과 의존 커밋 채택 제안 | JOINT.C2, X3.3 |
| JOINT.C6 | bass | 확장 RKTE·BHIF 결합 관측량의 범위별 마감 | JOINT.C4, REC.R8, REI.R6, REI.R7 |
