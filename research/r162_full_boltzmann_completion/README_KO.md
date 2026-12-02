# R162 요약 — full Boltzmann solver 완성 위임 패키지

R162 는 문서 라운드다 (코드 변경 없음). 기준 커밋 `53f77b5d`, 브랜치
`research/r162-full-boltzmann-dag-20261202`.

## 무엇을 위임하나

두 계열을 모두 끝까지 완성한다.

- H (hierarchy decomposition): Lie/PSTF spin-harmonic 위계. 배경 → mean sky → 섭동 모드 → LoS → 공분산.
- Q (decomposition 없음): 방향 격자 (Mode A 밝기, Mode B 완전 f). 배경 → mean sky → 섭동 (격자 위 dJ) → 공분산.

대상: 11 계열 (FLRW, I, II, VI0, VII0, VIII, IX, IV, V, VIh, VIIh), untilted 와 tilted, 관측자 boost 포함, 산출물 C^{XY}_{lm,l'm'}, C_l, BiPoSH, 유효성 마스크.

## 핵심 결정 (spec D1–D13)

- 정본 소유자: H = `perturb::{background, mode, algebra, los, covariance}`, Q = `kinetic::qevolve` + `bianchi.q`, 신규 `kinetic::qsky`, `perturb::qmode`. `homogeneous_sky` 는 동결된 witness.
- 공유: 초기 데이터, 전리 테이블, IMEX core, 섭동의 중력·물질 sector (mode.rs 에서 비트 동일 추출), mode basis + guard, LoS, 공분산 조립, product schema. 두 계열 차이는 복사장 표현뿐 → H–Q 비교가 표현 차이만 시험.
- Q 섭동 = 방향 격자 위 discrete ordinates (R160 D4.3 그대로). free streaming 이 격자 대역을 넘는 k 는 흡수 필터 + 지표 I_Q 로 fail closed → Q 는 k ≤ k_Q (저 ℓ) 대역 제한. 무제한 k 는 선택 노드 B2.1 (적분형, 사용자 결정 Q5).
- E6 수정은 공유 LoS 에 한 번. Q 의 저 k 직접 진화 (LoS 미사용) 가 독립 오라클 (XM2).
- 근사 금지 9종 (TCA, UFA, RSA, FSA/유체 닫힘, regime 전환, FLRW 전용 축약, 배경 선형화, 배경 속도 전개, 속도용 근사). 추적 근사 9종은 지표 + 임계값 + coverage 표시 필수 (lmax 절단, MB95 closure, flat symbol, Q 대역, cold Thomson, 외부 전리이력, MB95 초기조건, R160 D5.3 의 편광 속도항 누락 등).
- 일관성 계약: 양쪽 수렴 영역에서 측정된 refinement 오차 이내 일치. H 절단이 실패하는 비섭동 영역은 Q 가 기준이고 H 는 flag 또는 fail closed (XNP1). 양쪽 refinement 후에도 남는 차이는 유도된 항이 설명할 때까지 결함.

## 파일

- `docs/FULL-BOLTZMANN-CONTRACT.md`, `docs/full-boltzmann-contract.json`: 계약 (의미 / 수치). tolerance 는 FIXED (R160/R161 증거) / PROVISIONAL (측정 ruling) / TBD.
- `docs/superpowers/specs/2026-12-02-full-boltzmann-completion-design.md`: 설계.
- `docs/superpowers/plans/2026-12-02-full-boltzmann-completion.md`: 44 task (`### Task X0.1` 형식, superpowers SDD 스크립트 호환).
- `DAG.yaml`, `DAG.md`: 의존성, M0–M6, 직렬 순서 (H/Q 교차), critical path.
- `VALIDATION_MATRIX.md`: 53 행.
- `SUBAGENT_PROTOCOL.md`: 역할, task 루프, ruling, theory gate, milestone gate, 정지 조건.
- `QUESTIONS.md`: 사용자 결정 11개 + 답 전까지 따를 ruling.
- `HANDOFF_PROMPT.md`: 로컬 세션에 붙여넣을 프롬프트.

## theory gate (로컬 에이전트가 추측 금지, to-research handoff 후 다음 노드)

H4.1 (E6 explicit G_v), H6.1 · Q9.1 (tilted 섭동), B1.1 · B1.2 (VII0 · IX exact basis), B2.1 (선택).

## 사용자 결정 대기 (QUESTIONS.md)

ℓ 목표, CAMB 허용오차, exact basis 범위, massive ν, Q 고 k, Mode B 지위, 비등방 REC/REI 책임, 성능 예산, PR 대상, Strang 경로 존치, witness 처리.

## R162b 갱신 (2026-12-02, 사용자 답변 및 15:22 요청 반영)

- 사용자 결정: l_max = 2500 (모든 산출물; 20:40 결정으로 adaptive l_target 으로 대체, hardcoded 상한 없음, contract section 15), SCI11-high · PERF2 FIXED, 모든 곡률 family exact basis, band-limited 산출물 금지 (B2.1 필수), 이온화는 rec_bianchi · rei_bianchi 소유.
- 유도: `theory/volume_VIII.tex` (dossier Volume VIII). 각 결과에 D (유도 완료) · R (문헌) · O (미해결) 표시, gate 표 포함. 수치 검증 스크립트 `theory/checks/`.
- plan 57 task, 검증 행렬 63 행.
- 열린 theory gate (D): H4.1 (transverse sector 는 VT9 pure-gauge test 로 판정), X5.3, B0.1, B1.1-B1.5 (VIII Plancherel 상수는 sum rule 로 고정), H5.3 · B2.1 의 Bianchi I 및 semidirect 부분.
- 닫힌 gate (O): H6.1 · Q9.1 (tilted 섭동), IX · VIII 의 high-l. external gate: X3.3.
