# R163 요약 — fully nonlinear 섭동의 1+3 정규직교틀 PSTF 정식화

라운드: R163 (deep research run), 2026-12-02. 브랜치 `research/r163-fully-nonlinear-1p3-20261202`.

## 목표
사용자 지시: 1·2차 섭동을 넘어 차수에서 끊지 않는 fully nonlinear 섭동을 BASS에 이식하는 것이
최종 목표이며, 1+3 covariant PSTF tetrad 정식화를 쓴다. 이번 라운드는 이론·검증·계획을 만들고,
코드는 이후 라운드에서 한다.

## 결론 (잠정)
1. **틀**: 소용돌이 없는 법선 정규직교틀(normal frame), shift 0, 배경 triad 회전 Ω̄(t).
   물질틀(F1)은 전역 시간이 없어 주 정식화에서 제외.
2. **"fully nonlinear"의 뜻**: Bianchi 배경 Ū와의 차이 Δ를 전개 없이 푸는 것. lapse와 Ω를
   주어진 함수로 두면 기하+자유복사 계는 2차 다항식이므로
   ∂_tΔ = N̄[𝒥Δ + 𝒬(Δ,Δ) + ℛ(Δ)] 가 정확한 식이다(ℛ은 유체 원시변수 복원과 Thomson의
   대수적 사상, 정확히 계산). n차 섭동론은 이 식의 Picard n단계일 뿐이고, 직접 시간적분이 모든 차수다.
3. **게이지**: 생산용은 CMC(균일 팽창) slicing. lapse 방정식 −D²N + VN = N̄V̄,
   V = 3σ² + (3/2)(μ+p) − ½ ³R. 기울어진 배경에서도 균질 slicing과 일치하고 시간 게이지 잔여가 없다.
   고정 배경 lapse(synchronous형)는 정확히 2차인 검증용 쌍둥이.
4. **광자**: 측지선 흐름 R, V와 V = g×e, 방향과 편광 스크린의 강체 공회전(각속도 g),
   스크린 회전율 ω_s = g·e. 세기 모멘트(k=3,4)의 fully nonlinear PSTF 계층 전체 계수를 유도·수치 검증.
   L=0,1은 에너지·운동량 보존식과 정확히 일치. 편광 E/B PSTF 결합은 R164 과제(지금은 방향격자 Q형으로 처리).
5. **Vol VIII 미해결 항목**: §9 (1) 기울어진 배경의 선형식 = 생성된 우변의 야코비안(구조적으로 종결),
   (2) 게이지 = CMC(종결), (3) 초기자료 = conformal method로 축소(문헌 재확인 필요).
   E6 transverse: 법선틀 경로에서는 문제가 생기지 않음(추론, VN8이 판정). IX/VIII 고-ℓ: 미해결 유지.
6. **범위와 비용**: 8 GB GPU에서 3+1은 128³, ℓ≈50–100이 한계. ℓ=2500 비선형 직접계산은 불가(약 5600³ 셀).
   순서: G2(1+1) → 3+1 compact class A → VIII·class B causal window.

## 산출물
- `theory/volume_IX.tex` — Dossier Volume IX (18쪽; PDF는 `pdflatex` 3회로 빌드, R162 관례대로 저장소에는 미포함).
- `theory/checks/*.py` — 검증 스크립트 7개 (잔차 1e-14 ~ 1e-42). Ω 부호: 스크립트는 Ω_chk = −Ω.
- `state/` — RESEARCH_STATE, EVIDENCE_LEDGER, HYPOTHESIS_GRAPH(인라인 적대적 검토 포함),
  DECISION_LOG(인라인 게이트), NEGATIVE_RESULTS.
- `ROADMAP.md` — R164 이론 과제, 구현 마일스톤 NL0–NL9, FBC 제안 P1–P4(미적용), 위험·대안.
- `QUESTIONS.md` — 사용자 결정 7개 (기본값 명시).

## 한계
- 적대적 검토와 게이트는 같은 저자가 작성(서브에이전트 미사용 지시) — 독립 게이트 아님.
- MEMORY 표시 문헌(York/Cook, Andersson–Moncrief, Choquet-Bruhat, Challinor 2000)은 미확인.
- 결합계(CMC + ONF + PSTF + Thomson)의 적정성(well-posedness) 증명 없음; VN5가 운용 게이트.

## R163b 갱신 (2026-12-02 19:06 사용자 결정 반영)
- **CPU 전용**: GPU 경로 삭제. 고전 최적화: SoA 배치, 셀 방향 SIMD, 캐시 타일링, 커널 융합,
  work-stealing 스레드, CMC lapse는 multigrid. 타일·스레드·벡터 폭은 시작 시 측정(하드코딩 없음).
- **ℓ 제약 제거**: L_max·하늘 다중극 상한 없음. L_max는 기존 direction-grid(Q) solver와의 차이
  I_HQ(Vol IX (16.1))와 꼬리 지표 I_L로 adaptive 결정, 허용오차는 계약에서 추후 지정.
  메모리 초과 예상이면 할당 전 중단·보고(조용히 L_max를 깎지 않음).
- **VigilODE 활용**: IMEX는 기준 경로 유지. VigilODE 역할 V1–V5 — 분할 없는 matrix-free RODAS5P
  (정확한 JVP: 2차 다항식이라 중심차분이 절단오차 없이 정확, Prop 16.2), IMEX 내부 implicit stage
  풀이, 배경 dense output, 광선 적분, IMEX와의 교차검증(VN13). exact-collision Strang 분할은 R161
  Prop 2(수치 점성 h/2) 때문에 기본값에서 제외. VigilODE 쪽 요청: VX1 사용자 preconditioner,
  VX2 대형 상태 streaming 출력, VX3 소규모 독립 문제 배치.
- **새 검증**: `check_factor_sparsity.py` — 분해된 광자 연산자의 선택규칙 위반 0, 행당 비영 원소
  최대 6, 중심차분 JVP 오차 2e-13. VN13–VN15 추가.
