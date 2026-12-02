# R166 — Bianchi 일반 line-of-sight 적분, FBC 위임 문서 개정, VigilODE 적극 활용

브랜치 `research/r166-bianchi-los-fbc-handoff-20261203`, 기준 `12893e59`(R165).

## 요청 (원문)

- 2026-12-03 04:03 KST: "4. bianchi type(tilt/boost 여부 무관)에 일반화된 line-of-sight integral을
  연구해줘. 5. 최종 full boltzmann solver를 완성하기 위한 작업을 local coding agent에게 위임하고
  싶은데 상세한 계약/DAG 및 spec/subagent-driven development 방식의 개발문서/handoff prompt를 개정해줘."
- 04:14 KST: "업그레이드된 vigilode를 보다 더 적극적으로 이용해줘."

## 항목 4: 결과 (dossier Volume XII, `theory/volume_XII.tex`, 10쪽)

1. **불변 LoS.** 특성곡선(영측지선)을 따라 f는 스칼라 선형 방정식. Duhamel 공식
   f_o = e^{-τ_i} f_i + ∫ e^{-τ} 𝒥 dλ에서 f, α dλ, 𝒥 dλ 모두 불변. 기준틀은 산란자(전자 정지틀)와
   관측자(끝점 라벨링) 두 곳에서만 들어옴. 시공간, tilt, 관측자 무관. [D]
2. **정규틀 볼로메트릭 형태.** 모든 Bianchi type: 비등방 적색이동 가중 −4σ(e,e), 방향 drift(Vol X
   Prop 3.1/3.3). tilt는 방향 의존 소광 νγ(1−v·e)와 원천 D³G'[D⁻⁴J](e')로만 들어가고 광선 사상은 불변.
   부스트된 평형 D⁴는 충돌항 0 (잔차 7.8e-15). [D]
3. **일반화 radial function.** 블록 전파자의 adjoint를 원천 부분공간에 사영한 것. FLRW 극한
   √(2ℓ+1)(−i)^ℓ j_ℓ(kΔt) (1.1e-14). H(adjoint)와 Q(광선) 두 evaluator가 같은 값: 전단 Bianchi I
   tilt 없음 2.1e-13/1.6e-12, tilt v=0.3 1.0e-13/3.0e-11; 정적 IX(round, 비등방) ≤2.5e-9. [D]
4. **광선 사상 하나로 모든 모드.** 특성곡선은 배경·관측자·전자속도장에만 의존, 섭동 라벨은 위상
   e^{iq·x} 또는 u†π(g)로만 들어감. [D]
5. **모든 rank 원천.** 비등방 배경에서 섭동 원천은 모든 rank를 가짐. FLRW식 ℓ≤2 원천만 쓰면
   응답의 15%(ℓ≤12)를 놓침. AP-F6(FLRW 축약) 위반에 해당. [D]
6. **관측자 부스트.** J_obs = D_o⁴ J_n 정확. 1차 커널 = Vol X Prop 3.4의 k=4. 단극 γ²(1+β²/3),
   flux −(4/3)γ²β (≤9e-14). 부스트 합성 = Wigner 회전 (10.2°, 13.1°) → 선호 틀 없음. [D]
7. **편광.** 스크린 각 ψ를 광선 사상에 실어 e^{isψ}. tilt된 편광 원천의 LoS 형태는 미검증. [R]/[I]
8. **스펙트럼 한계.** 흑체 혼합 → y=⟨Θ²⟩/2 (Θ~0.1이면 5e-3). 볼로메트릭은 정확, 주파수별
   온도는 Mode B만 정확. 보고 "온도" 정의 필요 → FBC QUESTIONS Q16. [R*], L6로 검증.
9. **VigilODE twin.** RODAS5P(`Rodas5p::solve`, 고정 방법) banded(193,193)/dense Jacobian으로 계층
   적분: DOP853 대비 3.1e-10–5.1e-10; VigilODE dense output으로 LoS 공급 시 3.3e-10/4.5e-10.
   벽시계 시간은 twin 자체의 dense RHS가 지배 → VigilODE 성능 측정 아님.

검증 스크립트: `theory/checks/` (README에 실행법·시간). L1–L2, L3, L4, L6, V1 모두 PASS(합 ~276 s).
L5(spin-2 부스트 공변성)는 미실행, FBC 행 LOS-P1로 이관.

## 열린 항목

class B 광선 측 twist 인자 Δ^{1/2} [I]; 시간의존 비등방 IX + 틀 회전 [I]; tilt 편광 LoS [I];
IX/VIII 고ℓ 사영 [O]; 보고 온도 정의(Q16); VigilODE Auto 사용 여부(Q14, AP-F5).
독립 리뷰 미실행(서브에이전트 요청 없음) — 저자 자체 검토만.
