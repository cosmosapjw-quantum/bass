# R164 요약 (2026-12-02)

요청 (20:40 KST): FBC 의 ℓ 범위를 adaptive 로 전환; RKTE 4장의 1+3 covariant PSTF tetrad 기반
generalized harmonics 로 기존 spherical harmonics 를 대체; class B · IX · VIII 문제를 generalized
harmonics, 함수해석, 대수기하, 미분위상과 FRG 를 연결해 우회.

## 1. FBC adaptive ℓ (contract v1.2, section 15)

- `targets.l_max` = null, `targets.multipole_policy` 추가. l_target · L_max · N_dir · bipolar degree 에
  hardcoded 상한 없음. 자원 예산은 할당 전에 확인하고 초과 시 중단 (fail-closed).
- L_max 는 I_HQ (Q 와의 차이), I_L, I_goal (adjoint-weighted 절단 결손) 로 조정. 새 키 IND-HQ,
  IND-GOAL (TBD). 검증 행 ADP1-ADP4.
- SCI11-high (ℓ ≤ 2000, 1e-3) 와 PERF2 (CAMB 10배) 는 값 유지. CAMB 는 같은 l_target 으로 비교.
  2500 은 참조 설정일 뿐 상한 아님.
- I_HQ 는 H 와 Q 가 공유하는 오류 (source, 이온화 표, 배경, gauge) 를 못 봄 → SCI11, 보존법칙,
  gauge 불변성으로 보완 (FRG kernel criterion).
- R162 문서 · plan · spec 의 "l_max = 2500" 은 superseded 표시로 처리 (재작성 없음).

## 2. Dossier Volume X (15 pp.) — Part I: generalized harmonics

- 각도 계수 = 관측자 정지공간의 텐서 + weight + multiplicity 지표. 2점 함수 = matrix-unit kernel.
  충돌 = multiplicity 공간의 block multiplier.
- Vol IX drift V = RKTE drift ξ + Ω×e + frame connection (C1, 9e-16). All-rank raw moment 식 (C1).
- 편광 weight form: V·D − i s ω_s, |Δj| ≤ 2, Ω 부분은 회전 생성자, s ≠ 0 이면 L=1 대각항
  −sm/(j(j+1)) 로 E↔B 결합 (C2, ≤ 8e-13). Vol IX 에 없던 비선형 편광 결합표의 근거.
- 관측자 변환 (boost): stress tensor 공변 (C3, 7e-15), rank mixing 진폭 −v(ℓ+1)(ℓ+k)/(2ℓ+1).
- 양수성: 절단 합은 음수가 됨 (−12 %); Fejér 형 SO(3) kernel 은 정확히 band-limited 하면서 양수
  보존 (C4). 행렬 Hausdorff (FRG XII.1) 로 closure 의 realizability 구간.
- Goal-oriented 절단 오차 항등식 (FRG eq. 239): LoS adjoint × 생략 rank 결합 → I_goal.

## 3. Part II: FRG 기반 우회책

- Class B: Kodama 2002 로 compactness 사실 정정 (IV, VI_h 불가; III 은 더 큰 대칭; V, VII_h 는
  등방). 관측량은 K_obs (관측자 domain of dependence) 에만 의존 → 전역 확장은 관측 불가능한
  witness. Fixed-lapse twin 은 window tower 가 Mittag-Leffler (lim¹ = 0), CMC 는 한 window 안에서만.
  Fibre covariance 의 대역폭: 해석 strip π/(2|a|) 로 결정, k 와 무관 (C5: 1.546 vs 1.571).
  Hard banding 은 PSD 를 깸 (−9 %), Schur taper 는 보존.
- IX: S³ 위에서 관측자 회전 = conjugation → 블록마다 sky projection 이 단일 multipole rank
  (C6, hyperspherical 함수 sin^ℓχ C^{(ℓ+1)}_{2j−ℓ}). 공분산은 6j 계수로 banded, 홀수 offset 존재
  (g→g⁻¹ 비대칭). 블록 = 비대칭 팽이: 짝수 rank 만, rank-L 은 ε^{L/2} (C7). Berezin–Lieb 양측
  경계로 SCI18 블록 trace 를 대각화 없이 묶음 (폭 ~1/j). Weyl 법칙, 준위곡선은 genus-one
  (두 quadric 의 교집합), separatrix 는 Morse saddle c₂².
- VIII: Vol IX 의 "VIII 은 compact quotient 없음" 은 틀림 → Addendum B 로 정정 (Fuchsian 군의
  preimage). 관측자 공이 injectivity radius 보다 작으면 관측은 universal cover 를 통해 인수분해 →
  causal window 유지. Compact quotient 공분산은 image 합 (FRG Vol II VIII.F 와 같은 구조).
  고-ℓ 대역폭은 3D 해석 symbol 논증 (I), 수치 검증은 미해결.

## 4. 상태와 다음 단계

- 검증 C1-C7 모두 PASS (`theory/checks/README.md`).
- 미해결: VIII 3D 수치 검증, VI_h strip, VIII Plancherel 상수, class B gluing, I_goal 추정기,
  closure realizability 측정, IX 비등방 ray remainder. 독립 리뷰 미실행.
- R165 제안: `ROADMAP.md` P1-P8.
- Dropbox 반영은 사용자 확인 후.
