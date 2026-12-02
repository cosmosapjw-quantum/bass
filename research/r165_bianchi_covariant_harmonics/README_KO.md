# R165 요약 (2026-12-03)

요청 (2026-12-02 23:06 KST): (1) Dropbox PDF 이름 변경 허용, (2) RKTE/1+3 covariant generalized
harmonics 로 구면대칭의 spherical harmonics 를 Bianchi group 별로 일반화, (3) D²Q = −k²Q 를
일반화하고 FRG/RKTE 와 연동해 남은 문제 (Plancherel 상수 등) 해결.

## 0. Dropbox 이름 변경 (완료)

- `id:BSpOijBcT10AAAAAAEiijA` → `/dossier/Dossier_X_Generalized_Harmonics_FRG.pdf` (407726 B)
- `id:BSpOijBcT10AAAAAAEiijQ` → `/dossier/Dossier_IX_Fully_Nonlinear_1p3_R164.pdf` (410498 B)
- 되돌리기: 각각 `/dossier/volume_X.pdf`, `/dossier/volume_IX.pdf` 로 move (확인 후).

## 1. Dossier Volume XI (14 pp.) — Part I: harmonics

- Harmonic: Q_ψ(g) = Δ(g)^{−1/2}⟨π(g)ψ, u⟩ (twisted matrix coefficient). e_aQ_ψ = Q_{(dπ(e_a)+a_a)ψ},
  −Δ_LB Q_ψ = Q_{H_πψ}, H_π = |a|² − Σ dπ(e_a)² ≥ |a|². D²Q = −k²Q ⇔ H_πψ = k²ψ: k² 이 연산자
  H_π 로 바뀜. FLRW 극한: I (평면파), V (K_{iν}, open), 둥근 IX (Wigner D, closed, ν = 2j+1).
  Vol VIII Prop 1.2 의 pointwise 형태임을 명시. H1: 10개 유형 좌표 Laplacian 과 2.5e-10 일치,
  twist 없으면 class B 에서 O(1) 실패.
- Tensor harmonics: H_π ⊗ (R³)^{⊗ℓ}, D_c 에 frame connection. −D^bD_b = |a|² − ΣY_b² (Y_b skew),
  Ricci intertwining, PSTF divergence = −(2/3)(k² − R/2)Dψ + S·Dψ; FLRW 에서 2K, 3K, 6K shift (H2).
  항등식 자체는 twist 무관, twist 는 self-adjointness 를 결정.
- 시간 의존: comoving harmonic 은 H_π(s) 들이 commute 할 때만 (I, LRS IX, LRS VIII, 등방).
- Block streaming S_π 는 twist 가 있어야 skew (div_S V = 2a·e). 없으면 S + S† = −2a·e (H3).
- Lanczos κ_ℓ: 둥근 IX 에서 closed FLRW 값과 3e-13 일치, ℓ = 2j+1 에서 종료. 비등방: rank 1, 2
  는 순수, ℓ = 3 부터 trace-free Ricci 로 혼합, β_{2j+1} ∝ ε.
- Catalogue: I–IX 각 유형의 harmonic, H_π, 스펙트럼, FLRW 대응 표.
- Sky projection (geodesic sphere): V → open hyperspherical Bessel (3e-10), 둥근 IX → closed
  (ℓ ≥ 2j+1 은 0). 비등방 기여는 ε 에 선형 (H9).

## 2. Part II: Plancherel 상수와 인증된 합

- Semidirect (I–VII_h): P(−Δ)(e,e) = ∫d²q/(2π)² ⟨0|P(H_q)|0⟩; orbit form 은 Duflo–Moore. 10개 유형
  A0, A1, A2 일치, V 정확해 4e-11 (H6).
- IX: c1c2c3/16π² Σ(2j+1) tr P(H_j). SU(2)/SO(3) 는 heat 계수로 구분 불가 (H4).
- VIII (Vol VIII task B1.4 해결): 상수 c1c2c3/4π² 가 principal, discrete 양쪽에 공통. 유도: compact
  fibre 방향 Fourier → 쌍곡평면 Landau 문제 (Comtet: continuum ↔ principal, Landau level ↔
  discrete). H5: A0 9e-9, A1 1.3e-6, A2 7.6e-5; (κ_P, κ_D) = (1, 1) 4e-6 (FRG XVI.3 identifiability).
  τ 무관 밀도는 A1 에서 11 % 틀림.
- 인증된 block trace (FRG XII.1): Lanczos Jacobi 행렬의 Gauss ≤ ⟨u|f(H)|u⟩ ≤ Gauss–Radau.
  IX 폭 3.8e-7 (Berezin–Lieb 0.115 대비), VIII 에도 적용; interlacing 으로 무한 VIII trace 를
  양쪽에서 묶음 (H7).
- VI_h strip (normal M): 같은 부호 π/(2λ1) (sharp), 반대 부호 ≥ π/(2(λ1+|λ2|)); VI_0 닫힌 식.
  창 감쇠율은 turning point 의 국소 strip (−1.7 %, −2.0 %) (H8). Non-normal M, D < 0 은 미해결.

## 3. 상태

- H1–H9 모두 PASS (`theory/checks/README.md`, 총 123 s).
- Vol VIII Addendum A (B1.4 해결), Vol X Addendum A (해결 항목 포인터). 기존 식 변경 없음.
- 미해결: non-normal VI_h, VIII 3D bandwidth, 비등방 ray map, class B gluing, open FLRW 고차
  rank 식 (R*). 독립 리뷰 미실행 (서브에이전트는 요청 시).
- R166 제안: `ROADMAP.md` Q1–Q8. Volume XI 의 Dropbox 업로드는 확인 후.
