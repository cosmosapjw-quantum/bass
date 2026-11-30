# R153-CLOUD: 정칙 초기 자료, 질량 있는 무충돌 종, z = 1e5 시작의 비섭동 배경 C_lm^XY

기준 커밋: BASS `3382562b76` (R118-C4AS C10), REC `237721a705`, REI `974d430623`,
htt_base `a92114c2c0` (R152). 이론 루프는 `THEORY.md` (Phase 1-10), 수치 결과는
`RESULTS/*.json`, 검증은 `_rustcore` 테스트다. 이 문서의 수치는 모두 그 파일과
테스트 출력에서 옮겼다. 사실, 해석, 미해결을 절로 나눴다.

## 0. 요약 (사실)

- 초기 자료 계약 `bass.initial/1` (`--initial FILE`). 한 초기 slice를 Lie 상수
  (N, A), shear (직접 주거나 `regular`), 광자와 free-streaming 종의 온도 screen
  (boost, quadrupole, 실수 multipole), 두 cold stream의 속도, 운동량 구속 closure로
  적는다. `InitialSpec::resolve`가 Gauss와 Codazzi를 만족하는 자료로 풀고, solver는
  자기가 실제로 만든 종의 모멘트로 두 구속을 다시 재서 어긋나면 실행하지 않는다.
- 정칙 (regular) 모드. 곡률 1차에서 Sigma = -c_Sigma(y, f) S(N, A),
  Theta_nu(e) = -r_Psi Sigma_ab e_a e_b이고 광자, baryon, CDM은 등방 정지다. S는
  3-곡률의 trace-free 부분, y = rho_m/rho_r, f는 복사 중 free-streaming 비율이다.
  c_Sigma와 r_Psi는 스칼라 ODE 하나에서 나온다 (y -> 0에서 1/(3 + 4f/5)와 1/2,
  y -> 무한대에서 2/5와 1). 식은 type을 묻지 않는다. 발산 항등식
  L(S(N, A)) = 0 때문에 정칙 상태는 어떤 대수에서도 운동량이 0이다. type별 파일은
  없다.
- 운동량 구속 closure 세 가지: `check` (어긋나면 거부), `shear` (운동량을 실어 주는
  최소 노름 shear), `balance X` (shear는 두고 한 운반체 X의 속도를 풀어 순 flux를
  기하가 허용하는 값으로 맞춤). 이른 slice의 tilt는 `balance`로 넣는다 (6.5절).
- 질량 있는 무충돌 종 (`--massive-species`). Fermi-Dirac 가중 Gauss-Laguerre
  운동량 노드와 방향 격자 위의 Lagrangian 입자가 보편 Vlasov 법칙
  (ln p)' = -1 - e.Sigma.e, e' = -(Sigma e - (e.Sigma.e) e) + (R + v A x e + v N e) x e,
  (ln W)' = -3 + 2 v A.e를 따른다. closure, 유체 근사, 작은 비등방 전개가 없다.
  기존 dust stream과 광자 법칙이 v -> 0, v = 1 극한이다.
- REC `saha`와 `rec_early_history`: z > 8000은 H I / He I / He II Saha 평형, 그 아래는
  커밋된 HyRec 이력을 비트 그대로 잇는 BASS `--ionization` 표. REI
  `bass_ionization --f-he`: 재이온화 병합이 REC의 헬륨 비율을 쓸 수 있고, 두 owner의
  차이를 보고한다.
- z = 1e5 -> 0 한 번의 실행: Thomson 깊이 합 1.95e4, 1280 step에서 20초 (LoS
  l <= 32), 1536 step에 질량 종, matched recombination, LoS l <= 64를 켜면 102초
  (2 core). type과 h는 처음과 끝이 같고 (h = 0.25가 4e-15까지), Gauss 잔차는
  8.0e-6에서 step을 반으로 줄이면 2.0e-6, Codazzi는 2.6e-15 이하다.
- 시작 시각 민감도 (6.1절). z = 1e5에서 출발한 정칙 이력을 기준으로, 같은 step
  격자의 z1에서 새로 시작한 실행의 a_lm (l = 2..32) 차이:

  | z1 | T, 정칙 | E, 정칙 | T, shear 0 | E, shear 0 |
  |---|---|---|---|---|
  | 9999 | 1.4e-9 | 1.2e-6 | 4.3e-6 | 2.9e-3 |
  | 2995 | 2.9e-9 | 1.1e-5 | 7.3e-6 | 2.9e-2 |
  | 1498 | 9.9e-8 | 9.7e-5 | 1.2e-4 | 0.32 |
  | 1103 | 1.3e-5 | 0.37 | 3.6e-4 | 0.68 |

- 긴 적분은 `--expansion-equation gauss-reduced`가 필요하다. Raychaudhuri는 z = 1e4
  -> 0 (1024 step)에서 Gauss 잔차 3.8e-2, 오늘의 Omega_m 0.324를 낸다. gauss-reduced는
  1.2e-5와 0.31500 (기준 모형 0.3150)이다.
- `BianchiGroup::classify`가 (N, A)의 공통 크기에 의존했다 (노름 2e-5의 VII_h를
  VI*_{-1/9}로 표시). 공통 배율로 나눈 뒤 판정하도록 고쳤다.
- 검증: BASS `cargo test --release --locked` 326 passed / 0 failed (기준선 302, 새
  24개), REC 150 passed (새 4개), REI `--lib --tests` 358 passed (새 1개).
  R153 이전 CLI 14개 경우의 모든 출력 파일이 부모 커밋 바이너리와 byte-identical
  (V1). 명시적 `--initial` 자료와 기존 `--lie-ic` 경로의 차이는 0이다.

## 1. 출발점 (R113 이후)

- 로컬 에이전트가 R113 브랜치를 병합했고 (BASS merge `c6b7dbf6`, R114 `4abb1d3b`),
  R113 리뷰 지적 F0-1..F0-10을 고쳤으며, R113의 HOLD 항목 T1-T4를 구현했다: R116
  grid-free harmonic Thomson, R116-B species thermal, R117 partitioned SDIRK 결합,
  R118 spectral moment replay. 이후 R119-R152는 이 producer들을 소비하는 라운드다.
- 그 기록에서 producer 쪽에 반복해서 남은 빈칸은 세 가지였다: (1) 초기 자료 계약이
  없어 z = 1100에서 임의 shear나 shear 0으로 시작한다, (2) 질량 있는 종이 없다,
  (3) z = 8000 위의 전자 이력이 없어 재결합 전에서 시작할 수 없다.
- 이번 라운드는 그 셋을 producer 코드로 채운다. 관측 자료 비교와 긴 계산은 로컬
  몫이다.

## 2. 이론 10단계 루프 (`THEORY.md` 요약)

| Phase | 내용 |
|---|---|
| 1 계약 | 범위: 균질 배경, 섭동 없음, 1+3 covariant tetrad, 모든 Bianchi type을 한 식으로 |
| 2 증거 | R113-R152 코드와 기록, Dossier I-II의 Hubble-normalized 방정식 |
| 3 정의 | eta = ln a clock의 (Sigma, N, A, Omega), 구속 연산자 L, screen Theta(e) |
| 4 대안 | H1 초기 상태 (shear 0 / 임의 / 정칙), H2 질량 종 표현, H3 구속 closure, H4 이른 전자 이력 |
| 5 유도 | D1 발산 항등식과 L의 rank, D2 정칙 모드, D3 구속된 초기 자료, D4 질량 Vlasov, D5 Saha |
| 6 반박 | 정칙 가정의 적용 범위, 유한 시작의 비정칙 성분, stiff 결합의 차수 저하 |
| 7 수학 점검 | 항등식과 rank (수치), 계수 극한, 모멘트 균형, Fermi-Dirac 구적 수렴 |
| 8 검증 설계 | V1-V11 |
| 9 결정 | H1(c), H2(a), H3(a, b), H4(a) 채택과 구현 계약 |
| 10 closeout | 측정값 대조, 코딩 중 이론에 더해진 다섯 가지, promote / hold / reject |

핵심 식.

- D1. L(T)_a = 3 T_ab A_b + eps_abc N_bd T_dc. Jacobi (N A = 0)를 만족하는 모든
  대수에서 L(S(N, A)) = 0 (축약 Bianchi 항등식). L의 rank는 I와 등방 IX에서 0,
  II, 등방 VII_0, n이 둘 같은 VIII, 예외형 VI*_{-1/9}에서 2, 그 밖은 3.
- D2. 스칼라 계 sigma' = (q0 - 2) sigma - k - (8/5) f psi/(1 + y), psi' = sigma,
  q0 = 1 - y/(2(1 + y)), k = y^2/(1 + y) (' = d/d ln y)의 정칙해가 c_Sigma = -sigma/k,
  r_Psi = psi/sigma를 준다. 동차해는 정칙해에 대해 a^{-5/2}로 줄어든다 (복사기에는
  진동을 동반).
- D3. 구속 3 Omega F = L(Sigma). Gauss는 Omega를 정한다.
- D4. 위 Vlasov 법칙과 모멘트 균형 n' = -3n + 2 A.J,
  rho' = -3 rho - tr P - Sigma:P + 2 A.q,
  q' = -4q - Sigma q + R x q + 3 A_b P_ab - A tr P + eps N P.
- D5. H I, He I (24.587389 eV), He II (54.417765 eV) Saha와 전하 중성.

## 3. 코딩 10단계 루프

| 단계 | 내용 | 결과 |
|---|---|---|
| 1 계약 | 추가만 한다. 기존 진입점의 부동소수점 연산 순서를 바꾸지 않는다 | V1로 확인 |
| 2 기준선 | BASS 302 passed (39 test binary), 부모 커밋 CLI 바이너리 보관 | sha256 `d0c4d5e1...` |
| 3 위치 파악 | `solve_general_inner`의 초기화, `source`, `evolve_cell`, `coupled.rs`, LoS replay의 초기 하늘, CLI | - |
| 4 설계 | `Extensions {initial, massive}`, `Chemistry`, `solve_extended`; `Screen`, `Closure`; 새 출력 파일은 새 옵션에서만 | - |
| 5 구현 | 4절 표 | - |
| 6 단위 검증 | `massive` 6, `initial` 8, `geom::group` 1 | pass |
| 7 통합 검증 | `tests/r153_regular_massive.rs` 9 | pass |
| 8 수치 캠페인 | `run_campaign.py` 다섯 stage, `v1_legacy_identity.py` | `RESULTS/` |
| 9 리뷰 | diff를 리뷰어 규율로 다시 읽음 (같은 세션, 독립 에이전트 아님). 고친 것: 이른 slice에서 shear closure가 O(1) shear를 요구 -> `balance` closure 추가; classifier의 크기 의존; Raychaudhuri의 Gauss mode -> 드라이버 기본을 gauss-reduced로; 광학 깊이 후처리의 보간; 성분별 (T/E/B) 차이 지표 | 반영 |
| 10 closeout | THEORY Phase 10, 이 문서, htt_base R153 기록 | - |

## 4. 구현 지도

| 파일 | 내용 |
|---|---|
| `_rustcore/src/homogeneous_sky/initial.rs` (새 파일) | `Screen`, `regular_coefficients`, `codazzi_map`, `codazzi_rank`, `shear_correction`, `InitialSpec::{parse, resolve}`, `Closure::{Check, Shear, Balance(Carrier)}`, `InitialData`, `InitialReport` |
| `_rustcore/src/homogeneous_sky/massive.rs` (새 파일) | `MassiveOptions`, `fermi_dirac_rule`, `MassiveSpecies::{new, advance, moments, balance}` |
| `homogeneous_sky/solve.rs` | `Extensions`, `Chemistry`, `solve_extended`; 질량 종을 `evolve_cell`, `source`에 연결 (`source_with_massive`는 질량 종이 있을 때만); 초기 구속 측정과 거부; `Snapshot.{massive, omega_massive}` |
| `homogeneous_sky/coupled.rs` | SDIRK 결합 경로에 질량 종 전달 |
| `homogeneous_sky/field.rs` | `Field::with_screen` (rays는 격자에서 정확히, harmonic은 l <= lmax 사영) |
| `homogeneous_sky/replay.rs` | `arrival_with_screen`, `los_sky_with_screen` (초기 광자 screen에서 출발하는 LoS) |
| `kinetic/tilted_dust.rs` | `Dust::two_species` (두 stream의 독립 속도) |
| `geom/group.rs` | `classify`의 배율 불변화 |
| `examples/homogeneous_sky.rs` | `--initial`, `--massive-species`; `initial_state.txt`, `final_state.txt`, `massive.tsv`; run.txt 키 |
| REC `rust/rec_microphysics/src/saha.rs`, `src/bin/rec_early_history.rs` | Saha 평형, 이른 이력 표 |
| REI `rust/rei_microphysics/src/bass_ionization.rs`, `examples/bass_ionization.rs` | `rec_plateau`, `--f-he` |

`bass.initial/1` 파일 (공백 구분, `#` 주석):

```
n  n11 n22 n33 n12 n13 n23            # 필수, Hubble-normalized, Fermi 틀
a  a1 a2 a3                           # 필수
shear regular | s11 s22 s33 s12 s13 s23
shear-extra s11 ... s23               # 정칙 shear에 더하는 비정칙 성분
photon-beta | neutrino-beta | baryon-beta | cdm-beta  bx by bz
photon-quadrupole p11 ... p23         # Theta = -Psi:ee
neutrino-quadrupole regular | none | p11 ... p23
photon-mode | neutrino-mode  L M re im # 실수 온도 multipole, M >= 0
codazzi check | shear | balance photon|neutrino|baryon|cdm|plasma
```

`--massive-species SHARE:M_OVER_T[:NY[:NMU:NPHI]][,...]`: SHARE는 초기 비-dust
에너지 중 몫 (정지 질량 포함), M_OVER_T는 방출 시점 온도 단위의 질량. 질량 종은
`--initial`의 free-streaming screen을 함께 쓴다. 새 출력 파일은 새 옵션을 줄 때만
생긴다. 초기 광자 screen이 등방이 아니면 spectral, frequency, temperature replay는
거부된다 (그 replay들은 등방 Planck 초기 하늘을 가정한다).

## 5. 검증 V1-V11

| ID | 측정 | 판정 |
|---|---|---|
| V1 | 이전 CLI 14개 경우 (tracer, active, 두 dust 초기화, 세 route, table, matched, species-thermal, species-SDIRK 균일/격자, LoS와 spectral/frequency/temperature replay)의 모든 출력 파일 byte-identical; 명시적 `--initial` 대 `--lie-ic` 차이 0 | pass |
| V2 | max abs(L(S))/(abs N + abs A)^3 = 9.3e-16 (회전 포함 27개 대수); rank 표; shear closure 잔차 2e-13 이하 | pass |
| V3 | c_Sigma(0.034; 0.4089) = 0.302262756, r_Psi = 0.504627170, 독립 prototype과 1e-9 | pass |
| V4 | 시작 시 Gauss 0, Codazzi 1e-13 이하. tight coupling에서 정칙 상태 추적 3.8e-4 (64 step), 1.95e-4 (128 step), 외삽 1e-5; VII_0, VIII, IX, IV, VII_h가 0.5 % 안에서 같음 | pass |
| V5 | 6.1절 | pass, 적용 범위 명시 |
| V6 | Fermi-Dirac 구적 2.1e-5 / 5.8e-8 / 1.8e-11 (n = 8 / 16 / 32); 입자 법칙 대 기존 geodesic kernel 4e-16; FLRW 적색편이 1e-14; cold 극한과 모멘트 균형 2차; 질량 0 입자 대 중성미자 field 1.6e-10; cold 종 대 dust 1.6e-9 | pass |
| V7 | H 대 Friedmann 구적: 1.3e-5 -> 3.3e-6 (2.00차, gauss-reduced); z = 1e4 -> 0에서 5.8e-6 -> 1.5e-6 (2.0차); 0.06 eV 상태의 오늘 Omega가 독립 Simpson 구적과 -2.6e-6 | 2차 확인; 설계 gate 1e-6은 step을 한 번 더 반으로 줄여야 닿음 |
| V8 | screen이 있는 자료의 rays 대 harmonic: 풀린 shear 7e-14, 최종 shear 1.4e-8; atlas의 T 모드 1e-10 - 1e-9 | pass |
| V9 | Saha - HyRec: -8.6e-9 (z = 8000) ... -4.3e-5 (z = 6000) | 보고 |
| V10 | 6.2, 6.4절 | 보고 |
| V11 | REI 단위 테스트와 z_emit = 1e5 표의 CLI 실행 | pass |

## 6. 수치 결과

모든 실행: recoil Thomson, SDIRK2 cell, congruence Lie update, gauss-reduced 팽창,
REC 기준 우주론의 초기 조성. a_lm 차이는 같은 성분 (T, E, B)의 최대 모드로 나눈
최대 절대 차이다. 재생된 a_lm의 반올림 바닥은 단위 monopole의 약 1e-15다.

### 6.1 시작 시각 독립성 (`RESULTS/START_INDEPENDENCE.json`)

z0 = 1e5에서 정칙 자료로 출발한 기준 이력 (1280 step, d_eta = 0.0090)을 z1에서
끊어, 진화한 (N, A)와 조성으로 (a) 정칙 재시작, (b) shear 0 재시작을 같은 step
격자에서 z = 0까지 돌렸다. VII_0와 VII_h (h = 1/4)는 표시된 자릿수까지 같다.

| z1 | Thomson rate / e-fold | shear 추적 | T 정칙 | E 정칙 | T shear 0 | E shear 0 | ((1+z_dec)/(1+z1))^{5/2} |
|---|---|---|---|---|---|---|---|
| 29961 | 5994 | 1.2e-4 | 4.6e-10 | 2.5e-6 | 4.8e-7 | 4.5e-4 | 2.5e-4 |
| 9999 | 1823 | 9.2e-5 | 1.4e-9 | 1.2e-6 | 4.3e-6 | 2.9e-3 | 3.9e-3 |
| 5002 | 757 | 1.2e-4 | 1.2e-9 | 1.7e-6 | 1.1e-5 | 8.6e-4 | 2.2e-2 |
| 2995 | 402 | 3.1e-4 | 2.9e-9 | 1.1e-5 | 7.3e-6 | 2.9e-2 | 8.0e-2 |
| 1998 | 229 | 4.8e-4 | 2.5e-8 | 6.8e-5 | 3.2e-5 | 0.13 | 0.22 |
| 1498 | 144 | 6.5e-4 | 9.9e-8 | 9.7e-5 | 1.2e-4 | 0.32 | 0.45 |
| 1196 | 36 | 1.0e-3 | 2.0e-6 | 0.14 | 2.8e-4 | 0.59 | 0.79 |
| 1103 | 15 | 1.5e-3 | 1.3e-5 | 0.37 | 3.6e-4 | 0.68 | 0.97 |

"shear 추적"은 z1에서 진화한 shear와 그 slice의 정칙 shear의 상대 거리다. B는 E를
따른다. 이 기준 이력은 재이온화가 없어 E 모드가 1e-8 크기이므로 E 정칙 열의
1e-6대 값은 반올림 바닥이다.

### 6.2 정칙 atlas (`RESULTS/REGULAR_ATLAS.json`)

z = 1e4 -> 0, 1024 step, 구조 상수 크기 1e-4 (z = 1e4에서), 회전 (roll, pitch, yaw)
= (0.7, -0.4, 1.9)로 축에서 벗어난 대표. rays (16 x 36)와 harmonic (lmax 16), LoS
l <= 32. rays 실행 하나에 약 15초.

| type | rank L | max abs a_lm (l >= 2) | abs Sigma (z = 0) | K (z = 0) | rays 대 harmonic, T |
|---|---|---|---|---|---|
| I | 0 | 2.5e-15 | 2.9e-19 | 0 | - |
| II | 2 | 5.4e-5 | 5.3e-5 | 1.0e-5 | 4.8e-10 |
| VI_0 | 3 | 1.1e-4 | 1.1e-4 | 4.1e-5 | 6.5e-10 |
| VII_0 | 3 | 5.4e-5 | 3.7e-5 | 1.7e-6 | 1.1e-9 |
| VIII | 3 | 1.2e-4 | 1.2e-4 | 5.3e-5 | 3.3e-10 |
| IX | 3 | 3.9e-5 | 2.9e-5 | -2.7e-5 | 5.2e-10 |
| V | 3 | 3.4e-14 | 1.1e-17 | 1.2e-4 | - |
| IV | 3 | 1.3e-4 | 1.1e-4 | 1.3e-4 | 2.4e-10 |
| VI_h (h = -1/4) | 3 | 2.3e-4 | 1.4e-4 | 7.2e-5 | 3.0e-10 |
| III | 3 | 4.0e-4 | 2.1e-4 | 1.7e-4 | 9.3e-11 |
| VI*_{-1/9} | 2 | 1.8e-4 | 1.2e-4 | 5.5e-5 | 2.0e-10 |
| VII_h (h = 1/4) | 3 | 5.5e-5 | 4.1e-5 | 3.1e-5 | 9.1e-10 |

모든 경우에 type 표시가 처음과 끝에서 같고, h는 2e-14 안에서 보존되며, Gauss
잔차 1.2e-5 이하, Codazzi 2.5e-14 이하, Jacobi 6e-19 이하다. I와 V는 S = 0이라
정칙 모드가 정확히 FLRW (평탄, 열린)이고 a_lm이 반올림 바닥이다. E와 B의 route
차이 (2e-7 - 6e-6)는 1e-9 크기 모드의 반올림 바닥이다.

### 6.3 질량 있는 종 (`RESULTS/MASSIVE.json`)

z = 1e4 -> 0, 운동량 노드 16, 방향 8 x 16. 질량 상태 하나가 세 중성미자 몫 중
하나를 대신한다 (T_nu0 = (4/11)^{1/3} T_CMB 기준 m/T).

| 경우 | H 대 구적 (1024 / 2048 step) | Omega_massive 오늘 (BASS / 구적) | w (처음 / 끝) | VII_0: C_2^TT 비 | a_lm 차이 |
|---|---|---|---|---|---|
| 질량 0 | 5.9e-6 / 1.5e-6 | - | - | 1 | - |
| 0.06 eV 한 상태 | 5.8e-6 / 1.5e-6 | 1.42009e-3 / 1.42009e-3 (-2.6e-6) | 0.33327 / 3.4e-5 | 0.9933 | 3.4e-3 |
| 0.1 eV 세 상태 | 5.8e-6 / 1.4e-6 | 7.06029e-3 / 7.06030e-3 (-2.1e-6) | 0.33316 / 1.2e-5 | 0.9659 | 1.7e-2 |

H의 수렴 차수는 세 경우 모두 2.0이다. C_l과 a_lm 열은 z = 1e4에서 같은 (N, A)를
준 VII_0 정칙 이력을 질량 0 경우와 비교한 값이다 (오늘의 Omega_m, Omega_Lambda가
함께 달라진다).

### 6.4 z = 1e5 -> 0 시연 (`RESULTS/LONG_DEMO.json`)

회전된 VII_h (h = 1/4, z = 1e5에서 abs N = 2.9e-5), 정칙 shear, CDM 속도
(3, 1, -2)e-4를 광자-baryon plasma가 상쇄 (`codazzi balance plasma`, plasma 속도
1.4e-5, 순 flux 0), 0.06 eV 질량 상태 하나, REC 이른 표 + REI AX08 `ZERO` 재이온화
(REC 헬륨), matched recombination (z = 20에서 정지), baryon 정지 관측자, LoS
l <= 64 (96 x 192).

| 실행 | 시간 (s) | max Gauss | max Codazzi |
|---|---|---|---|
| main (1536 step) | 102 | 8.0e-6 | 2.6e-15 |
| refined (3072 step) | 157 | 2.0e-6 | 1.5e-15 |
| harmonic lmax 24 | 161 | 8.0e-6 | 1.8e-15 |
| table only | 96 | 8.0e-6 | 2.6e-15 |
| 재이온화 없음 | 104 | 8.0e-6 | 2.6e-15 |

- 오늘의 상태: Omega_dust 0.31452, Omega_Lambda 0.68387, Omega_massive 1.4199e-3,
  K = 9.6e-5, abs Sigma = 1.27e-4, type VII_h, h = 0.2500000000000038.
- 재생된 하늘: max abs a_lm = 1.68e-4 (l = 2), 3.3e-6 (l = 3), 3.8e-8 (l = 4),
  1.2e-11 (l = 6), l >= 8은 반올림 바닥. C_2: TT 1.86e-8, TE 6.8e-11, EE 2.5e-13,
  BB 3.4e-16.
- 차이 (T / E / B): step 반감 2.6e-6 / 5.5e-6 / 5.3e-6; rays 대 harmonic (l <= 24)
  1.7e-11 / 9.2e-10 / 8.1e-9; matched 대 table 1.8e-8 / 1.2e-6 / 2.4e-6 (delta x_e
  최대 1.1e-5, z = 1200); 재이온화 유무 1.3e-2 / 0.99 / 0.98.
- Thomson 깊이: z < 800에서 0.09620 (refined 0.09620), z < 50에서 0.05437 (재이온화
  없으면 1.6e-4). 재이온화가 없으면 C_2^EE는 1.1e-4배, C_2^TT는 1.027배다.
- 속도: CDM stream 3.7e-4 -> 3.7e-9 (1/a), baryon 9.0e-9, 광자 에너지 틀 7.6e-6,
  복사 전체 (광자 + 질량 0 중성미자) 에너지 틀 5.2e-6. baryon 관측자의 복사 대비
  local boost는 5.2e-6이다.

### 6.5 대조 실험 (`RESULTS/CONTROLS.json`)

- 팽창 방정식 (VII_0, z = 1e4 -> 0, 1024 step): gauss-reduced는 max Gauss 1.2e-5,
  Omega_dust 0.314996; Raychaudhuri는 3.8e-2, 0.32409 (기준 0.3150).
- 운동량 closure (z = 1e5, VII_h, CDM 속도 3.7e-4): `shear`는 abs Sigma = 1.06,
  Omega_matter = 0.813 (25회 반복); `balance plasma`는 shear 보정 0, abs Sigma =
  7.7e-11, 2회 반복.
- 시간 세분 (VII_0, z = 1e5 -> 0; 5120 step 대비): T 2.0e-5 / 4.7e-6 / 9.4e-7,
  E 9.0e-5 / 2.7e-5 / 6.4e-6 (640 / 1280 / 2560 step); Gauss 4.7e-5, 1.2e-5, 2.9e-6,
  7.2e-7. 실행 시간 12, 18, 31, 59초.
- Lagrangian 격자 세분 (24 x 52 대비): 12 x 28에서 T 4.0e-10, 16 x 36에서 2.3e-10.

## 7. 해석과 한계

해석.

- 온도 모드는 늦게 정해진다. 정칙 shear는 물질기에 a로 자라므로 l >= 2 온도
  비등방은 z가 수 이하일 때 쌓인다. 그래서 표의 두 재시작 (정칙, shear 0)에는
  1e-4 수준으로만 반응한다. 임의의 초기 shear는 (초기 shear - 정칙 shear) 크기의
  비정칙 모드를 더하고 그 기여는 그 크기에 비례한다. 초기 shear가 곡률이 정하는
  값보다 훨씬 큰 실행은 감쇠 모드가 지배하는 다른 모형이며 이 표의 범위 밖이다.
- 편광 모드는 decoupling과 재이온화에서 그 시각의 quadrupole로 정해진다. z = 1100
  부근에서 shear 0이나 임의 shear로 시작한 실행의 E, B는 초기 선택을 그대로 담는다
  (표의 0.68). 정칙 시작은 z1 >= 1500에서 1e-4 이하로 재현한다. 그 아래에서는
  광자가 tight coupling을 벗어나는 중이라 "광자 등방, 비편광" 가정이 깨진다.
  권장 시작은 z_i >= 3000, 기본 1e4 - 1e5다.
- 이른 slice에서 구조 상수는 작다. 주어진 운동량을 shear가 실으려면 shear가
  운동량/abs N 크기여야 한다. 정칙 상태 안에서는 곡률 차수에서 종별 flux가 생기지
  않는다 (L(pi)가 L(S) = 0에 비례). 따라서 이른 시각의 tilt는 순 flux가 0인 상대
  속도 모드다. CDM 상대 속도는 1/a로 줄고, plasma 쪽 광자 dipole은 decoupling 때의
  값으로 남는다.
- 이 예들에서 재이온화가 낮은 l의 E 모드를 거의 전부 만든다 (늦은 시각의 큰
  quadrupole에 tau = 0.054가 곱해짐).

한계.

- 정칙 상태는 곡률 1차다. 1/tau' 차수의 광자 quadrupole과 편광은 초기 자료에 없다
  (solver가 만든다).
- stiff Thomson cell의 잔여 광자 응력 때문에 tight coupling 구간의 shear 원천에
  약 0.024 d_eta의 상대 오차가 있다 (d_eta = 0.009에서 2e-4, step에 1차).
- 질량 종은 무충돌이고 초기 섭동은 온도 screen 꼴이다. matched recombination의 기준
  팽창과 radiation-total 틀 보고에는 들어가지 않는다.
- REC와 REI의 헬륨 비율이 다르다 (0.08188 대 0.08130). `--f-he`는 표의 양 끝만
  맞춘다. z < 4 재이온화 꼬리는 R110의 조건부 placeholder다.
- 관측 자료와의 비교는 하지 않았다. 여기의 C_l은 한 이력의 결정론적 template이다.
- 리뷰는 같은 세션에서 했다. 독립 리뷰는 로컬의 F0 단계에 남겼다.

## 8. 재현

```bash
# REC
cd rec_bianchi/rust/rec_microphysics && cargo test --release --locked   # 150 passed
cargo build --release --locked --bin rec_early_history
# REI
cd rei_bianchi/rust/rei_microphysics && cargo test --release --locked --lib --tests   # 358 passed
cargo build --release --locked --example bass_ionization
gzip -dc ../../research/rei_igm_sync_20261116/approximation_validity/incremental_fifth/results_five/five_case_abundances.csv.gz > AX08.csv
# BASS
cd bass/_rustcore && cargo test --release --locked                      # 326 passed
cargo build --release --locked --example homogeneous_sky
cd ../research/r153_cloud_regular_massive_sky
python3 v1_legacy_identity.py --head PARENT_BINARY --new NEW_BINARY --repo ../.. \
    --work NEW_DIR --out NEW.json            # 절대 경로로 줄 것
for stage in chain atlas massive long controls; do
  python3 run_campaign.py $stage --bass-binary NEW_BINARY \
    --rec-binary REC/target/release/rec_early_history \
    --rec-history REC_REPO/research/rec_r3o_grid_frontiers_20261019/reused_h_trace_001/producer_inputs/independent_integer_z_history.csv \
    --rei-binary REI/target/release/examples/bass_ionization --rei-ax08 AX08.csv \
    --work NEW_DIR_$stage --out NEW_$stage.json
done
```

`seconds`와 바이너리 sha256을 뺀 모든 값이 `RESULTS/`의 JSON과 같아야 한다 (이
세션에서 서로 다른 두 빌드가 chain 결과를 같은 값으로 냈다). 직접 실행 예:

```bash
printf 'n 0 1.2e-4 0.8e-4 0 0 0\na 0 0 0\nshear regular\n' > vii0.ic
rec_early_history --history HISTORY.csv --z-emit 10000 > xe.tsv 2> xe.json
homogeneous_sky --out OUT --initial vii0.ic --duration 9.210440366976517 --steps 1024 \
  --nmu 16 --nphi 36 --feedback recoil --expansion-equation gauss-reduced \
  --dust-fraction 0.2550417296849141 --baryon-fraction 0.15653723972015054 \
  --neutrino-fraction 0.4082846699067635 --omega-lambda 5.54373737897462e-13 \
  --ionization xe.tsv --n-h-emit-m3 N_H_FROM_JSON --h-emit-s H_FROM_JSON \
  --collision sdirk2 --lie-update congruence --los-lmax 32 --los-ntheta 48 --los-nphi 96
```

## 9. 미해결 (다음 라운드 후보)

1. 정칙 상태의 1/tau' 차수 (tight coupling의 광자 quadrupole과 편광). 재결합 안쪽
   시작을 가능하게 한다.
2. stiffly accurate Thomson cell (지수형 또는 Radau). 0.024 d_eta 잔여를 없앤다.
3. 곡률 2차의 정칙 상태와, 그 차수에서 class B에 나타나는 줄지 않는 tilt.
4. 질량 종을 matched recombination 기준 팽창과 틀 보고에 넣기; 온도 screen을 넘는
   운동량 의존 초기 섭동.
5. REC와 REI의 헬륨 규약 통일 (REI 경우를 REC 조성으로 다시 계산).
6. z < 4 재이온화 꼬리의 물리 모형.
