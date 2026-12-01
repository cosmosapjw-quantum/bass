# R160-CLOUD: 비섭동 Bianchi 배경 위의 원시 섭동과 C_lm^XY

작성 2026-12-02. 이론 문서는 `THEORY.md`(Phase 1-10, 정오표 E1-E7), 수치 결과는
`RESULTS/`, 로컬 작업 지시는 `LOCAL_AGENT_HANDOFF.md`에 있다.

## 1. 출발점

세 저장소의 상태를 먼저 확인했다. BASS는 R113에서 비섭동 Bianchi 배경이 만드는
결정론적 하늘 템플릿(평균장)을 모든 family에 대해 Lie 대수 데이터로 생성할 수 있었고,
R153과 R155는 정규 Bianchi 해와 그 관측 한계를 정리했다. 비어 있던 부분은 원시
(확률적) 섭동이었다. 즉 C^{XY}_{lm,l'm'}의 공분산, 대각 성분 C_lm, 그리고 그 위에
얹히는 평균 템플릿과 국소 boost를 같은 코드에서 얻는 경로가 없었다. REC는
HyRec 이력과 그 위의 Saha 구간을 BASS용 표로 내보냈고, REI는 재이온화 미시물리를
가지고 있었다.

## 2. 이론 루프 (THEORY Phase 1-10)

모든 family를 하나의 식으로 다루기 위해 1+3 정규직교 tetrad에서 Lie 대수의 구조상수
(N, A)만을 type 상수로 쓴다. 섭동된 frame의 교환함수(D2), 선형화한 Ricci와 두
구속조건(D3), 섭동된 Liouville 연산자가 "섭동된 Lie 데이터에서의 R113 연산자"라는
사실(D4), 움직이는 전자의 일차 Thomson 핵(D5), 물질(D6), MB95 초기조건과 정규화(D7),
배경 광선 위의 line of sight(D8), 공분산(D9), 국소 boost(D10), flat symbol 오차
O(s)(D11)를 유도했다. 코딩 중 독립 기준과 비교하면서 다음을 고쳤다.

- E1: 운동량 구속조건의 부호(K = +h'/2일 때 D_b K^b_a - D_a K = -8 pi G q_a).
- E2: 편광 결합 부호 s = -1을 Thomson 산란으로부터 직접 유도.
- E3: 동기 게이지의 계량 항은 kappa^2로 커지며 서로 상쇄한다. 광선을 따라 부분적분
  (재결합 이후 창 함수로 켬)하여 Bessel 적분 간격에 대한 의존을 1e-6으로 없앴다.
- E4: 최고차 multipole의 흡수형 closure는 L = 8에서 재이온화 EE를 2-12 % 틀리게
  한다. L = 20에서 CAMB와 0.7 % 이내.
- E5: 기울지 않은 배경은 초기 shear의 Codazzi flux가 0이어야 한다(위반 시 거부).
- E6(미해결): 비등방 배경 밝기에 곱해지는 동기 게이지 항(Z ~ kappa^2 g,
  dN ~ kappa gamma)은 아직 직접 적분된다. 강한 shear에서 스펙트럼이 FLRW의 8-19배로
  나오는 것은 이 항의 상쇄 실패로 판단한다.
- E7: flat symbol은 곡률 스케일 근처의 파수에서 깨진다(VII_h, IX의 최저 k에서
  반대칭 Ricci 3.2, 운동량 잔차 2e-2-6e-2). 초곡률 가드가 필요하다.

## 3. 코딩 루프 (BASS `_rustcore/src/perturb`)

- `algebra`: 교환함수, Koszul 접속, 섭동 교환함수, 선형 Ricci, 구속조건.
- `background`: 광자와 중성미자의 Lie 계층, 정확한 Thomson 블록, Gauss 사영,
  광학 깊이, T_b에서 얻는 음속, Strang 부분단계, Codazzi 가드.
- `mode`: 하나의 Fourier 라벨, 동기 정규 게이지, Thomson-drag 블록은 정확히,
  나머지는 RK4. 저장 격자 위에서 보간된 부분단계, 두 구속조건으로 사영한 MB95 초기조건.
- `los`: 수송된 screen 기저를 가진 배경 광선, 고정 방향의 Rayleigh 전개와 띠제한
  나머지(FLRW에서는 정확한 Bessel LoS), spin Gaunt 축약, E3 부분적분, boost.
- `covariance`: 반구 방향 x 반경 구적, 켤레 짝, 띠 Hermitian 저장, BipoSH,
  FLRW control variate.
- `examples/perturbed_sky.rs`: TSV 출력 드라이버.

REC에는 `rec_early_history --columns z`를 추가해 z, x_e, T_b 표를 직접 만든다
(HyRec의 Tm_K, Saha 구간은 T_CMB (1 + z)). REI와 htt_base는 바꾸지 않았다.

## 4. 검증

| ID | 내용 | 결과 |
|---|---|---|
| V1-V3 | 접속, 배경 Ricci, 섭동 교환함수, 선형 Ricci | 통과 |
| V4' | FLRW H(z) 1e-12; Bianchi I sigma a^3 보존, 분할 오차 1차(4배 부분단계에서 비 4.0) | 통과(1차 오차 기록) |
| V5 | 일차 이동 전자 Thomson 대 정확한 boost 핵, beta = 1e-3에서 2e-6 | 통과 |
| V6 | 사영 후 구속조건 1e-12, 진화 중 Hamiltonian 4e-5, 운동량 2.4e-4 | 통과 |
| V8 | FLRW 대 CAMB 2.0.5(같은 x_e(z)): l = 2-30에서 TT 0.78 %, EE 0.33 %, TE 0.09 % of sqrt(TT EE) | 통과 |
| V9 | 3D 구적을 거친 FLRW의 등방성: 비대각/대각 3e-14 | 통과 |
| V11 | shear가 있는 Bianchi II 전체를 한 화소만큼 회전하면 모든 응답이 exp(-i m alpha)로 회전, 1e-8 | 통과 |
| V12 | beta = 1e-3 boost 대 일차 aberration 연산자, 일차 이동의 3 % 이내 | 통과 |
| V7, V10 | 분리 우주 극한, 비등방 수렴 | 미실행 |

## 5. 결정

- 엔진은 PROMOTE: FLRW에서 정확한 LoS 코드이며, family는 (N, A)로만 들어가고
  같은 경로가 I, VII_h, IX와 boost에서 끝까지 돈다.
- 비등방 공분산의 정량적 주장(비대각 결합, m 의존, BipoSH)은 HOLD: E6과 V7 이후.
  `RESULTS/runs/bianchi_I`의 강한 shear 결과는 예측이 아니라 E6의 실패 기록이다.
- 곡률 family의 곡률 스케일 근처 파수는 HOLD(E7).

## 6. 재현

```sh
cd _rustcore
cargo test --release --locked --lib perturb::            # 17 통과, 4 ignored(진단용)
R160_XE=../research/r160_cloud_perturbed_lie_sky/RESULTS/camb_xe_tb.txt \
R160_LMAX=20 R160_KMAX=0.05 R160_KLIN=1e-3 R160_NLOG=120 R160_DK=3.6e-5 \
cargo test --release --locked --lib perturb::los::tests::debug_flrw_cl -- --ignored --nocapture   # V8, 약 11분(2코어)
cargo run --release --example perturbed_sky -- --help
```

CAMB 기준표는 `RESULTS/camb_reference.py`로 다시 만든다.

## 7. 다음 단계

E6의 게이지 안전 형식(비등방 배경 항의 광선 부분적분과 CDM 프레임 변위·변형의 장
재정의), V7 분리 우주 검정, 초곡률 가드(E7), tight coupling의 지수 적분(ETD),
편광된 이동 전자 항, 기운 배경, l_out ~ 20 생산 격자(로컬).
