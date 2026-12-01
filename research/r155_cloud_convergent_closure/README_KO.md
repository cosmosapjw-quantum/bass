# R155-CLOUD: 정칙 모드의 leading-order 환원, 전달 계수, twist 사다리, R154 감사 항목

기준 커밋: BASS `4f429764` (R154 F0-1), REC `bd301edd`, REI `38fa3f39`, htt_base
`3a21b92c` (R154). REC와 REI binary는 R153-CLOUD head (`b4e5017f`, `bf254cea`)에서
빌드했고, 두 저장소의 `rust/`는 local merge 커밋과 차이가 없다 (`git diff` 빈 출력).
이론 루프는 `THEORY.md` (Phase 1-10), 수치는 `RESULTS/*.json`이다.
이 문서의 수치는 모두 그 파일과 테스트 출력에서 옮겼다. 관측 자료를 쓰는 추정과
한계는 htt_base `R155_CLOUD_CONVERGENT_CLOSURE_20261201/`에 있다.

## 1. 사실

- 환원 (`RESULTS/TRANSFER.json`). 곡률 1차에서 정칙 이력의 하늘은 한 trace-free
  텐서의 사중극이다: Delta T / T = g_T Sigma0:nn, E 텐서 = g_E Sigma0, B = 0,
  Sigma0 = -c_Sigma S(N_0, A_0). 열 type (II, III, IV, VI_0, VI_h, VI*, VII_0, VII_h,
  VIII, IX)이 같은 계수를 준다: g_T 폭 1.9e-4, g_E 폭 2.5e-4.
- 독립 계산 (`scalar_transfer.py`). solver와 코드를 공유하지 않는 네 변수 ODE가
  g_T = -1.861416, g_E = -6.843134e-3, c_Sigma = 0.5270688을 준다. solver의 step 외삽값은
  -1.861440, -6.843139e-3이고 상대 차이는 1.3e-5, 7.7e-7이다. 재결합만 두면
  g_E = -7.10e-5: E 사중극은 재이온화가 만든다 (g_E / tau = -0.1256).
- 다음 차수. VII_0: T3/T2 = 0.547 s, B2/E2 = 1.295 s, T4/T2 = 0.301 s^2. VI_h: 0.542 s,
  0.595 s, 0.497 s^2. g_T 이동은 0.55-0.58 s^2 (VII_0), 0.32-0.35 s^2 (VI_h).
  s는 오늘의 구조 상수 크기다.
- 시작 시각. z = 1e5 출발과 1e4 출발이 같은 g_T를 준다 (-1.8614548, -1.8614544).
- twist 사다리 (`RESULTS/TWIST.json`, `TWIST_TEMPLATES.npz`). N = diag(0, n(1+d), n(1-d)),
  A = (sqrt(h) n, 0, 0). d = 0은 정확한 FLRW다. n = 0.05, 0.1, 0.2, 0.4, 0.8, 1.5, 3에서
  온도 사중극 비율 0.998, 0.993, 0.972, 0.880, 0.426, 0.008, 1e-4, 평균 l 2.00-15.15,
  l > 40 꼬리 3e-16 이하. d에 대한 선형성 4e-6 (d = 1e-5), 1 % (d = 0.05).
  template은 단위 d당 a_lm (l <= 48, T/E/B)이다.
- 감사 실험 (`RESULTS/AUDIT.json`).
  - 재시작 쌍 (type IX): scale 1e-3에서 상대 차이 3e-9 (T4), 3e-7 (T6); scale 1e-4에서
    1e-5, 0.23. 절대 차이는 둘 다 1e-14다.
  - cold stream: a p의 상대 변화 3.9059e-5, 예측 3.9020e-5, 오차/변화 1.6e-3.
  - dipole: T/T_0 - 1에 대해 d = b - (4/5) Q b. 맞춘 계수 0.80020, 차이 4.38e-5에서
    1.56e-7로 줄어든다. b는 광자 에너지 frame에 대한 관측자 속도다.
  - closure 차수: shear closure의 Codazzi 잔차 차수 1.17-1.41 (sdirk2), 1.25-1.42
    (backward Euler), Thomson을 끄면 2.02. balance closure는 3e-15 이하.
- 늦은 shear 이력 (`RESULTS/REGULAR_HISTORY.json`): Sigma(z)/Sigma(0) = 1.029 (0.05),
  1.110 (0.5), 1.008 (1), 0.757 (2), 0.586 (3), 0.217 (10). htt_base의 1차 광학 kernel이
  이 표를 읽는다.
- 코드. 초기 상태 parser가 final_state.txt 표기 (`n=`, `a=`, `shear=`)를 읽는다. 질량 종
  실행의 run.txt에 `massive_scope` 한 줄이 생긴다. 테스트 41 suite, 327 pass, 0 fail.
  부모 binary와 legacy identity 14/14. 질량 종 실행을 새 binary로 다시 돌리면 자료 파일
  여덟 개가 바이트 단위로 같고 run.txt에 key 하나만 늘어난다.

## 2. 해석

- 정칙 class에서 type은 leading order 관측량을 바꾸지 않는다. type이 정하는 것은
  S(N, A)가 가질 수 있는 모양의 집합뿐이다 (THEORY D3).
- R154의 l >= 4 재시작 차이는 절대 재현 한계다. 신호가 작을수록 상대 차이가 커진다.
- shear closure의 1차 수렴은 분할 Thomson cell의 시간 적분에서 온다. closure나 시작
  조건 탓이 아니다. 지금 정밀도에서는 사용 한계로 둔다 (잔차 4e-9 - 2e-8).
- stream 운동량 변화와 dipole 차이는 결함이 아니라 예측되는 물리 효과다.

## 3. 미해결

- 비정칙 sector (tilt, vorticity, decaying mode)는 이 round의 범위 밖이다.
- VIII은 twist 사다리로 돌리지 않았다. "l = 2를 벗어나는 type은 VII_0, VII_h뿐"이라는
  배타성은 등방 집합 논증에 기댄다 (THEORY Phase 10, H3 hold).
- R154 감사 A2 (relative gate), A4 (factor-3 rule), A8 (`f3_compare.py` 범위), 그리고
  A1의 Saha 상수는 이번에 다루지 않았다.
- 다른 세션의 독립 리뷰는 없었다. 검증은 독립 ODE, healpy 합성, 정확한 null ray 계산처럼
  경로가 다른 계산으로 했다.

## 4. 재현

```sh
cd research/r155_cloud_convergent_closure
python3 run_r155.py transfer --bass-binary B --rec-binary R --rec-history H \
    --rei-binary I --rei-ax08 X --work NEW_DIR --out NEW.json      # twist, audit도 같은 꼴
python3 scalar_transfer.py --ionization TABLE --rec-report REPORT.json --out NEW.json
python3 scalar_transfer.py --ionization TABLE --rec-report REPORT.json --history 801 --out NEW.json
(cd ../../_rustcore && cargo test --release --locked)
```

경로는 절대 경로로 준다. 보고서에 적힌 solver 시간의 합은 2 core에서 transfer 3.3분,
twist 6.6분이다 (REC/REI 표 생성 시간 제외). audit 보고서는 실행 시간을 적지 않는다.
