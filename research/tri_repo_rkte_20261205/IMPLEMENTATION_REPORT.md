# BASS–REC–REI RKTE 공동 개발 개편 보고서

2026-12-05 · FBC1.3.2 · 새 과학 기능은 planned, 개발 조정 도구와 문서 개편은 구현·검증됨.

## 변경 결과

기존 BASS69개 core 작업에 REC8개, REI7개, 공동6개를 결합해90개 작업의 실행 진입점을 `DEVELOPMENT-DAG.json`으로 바꿨다. 154hard/21soft edge이며 core69개 ID·내부 의존·수용 행을 유지했다. `PLAN-NEXT.md`, `STATE.md`, README, core contract/spec/plan, handoff와 subagent protocol이 이 새 진입점을 사용한다. 각 native repo에도 현재 plan/dossier와 root pointer를 배치했다.

개발 기준은 BASS63c9df815a2e7e6b02462c61698128e3140eccf9, REC72ff20db50548eb7b2717eecc57ab0bd220b98fc, REI0fbf72b0accc513b4863496e03662475c4302678이다. BASS development source lock과 Cargo production pins를 구분했다. REC divergent R160 exporter와 REI publication research patches를 이미 통합된 native 기능으로 취급하지 않는다.

사용자의 이번 요청에 따라 기존 외부 REC/REI repo 수정 금지 문구를 범위 내 공동 개발 허용으로 고쳤다. immutable R166 기준은 보존하고 검사기는 정확히 이 한 예외만 허용한다. 기존70 tolerance records,83 validation rows, required families, physics coverage, approximation policy와 production pins는 유지했다. M2/M5/M6 milestone 제목이 YAML의 여러 null key로 분리된 결함도 고쳤다.

## RKTE 이론의 구체적 적용

REC는 물질시계/광자 flux, source-matched atomic capture와 열원, finite-tilt 문턱과 각도 closure, accepted causal history/JVP/restart, mass-adjoint goal error, 비중복 owner swap, H/He·Bianchi 범위 확장의8개 과제를 갖는다. REI는 출판 threshold/IMEX 패치의 native 채택, typed history, 실제 REC initial slice, reaction/spectral ledger, BASS optical receiver, live memory/adjoint, 기존 AX 목표의 범위별 마감7개 과제를 갖는다.

공통 교환은 history → spectral feedback → dynamical feedback의 세 capability로 구분한다. e-fold eta와 conformal time, normal/material proper time, proper density와 species 분모, 초기 epoch와 주파수/각도 수신율을 명시한다. 기존 REC→REI 초기상태만 한 번 소비하는 독립 runtime 소유권은 유지한다. disabled historical HyRec schema의 조성 차이나 활성 상태를 재해석하지 않는다.

수신율 검증에는 같은 광자 수/에너지이지만 다른 이온화·가열률을 만드는 양의 유한 스펙트럼 반례를 사용한다. Case-A ground emission은 전체 recombination 사건의 disjoint allocation으로 보존한다. 에너지 합이0이라는 이유만으로 중복된 balanced reaction을 통과시키지 않는다. 초기 hidden preparation, retarded memory, variable-mass adjoint의 경계항과 범위를 명시한다.

## 구현한 개발 도구

`scripts/tri_repo_plan.py`는 validate/ready/inspect/packet을 제공한다. validate는 통합 DAG와 기존 FBC 보호 항목을 검사한다. ready는 실제 완료 증거와 선행 작업을 읽고 repo당 하나의 쓰기 작업을 고른다. inspect는 실제 Git workspace의 baseline ancestry, HEAD·branch·dirty 상태와 현재 계획 존재를 확인한다. packet은 새 디렉터리에 지시서와 JSON을 만들며 기존 디렉터리를 덮어쓰지 않는다. 실제 agent dispatch는 controller가 수행하고, 도구는 과학 명령을 자동 실행하거나 제품을 자동 수용하지 않는다.

빈 progress의 첫 wave는 **X0.1 / REC.R1 / REI.R1**이다. JOINT.C1과 REC.R3도 독립적으로 준비돼 있다. C1은 reference validator와 공통 fixture까지 완료하고, native parser는 R2/X3.2에서 구현한다. 물리 피드백 반복은 X3.3/C4 안에서 실행하며 개발 DAG에 역방향 edge를 만들지 않는다. C5는 history 경로의 실제 제품 검증·pin 제안, C6는 확장 연구의 지정된 범위를 담당한다.

## 실제 확인한 결과

| 확인 | 결과와 범위 |
|---|---|
| Coordinator unit tests | 14tests exit0; cycle/unknown dependency/owner, 잘못된 completion, protected block, per-repo wave, Git ancestry와 packet overwrite 거절 |
| Actual effective DAG | 90nodes,154hard/21soft; FBC1.3.2 protected comparisons 모두true; science completion0 |
| Exact finite witnesses | SymPy1.14.0 정확산술7 checks 통과; quotient/thermal/stoichiometry/equal-N,U receiver 반례 |
| REC native interface | 실제 frame 단일 시험1pass,7filtered, exit0 |
| REI native interface | 실제 bass_ionization4pass,exit0. 최초 sparse checkout10fixture 누락으로 compile101; 동일 baseline tracked files만 materialize한 후 같은 명령 재실행 |
| Native dossier build | XIV9pages, XV11pages, XVI8pages. XeLaTeX3passes+conversion exit0, overfull/undefined/duplicate/missing glyph/rerun0 |
| PDF assembly | 새28pages, 기존판을 보존한232pages; 모든 page text/render/link/outline/label 검증, 재조립 동일bytes |
| Paragraph logic | Selected joint explanation review0issues; 수학 증명의 대체 근거로 사용하지 않음 |

실제 remote workspace 검사와 최종 source commit은 함께 제공하는 `WORKSPACE_INSPECTION.json` 및 publication receipt에서 확인한다. 최초 환경 실패와 복구는 `native_baselines.json`에 남아 있다. REI의 기존 atomic API deprecation warning은 기존 코드 경고로 보존했으며 이번 계획 수정에 포함하지 않았다.

## 검토에서 바로잡은 부분

한 번의 제한된 독립 검토에서 C1이 자신에게 의존하는 native parser를 기다리는 의미상 교착을 찾았다. C1 완료를 shared reference validator/fixture로 고치고 native 소비는 후속 task에 두었다. 또한 per-He fractions를 먼저 정의한 뒤 일반 abundance 식에 per-H 분모를 쓰는 표기 모호성을 발견해 X_i=n_i/n_H와 per-He 미분식을 분리했다. REC task 표의 열폭 초과8건은 열폭 한 줄만 조정했다.

## 완료로 주장하지 않는 범위

기존 core69개와 새21개 과학 과제 자체를 실행한 것은 아니다. X0.1 전체 Rust/Python-extension/R161 기준선, REC full H/He/all-Bianchi closure, REI AX11–16 전체 수용, 새 spectral/dynamic coupled run과 continuum goal certificate는 각 실제 과제의 증거를 기다린다. REC 원래 PARTIAL_ADVANCE_NOT_ADMITTED와 REI10accepted/17, 새 admission delta0를 유지한다. 위 테스트는 기존 interface와 새 coordination 도구의 범위에 한정한다.

현재 파일은 기존 원본을 보존한 별도 task branch와 draft review 경로로 제공한다. 정상 push/draft PR까지만 수행하며 merge나 production pin 채택은 하지 않는다. dossier와 관련 source·test·receipt를 같이 제공하므로 현재 작업을 바로 이어갈 수 있다.
