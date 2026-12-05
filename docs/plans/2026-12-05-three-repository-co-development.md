# BASS–REC–REI 병행 개발계획

2026-12-05 · FBC 1.3.2 · 실행 진입점 `DEVELOPMENT-DAG.json`

**Goal:** BASS의 69개 Full Boltzmann 작업을 유지하면서 REC의 재결합·열진화 및 REI의 재이온화·복사 전달을 각 저장소에서 개발하고, 동일한 물리 교환 규약과 실제 결합 검증으로 연결한다. 계획·이론 편집과 과학 기능의 구현 완료를 구분한다.

**Architecture:** BASS가 공동 DAG와 작업 배치를 소유한다. REC와 REI는 자체 미시물리·이력 진화의 소유권을 유지한다. BASS는 배경과 관측량을 소유하며, 각 native worker의 결과를 소비한다. 기존 core YAML을 import하고 REC 8개, REI 7개, 공동 6개 작업을 결합한다. 총 **90개 작업**이며 기존 69개 ID·내부 hard edge·수용 행은 보존한다.

**Tech Stack:** 각 저장소의 기존 Rust native crates와 Python 개발 도구, LaTeX dossier, CPU 실행, 기존 고정-method VigilODE 경로. 조정 도구는 Python/PyYAML이며 과학 솔버를 대신하지 않는다.

## 1. 기준 문서와 현재 상태

| 저장소 | 기준 커밋 | 현재 과학 상태 |
|---|---|---|
| BASS | `63c9df815a2e7e6b02462c61698128e3140eccf9` | RKTE–BHIF dossier/code 수정이 포함된 R166 후속. FBC는 `HANDOFF_DRAFT_NOT_IMPLEMENTED`; X0.1 전체 기준선도 미완료. |
| REC | `72ff20db50548eb7b2717eecc57ab0bd220b98fc` | native thermal two-path 연구를 포함. 원래 `PR-05C2C1B2B1E1C`는 `PARTIAL_ADVANCE_NOT_ADMITTED`, 추가 수용 0. |
| REI | `0fbf72b0accc513b4863496e03662475c4302678` | 최신 IGM/Lyα publication 계보. 원래 AX00–AX16 중 수용 10개 보존; mode8/IMEX 등의 연구 패치가 모두 native 제품에 반영된 것은 아님. |

선택한 REC 기준에는 divergent R160 exporter `f8edced...`가 들어 있다고 가정하지 않는다. REI sibling `d97dbbbe...`의 연구 결과도 자동 merge하지 않는다. `DEVELOPMENT_SOURCES.json`은 개발 기준이며 BASS Cargo production pin과 별개다.

먼저 `docs/FULL-BOLTZMANN-CONTRACT.md`, `docs/THREE-REPOSITORY-EXCHANGE.md`, 각 native `PLAN-NEXT.md`를 읽는다. REC/REI 작업 원문은 각각 `docs/plans/2026-12-05-rkte-co-development.md`에 있고, BASS의 동기화된 node manifest는 `research/tri_repo_rkte_20261205/{REC,REI,JOINT}_NODES.json`이다.

## 2. Global Constraints

- metric signature, 물리 상수, 기존 rate primitive·허용 오차·수용 상태를 보존한다. 새 과학 임계값을 이 계획에서 발명하지 않는다.
- `eta` 이름으로 시계를 추정하지 않는다. e-fold, conformal, normal/material proper time의 종류·원점·단위를 명시한다. H-divided chart를 turnaround에 쓰지 않는다.
- proper H 기준 전자분율과 element 기준 He fractions를 구분한다. historical disabled boundary와 C2G independent initial donor를 분리한다.
- REC가 REI에 제공하는 기존 initial-only 소유권을 유지한다. BASS가 자체 ionization solver를 중복 구현하지 않는다.
- bolometric/history 입력으로 spectral·dynamic capability를 선언하지 않는다. 반응 수·수신율·수신 상태의 변화를 함께 검사한다.
- 기존 CPU-only, fixed-method 경로, adaptive multipole 및 unsupported/partial 제품의 기존 규칙을 유지한다.
- 한 저장소에는 동시에 하나의 쓰기 작업만 배치한다. 읽기·과학 검토는 별도 가능하다. 각 worker는 정해진 경로만 편집한다.
- scientific controller는 수식·scope·수용 조건을 고정한다. 기계적 코드 구현과 테스트는 충분한 계약을 받은 coding worker가 수행한다. 검토는 필요한 한 번의 제한된 재검토 후 실제 수정/결정으로 끝낸다.
- 원래 dirty checkout은 보존하고 작업 branch에서 수정한다. 정상 push와 draft PR은 허용; merge, protected 수치 변경 및 production pin 채택은 기존 권한을 따른다.

## 3. 첫 병렬 작업과 뒤따르는 갈래

처음에는 과거 결과를 완료로 가져오지 않은 빈 progress로 실행한다. 기본 첫 dispatch wave는 다음과 같다.

| 저장소 | 첫 작업 | 다음에 바로 할 수 있는 독립 작업 |
|---|---|---|
| BASS | X0.1: 기존 전체 Rust/Python-extension/R161 기준선 | JOINT.C1: 공통 schema/fixture. 전체 기준선을 hard prerequisite로 두지 않는다. |
| REC | REC.R1: 현재 provider·R160 exporter의 정확한 계보와 포팅 판단 | REC.R3: 원자 포획·열원 source matching. BASS 전체 완료를 기다리지 않는다. |
| REI | REI.R1: 최신 threshold/IMEX 연구 구현의 native 채택·검증 | REI.R2: 공통 schema 이후 history adapter; R4의 원자·열원 작업은 R1 이후 독립 진행. |

REC.R2/REI.R2는 공통 C1 fixture를 소비하고, X3.2는 양측 adapter와 자신의 원래 X3.1을 기다린다. REI.R3는 REC.R2의 **실제 qualified donor**를 소비하며 REC.R7/R8 완료를 요구하지 않는다. C2는 X3.2와 양측 history/initial-boundary 결과를 결합하고, X3.3은 그 뒤 기존 SCI19 self-consistency를 구현한다.

```mermaid
flowchart TD
  C1["C1: 공통 교환 규약"] --> R2["REC.R2: native adapter"]
  C1 --> I2["REI.R2: native adapter"]
  R2 --> X32["X3.2: BASS history 연결"]
  I2 --> X32
  R2 --> I3["REI.R3: 초기 donor"]
  I2 --> I3
  X32 --> C2["C2: history 결합 검증"]
  I3 --> C2
  C2 --> X33["X3.3: self-consistency"]
```

이 그림은 교환 관련 hard edge만 보인다. 90개 전체 작업·원래 prerequisite·병렬 후보는 machine DAG가 권위다. 기존 X3.3→배경 재계산의 물리 반복은 해당 작업 안에서 실행한다.

## 4. 공동 작업별 구현 계약

### JOINT.C1 — 공통 물리 schema와 fixture

**Depends:** 없음. **Owner:** BASS.

**Files:** `docs/schemas/bass_background_history_v1.json`, `bass_ionization_table_v1.json`, `bass_spectral_feedback_v1.json`; `research/tri_repo_rkte_20261205/fixtures/`.

**Interface:** 명시적 clock/frame/composition/provider/interval을 가진 geometry와 history, capability별 spectral/reaction envelope. 자세한 정의는 `docs/THREE-REPOSITORY-EXCHANGE.md`를 따른다.

**Steps:** 실제 consumer의 단위와 원점 대조 → 최소 positive fixture → 잘못된 clock, He inventory, epoch 및 부족한 spectral 정보의 negative fixture → 공통 reference validator에서 실행. Native parser 소비는 REC.R2/REI.R2/X3.2, 양측 결합은 C2의 완료기준이다. C1은 reference-fixture 검증으로 한정하며 native adapter 완료를 기다리지 않는다.

**Acceptance:** 기존 SCI17/REP2/SW4 의미 보존. 단순 schema 문서 작성은 native 교환 검증이 아니다.

### JOINT.C2 — initial donor와 history 결합

**Depends:** X3.2, REC.R2, REI.R3. **Files:** `_rustcore/src/fullsky/ionization.rs`, `_rustcore/tests/tri_repo_history_exchange.rs`, `results/history/`.

**Steps:** 같은 geometry·inventory fixture로 각 solver 실행 → REC initial donor를 REI에 한 번 전달 → 독립 REI 진화 → BASS의 실제 legacy/new consumer별 opacity·thermal readout → epoch 양쪽의 interpolation/범위 확인.

**Acceptance:** 기존 history knots·소유권·단위를 유지한다. supplied HyRec control과 independent native provider를 구분하고, 누락된 low-z tail을 자동 생성하지 않는다.

### JOINT.C3 — spectral receiver 연결

**Depends:** C2, Q6.1, REC.R4, REI.R4. **Files:** `_rustcore/src/fullsky/spectral_feedback.rs`, `_rustcore/tests/tri_repo_spectral_feedback.rs`, `results/spectral/`.

**Steps:** 주파수/각도 payload → 원래 atomic cross section으로 실제 Γ·가열 적분 → 문턱 remap와 경계 flux → number/energy가 같지만 receiver가 다른 fixture → 해당 native refinement 비교.

**Acceptance:** bolometric 또는 N/U 보존만으로 성공하지 않는다. Case-A ground leg와 기존 recombination event를 중복 집계하지 않는다. L1.6/Q16 온도 이름 결정은 별도 제품 의무로 유지한다.

### JOINT.C4 — 동역학·반응·memory 결합

**Depends:** C3, X3.3, REC.R7, REI.R5. **Files:** `_rustcore/src/fullsky/coupled_microphysics.rs`, `_rustcore/tests/tri_repo_coupled_microphysics.rs`, `results/dynamic/`.

**Steps:** 양쪽 반응 leg와 stress/work를 대응 → accepted history transaction/restart 확인 → 실제 coupled residual의 JVP 비교 → 동일 입력의 유한 반복 → SCI19 및 각 native 수용 조건으로 판정.

**Acceptance:** prescribed bath를 closed Einstein source로 승격하지 않는다. 시간 이력·초기 hidden state·source ownership을 유지한다. full goal certificate가 forward owner-swap의 무조건 선행조건은 아니다.

### JOINT.C5 — history 제품과 pin proposal

**Depends:** C2, X3.3. **Files:** `_rustcore/Cargo.toml`, `_rustcore/Cargo.lock`의 **검토 가능한 제안**, `results/pin_proposal/`.

**Steps:** 실제 history-coupled product 검증 → 호환 provider commit 지정 → 기존 기준으로 비교 → 별도 production pin 채택 판단. 이번 계획 개편에서 pin은 바뀌지 않는다.

**Acceptance:** history-only 결과의 범위를 표시하고 spectral/dynamic 미완료를 유지한다. X11.1은 C5를 소비한다. 이 추가 hard dependency는 기존 계약상 요구된 ionization self-consistency를 공동 release 경로에 명시하는 것이며 허용 오차나 제품 범위를 줄이지 않는다.

### JOINT.C6 — 확장 연구의 범위별 마감

**Depends:** C4, REC.R8, REI.R6, REI.R7. **Files:** `docs/dossier/Dossier_XVI_Three_Repository_Development.tex`, `results/extended_scope/`.

**Acceptance:** 지정된 H/He·tilt·Bianchi·주파수·epoch·관측량에 대해서만 증거를 연결한다. 유한 mass-adjoint identity와 연속계 오차 보증을 구분한다. 이 연구 갈래는 앞선 history-only C5와 무관한 core 작업을 막지 않는다.

## 5. 실제 조정 명령

저장소 루트에서:

```bash
python scripts/tri_repo_plan.py validate
python scripts/tri_repo_plan.py ready
python scripts/tri_repo_plan.py inspect \
  --workspace bass=/home/cosmosapjw/worktrees/bass-rkte-co-development-20261205 \
  --workspace rec_bianchi=/home/cosmosapjw/worktrees/rec-rkte-co-development-20261205 \
  --workspace rei_bianchi=/home/cosmosapjw/worktrees/rei-rkte-co-development-20261205
python scripts/tri_repo_plan.py packet X0.1 --output-dir /tmp/bass-X0.1-task
python scripts/tri_repo_plan.py packet REC.R1 --output-dir /tmp/rec-R1-task
python scripts/tri_repo_plan.py packet REI.R1 --output-dir /tmp/rei-R1-task
```

`packet`은 새 디렉터리에 검토 가능한 작업지시서와 JSON을 작성한다. 실제 native agent를 생성하는 기능은 controller가 수행한다. `ready`는 의존성이 만족된 후보와 repo당 하나의 wave를 반환한다. 완료는 실제 commit·evidence·수용 확인을 가진 progress로만 입력한다. partial/blocked/failed가 complete로 바뀌지 않으며, 한 repo의 실패가 독립 노드까지 중단시키지 않는다.

새 과학 테스트 target은 각 node의 command에 `proposed_after_implementation`으로 표시했다. 지금 존재하지 않는 target을 실행했다고 보고하지 않는다. 현재 수정의 실행 결과는 `research/tri_repo_rkte_20261205/IMPLEMENTATION_REPORT.md`를 따른다.

## 6. 변경·실패·마감 규칙

worker는 task ID, 기준 commit, 바뀐 파일, 실제 명령/exit 및 결과 범위를 반환한다. 실패는 이론, 수치, 구현, 환경/입력 부재로 나누고 원래 로그를 보존한다. 작은 환경 누락을 복구해 재실행하면 첫 실패와 회복을 함께 남긴다. 과학 증거가 없는 계획/문서 통과는 coverage 변경 사유가 아니다.

정상 task branch push와 draft PR까지 진행한다. 생산 pin, merge 및 protected 수치 변경은 기존 계약을 따른다. 이번 사용자 요청은 REC·REI의 **범위 내 개발**을 명시적으로 허용하므로 외부 repo라는 이유만으로 중단하지 않는다.
