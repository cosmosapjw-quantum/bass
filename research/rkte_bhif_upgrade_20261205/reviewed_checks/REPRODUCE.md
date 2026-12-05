# Dossier IX–XII 계산 사본: 교정과 현재 재현

검토일은 2026-12-05 (Asia/Seoul)이다. 이 묶음은 Dropbox에서 복구한 검사 디렉터리 네 개의 36개 원본 파일을 복사하여 만든 실행 가능한 사본이다. 배포본의 `original_checks/`에도 원래 검사 파일 36개를 동봉했다. `ORIGINAL_MANIFEST.json`에 원본별 byte 수와 SHA-256을 기록했다. 원본 소스의 byte는 변경하지 않았다.

## 변경 내용

`Dossier_XII_checks/r166_common.py`의 원래 import는 별도 연구 checkout의 상대 경로만 가정했다. 복구된 Dropbox 배치에서 `import r166_common`은 `ModuleNotFoundError: No module named 'r165_common'`과 exit 1로 실패했다. 교정본은 묶음 내부의 형제 디렉터리 `Dossier_XI_checks`를 먼저 확인하고, 원래 연구 checkout 경로도 명시적인 두 번째 후보로 유지한다. 둘 다 없으면 원인을 드러내는 `ImportError`를 낸다. caller의 작업 디렉터리에 의존하지 않는다.

X의 C1–C7, XI의 H1–H9, XII의 L1–L2/L3/L4/L6/V1에 해당하는 21개 script는 최종 predicate가 거짓이어도 `FAIL`을 출력한 뒤 exit 0으로 끝날 수 있었다. 각 원래 최종 판정 바로 뒤에 같은 predicate에 대한 `SystemExit(1)`을 추가했다. 기존 식, 초기조건, grid, 계산 범위, reference 값과 tolerance는 변경하지 않았다. `REPAIR_MANIFEST.json`과 `CHECK_REPAIRS.patch`에서 22개 소스 변경을 확인할 수 있다.

IX의 7개 script는 잔차·추정 계수를 출력하는 관측형 진단이다. 임의의 새 허용오차나 PASS 판정을 추가하지 않았고, 이번 재실행의 PASS 수에 포함하지 않았다. 각 디렉터리의 원 README는 과거 실행 기록과 규약을 보존한 문서이며, 이번 실행 상태는 `results/run_20261205/CHECK_RESULTS.json`을 따른다.

## 실행

이 디렉터리의 부모 경로가 바뀌어도 일반 검사는 다음처럼 실행할 수 있다. `--output`은 아직 존재하지 않는 경로를 지정한다. 기존 실행 로그를 덮어쓰지 않는다.

```bash
python run_checks.py --workers 2 --output results/replay_01
```

runner는 원 README의 개별 Python script를 해당 디렉터리에서 subprocess로 실행한다. 하나의 script가 실패하거나 timeout이 발생하면 최종 runner도 실패한다. `PASS` 문자열만 있는 경우라도 exit code와 marker의 일치를 함께 확인한다. V1의 명시적인 `SKIP`은 별도 상태로 기록하며 PASS로 세지 않는다. 기본 timeout은 script당 900초다. BLAS/OpenMP thread는 1로 제한하고 두 script까지 병렬 실행한다. 원래의 Python package를 선택하는 데 caller의 `PYTHONPATH`가 끼어들지 않도록 제거한다.

한 권만 실행하거나 IX 관측 진단을 선택할 수 있다.

```bash
python run_checks.py --groups XI --workers 1 --output results/replay_xi
python run_checks.py --groups X XI XII --include-ix-diagnostics --output results/replay_with_ix
```

IX script는 명시적인 numerical acceptance predicate가 없으므로 실행 성공 시에도 `OBSERVED_DIAGNOSTIC`로만 기록한다. 이 옵션은 이번 기록에서 실행하지 않았다. L5는 복구된 XII에서 계획된 미실행 항목이며 실행 script가 없다.

## 현재 실행 결과

현재 실행은 2026-12-05 08:54:46–08:56:22 KST에 수행했다. Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0, mpmath 1.3.0이다. Linux x86_64 환경과 실제 argv·cwd·input hash·log hash는 machine-readable 결과에 기록했다.

| 구분 | 이번 실행 상태 | 의미 |
|---|---|---|
| C1–C7 | 7 scripts `NUMERIC_CHECK_PASS` | 원래 유한 계산 predicate 만족 |
| H1–H9 | 9 scripts `NUMERIC_CHECK_PASS` | 원래 유한 계산 predicate 만족 |
| L1–L2, L3, L4, L6 | 4 scripts `NUMERIC_CHECK_PASS` | L1–L2는 하나의 script |
| V1 | `SKIP_MISSING_OPTIONAL_BINARY` | `/tmp/r166_vigil_target/release/r166_vigil_twin` 부재; 실행 검증 아님 |
| IX 진단 7개 | 이번에 미실행 | 원본·과거 기록만 보존 |
| L5 | 실행 script 없음 | 계획 항목 유지 |

총 20개 script가 원래 assertion으로 통과했고, 1개 optional script를 건너뛰었다. 이 개수는 논문 정리 수, 전체 BASS task 완료 수 또는 새로운 original DAG admission 수가 아니다.

## 실패 전달 대조

`check_failure_exit.py`는 원본과 교정본 H4를 각각 전체 실행한다. disposable in-memory 사본의 기존 누적 `ok = True` 초기화만 `False`로 바꾸고, 나머지 수치 계산과 tolerance는 유지한다. 실제 원본 파일과 교정본 파일은 수정하지 않는다.

```bash
python check_failure_exit.py
```

이 재현은 동봉된 `original_checks/`를 사용하므로 외부 조사 경로가 필요 없다. 기본 실행은 `results/failure_exit_replay_<UTC timestamp>/`에 새 기록을 남긴다. 고정한 새 위치가 필요하면 `python check_failure_exit.py --output results/failure_control_02`처럼 지정한다. 절대 경로도 허용하며 기존 디렉터리는 덮어쓰지 않는다. 현재 결과는 원본 `H4 FAIL`, exit 0과 교정본 `H4 FAIL`, exit 1이다. `results/failure_exit_control/RESULTS.json`에 원본·교정본·임시 변형 hash와 output hash를 저장했다. 이 강제 실패는 물리 계산 실패의 관측값이 아니라 종료코드 결함을 판별하는 대조다.

## 검산의 범위

- H1의 Class B twisted harmonic residual은 약 `5.5e-11`–`2.0e-10`이고 untwisted negative control은 `1.3`–`1.8`이다. 실제 선택된 frame과 함수의 측도/부호 검산이다.
- H5는 선택한 principal/discrete density를 넣은 heat coefficient 및 quadrature 안정성 검산이다. density의 문헌 정리 전체를 수치적으로 증명한 것은 아니다.
- H7(c)의 마지막 floating trace bracket width는 다시 `-2.4e-15`로 출력됐다. 기존 tolerance를 포함한 predicate는 통과하지만 이 계산은 outward rounding을 사용하는 rigorous interval certificate가 아니다. 코드의 eigenvalue clipping 및 reference eigensolver roundoff도 그대로 보존했다.
- H8의 finite search와 성공한 Newton 근은 전체 복소영역의 모든 근을 나열하지 않는다. 원래의 탈출 시작점 처리를 바꾸지 않았다.
- L1–L2의 untilted rays/hierarchy 차이는 `1.6e-12`, adjoint/hierarchy는 `2.1e-13`이다. 별도 우주 source를 `l<=2`로 자른 대조는 `1.5e-1`의 오차를 남겼다. tilted rays/hierarchy는 `3.0e-11`이다.
- L4의 anisotropic IX, `eta=1.2`, rank-2 source에서 H/Q 차이는 `2.5e-9`로 원래 `1e-8` 기준 안에 있다. isotropic termination을 anisotropic geometry로 옮기면 안 된다는 high-rank 내용도 기록돼 있다.
- L6는 원래 평균을 제거한 온도 혼합 fixture를 검산했다. 일반 mean에 대한 재정의나 비선형 full frequency-dependent Boltzmann solver 검증으로 확대하지 않는다.

이 실행은 float64 유한 계산의 현재 재현이며, continuum completeness, unbounded operator domain, 모든 global quotient, 일반 시간 의존 basis, 전체 collision Ward identity, 관측 CMB inference, 또는 BASS 실행 코드의 일반 인증을 추가하지 않는다. 수학 식의 가정 수정은 별도의 revised dossier에 기록한다.

## 읽은 문맥과 남은 항목

이번 실행 교정에서 네 권의 check README, X–XII의 모든 최종 acceptance predicate, XII helper import, XI/H7의 roundoff 처리, IX script의 출력 방식, XII optional VigilODE 분기를 읽었다. 원본 import 실패, 교정 import 성공, 전체 선택 검사 실행, 종료코드 negative control 및 원본 SHA 보존을 확인했다. 추가 자동 연구 캠페인이나 task admission 변경은 수행하지 않았다.

VigilODE binary가 확보되면 같은 V1 script에 `R166_VIGIL_BIN`을 지정하여 재현할 수 있다. 이 묶음은 해당 binary를 새로 빌드하거나 provenance가 없는 executable로 대체하지 않았다. BASS 최신 R166 code/contract review는 별도 담당 결과와 연결한다.

## 배포본에서 실패 종료코드 대조 재실행

`python check_failure_exit.py`는 동봉된 `original_checks/`와 현재 사본을 비교하며, 매번 UTC timestamp를 붙인 새 디렉터리를 사용한다. 이전 배포 snapshot의 고정 `results/failure_exit_replay/`는 이미 보존된 결과와 충돌해 실행 전에 실패했다. 이 하니스 경로 결함의 실제 RED와 반복 실행 후 GREEN은 `../verification/FAILURE_REPLAY_PORTABILITY_*.json`에 보존했다. 수치식·허용오차·판정과 기존 결과 byte는 바꾸지 않았다. 저장소에서 현재 유지보수하는 검사 소스는 각 R163–R166의 `theory/checks/`이며, 이 사본은 이번 실행과 독립 배포를 위한 고정 snapshot이다. 배포 시 두 사본의 변경 소스 hash를 대조했다.
