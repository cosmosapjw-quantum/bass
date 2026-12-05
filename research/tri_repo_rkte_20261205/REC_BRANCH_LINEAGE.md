# REC baseline and branch lineage

검사일: 2026-12-05. Remote read-only `git ls-remote --heads origin` 반환 0, remote heads 229개. 그중 `publish`, `publication`, `paper`, `manuscript`, `standalone`을 이름에 포함한 branch는 없었다. 이는 branch-name 관찰이며 모든 commit 내용의 논문성 여부를 판정한 것은 아니다.

| 항목 | exact identity / 상태 | 계획에서의 의미 |
|---|---|---|
| default main | `5a09f3797210284f83a1a1adb0e0092d1ac48475` | 역사적 v0.75 entry; 최신 누적 science baseline으로 대체하지 않음 |
| two-lane | `dde4aeba096b9c57084822703402e9b9a8332d03` | autonomous의 직접 predecessor |
| autonomous | `946199bfb2fbc536779f9a946d721757d87df6eb` | two-lane보다 1 commit ahead/0 behind; native 독립 runtime 누적 |
| thermal two-path | `72ff20db50548eb7b2717eecc57ab0bd220b98fc` | autonomous보다 20 ahead/0 behind; 채택 baseline |
| R160 export donor | `f8edced996c12efa2084ba36af3b7858a038fdee` | parent `b4e5017f0700fab4682c903fec8dae453836f406`; `rec_early_history.rs` 1개 추가 diff; divergent |
| R160 vs autonomous | autonomous 기준 ahead232/behind1 | 300-path API 반환 한도를 넘어 전수 diff라고 주장하지 않음 |
| actual common Git dir | `/home/cosmosapjw/worktrees/rec-rei-optical-consumer-20261101/.git` | root가 이 저장소에 최신 ref fetch; baseline resolve 확인; 검사시 기존 worktree clean |
| candidate user path | `/home/cosmosapjw/rec_bianchi` 없음 | 추정 경로 사용 안 함 |
| standalone local snapshot | `/home/cosmosapjw/rec_standalone_20261201.RZiO88`, non-Git | rust crate snapshot; 독립 branch authority로 취급하지 않음 |
| independent coordinator dir | `/home/cosmosapjw/rec_independent_20261201_coord`, non-Git | upstream/recovery_verify/donor 보관 디렉터리 |
| Dropbox REC | `/home/cosmosapjw/Dropbox/rec_bianchi`, non-Git | 문서 저장 위치; Git authority 아님 |

## 946199bf → 72ff20db의 실제 변화

GitHub compare는 20 ahead / 0 behind, 33개 changed path를 반환했다. 새 누적 과학은 successful-capture thermal moments, fixed-opacity directional/harmonic 비교, threshold counterexample 수리와 281/561 finite graph 비교다. 313-population/314-history autonomous 기반과 원 owner-swap 미해결 상태는 보존된다.

- `docs/CURRENT_STATE.md`
- `research/rec_thermal_twopath_20261202/C5-build.log`
- `research/rec_thermal_twopath_20261202/C6-first.log`
- `research/rec_thermal_twopath_20261202/C6-tests.log`
- `research/rec_thermal_twopath_20261202/C7.json`
- `research/rec_thermal_twopath_20261202/C8.json`
- `research/rec_thermal_twopath_20261202/C9-audit.json`
- `research/rec_thermal_twopath_20261202/C9-red.log`
- `research/rec_thermal_twopath_20261202/C9-tests.log`
- `research/rec_thermal_twopath_20261202/LOOP.md`
- `research/rec_thermal_twopath_20261202/ORIGINAL_DAG_DELTA.json`
- `research/rec_thermal_twopath_20261202/REPRODUCE.md`
- `research/rec_thermal_twopath_20261202/STAGES_THROUGH_C9.tsv`
- `research/rec_thermal_twopath_20261202/analyze.py`
- `research/rec_thermal_twopath_20261202/angles.csv`
- `research/rec_thermal_twopath_20261202/atom_20_128.csv`
- `research/rec_thermal_twopath_20261202/atom_32_128.csv`
- `research/rec_thermal_twopath_20261202/atom_40_128.csv`
- `research/rec_thermal_twopath_20261202/atom_48_128.csv`
- `research/rec_thermal_twopath_20261202/atom_48_192.csv`
- `research/rec_thermal_twopath_20261202/atom_48_64.csv`
- `research/rec_thermal_twopath_20261202/baseline-build.log`
- `research/rec_thermal_twopath_20261202/baseline.csv`
- `research/rec_thermal_twopath_20261202/finite20_561.csv`
- `research/rec_thermal_twopath_20261202/finite20_561.log`
- `research/rec_thermal_twopath_20261202/inputs.sha256`
- `research/rec_thermal_twopath_20261202/interpolation20.csv`
- `research/rec_thermal_twopath_20261202/probe.json`
- `research/rec_thermal_twopath_20261202/probe.py`
- `rust/rec_microphysics/examples/rec_thermal_twopath.rs`
- `rust/rec_microphysics/src/rec_integrated/autonomous/mod.rs`
- `rust/rec_microphysics/src/rec_integrated/autonomous/thermal_twopath.rs`
- `rust/rec_microphysics/tests/thermal_twopath.rs`

## Admission distinction

Latest science baseline, packaging/publication identity, source data identity 및 original DAG admission은 별개다. 새로운 계획은 native 단독 실행 경로를 최신 권위로 채택하지만 R160 donor의 실제 port, historical boundary activation, full owner swap 및 full H/He·all-Bianchi 완료를 승격하지 않는다.

