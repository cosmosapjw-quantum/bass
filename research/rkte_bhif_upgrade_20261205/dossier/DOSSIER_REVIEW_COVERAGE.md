# BASS dossier 검토 범위 — 2026-12-05

## 회수 범위와 의미

Dropbox `/dossier`의 최초 recursive listing은 `has_more=false`까지 확인한 56개 파일과 6개 폴더였다. 이후 사용자가 올린 `volume_XII.pdf` 1개를 별도 snapshot으로 더해 현재 회수 파일은 **57개, 6,929,926 bytes**다. 15 PDF, 6 TeX, 30 Python, 4 README, 1 Rust, 1 Cargo TOML로 구성된다. 모든 다운로드의 Dropbox content hash를 재계산하여 확인했고, 원본 57개의 SHA-256이 현재도 바뀌지 않았음을 확인했다. 원본별 id/path/size/hash와 문서 21개의 실제 rev/server timestamp는 동반 JSON에 들어 있다.

이 수치는 지정 dossier 폴더의 회수 범위다. 별도로 검색한 `BASS_BACKUPS`와 `BASS_DERIVATION_DOSSIERS_20260912`의 큰 트리는 일부 listing이 미완료이므로 그 전체를 같은 수준으로 읽었다고 표시하지 않는다. 최근 repo/plan 전수조사, 계약 변경 및 implementation acceptance는 별도의 root/code 조사 결과가 authority다. 여기서는 native dossier 본문과 직접 연결된 소스를 다룬다.

`full_body_read`는 가정, 식, 논증, 적용범위, 근거와 최신 연결을 전체 텍스트에서 검토했다는 뜻이다. 그 문서에 들어 있는 모든 논문을 새로 읽거나 모든 수치값을 독립 재계산했다는 뜻은 아니다. PDF duplicate의 title/hash 점검, source 기반 검토, 실제 실행을 각각 다른 상태로 기록했다.

## 이전 I–VII의 전체 본문 검토

| 권 | PDF pages | 검토 내용 | 판정 |
|---|---:|---|---|
| I | 12 | Normal-length geometry, all Bianchi Codazzi strata, physical Gram, exact local feasibility, constraint/source propagation and regular maximum expansion. | 전체 본문 읽기; 원본 유지 |
| II | 15 | Mass-shell/event units, relative-tilt abundances, native spin convention, finite-band fluxes, finite boosts, thermal/recoil domain and entropy assumptions. | 전체 본문 읽기; 원본 유지 |
| III | 29 | Finite-mass E1, continuum/recombination, cascade memory, sudden-quench moments, chemical/thermal accounting, Coulomb finite-window enclosure and positive matrix moments. | 전체 본문 읽기; 원본 유지 |
| IV | 33 | Current and material clock, seventeen-state handoff, absorption reduction, event surfaces, redshift folds, finite-bin errors, nonthermal fronts, stress/work and source-specific column bounds. | 전체 본문 읽기; 원본 유지 |
| V | 7 | Nonorthogonal physical norm, positive propagation and memory, complete collision tangents, adjoint/output residual and uncertainty scope. | 전체 본문 읽기; 원본 유지 |
| VI | 7 | Threshold-regular capture, event versus thermal detailed-balance factors, target motion and bounded tail assumptions. | 전체 본문 읽기; 원본 유지 |
| VII | 9 | Ordered coherency, ray-resolved radiance, transported detector, finite aperture, real positivity versus analytic extension, intensity floor and conditional finite examples. | 전체 본문 읽기; 원본 유지 |

I–VII는 단위, 각 결과의 finite domain, proper-time event measure, physical current, threshold/closure와 empirical uncertainty의 구별이 이미 명시적이다. 이번 읽기에서 새 명백한 수학·물리 모순은 발견되지 않았다. 따라서 초기 증명을 일괄 하향하거나 확인되지 않은 solver 성과를 덧붙이지 않았다. 정상 clock의 H=0 regularity, class-B divergence, native screen convention, finite-band boundary flux, source/temperature/chemical energy accounting, current-preserving event와 stress change, moving surface 및 hard-bin fold를 최신 VIII–XIII 연결의 유지 조건으로 삼는다.

III의 원자 finite-window enclosure와 IV의 finite prescribed-model numerical values는 기존 문서의 주장과 그 제한을 읽었으며 이번 dossier 편집에서 새로 실행하지 않았다. 특히 atomic numerical interval을 empirical total uncertainty 또는 모든 cosmological history에 대한 bound로 승격하지 않았다. 이 두 권의 전수읽기 담당은 `bass_dossier`이며, 도입부 일부만 확인한 별도 담당을 전수검토자로 기록하지 않는다.

## 초기 Integrated의 대응 확인

92-page `BASS_Integrated_Dossier.pdf`의 front matter와 bibliography를 읽고 아홉 장 모두를 대응 I–VII와 비교했다. `compare_integrated.py`는 PDF 좌표로 running header/footer만 제거하고, 장·식 번호 및 citation numbering만 정규화한다. 실제 scientific decimal numbers, 표의 독립 정수와 식의 분모는 보존한다. **9/9 chapter에서 token sequence ratio=1.0, unmatched edit=0**이다. 이는 정의된 정규화 아래의 본문 일치이며 PDF byte identity 주장이 아니다.

| Integrated 장 | 대응 원본 |
|---|---|
| 1 | I §1 |
| 2 | II §1 |
| 3–4 | III §§1–2 |
| 5–6 | IV §§1–2 |
| 7 | V §1 |
| 8 | VI §1 |
| 9 | VII §1 |

재현 자료는 `intake_dropbox/integrated_chapter_comparison.json`, `integrated_unique_review.txt`, `compare_integrated.py`다. 본문 대응 확인과 읽기에서 기존 Integrated에 별도의 고유 수학 내용은 발견되지 않았다.

## VIII–XII native 전수 읽기와 실제 개정

다섯 native는 전체 본문을 읽은 뒤 exact R166 commit `4d27a99516a4efb2f348742b874cd50907856e00`과 Dropbox source의 차이를 확인했다. VIII와 X에는 R166의 후속 Addendum A를 복원했다. IX_R164, XI, XII는 해당 Dropbox native와 byte-identical이다. 원래 IX에서 R164로 가는 diff도 전체 확인했으며 VIII compact quotient correction과 X pointers가 추가된 역사적 관계를 기록했다.

본문, 증명, 초록 및 status table까지 포함한 160개 source-backed 치환을 수행했다. 내용·근거와 pre-typesetting hashes는 `DOSSIER_CHANGELOG.md`, 정확한 old/new는 `DOSSIER_REVISION_MANIFEST.json`에 있다. 최종 조판 변경과 PDF build는 별도 최종 manifest를 따른다. 보존한 결과와 실제 수정한 오류를 섞어 일반적인 신뢰도 하락으로 표현하지 않는다.

원래 XI PDF는 실제 XII다. 새 `volume_XII.pdf`, 원래 XII PDF 및 잘못 이름 붙은 XI PDF의 byte가 모두 동일함을 확인했다. 따라서 XI 내용은 native TeX에서 읽고 개정하며, 올바른 XI PDF를 native에서 재생성한다. 새 사용자 업로드도 immutable raw snapshot으로 보존한다.

## 검사 소스의 범위

네 checks 폴더의 36개 원본을 보존했다. 별도 담당은 네 README와 X–XII final acceptance predicates, XII helper import, XI/H7 rounding 처리, IX diagnostic 출력 및 optional Vigil 분기를 읽었다. 이 범위 이상의 모든 helper/Rust 내부를 독립 전수감사했다고 표시하지 않는다.

현재 replay는 원래 수학식과 tolerance를 유지한 C1–C7, H1–H9, L1–L2/L3/L4/L6 20 scripts 통과와 V1 optional binary 부재 SKIP 1건이다. IX 일곱 diagnostic은 이번 replay에서 미실행이다. L5 script는 회수 source에 없다. `reviewed_checks/REPRODUCE.md`와 실제 `results/run_20261205/CHECK_RESULTS.json`을 따른다. 이 finite-check 수치는 BASS task completion 또는 일반 nonlinear solver 검증 수가 아니다.

교정 사본은 helper import portability 및 failure exit 전파를 수정했다. 값·부호·grid·tolerance는 원래대로 보존했다. H7의 약 -2.4e-15 bracket width를 그대로 기록하므로 float comparison을 interval certification으로 읽지 않는다. 변경된 native 수학과 현재 production consumer의 일치 여부는 각각 명시적인 implementation report/receipt로 연결한다.

## 파일별 machine-readable 기록

`DOSSIER_REVIEW_COVERAGE.json`의 `records`는 57개 원본 각각에 대해 recovery identity, review class, scope, disposition 및 실행 상태가 있으면 그 상태를 기록한다. `full_body_read_and_revised`, `complete_supersession_diff`, `source_based_review`, `byte_identity_and_title_review`, `predicate_and_runtime_review`, `support_artifact_inventory`를 구별한다. 전체 raw 보존과 source coverage를 완료했다고 해서 모든 physical model의 numerical reproduction까지 완료했다고 주장하지 않는다.
