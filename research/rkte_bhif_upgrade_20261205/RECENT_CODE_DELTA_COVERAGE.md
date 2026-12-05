# R166 최근 코드 변경 조사 범위 부록

작성일: 2026-12-05 (Asia/Seoul). 게시 직전의 별도 source-inspection 부록이다. 새 계산·시험·원격 mutation을 수행하지 않았고 기존 보고서·그림·source ZIP을 수정하지 않았다.

## 1. 기준과 결론

기준 `1092dd41bee48553cad94c64752ec84510706bfe`에서 R166 `4d27a99516a4efb2f348742b874cd50907856e00`까지 31 commits ahead / 0 behind이며 merge base는 기준과 같다. Compare의 **123/123 경로**를 분류했다. Native code/example 12개 중 11개 changed hunks를 새로 읽었고 LOS 1개는 기존 검토를 참조했다. **이 제한된 source review에서 새 차단 결함은 발견하지 않았다.**

실제 solver 변화는 IMEX core, opt-in Q Mode A API, background와 perturbation mode 기본 IMEX 경로다. 최근 회귀시험 10개가 기존 baseline/final 로그에 모두 `... ok`다. 기본 ARK324와 초지평선 시험의 ARS222, curved Q remap 분할과 background 저장격자 보간의 제한을 구분한다.

**123개 경로의 분류 완료는 모든 본문·수식의 독립 검증 완료가 아니다.** 이미 검토한 계약·계획·dossier·LOS를 재감사하지 않았다. 새로 읽은 경로와 분류만 한 경로를 아래에 구분했다.

## 2. 분류 합계

| 분류 | 경로 수 | 이번 처리 |
|---|---:|---|
| Rust example/probe | 5 | 정확한 source와 전체 changed hunks 읽음 |
| Rust production | 4 | 정확한 source와 전체 changed hunks 읽음 |
| Rust module export | 1 | 정확한 source와 전체 changed hunks 읽음 |
| Rust test-only | 1 | 정확한 source와 전체 changed hunks 읽음 |
| 기존 LOS | 1 | 기존 검토 참조, 반복 없음 |
| 계약·계획·spec | 4 | inventory 분류; 별도 기존 review와 구별 |
| Research 문서·상태·handoff | 47 | inventory 분류; 별도 기존 review와 구별 |
| 보존 수치·log·figure | 19 | inventory 분류; 별도 기존 review와 구별 |
| Python check/oracle/support | 33 | inventory 분류; 별도 기존 review와 구별 |
| Native dossier TeX | 5 | inventory 분류; 별도 기존 review와 구별 |
| Vigil source/manifest | 3 | inventory 분류; 별도 기존 review와 구별 |

일부 마지막 R166 text 경로의 GitHub line statistics가 0이다. 이를 empty file의 증거로 사용하지 않았고 JSON에 원 metadata를 보존했다.

## 3. Production 변경과 영향

### IMEX core와 Q

`ode/imex.rs` 전체 445줄은 ARK3(2)4L[2]SA, ARS222, ARS443와 embedded/step-doubling 추정 및 adaptive controller를 도입한다. finite 검사, implicit solve, rejection 예산과 accepted-step projection hook을 둔다. Projection 기본값은 no-op이고 물리적 사용 여부는 caller가 정한다. 유한 fixture의 order/안정성을 일반 stiff-order 증명이나 interval error 인증으로 확대하지 않는다.

`QState::evolve_imex`는 rest-electron Mode A용 opt-in API로 기존 Q 기본 진입점의 전면 교체가 아니다. Positive scaled brightness와 finite low-rank Thomson/Gram solve를 쓰고 성공한 cloned state를 반영한다. Mode B 및 moving-baryon 입력은 지원 밖이다. **Curved residual remap은 IMEX 전후 두 half-segment 분할과 유한 remap orders (6,6,2)로 남아 있다.** 일반 곡률의 unsplit·무근사 solver가 완성됐다는 뜻이 아니다.

### Background

`Collisions`를 추가하며 기본값은 `imex=Some((1e-8,1e-12)), polarized=true`다. `None`은 legacy Strang이다. Stage-time rate/H, harmonic Thomson generator/resolvent, polarized T2/E2 block과 optional unpolarized rates를 사용하며 accepted step에서 Gauss projection을 한다. Native eta는 e-fold 좌표이고 storage·gas-temperature·conformal-time 외부 갱신은 남는다.

H/Q 비교는 지정한 BI와 diagonal VII0 fixture의 증거다. VII0 refinement는 L, Q 방향격자와 segment 크기를 동시에 변경하므로 개선을 angular truncation 감소 하나로 귀속하거나 모든 Bianchi geometry의 검증으로 일반화하지 않는다.

### Perturbation mode

기본값은 `imex=Some((1e-5,1e-10))`, `Ark324`다. `Ars222`, group floors, step counters와 custom-state `evolve_from`를 추가했다. Rest-electron polarized Thomson과 photon-dipole/baryon drag는 implicit block이고 gravity·streaming·anisotropic-background 항은 explicit이다. Stage background는 저장점 사이 선형 보간이며 `dmax`가 IMEX step을 제한하고 `cfl`은 legacy 경로에 적용된다.

`project_constraints`의 문서상 의미는 generated initial data 투영이다. `initial_state`에서 적용되며 양 integrator가 매 step 투영을 약속하는 옵션이 아니다. Supplied `s0`를 보존하는 `evolve_from`를 새 투영 누락 결함으로 판정하지 않았다.

**초지평선 범위:** `mode.rs` 1137–1156 시험은 `Ars222`를 명시한다. 인접 주석은 작은 photon dipole/baryon velocity 성분에서 ARK 상대 momentum residual 약 `2.5e-2`가 error norm에 드러나지 않았다고 기록한다. 이것은 **기존 source comment에서 읽은 기록이며 이번 재현 수치가 아니다.** 해당 PASS는 기본 ARK324의 같은 상대 제약 정확도를 인증하지 않는다. Tighter IMEX tolerance도 저장격자 보간 오차를 제거하지 않는다.

### Algebra와 예제

`algebra.rs`는 production 식을 바꾸지 않고 finite SU(2) asymmetric-top trace/variance regression만 추가한다. Global curved-harmonic solver나 E7 해결을 뜻하지 않는다. `ode/mod.rs`는 export 한 줄이다.

새 `bianchi_mean_sky.rs` 100줄은 11개 homogeneous fixture의 observer harmonic을 읽어 240×120 map과 summary를 쓴다. Ionization 입력이 없으면 toy smooth recombination을 쓴다. 보존 map을 이번 실행 산출물로 간주하지 않았다. 다른 네 예제는 `collisions: Default::default()`를 공급하여 새 background default를 상속한다. 기존 gate가 이 다섯 중 build/run한 것은 `spin_endpoint`뿐이다.

## 4. 기존 실행 로그와 source 대응

신규 시험 실행은 0회다. 아래 10개 이름은 baseline/final 두 로그에 모두 `... ok`로 존재한다.

| 시험 | 기존 실행 fixture | 제한 |
|---|---|---|
| `kinetic::qevolve::tests::imex_mode_a_reproduces_chapman_enskog_where_strang_fails` | Mode A photon-only axisymmetric BI, shear .02, grid12x24, nu0=1e4 and1e2; CE tolerance1e-4 and stored Legendre -0.3469734 tolerance1e-5. | Rest electrons only; stored Python oracle not freshly rerun. |
| `ode::imex::tests::imex_pairs_reach_their_classical_order` | 2D nonlinear self-convergence n20/40/80/160, orders3/2/3 within.2, embedded2 within.25. | Fixture convergence, not a universal stiff-order proof. |
| `ode::imex::tests::imex_slow_rate_is_exact_for_every_stiffness` | Finite stiffness samples 1e-2,1,1e2,1e4,1e6,1e8; slow-rate tolerance1e-5, fast stability. | The test name exceeds the finite-sample assertion; no every-parameter exactness claim. |
| `ode::imex::tests::error_control_tracks_tolerance_in_a_stiff_problem` | Prothero-Robinson lambda=-1e6, rtol1e-4/1e-6/1e-8, ARK324 and ARS222, true error<100rtol. | Specific stiff fixture; no validated interval error. |
| `perturb::background::tests::imex_background_reproduces_chapman_enskog` | Polarized photon-only BI, L8, shear.02; nu0=1e4 CE within1e-4, nu0=1e2 vs stored -0.4227823 within2e-6. | Stored reference, not a fresh independent Python replay. |
| `perturb::background::tests::hierarchy_and_full_boltzmann_agree_on_homogeneous_backgrounds` | Bounded BI and diagonal VII0 H/Q fixtures; collisionless and weak/strong collisions. | VII0 refines L, Q grid and segment together; no isolated angular-error attribution or all-Bianchi certificate. |
| `perturb::algebra::tests::bianchi_ix_laplacian_is_an_asymmetric_top_with_second_order_flat_defect` | Finite SU(2) blocks 2j=2,5,14,40, two anisotropies; trace mean1e-12, variance correction1e-10. | Test-only change; finite traces do not implement global curved harmonics or resolve E7. |
| `perturb::mode::tests::flrw_superhorizon_curvature_is_conserved_and_constraints_hold` | Explicit Ars222, L6, k=1e-6 and.02/Mpc; sampled constraints<1e-3, small-k curvature1e-4. | Does not certify default Ark324; source comment reports ~2.5e-2 momentum residual, not reproduced here. |
| `perturb::mode::tests::kappa_zero_mode_is_the_homogeneous_shear_response` | BI finite differences +/-1e-3 diag(1,1,-2), L8, eta4/7.5/10; shear/neutrino2e-5, photons1e-3. | Custom initial data, projection/closure off; stored-background interpolation limits photons. |
| `perturb::mode::tests::imex_mode_converges_where_strang_misses_the_acoustic_source` | FLRW L8 k=.05/Mpc, rtol1e-5 vs1e-7; source1e-3, CDM1e-5, legacy source discrepancy>.1. | Tolerance refinement of this fixture; no fresh CAMB spectrum replay. |

R166 baseline native library는 **233 passed / 0 failed / 12 ignored**, 최종 native library는 **234 passed / 0 failed / 12 ignored**다. 증가한 1개는 앞서 추가한 LOS adapter 시험이다. Named integration/example test를 포함한 기존 최종 gate 합은 248 passed다.

기존 환경은 cosmosapjw, Linux 7.0.0-44-generic x86_64, rustc 1.99.0 (b940084d7, 2026-09-28), cargo 1.99.0 (5f94df478, 2026-08-27), `--offline --locked --release`, Cargo jobs4 / Rust test threads2 / Rayon2 / OpenBLAS1이다. 최종 compiler warning은 0개였다.

12개의 기존 `#[ignore] debug_*` probe는 실행하지 않았다. Superhorizon components/momentum, drag, IMEX debug, CAMB transfer 비교 등이 포함된다. 전체 Python pytest·새 Python extension differential, 모든 Rust integration target, external Vigil replay, 모든 예제와 archive 재생성도 이 native gate에서 실행하지 않았다. 별도 dossier Python receipt를 native PASS 범위로 합쳐 말하지 않는다.

## 5. Source-inspection identity receipt

고정 revision의 읽기 전용 `git show`/`git diff --unified=6`로 full head text를 확보했다. 다음 11파일의 모든 changed hunk와 표시된 context를 읽었다. 새 파일 두 개는 full body를 읽었고, 나머지 unchanged full body까지 읽었다고 주장하지 않는다. JSON은 diff hash/hunks와 mode 추가 context 범위도 보존한다.

| 경로 | 정확한 R166 Git blob | 본문 줄 수 |
|---|---|---:|
| `_rustcore/src/kinetic/qevolve.rs` | `a1ae2c0af0262a511ba3dc2ac1275a6469fc915a` | 1289 |
| `_rustcore/src/ode/imex.rs` | `89838eadae7701ab47bd8b8affb124fa52fcd14c` | 445 |
| `_rustcore/src/ode/mod.rs` | `f4907e5db9646d1aa34d306daa2b350e26e558e8` | 4 |
| `_rustcore/src/perturb/algebra.rs` | `319db4f110586f74c3df25dddacf1e81ec3c3836` | 468 |
| `_rustcore/src/perturb/background.rs` | `7c6e89f398b1176299064f2403ee433631ca5d43` | 1200 |
| `_rustcore/src/perturb/mode.rs` | `77394cf236f19ba926bf60442002f9be0ca4b080` | 1512 |
| `_rustcore/examples/bianchi_mean_sky.rs` | `eacb54f35f6a306eb03c4f67f25f0fb508ba7230` | 100 |
| `_rustcore/examples/gauge_probe.rs` | `ad2d0c9bc9687fe582aa524fd86476667f9ad013` | 100 |
| `_rustcore/examples/perturbed_sky.rs` | `832ea5e7e830da820b217e6c17dd52c9565a1b07` | 269 |
| `_rustcore/examples/receiver_probe.rs` | `153b2b386695ef55f6880f6a4e1459e95a44c739` | 187 |
| `_rustcore/examples/spin_endpoint.rs` | `62d2dc3f3e90ed68ad87ce07d8aefbd2de002827` | 199 |

Capture payload SHA256: `1e5a31ce14669363a2853732cb827561dfe8b80df02beddce1451a80e094cc3f`. Compare SHA256: `6150d0dd64a27fd83a05cde1ca05957bb34daefb12e7866331292fc799db0734`. Captured source의 Git blob와 SHA256은 모두 identity receipt와 일치한다. Byte identity는 모든 수식의 의미론적 검증과 다르다.

기존 LOS·계약/계획 identity는 `intake_r166/RAW_SOURCE_MANIFEST.json`, 기존 code gate는 `intake_code/IMPLEMENTATION_REPORT.md`, dossier 별도 coverage는 `revised_dossier/DOSSIER_REVIEW_COVERAGE.json`을 참조한다. 그 결과를 이 부록의 새 실행으로 표시하지 않았다.

## 6. 전체 경로 목록

`읽음`은 이번 changed-hunk inspection, `기존 LOS`는 기존 검토 참조, `분류`는 이번 inventory classification만 뜻한다. 다른 팀의 기존 본문 review를 반복하거나 그 범위를 새로 주장하지 않는다.

| # | 경로 | 분류 | 이번 처리 |
|---:|---|---|---|
| 1 | `_rustcore/examples/bianchi_mean_sky.rs` | Rust example/probe | 읽음 |
| 2 | `_rustcore/examples/gauge_probe.rs` | Rust example/probe | 읽음 |
| 3 | `_rustcore/examples/perturbed_sky.rs` | Rust example/probe | 읽음 |
| 4 | `_rustcore/examples/receiver_probe.rs` | Rust example/probe | 읽음 |
| 5 | `_rustcore/examples/spin_endpoint.rs` | Rust example/probe | 읽음 |
| 6 | `_rustcore/src/kinetic/qevolve.rs` | Rust production | 읽음 |
| 7 | `_rustcore/src/ode/imex.rs` | Rust production | 읽음 |
| 8 | `_rustcore/src/ode/mod.rs` | Rust module export | 읽음 |
| 9 | `_rustcore/src/perturb/algebra.rs` | Rust test-only | 읽음 |
| 10 | `_rustcore/src/perturb/background.rs` | Rust production | 읽음 |
| 11 | `_rustcore/src/perturb/los.rs` | 기존 LOS | 기존 LOS |
| 12 | `_rustcore/src/perturb/mode.rs` | Rust production | 읽음 |
| 13 | `docs/FULL-BOLTZMANN-CONTRACT.md` | 계약·계획·spec | 분류 |
| 14 | `docs/full-boltzmann-contract.json` | 계약·계획·spec | 분류 |
| 15 | `docs/superpowers/plans/2026-12-02-full-boltzmann-completion.md` | 계약·계획·spec | 분류 |
| 16 | `docs/superpowers/specs/2026-12-02-full-boltzmann-completion-design.md` | 계약·계획·spec | 분류 |
| 17 | `research/r161_cloud_approxfree_dual/CODING.md` | Research 문서·상태·handoff | 분류 |
| 18 | `research/r161_cloud_approxfree_dual/LOCAL_AGENT_HANDOFF.md` | Research 문서·상태·handoff | 분류 |
| 19 | `research/r161_cloud_approxfree_dual/README_KO.md` | Research 문서·상태·handoff | 분류 |
| 20 | `research/r161_cloud_approxfree_dual/RESULTS/V8_IMEX_VS_CAMB.json` | 보존 수치·log·figure | 분류 |
| 21 | `research/r161_cloud_approxfree_dual/RESULTS/mean_sky/FLRW.tsv` | 보존 수치·log·figure | 분류 |
| 22 | `research/r161_cloud_approxfree_dual/RESULTS/mean_sky/I.tsv` | 보존 수치·log·figure | 분류 |
| 23 | `research/r161_cloud_approxfree_dual/RESULTS/mean_sky/II.tsv` | 보존 수치·log·figure | 분류 |
| 24 | `research/r161_cloud_approxfree_dual/RESULTS/mean_sky/IV.tsv` | 보존 수치·log·figure | 분류 |
| 25 | `research/r161_cloud_approxfree_dual/RESULTS/mean_sky/IX.tsv` | 보존 수치·log·figure | 분류 |
| 26 | `research/r161_cloud_approxfree_dual/RESULTS/mean_sky/V.tsv` | 보존 수치·log·figure | 분류 |
| 27 | `research/r161_cloud_approxfree_dual/RESULTS/mean_sky/VI0.tsv` | 보존 수치·log·figure | 분류 |
| 28 | `research/r161_cloud_approxfree_dual/RESULTS/mean_sky/VII0.tsv` | 보존 수치·log·figure | 분류 |
| 29 | `research/r161_cloud_approxfree_dual/RESULTS/mean_sky/VIII.tsv` | 보존 수치·log·figure | 분류 |
| 30 | `research/r161_cloud_approxfree_dual/RESULTS/mean_sky/VIIh.tsv` | 보존 수치·log·figure | 분류 |
| 31 | `research/r161_cloud_approxfree_dual/RESULTS/mean_sky/VIh.tsv` | 보존 수치·log·figure | 분류 |
| 32 | `research/r161_cloud_approxfree_dual/RESULTS/mean_sky/mollweide_types.png` | 보존 수치·log·figure | 분류 |
| 33 | `research/r161_cloud_approxfree_dual/RESULTS/mean_sky/summary.tsv` | 보존 수치·log·figure | 분류 |
| 34 | `research/r161_cloud_approxfree_dual/RESULTS/p1_reference.json` | 보존 수치·log·figure | 분류 |
| 35 | `research/r161_cloud_approxfree_dual/RESULTS/t6_schemes.json` | 보존 수치·log·figure | 분류 |
| 36 | `research/r161_cloud_approxfree_dual/RESULTS/t6_schemes.log` | 보존 수치·log·figure | 분류 |
| 37 | `research/r161_cloud_approxfree_dual/RESULTS/v8_imex.log` | 보존 수치·log·figure | 분류 |
| 38 | `research/r161_cloud_approxfree_dual/STATE.md` | Research 문서·상태·handoff | 분류 |
| 39 | `research/r161_cloud_approxfree_dual/THEORY.md` | Research 문서·상태·handoff | 분류 |
| 40 | `research/r161_cloud_approxfree_dual/scripts/p1_reference.py` | Python check/oracle/support | 분류 |
| 41 | `research/r162_full_boltzmann_completion/CODE_TASK.md` | Research 문서·상태·handoff | 분류 |
| 42 | `research/r162_full_boltzmann_completion/DAG.md` | Research 문서·상태·handoff | 분류 |
| 43 | `research/r162_full_boltzmann_completion/DAG.yaml` | Research 문서·상태·handoff | 분류 |
| 44 | `research/r162_full_boltzmann_completion/HANDOFF_PROMPT.md` | Research 문서·상태·handoff | 분류 |
| 45 | `research/r162_full_boltzmann_completion/QUESTIONS.md` | Research 문서·상태·handoff | 분류 |
| 46 | `research/r162_full_boltzmann_completion/README.md` | Research 문서·상태·handoff | 분류 |
| 47 | `research/r162_full_boltzmann_completion/README_KO.md` | Research 문서·상태·handoff | 분류 |
| 48 | `research/r162_full_boltzmann_completion/SUBAGENT_PROTOCOL.md` | Research 문서·상태·handoff | 분류 |
| 49 | `research/r162_full_boltzmann_completion/VALIDATION_MATRIX.md` | Research 문서·상태·handoff | 분류 |
| 50 | `research/r162_full_boltzmann_completion/theory/checks/check_boost.py` | Python check/oracle/support | 분류 |
| 51 | `research/r162_full_boltzmann_completion/theory/checks/check_tilt.py` | Python check/oracle/support | 분류 |
| 52 | `research/r162_full_boltzmann_completion/theory/volume_VIII.tex` | Native dossier TeX | 분류 |
| 53 | `research/r163_fully_nonlinear_1p3/QUESTIONS.md` | Research 문서·상태·handoff | 분류 |
| 54 | `research/r163_fully_nonlinear_1p3/README_KO.md` | Research 문서·상태·handoff | 분류 |
| 55 | `research/r163_fully_nonlinear_1p3/ROADMAP.md` | Research 문서·상태·handoff | 분류 |
| 56 | `research/r163_fully_nonlinear_1p3/state/DECISION_LOG.md` | Research 문서·상태·handoff | 분류 |
| 57 | `research/r163_fully_nonlinear_1p3/state/EVIDENCE_LEDGER.md` | Research 문서·상태·handoff | 분류 |
| 58 | `research/r163_fully_nonlinear_1p3/state/HYPOTHESIS_GRAPH.md` | Research 문서·상태·handoff | 분류 |
| 59 | `research/r163_fully_nonlinear_1p3/state/NEGATIVE_RESULTS.md` | Research 문서·상태·handoff | 분류 |
| 60 | `research/r163_fully_nonlinear_1p3/state/RESEARCH_STATE.md` | Research 문서·상태·handoff | 분류 |
| 61 | `research/r163_fully_nonlinear_1p3/theory/checks/README.md` | Research 문서·상태·handoff | 분류 |
| 62 | `research/r163_fully_nonlinear_1p3/theory/checks/check_factor_sparsity.py` | Python check/oracle/support | 분류 |
| 63 | `research/r163_fully_nonlinear_1p3/theory/checks/check_generic_evolution.py` | Python check/oracle/support | 분류 |
| 64 | `research/r163_fully_nonlinear_1p3/theory/checks/check_onf_identities.py` | Python check/oracle/support | 분류 |
| 65 | `research/r163_fully_nonlinear_1p3/theory/checks/check_pstf_hierarchy.py` | Python check/oracle/support | 분류 |
| 66 | `research/r163_fully_nonlinear_1p3/theory/checks/check_screen_rotation.py` | Python check/oracle/support | 분류 |
| 67 | `research/r163_fully_nonlinear_1p3/theory/checks/check_spatial_jacobi.py` | Python check/oracle/support | 분류 |
| 68 | `research/r163_fully_nonlinear_1p3/theory/checks/fit_onf_evolution.py` | Python check/oracle/support | 분류 |
| 69 | `research/r163_fully_nonlinear_1p3/theory/volume_IX.tex` | Native dossier TeX | 분류 |
| 70 | `research/r164_generalized_harmonics_frg/README_KO.md` | Research 문서·상태·handoff | 분류 |
| 71 | `research/r164_generalized_harmonics_frg/ROADMAP.md` | Research 문서·상태·handoff | 분류 |
| 72 | `research/r164_generalized_harmonics_frg/state/DECISION_LOG.md` | Research 문서·상태·handoff | 분류 |
| 73 | `research/r164_generalized_harmonics_frg/state/EVIDENCE_LEDGER.md` | Research 문서·상태·handoff | 분류 |
| 74 | `research/r164_generalized_harmonics_frg/state/HYPOTHESIS_GRAPH.md` | Research 문서·상태·handoff | 분류 |
| 75 | `research/r164_generalized_harmonics_frg/state/NEGATIVE_RESULTS.md` | Research 문서·상태·handoff | 분류 |
| 76 | `research/r164_generalized_harmonics_frg/state/RESEARCH_STATE.md` | Research 문서·상태·handoff | 분류 |
| 77 | `research/r164_generalized_harmonics_frg/theory/checks/README.md` | Research 문서·상태·handoff | 분류 |
| 78 | `research/r164_generalized_harmonics_frg/theory/checks/check_ix_block_spectrum.py` | Python check/oracle/support | 분류 |
| 79 | `research/r164_generalized_harmonics_frg/theory/checks/check_observer_boost.py` | Python check/oracle/support | 분류 |
| 80 | `research/r164_generalized_harmonics_frg/theory/checks/check_positive_filters.py` | Python check/oracle/support | 분류 |
| 81 | `research/r164_generalized_harmonics_frg/theory/checks/check_rkte_moment_transport.py` | Python check/oracle/support | 분류 |
| 82 | `research/r164_generalized_harmonics_frg/theory/checks/check_semidirect_bandwidth.py` | Python check/oracle/support | 분류 |
| 83 | `research/r164_generalized_harmonics_frg/theory/checks/check_spin_weighted_recoupling.py` | Python check/oracle/support | 분류 |
| 84 | `research/r164_generalized_harmonics_frg/theory/checks/check_su2_sky_projection.py` | Python check/oracle/support | 분류 |
| 85 | `research/r164_generalized_harmonics_frg/theory/volume_X.tex` | Native dossier TeX | 분류 |
| 86 | `research/r165_bianchi_covariant_harmonics/README_KO.md` | Research 문서·상태·handoff | 분류 |
| 87 | `research/r165_bianchi_covariant_harmonics/ROADMAP.md` | Research 문서·상태·handoff | 분류 |
| 88 | `research/r165_bianchi_covariant_harmonics/state/DECISION_LOG.md` | Research 문서·상태·handoff | 분류 |
| 89 | `research/r165_bianchi_covariant_harmonics/state/EVIDENCE_LEDGER.md` | Research 문서·상태·handoff | 분류 |
| 90 | `research/r165_bianchi_covariant_harmonics/state/HYPOTHESIS_GRAPH.md` | Research 문서·상태·handoff | 분류 |
| 91 | `research/r165_bianchi_covariant_harmonics/state/NEGATIVE_RESULTS.md` | Research 문서·상태·handoff | 분류 |
| 92 | `research/r165_bianchi_covariant_harmonics/state/RESEARCH_STATE.md` | Research 문서·상태·handoff | 분류 |
| 93 | `research/r165_bianchi_covariant_harmonics/theory/checks/README.md` | Research 문서·상태·handoff | 분류 |
| 94 | `research/r165_bianchi_covariant_harmonics/theory/checks/check_block_streaming.py` | Python check/oracle/support | 분류 |
| 95 | `research/r165_bianchi_covariant_harmonics/theory/checks/check_certified_traces.py` | Python check/oracle/support | 분류 |
| 96 | `research/r165_bianchi_covariant_harmonics/theory/checks/check_harmonic_equation.py` | Python check/oracle/support | 분류 |
| 97 | `research/r165_bianchi_covariant_harmonics/theory/checks/check_isotropic_sky_projection.py` | Python check/oracle/support | 분류 |
| 98 | `research/r165_bianchi_covariant_harmonics/theory/checks/check_plancherel_ix.py` | Python check/oracle/support | 분류 |
| 99 | `research/r165_bianchi_covariant_harmonics/theory/checks/check_plancherel_semidirect.py` | Python check/oracle/support | 분류 |
| 100 | `research/r165_bianchi_covariant_harmonics/theory/checks/check_plancherel_viii.py` | Python check/oracle/support | 분류 |
| 101 | `research/r165_bianchi_covariant_harmonics/theory/checks/check_tensor_harmonics.py` | Python check/oracle/support | 분류 |
| 102 | `research/r165_bianchi_covariant_harmonics/theory/checks/check_vih_strip.py` | Python check/oracle/support | 분류 |
| 103 | `research/r165_bianchi_covariant_harmonics/theory/checks/r165_common.py` | Python check/oracle/support | 분류 |
| 104 | `research/r165_bianchi_covariant_harmonics/theory/volume_XI.tex` | Native dossier TeX | 분류 |
| 105 | `research/r166_bianchi_los_handoff/README_KO.md` | Research 문서·상태·handoff | 분류 |
| 106 | `research/r166_bianchi_los_handoff/ROADMAP.md` | Research 문서·상태·handoff | 분류 |
| 107 | `research/r166_bianchi_los_handoff/state/DECISION_LOG.md` | Research 문서·상태·handoff | 분류 |
| 108 | `research/r166_bianchi_los_handoff/state/EVIDENCE_LEDGER.md` | Research 문서·상태·handoff | 분류 |
| 109 | `research/r166_bianchi_los_handoff/state/HYPOTHESIS_GRAPH.md` | Research 문서·상태·handoff | 분류 |
| 110 | `research/r166_bianchi_los_handoff/state/NEGATIVE_RESULTS.md` | Research 문서·상태·handoff | 분류 |
| 111 | `research/r166_bianchi_los_handoff/state/RESEARCH_STATE.md` | Research 문서·상태·handoff | 분류 |
| 112 | `research/r166_bianchi_los_handoff/theory/checks/README.md` | Research 문서·상태·handoff | 분류 |
| 113 | `research/r166_bianchi_los_handoff/theory/checks/check_ix_block_rays.py` | Python check/oracle/support | 분류 |
| 114 | `research/r166_bianchi_los_handoff/theory/checks/check_los_bianchi_I.py` | Python check/oracle/support | 분류 |
| 115 | `research/r166_bianchi_los_handoff/theory/checks/check_observer_boost.py` | Python check/oracle/support | 분류 |
| 116 | `research/r166_bianchi_los_handoff/theory/checks/check_spectral_superposition.py` | Python check/oracle/support | 분류 |
| 117 | `research/r166_bianchi_los_handoff/theory/checks/check_vigil_twin.py` | Python check/oracle/support | 분류 |
| 118 | `research/r166_bianchi_los_handoff/theory/checks/r166_common.py` | Python check/oracle/support | 분류 |
| 119 | `research/r166_bianchi_los_handoff/theory/checks/vigil_twin/Cargo.lock` | Vigil source/manifest | 분류 |
| 120 | `research/r166_bianchi_los_handoff/theory/checks/vigil_twin/Cargo.toml` | Vigil source/manifest | 분류 |
| 121 | `research/r166_bianchi_los_handoff/theory/checks/vigil_twin/src/main.rs` | Vigil source/manifest | 분류 |
| 122 | `research/r166_bianchi_los_handoff/theory/checks/vigil_twin_stats.json` | 보존 수치·log·figure | 분류 |
| 123 | `research/r166_bianchi_los_handoff/theory/volume_XII.tex` | Native dossier TeX | 분류 |

## 7. 종료 범위

최근 native production diff의 읽기 누락 확인은 이 부록으로 종료한다. 새 원격 변경·추가 시험·구현 확대는 수행하지 않았다. 이 분류와 기존 PASS로 전체 Bianchi·collision·source continuum error 인증이나 full Einstein–Boltzmann completion을 주장하지 않는다.
