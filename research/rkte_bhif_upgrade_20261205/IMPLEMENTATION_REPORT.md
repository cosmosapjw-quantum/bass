# BASS dossier·개발계획·코드 통합 개정 보고

2026-12-05, Asia/Seoul. 기준은 최종 RKTE–BHIF 연구판과 실제 BASS R166 소스다.

## 결과와 적용 범위

기존 자료의 identity를 복원한 뒤 dossier 본문, 현재 개발계약·계획·dependency graph, 실제 native caller와 검사 코드를 함께 수정했다. 이 판은 I–VII의 기초 본문을 보존하고 VIII–XII의 native 원문에 160개 근거 있는 내용 치환을 적용하며, XIII에서 RKTE–BHIF의 정의·유도·계산식과 기존 BASS 구현의 관계를 연결한다. 구현에서는 음수 Mellin carrier의 실제 적분 결함을 고쳤고, 명시적인 screen adapter와 한정된 flat-streaming error control을 실제 caller에 연결했다.

지정 Dropbox `/dossier`는 새 XII를 포함한 57개 원본을 모두 회수했다. 각 파일의 읽기·검토·실행 범위는 `dossier/DOSSIER_REVIEW_COVERAGE.json`에 있다. 최근 개발 문서와 구현의 기준은 R166 commit `4d27a99516a4efb2f348742b874cd50907856e00`이다. 최초 조사에서 발견한 spin-C2F `1092dd41`은 최신 기준이 아니었다. R166은 그 commit보다 31개 앞서고 반대 방향 차이는 0개다. 이 authority 수정은 원래 조사 기록을 덮어쓰지 않고 남겼다.

이번 개정의 완료와 69-task Full Boltzmann programme의 완료는 다른 주장이다. 계약의 `HANDOFF_DRAFT_NOT_IMPLEMENTED` 상태와 기존 coverage를 그대로 유지한다. 기존 69개 task, dependency, 83개 validation row, 70개 tolerance record와 12개 FIXED tolerance를 보존했다. 기존 과학적 목표를 줄이거나 완료되지 않은 제품을 승인 상태로 올리지 않았다.

## 1. 원본, 새 XII와 올바른 XI

회수한 원본은 총 57개, 6,929,926 bytes다. 구성은 PDF 15개, TeX 6개, Python 30개, README 4개, Rust 1개, Cargo TOML 1개다. 실제 원본의 SHA-256와 Dropbox content hash를 확인했으며, 문서 21개의 Dropbox revision과 timestamp도 확보했다. 이는 이 dossier snapshot의 전수 회수이며, 별도 대형 backup tree 전체의 모든 내용을 새로 실행했다는 뜻이 아니다.

사용자가 새로 올린 `volume_XII.pdf`는 실제 XII(R166)이며, 363,473 bytes·10 pages다. SHA-256는 `0aab56f876c924f26b50d4aac80beb3522d70ede41a0155569ef49a7d2d6a9b7`이다. 원래 XII PDF 및 XI 이름으로 저장됐던 PDF와 byte-identical하다. 따라서 XI 파일명이 잘못 붙은 것이 확인됐다. 올바른 XI는 R166의 genuine XI TeX에서 다시 조판했다. 사용자가 올린 XII의 원본도 별도로 보존했다.

I–VII 전체 본문을 읽고 기존 92-page Integrated의 아홉 장과 대조했다. 헤더·페이지·장/식/인용번호만 정규화하고 과학적 수치는 보존한 비교에서 9/9장 token sequence가 일치했다. 따라서 통합판에 구 Integrated를 다시 붙여 같은 본문을 중복시키지 않았다. I–VII의 PDF 본문을 유지하고 VIII–XIII의 현재 개정판을 이어서 읽도록 구성했다. 이 비교는 본문 대응이며 PDF byte identity나 모든 과거 수치 결과의 재실행은 아니다.

VIII와 X는 Dropbox의 TeX보다 R166의 source가 더 최신이었다. 각각의 R165 normalization·harmonics addendum을 회복하여 본문에 반영했다. IX_R164, XI, XII의 R166 native는 Dropbox TeX와 byte-identical했다. 전체 old/new 치환과 근거는 `dossier/DOSSIER_REVISION_MANIFEST.json`, 조판 후 identity는 `dossier/FINAL_LAYOUT_MANIFEST.json`과 build receipt에서 확인할 수 있다.

## 2. 실제 수학·물리 편집

| 권 | 핵심 교정 | 보존한 범위 |
|---|---|---|
| VIII | normal-slice spatial domain과 tilted observer 구분; forward canonical ray 부호; finite IX와 infinite VIII K-type 구분; Plancherel 문헌/정규화; flat-symbol 가정과 curved FLRW 구분 | 실제 mode construction, R165 addendum과 기존 finite checks |
| IX | `F=P+A`의 full Jacobian `D(P+A)`와 remainder; polynomial proof의 `DP` 구분; CMC fixed-slice uniqueness와 global foliation 분리; elliptic lapse 및 Sobolev/tame 조건 | 비선형 방정식과 정확한 finite reductions; 미완성 collisional consumer를 임의로 완성 표시하지 않음 |
| X | exponential Schur taper가 dense임을 교정하고 positive finite Bartlett taper 유도; covariance recoupling의 signed phase; 물리 Gram/clock/adjoint와 filter bias | native polarization, 유효한 generalized-harmonic construction |
| XI | class-B universal continuous-spectrum 주장에 confining fibre 반례; quadratic-form domain/Friedrichs realization; universal-cover VIII Plancherel 문헌과 Haar rescaling; finite trace/rounding의 범위 | 기존 하계와 실제 spectrum 계산, numerical checks의 원 tolerance |
| XII | endpoint optical depth의 integrating-factor 부호; proper/conformal/e-fold clock 구분; prescribed geometry의 tilt 조건; moving-mass adjoint; Doppler weight; general-mean mixture variance | 기존 LOS formalism과 finite source/ray 비교 |
| XIII | local angular·global spatial representation의 연결; Gram/clock/basis matrix; complex helicity adapter; all-rank LOS·initial boundary·weak exchange; flat Bessel/Duhamel control | 기존 angular solver의 고정 orthonormal specialization |

특히 구조상수의 native 정의는

\[
 C^c{}_{ab}=\epsilon_{abd}n^{dc}+a_a\delta^c_b-a_b\delta^c_a
\]

이다. 옛 JSON과 계약 Markdown의 `+2 delta^c_[a a_b]`는 표준 antisymmetrization에서 반대 부호를 준다. `n=0, a=(1,0,0)`이면 native와 dossier의 `C^2_12=+1`에 대해 옛 문자열은 `−1`이다. 이를 explicit expansion으로 고쳤고 원문을 erratum과 R166 baseline에 보존했다. 물리 규약을 바꾼 것이 아니라 코드와 달랐던 문서의 전사 오류를 수정한 것이다. 나머지 convention fields와 모든 보호값은 의미적으로 동일하다.

local S²의 고정 orthonormal basis와 global spatial realization은 서로 다른 공간이다. 따라서 현재 angular RHS에 임의의 spatial Gram, observer-clock mass, moving-basis connection 또는 class-B half-density를 추가하지 않았다. 그 항은 실제 관련 consumer에서

\[
 M\dot a+Ka=c+s,\quad a=S b
 \quad\Longrightarrow\quad
 S^\dagger MS\,\dot b+
 (S^\dagger KS+S^\dagger M\dot S)b=S^\dagger(c+s)
\]

의 형태로 들어가야 한다. BASS의 e-fold/Hubble normalization은 `H≠0`인 chart에 한정하며, regular maximum expansion에서는 normal-length equation을 사용한다. 이 조건은 기존 I·IV와 후속 VIII·IX·XII가 같은 물리계를 표현하도록 유지한 것이다.

Class B의 경우 `M=diag(2,−1), q=(1,1)`에서

\[
 V(z)=\frac14+e^{4z}+e^{-2z}
\]

는 양 끝에서 발산한다. 이것은 모든 class-B fibre가 연속 spectrum을 가진다는 무조건적 진술의 반례다. 기존 quadratic-form lower bound와 특정 hyperbolic branch의 threshold를 모든 fibre spectral bottom과 동일시하지 않는다.

Endpoint optical depth `τ(t)=∫_t^{t_o} α(u)du`에 대해서는 `τ̇=−α`이고 적분인자는 `e^{−τ}`다. LOS attenuation도 이 endpoint convention에서는 `e^{−τ}`다. Observer boost는 `D_o=E_obs/E_N`, electron-frame scattering은 `D_e=E_N/E_e`로 써서 reciprocal factor를 혼동하지 않도록 했다. `d=1` screen/temperature kernel과 bolometric `d=4` intensity는 같은 표기로 처리하지 않는다.

## 3. 개발계약·계획의 실제 수정

현재 진입점은 repository root의 `PLAN-NEXT.md`다. `STATE.md`, README 및 두 과거 NEXT 문서에 현재 authority를 연결했고 과거 source snapshot을 보존했다. FBC 계약은 1.3.0에서 1.3.1로 갱신했다.

- 1,105-line completion plan의 loader 예시는 오래된 `CONTRACT_VERSION="1.0"` 대신 현재 major.minor `1.3`을 읽도록 고쳤다.
- YAML flow map 안의 쉼표 때문에 title 일부가 null key로 읽히던 일곱 항목을 고쳤다. 69개 node와 hard/soft dependency, execution order는 그대로다.
- 15개 RKTE 요구사항을 기존 task에 연결했다. 새 completion campaign을 만들지 않았다.
- PARTIAL cell은 diagnostic-only로 남고 GUARDED cell은 실제 predicate가 있어야 admitted product를 낸다.
- angular hierarchy 지표 `I_H`는 `IND-H`와 연결하고 bipolar `I_L`는 `IND-L`를 유지한다. tolerance 값은 바꾸지 않았다.
- exact curved bases와 B2.1, all-rank source와 initial boundary, mass adjoint, proper/conformal phase, REC/REI ownership과 CPU-only 목표를 현재 source에 맞췄다.
- 문헌에서 수입한 Plancherel 정리, finite numerical control, 아직 남은 general temporal E6와 실제 product admission을 구별했다.

`scripts/check_rkte_fbc_contract.py`는 이 문서/graph 계약을 검사한다. 현재 입력에서 69 task·15 requirement·83 row와 보호값 대조가 PASS했다. valid case 외에 malformed-title field, hard cycle, 없는 acceptance row, FIXED tolerance 변조, 오래된 loader version을 넣은 다섯 negative control은 모두 의도한 오류를 검출했다. 이 결과는 document consistency이며 전체 X0.3 family lint나 physics acceptance를 대체하지 않는다.

## 4. 검사 코드의 실행 결함과 재현

XII helper는 Dropbox 폴더 배치에서 `r165_common`을 찾지 못했다. 동봉된 XI 또는 원래 R165 repository path를 명시적으로 찾도록 고쳤다. 원래 배치의 `ModuleNotFoundError/exit 1`과 교정 후 정상 import를 각각 기록했다.

X–XII의 21개 predicate-bearing script는 원래 최종 predicate가 False여도 `FAIL`을 출력한 뒤 exit 0으로 끝날 수 있었다. 같은 predicate에 `SystemExit(1)`을 추가했다. 수학식, 입력, grid, tolerance는 그대로다. H4의 기존 cumulative predicate를 메모리 안에서만 False로 시작시키는 대조는 원본 `FAIL/exit 0`, 교정본 `FAIL/exit 1`을 재현했다. 이 강제 실패는 H4 물리의 실제 실패가 아니라 종료코드 전달 결함의 대조다.

| 실제 실행 | 결과 |
|---|---|
| C1–C7 | 7 script PASS |
| H1–H9 | 9 script PASS |
| L1–L2, L3, L4, L6 | 4 script PASS |
| V1 | optional VigilODE executable 부재로 SKIP |
| IX의 7개 관측형 diagnostic | 이번에 미실행, PASS 수 제외 |
| L5 | 원 회수 자료에 실행 script 없음 |

H7의 약 `−2.4×10^−15` bracket width도 그대로 기록했다. 기존 float tolerance의 통과를 rigorous interval certification으로 표시하지 않는다. L1–L2에서 source를 `l≤2`로만 잘랐을 때 약 0.15의 오류를 내는 대조도 재현했다. 세부 명령·환경·input/log hashes는 `reviewed_checks/results/`에 있다.

## 5. 실제 native 구현과 수치 결과

다음은 코드 commit `881408bbb49900aa1fedeef361db5a480dfba718`의 직접 구현·실행 기록이다. 뒤의 문서 통합 commit은 이 코드 bytes를 그대로 포함한다. 아래 원 보고서의 “push 미수행”은 코드 작업 단계의 상태이며, 최종 게시 상태는 배포본의 별도 publication receipt가 authority다.


### 기준과 변경 identity

기준 저장소는 `cosmosapjw-quantum/bass`다. 초기 조사에서 확인한 spin C2F `1092dd41` 이후에, 회수된 연구계획이 지정한 R166 commit `4d27a99516a4efb2f348742b874cd50907856e00`를 추가 확인했다. GitHub 비교와 장치의 실제 fetch 모두 R166이 1092dd41의 직계 후속 누적 상태임을 확인했다. 최종 구현과 최종 검증은 이 R166 기준에서 수행했다. 초기 조사 파일은 당시 SHA에 대한 증거로 보존하며, 최신 기준이라는 해석은 `R166_AUTHORITY_ADDENDUM.md`가 정정한다.

코드 commit은 `881408bbb49900aa1fedeef361db5a480dfba718`, tree는 `b052e8f8b0f726833dea53a284ff6440b8e721eb`다. 작업 branch는 `research/bass-rkte-bhif-upgrade-20261205`, 분리한 worktree는 `/home/cosmosapjw/worktrees/bass-rkte-bhif-upgrade-20261205`다. 기존 사용자 worktree를 보존했고, 소유한 코드·시험·예제 9개 파일만 commit했다. 이 코드 작업에서는 push를 수행하지 않았다.

최종 검사 입력 파일의 SHA-256 manifest identity는 `dda82c7469a403a66db2ea6a25025cb282269ddf228121b96c98dee679029db7`다. 최종 명령들에 같은 manifest를 연결했고, 실행 중 9개 파일이 바뀌지 않았음을 종료 시 다시 검사했다. 내려받은 최종 소스도 모두 그 manifest와 일치한다. `FINAL_ARTIFACT_MANIFEST.json`은 45개 소스·로그·receipt의 byte identity를 기록한다.

### 실제 수정

#### 1. 음수 Mellin carrier의 시간 세분화 결함

`LieHierarchy::new`는 유한한 signed carrier를 허용한다. 기존 `stream_impl`의 subdivision bound는 `lmax + 2 + carrier`를 사용하므로 큰 음수 carrier에서 세분화 수가 1로 줄었다. 연산자 크기 추정에는 carrier의 절댓값이 필요하므로 해당 항을 `carrier.abs()`로 고쳤다.

같은 유한 autonomous generator의 행렬지수를 독립적인 시간 적분 기준으로 사용했다. 검증점은 carrier = −80, lmax = 6, dt = 0.2, 대각 shear = (0.2, 0.2, −0.4), 나머지 Lie 자료 0이다. 원래 코드의 상대오차는 **0.7323439549672222**로 실제 assertion failure를 냈다. 한 줄의 수치 수정 후 같은 시험의 오차는 **1.478995907334e−5**가 되어 사전에 둔 `2e−5` 허용오차를 통과했다. 이 비교는 유한 angular generator의 시간 적분 정확도 검사이며 continuum angular truncation 검사가 아니다. 양수 carrier의 공식은 바뀌지 않았다.

근거: `verification/R166_NEGATIVE_CARRIER_RED.{json,log}`, `verification/R166_NEGATIVE_CARRIER_GREEN.{json,log}`, 최종 affected test 로그.

#### 2. 실제 LOS에 연결한 명시적 RKTE screen adapter

`spin_sht::RkteScreenCoefficients`는 길이가 맞는 square harmonic blocks와 유한 복소 계수를 검사하는 borrowed view다. 배열을 복제하지 않고 다음 대응을 제공한다.

| 의미 | 기존 BASS native slot | RKTE view | 기존 harmonic spin |
|---|---:|---:|---:|
| I | 0 | 0 | 0 |
| Q+iU | 1 | P− | +2 |
| Q−iU | 2 | P+ | −2 |

이 변경은 이름과 slot을 대응시킨다. 복소 Fourier helicity를 conjugate하거나 reality condition으로 묶지 않는다. `native_slots()`는 반대 방향의 정확한 slot 대응을 제공한다.

기존 `LineOfSight::local_stokes` 및 `direct_stokes`의 source·initial 경로가 이 view를 실제 소비한다. `ray_stokes`의 기존 physical antipodal exchange와 transported screen phase는 그대로 유지된다. 기존 식 `[I, rot*native_minus, conj(rot)*native_plus]`가 `[I, rot*canonical_plus, conj(rot)*canonical_minus]`로 표현된다. 추가 antipodal 교환은 없다. 보간 후 source에 nonfinite 값이 생기면 checked view가 오류를 반환한다.

시험은 독립 복소 Fourier amplitudes의 정확한 round trip, 비영 U의 Stokes 복원, passive screen rotation 부호, malformed/nonfinite block 거부, 실제 private `ray_stokes`의 복소 Q/U와 antipodal phase를 포함한다. 기존 endpoint controls도 실행했다. l=4 initial boundary의 최대 상대오차는 **1.4183127562865474e−15**, Cartesian receiver와의 최대 상대오차는 **1.8176216353699650e−14**였다.

근거: `../../../_rustcore/tests/rkte_screen_adapter.rs`, LOS 안의 `rkte_view_preserves_antipodal_exchange_once_for_complex_stokes`, `verification/FINAL_AFFECTED_TESTS.log`, `verification/FINAL_SPIN_ENDPOINT_CONTROLS.log`.

#### 3. LOS tail 의미와 한정된 continuum control

기존 `SkyResponse.tail`은 API 호환성을 위해 유지했다. 문서와 새 accessor `sampled_high_band_power_fraction()`는 이것을 `(remainder_lmax, ray_lmax]`에서 측정한 **resolved high-band power fraction**으로 명시한다. ray_lmax 위의 미표현 power, quadrature, source, phase 또는 전체 상태 오차의 상계라는 표현을 제거했다.

별도의 `kinetic::flat_streaming`은 RKTE–BHIF 보고서 `editorial/covspin_controls.tex`, Proposition 11.18의 exact-operator bound를 계산한다. 가정은 fixed orthonormal observer sphere, 고정 (s,m), unit-norm single-rank 초기자료 l0, source-free flat characteristic `exp(−i x μ)`와 정확한 orthogonal Galerkin finite operator다. 여기서 `x=c|k|Δη_conf`, `dη_conf=dt/a`이며 native e-fold clock과 구별한다.

양의 majorant는 다음과 같다.

\[
\overline T_L(x)=\sum_{n=L-\ell_0+1}^{\infty}a_n,\qquad
a_n=\frac{|x|^n}{(2n-1)!!}\exp\!\left[\frac{|x|^2}{2(2n+3)}\right].
\]

정확한 연산자 수준에서 continuum tail은 `bar_T`, projected state difference는 `|x| bar_T`로 제한된다. whole-state bound는 tail과 retained error의 orthogonal decomposition으로 계산하고 unitary norm bound 2로 제한한다. 계산하지 않은 양의 무한 tail은 버리지 않는다. n번째 항까지 포함한 뒤 `q=|x|/(2n+1)<1`이면 나머지를 `a_n q/(1−q)`로 묶는다.

초기 버전의 불필요한 L≤2048 검사를 독립 리뷰에서 제거했다. 최종 API는 유효 angular rank를 임의 상한으로 거부하지 않는다. checked arithmetic 또는 16,384-term 평가 예산 때문에 series를 계산하지 못하면 모든 rank에 유효한 unitary bounds `(tail, projected, whole)=(1,2,2)`를 반환하고 `UnitaryFallback`으로 표시한다. 큰 phase에서의 overflow도 같은 경로를 쓴다. 양의 underflow는 `MIN_POSITIVE` floor와 명시적인 flag로 드러낸다.

이것은 **exact-operator 정리의 f64 수치 평가**다. outward rounding을 한 interval certificate가 아니며, eigendecomposition·quadrature·실제 solver의 floating-point 오류를 포함하지 않는다. collisions, metric source, curved Bianchi evolution, stress feedback 또는 anisotropic covariance에 일반적으로 적용하지 않는다.

### 독립 finite benchmark 결과

새 예제 `rkte_flat_streaming`이 이 bound를 실제 사용한다. finite propagator는 spin μ recurrence의 Hermitian tridiagonal matrix를 eigen decomposition하여 계산한다. 독립 continuum reference는 기존 BASS `SpinSht`로 초기 section을 합성한 뒤 `exp(−ixμ)`를 pointwise 곱하고 높은 Gauss–Legendre grid에서 투영한다. recurrence의 diagonal `−sm/[l(l+1)]`, lower endpoint 0, ±spin/m 부호를 별도 quadrature와 비교했고, reference quadrature의 96→192 ring refinement도 검사했다.

다음 값은 s=m=l0=2, unit initial norm의 **projected L2 state error**다. 보고서의 maximum-coefficient error와 다른 norm이므로 서로 같은 열로 취급하지 않는다.

| L | x | projected L2 error | exact-operator bound의 수치 평가 | 상태 |
|---:|---:|---:|---:|---|
| 6 | 10 | 6.003188835242e−1 | 2 | unitary fallback |
| 14 | 10 | 3.830917490584e−3 | 2 | unitary fallback |
| 20 | 10 | 2.859439675120e−6 | 5.425223212284e−2 | positive majorant |
| 28 | 10 | 1.108746392440e−11 | 1.845540921695e−7 | positive majorant |
| 40 | 10 | 1.413768029146e−14 | 2.096371778558e−17 | numerical floor가 operator bound보다 큼 |
| 6 | 14 | 8.054317816364e−1 | 2 | unitary fallback |

L=6, x=14에서 finite norm은 1.000000000000001인데 projected state error는 약 0.8054다. 따라서 norm conservation을 truncation accuracy의 인증으로 쓸 수 없다는 원 보고서의 control이 실제 BASS basis에서 재현됐다.

L=40 행에서는 측정된 수치 차이가 작은 exact-operator bound보다 크다. 이 행을 엄밀한 부동소수점 오차 인증으로 판정하지 않는다. 예제의 assertion은 분리해서 선언한 `3e−11` numerical allowance를 사용한다. 출력은 interval-certified가 아님을 명시한다. 이 행의 차이는 finite eigensolver와 quadrature의 수치 정밀도 영역을 보여주며, 그 각각의 오차를 rigorously 분해한 결과는 아니다.

추가 scalar 및 negative-spin 사례, angular tail와 whole-state error는 `verification/FINAL_FLAT_BENCHMARK.log`와 `IMPLEMENTATION_RESULTS.json`에 모두 보존했다. 양의 series 자체는 독립 80-digit mpmath 값과 비교했다. 각 reference는 500개 양의 항과 남은 geometric remainder를 기록하며, 상세 값은 `verification/MAJORANT_REFERENCE.json`에 있다.

### 실제 실행한 최종 gate

실행 host는 `cosmosapjw`, Linux 7.0.0-44-generic, x86_64다. Toolchain은 `rustc 1.99.0 (b940084d7 2026-09-28)`, `cargo 1.99.0 (5f94df478 2026-08-27)`이며 장치 Python은 3.12.3이다. `CARGO_BUILD_JOBS=4`, `RUST_TEST_THREADS=2`, `RAYON_NUM_THREADS=2`, `OPENBLAS_NUM_THREADS=1`을 명시했고 별도 target directory를 사용했다.

모든 Rust 명령은 `--offline --locked --release`로 실행했다. REC/REI dependency와 Cargo lock을 바꾸거나 새 의존성을 추가하지 않았다. 기준 R166 native library baseline은 233 passed, 0 failed, 12 ignored였고, 최종 native library는 새 LOS 시험 1개를 더해 234 passed였다.

| 대상 | passed | failed | ignored |
|---|---:|---:|---:|
| native library 전체 | 234 | 0 | 12 |
| 기존 ModeB frequency/frame integration | 3 | 0 | 0 |
| negative carrier regression | 1 | 0 | 0 |
| RKTE screen adapter | 3 | 0 | 0 |
| flat bound | 4 | 0 | 0 |
| flat example 안의 independent tests | 3 | 0 | 0 |
| 합계 | **248** | **0** | **12** |

최종 test/build 로그에서 compiler warning은 0개다. 12개 ignored 시험은 기존 `#[ignore]`로 표시된 `debug_*` 항목(qevolve 1, background 4, LOS 1, mode 6)으로 남아 있다. 전체 이름과 실행 설정은 `verification/RUNTIME_AND_SCOPE.json`에 보존했다. 이 표는 실행한 affected suites의 결과이며 저장소의 모든 Python·Rust integration target을 전수 실행했다는 뜻은 아니다. 새 native extension을 빌드한 전체 pytest/Python differential gate와 external Vigil ODE twin은 이 Rust 코드 작업에서 실행하지 않았다. 별도의 dossier Python 재현과 혼동하지 않는다. 예제 2개 build, flat example 실행, 기존 spin endpoint controls 실행도 각각 exit 0을 확인했다. `git diff --check`와 소유 Rust 파일 formatting도 통과했다.

재현 명령의 정확한 argv, source manifest, exit code, 시간은 `verification/FINAL_*.json`과 대응 `.log`에 있다. `CODE_COMMIT.patch`는 소유 9개 파일의 변경을 포함한다. 같은 입력에서 실패한 carrier RED, 빠진 API의 RED, 제거한 angular cap의 RED도 덮어쓰지 않고 보존했다.

### 적용 한계와 종료 상태

세 가지 제한된 구현 작업은 **implementation-verified**, finite/continuum 비교는 명시한 tolerance와 quadrature에서 **numerically checked**다. 일반 spatial Gram, moving basis, observer clock, Class-B half-density 항을 현재의 고정 orthonormal local angular sphere RHS에 주입하지 않았다. 그 이전은 별도 spatial representation 계약이 갖춰져야 한다. 이 변경으로 E6/E7, anisotropic covariance, full Boltzmann completion, 전체 Bianchi continuum error certificate의 상태를 완료로 올리지 않는다.

독립 theory reviewer는 실제 LOS adapter, majorant remainder, underflow/fallback 처리를 검토했다. angular cap과 conformal clock 표기를 수정한 뒤 bounded source review에서 남은 차단 결함 없음으로 종결했다. 추가 기능을 늘리지 않고 최신 R166 기준의 이 코드 commit과 검증 증거를 문서 통합 작업에 넘긴다.


## 6. 재현과 남은 상태

먼저 저장소의 현재 작업 branch와 위 baseline/code identity를 확인한다. 계약 검사는 저장소 root에서 다음과 같이 실행한다.

```bash
python scripts/check_rkte_fbc_contract.py
python research/rkte_bhif_upgrade_20261205/check_contract_negative_controls.py
cargo test --offline --locked --release --manifest-path _rustcore/Cargo.toml \
  --lib --test rkte_negative_carrier --test rkte_screen_adapter \
  --test rkte_flat_bounds --test modeb_frequency_frame --example rkte_flat_streaming
```

Dossier의 finite checks는 `reviewed_checks/REPRODUCE.md`, 조판은 `dossier/build.py`를 따른다. PDF build에서 처음 발견한 누락 포맷과 font-map 문제는 실행환경 실패로 보존했다. 로컬 XeLaTeX 포맷 생성 후 문서를 재빌드했고, 실제 최종 build receipt는 undefined references·duplicate labels·missing glyphs·overfull boxes를 검사한다. 원본 문서의 과거 수치 기록은 이번 재실행 결과와 별도다.

이번 변경으로 일반 curved Bianchi의 continuum certificate, 무한 차원 moving basis의 모든 domain 문제, general temporal E6, 완성된 anisotropic covariance/inference, 전체 Python-extension differential baseline, external VigilODE route 또는 모든 FBC milestone을 완료로 표시하지 않는다. 단일 입력의 finite matrix exponential 비교도 모든 Mellin carrier와 모든 time-step에 대한 수렴 정리를 대신하지 않는다.

다음 개발은 새 계획을 만드는 것이 아니라 현재 `PLAN-NEXT.md`가 지정한 첫 미완료 task에서 이어진다. X0.1의 전체 native/Python-extension/R161 baseline을 채운 다음 기존 69-task dependency 순서를 따른다. 원래 FIXED tolerance, required families, dependency pins와 과학적 product gate가 기준이다.

## 근거 파일

- `dossier/DOSSIER_REVIEW_COVERAGE.md/.json`: 57개 원본별 회수·읽기·실행 범위.
- `dossier/DOSSIER_CHANGELOG.md`, `DOSSIER_REVISION_MANIFEST.json`: 160개 내용 변경과 근거.
- `THEORY_TRANSFER_REVIEW.md`, `THEORY_TRANSFER_REQUIREMENTS.json`: RKTE source labels/pages와 기존 task 매핑.
- `INDEPENDENT_REVIEW.md/.json`, `DOSSIER_XIII_REVIEW.md/.json`: 지정 범위의 독립 검토와 발견된 결함.
- `STRUCTURE_CONSTANTS_SIGN_EVIDENCE.json`, `R166_CONTRACT_BASELINE.json`: structure-constant 전사 교정과 baseline.
- `PROTECTED_FIELDS_COMPARISON.json`, `CONTRACT_CHECK.json`, `CONTRACT_NEGATIVE_CONTROLS.json`: 보호값과 문서 graph 검사.
- `verification/`: 원래 실패, 교정 후 성공, 최종 affected suites와 source identity.
- `reviewed_checks/`: portable 검사 사본, 원본, 수정 patch와 실제 finite 결과.
- `source_evidence/`: Dropbox 원본 identity, 새 XII 확인과 최신 R166 비교.
- `document_build/`: 원문 조판·검증 기록.

외부 게시 후의 branch/PR·Dropbox 경로·최종 파일 SHA는 배포본 publication receipt에 기록한다. 이 보고서의 과학적 결론은 그 게시 상태와 독립적이며, 게시 성공 없이 성공했다고 기록하지 않는다.

## 배포 재현 보완

최근 R166 변경 123개 경로의 분류와 native changed-hunk 검사 범위는 `RECENT_CODE_DELTA_COVERAGE.md/.json`에 기록했다. 기본 ARK324와 ARS222를 명시한 초지평선 회귀시험을 구별한다. source comment의 약 `2.5e−2` ARK momentum residual은 이번에 재측정한 값이 아니다.

동봉된 실패 종료코드 대조 하니스는 고정 결과 경로 때문에 재실행할 때 `FileExistsError`를 냈다. `check_failure_exit.py`가 기본값으로 새 UTC timestamp 경로를 만들도록 고쳤고, `--output`으로 새 상대·절대 경로도 선택할 수 있다. 기존 결과를 덮어쓰지 않는다. 실패를 직접 재현한 뒤 기본 경로 반복 실행과 명시적 외부 경로 실행을 검사했으며, 기존 수치 판정과 원본 byte는 유지했다. 관련 evidence는 `verification/FAILURE_REPLAY_PORTABILITY_RED.json`과 `FAILURE_REPLAY_PORTABILITY_GREEN.json`이다. 추가 native 계산이나 69-task 연구 캠페인을 실행한 것은 아니다.
