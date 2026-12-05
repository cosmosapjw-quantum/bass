# BASS RKTE–BHIF 코드 업그레이드 검증 보고

## 기준과 변경 identity

기준 저장소는 `cosmosapjw-quantum/bass`다. 초기 조사에서 확인한 spin C2F `1092dd41` 이후에, 회수된 연구계획이 지정한 R166 commit `4d27a99516a4efb2f348742b874cd50907856e00`를 추가 확인했다. GitHub 비교와 장치의 실제 fetch 모두 R166이 1092dd41의 직계 후속 누적 상태임을 확인했다. 최종 구현과 최종 검증은 이 R166 기준에서 수행했다. 초기 조사 파일은 당시 SHA에 대한 증거로 보존하며, 최신 기준이라는 해석은 `R166_AUTHORITY_ADDENDUM.md`가 정정한다.

코드 commit은 `881408bbb49900aa1fedeef361db5a480dfba718`, tree는 `b052e8f8b0f726833dea53a284ff6440b8e721eb`다. 작업 branch는 `research/bass-rkte-bhif-upgrade-20261205`, 분리한 worktree는 `/home/cosmosapjw/worktrees/bass-rkte-bhif-upgrade-20261205`다. 기존 사용자 worktree를 보존했고, 소유한 코드·시험·예제 9개 파일만 commit했다. 이 코드 작업에서는 push를 수행하지 않았다.

최종 검사 입력 파일의 SHA-256 manifest identity는 `dda82c7469a403a66db2ea6a25025cb282269ddf228121b96c98dee679029db7`다. 최종 명령들에 같은 manifest를 연결했고, 실행 중 9개 파일이 바뀌지 않았음을 종료 시 다시 검사했다. 내려받은 최종 소스도 모두 그 manifest와 일치한다. `FINAL_ARTIFACT_MANIFEST.json`은 45개 소스·로그·receipt의 byte identity를 기록한다.

## 실제 수정

### 1. 음수 Mellin carrier의 시간 세분화 결함

`LieHierarchy::new`는 유한한 signed carrier를 허용한다. 기존 `stream_impl`의 subdivision bound는 `lmax + 2 + carrier`를 사용하므로 큰 음수 carrier에서 세분화 수가 1로 줄었다. 연산자 크기 추정에는 carrier의 절댓값이 필요하므로 해당 항을 `carrier.abs()`로 고쳤다.

같은 유한 autonomous generator의 행렬지수를 독립적인 시간 적분 기준으로 사용했다. 검증점은 carrier = −80, lmax = 6, dt = 0.2, 대각 shear = (0.2, 0.2, −0.4), 나머지 Lie 자료 0이다. 원래 코드의 상대오차는 **0.7323439549672222**로 실제 assertion failure를 냈다. 한 줄의 수치 수정 후 같은 시험의 오차는 **1.478995907334e−5**가 되어 사전에 둔 `2e−5` 허용오차를 통과했다. 이 비교는 유한 angular generator의 시간 적분 정확도 검사이며 continuum angular truncation 검사가 아니다. 양수 carrier의 공식은 바뀌지 않았다.

근거: `verification/R166_NEGATIVE_CARRIER_RED.{json,log}`, `verification/R166_NEGATIVE_CARRIER_GREEN.{json,log}`, 최종 affected test 로그.

### 2. 실제 LOS에 연결한 명시적 RKTE screen adapter

`spin_sht::RkteScreenCoefficients`는 길이가 맞는 square harmonic blocks와 유한 복소 계수를 검사하는 borrowed view다. 배열을 복제하지 않고 다음 대응을 제공한다.

| 의미 | 기존 BASS native slot | RKTE view | 기존 harmonic spin |
|---|---:|---:|---:|
| I | 0 | 0 | 0 |
| Q+iU | 1 | P− | +2 |
| Q−iU | 2 | P+ | −2 |

이 변경은 이름과 slot을 대응시킨다. 복소 Fourier helicity를 conjugate하거나 reality condition으로 묶지 않는다. `native_slots()`는 반대 방향의 정확한 slot 대응을 제공한다.

기존 `LineOfSight::local_stokes` 및 `direct_stokes`의 source·initial 경로가 이 view를 실제 소비한다. `ray_stokes`의 기존 physical antipodal exchange와 transported screen phase는 그대로 유지된다. 기존 식 `[I, rot*native_minus, conj(rot)*native_plus]`가 `[I, rot*canonical_plus, conj(rot)*canonical_minus]`로 표현된다. 추가 antipodal 교환은 없다. 보간 후 source에 nonfinite 값이 생기면 checked view가 오류를 반환한다.

시험은 독립 복소 Fourier amplitudes의 정확한 round trip, 비영 U의 Stokes 복원, passive screen rotation 부호, malformed/nonfinite block 거부, 실제 private `ray_stokes`의 복소 Q/U와 antipodal phase를 포함한다. 기존 endpoint controls도 실행했다. l=4 initial boundary의 최대 상대오차는 **1.4183127562865474e−15**, Cartesian receiver와의 최대 상대오차는 **1.8176216353699650e−14**였다.

근거: `final_tree/_rustcore/tests/rkte_screen_adapter.rs`, LOS 안의 `rkte_view_preserves_antipodal_exchange_once_for_complex_stokes`, `verification/FINAL_AFFECTED_TESTS.log`, `verification/FINAL_SPIN_ENDPOINT_CONTROLS.log`.

### 3. LOS tail 의미와 한정된 continuum control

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

## 독립 finite benchmark 결과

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

## 실제 실행한 최종 gate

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

## 적용 한계와 종료 상태

세 가지 제한된 구현 작업은 **implementation-verified**, finite/continuum 비교는 명시한 tolerance와 quadrature에서 **numerically checked**다. 일반 spatial Gram, moving basis, observer clock, Class-B half-density 항을 현재의 고정 orthonormal local angular sphere RHS에 주입하지 않았다. 그 이전은 별도 spatial representation 계약이 갖춰져야 한다. 이 변경으로 E6/E7, anisotropic covariance, full Boltzmann completion, 전체 Bianchi continuum error certificate의 상태를 완료로 올리지 않는다.

독립 theory reviewer는 실제 LOS adapter, majorant remainder, underflow/fallback 처리를 검토했다. angular cap과 conformal clock 표기를 수정한 뒤 bounded source review에서 남은 차단 결함 없음으로 종결했다. 추가 기능을 늘리지 않고 최신 R166 기준의 이 코드 commit과 검증 증거를 문서 통합 작업에 넘긴다.
