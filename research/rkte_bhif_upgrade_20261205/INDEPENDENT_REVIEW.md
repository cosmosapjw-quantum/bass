# BASS 이관 수정의 독립 검토

2026-12-05. 검토 범위는 원 R166 `4d27a99516a4efb2f348742b874cd50907856e00`와 이번 편집본의 계약·설계·계획 diff, 요청된 VIII/IX 수식 변경, 새 screen adapter 및 flat-streaming bound다. 69-task 프로그램 전체를 재심사하거나 새 연구 캠페인을 수행한 결과가 아니다. 실제 읽은 파일과 SHA-256은 `INDEPENDENT_REVIEW.json`에 고정했다.

## 계약과 계획

원 계약의 전체 tolerance registry, required families, forbidden approximations, coverage, approval boundary, external dependency/pin 및 change rules는 비교한 수정본과 동일하다. 계약 상태는 `HANDOFF_DRAFT_NOT_IMPLEMENTED`이고 역사적 coverage 기준 `53f77b5d`도 보존된다. 69개 DAG ID와 dependency가 모두 유지되고 plan의 69개 task ID와 일치한다. 미정의 dependency나 cycle은 없다. 쉼표가 포함된 flow-style YAML title 때문에 7개 node에 생기던 null-valued key는 제거됐다.

`conventions.structure_constants`에는 원문에서 물려받은 전사 오류가 있었다. 표준 antisymmetrization으로 `2 delta^c_[a a_b]`를 풀면 `a_b delta^c_a - a_a delta^c_b`가 되지만, native `geom/group.rs::structure_constants`와 `perturb/algebra.rs::commutation_functions`, dossier VIII 식 (C)는 그 반대인 `a_a delta^c_b - a_b delta^c_a`를 사용한다. `n=0`, `a=(1,0,0)`에서 코드와 dossier는 `C^2_12=+1`, 옛 문자열은 `−1`을 준다. 현재 수정본은 원 문자열을 provenance로 남기고 explicit expansion을 코드 규약에 맞춰 고쳤다. 따라서 이 필드는 byte 단위로 달라졌으며, 실제 물리 부호 규약은 보존됐다. `STRUCTURE_CONSTANTS_SIGN_EVIDENCE.json`은 함수 원문 hash, 전개식, 전체 fixture tensor와 `chi=(2,0,0)`를 포함한다. 이 근거는 소스 확인과 Python의 literal-term 계산이며 별도 Rust 실행으로 표시하지 않았다.

다음 의미 교정은 기존 정의·조건을 일관되게 연결한다.

- X0.2 loader의 major.minor는 JSON 1.3.1과 맞는 1.3이다.
- PARTIAL은 개발 진단에만 사용한다. Product는 SUPPORTED 또는 실제 domain/indicator 조건을 만족하는 GUARDED를 요구한다.
- 각도 hierarchy의 `I_H`/`IND-H`와 bipolar covariance의 `I_L`/`IND-L`를 구분한다. 수치 threshold는 바꾸지 않는다.
- e-fold `dN=Hdt`와 conformal `d eta_conf=dt/a`를 구분하고, flat-FLRW 위상은 `x=k integral c dt/a`로 쓴다. e-fold 경로는 `H!=0` 구간을 요구한다.
- local orthonormal S²와 spatial transform의 Gram/half-density/moving-basis 항은 다른 경로다. 현재 angular RHS에 새 spatial 항을 중복 주입하지 않는다.
- all-rank source, initial boundary, time-dependent-mass adjoint를 유지한다. RayMap의 geometry/screen 부분과 electron history에 의존하는 attenuation 부분의 cache 조건을 구분한다.
- VIII Plancherel density의 원전 수입, metric Haar rescaling의 유도, heat-kernel 수치검산을 구분한다. mixed-sign Class B fibre의 양측 confining 예를 사용한다.

독립 검토에서 두 표기 문제도 발견하여 수정본에서 확인했다. Observer boost는 `D_o=E_obs/E_N`와 `I_obs=D_o^4 I_N`로 선언하고, electron scattering의 `D_e=E_N/E_e`와 구별한다. 또한 `tau(t)=integral_t^to alpha`에서는 `taudot=-alpha`이므로 적분인자가 `exp(-tau)`이며 forward attenuation도 같은 endpoint convention에서 `exp(-tau)`다. 일반 matrix propagator와 mass-adjoint 식 자체에는 오류가 발견되지 않았다.

## VIII·IX의 요청된 수식 변경

VIII `viii:eq:rayX`에서 forward proper-length clock와 photon propagation 방향을 사용하면 `dX/ds = ad_X/(1-exp(-ad_X)) epsilon`이다. 같은 방정식을 관측시각에서 작은 s로 적분하므로 별도의 minus를 다시 넣지 않는다. 이에 따라 적분식의 commutator 항은 `-1/2 integral_s^s0 [X,epsilon] ds'`이며 수정본과 일치한다. Flat limit에서 `epsilon=-n/a`를 넣으면 `X=chi n`이 된다. SU(2) ladder의 uniform expansion은 turning point에서 떨어진 `|m/j|<=1-epsilon`에서 `j sqrt(1-(m/j)^2)+O(1)`이고, `j+O(1)`로 줄이려면 `m^2=O(j)`가 필요하다.

IX에서 완전 RHS를 `F=P+A`로 쓰면 선형 연산자는 `J=D(P+A)|barU`이고 비다항 remainder는 `A(barU+Delta)-A(barU)-DA|barU Delta`다. 최초 수정본의 proof 한 줄에는 polynomial P의 전개에 full J를 사용한 잔여 불일치가 있었다. 이를 `DP|barU`로 고친 줄을 재확인했다. CMC의 fixed-slice elliptic lapse uniqueness와 global foliation의 존재·유일성 구분, lapse를 제거한 뒤 RHS가 비국소 functional이 된다는 설명, second-order field와 complete one-loop two-point prediction의 구분은 요청 범위에서 정합적이다.

## 새 코드의 독립 소스 검토

`RkteScreenCoefficients`는 native `[I,Q+iU,Q-iU]`를 canonical `[I,P_plus,P_minus]`에 slot swap만으로 연결한다. 두 Fourier helicity를 conjugation으로 묶지 않으며, `los::ray_stokes`의 실제 caller는 이전 `[I,rot*native_minus,conj(rot)*native_plus]` 식을 그대로 계산한다. Convention naming과 propagation-to-arrival antipode를 중복 적용하는 결함은 발견되지 않았다. 이 검토는 source inspection이며 실제 컴파일·test 결과는 코드 담당 실행 기록을 따른다.

Flat bound의 항

`a_n=|x|^n/(2n-1)!! exp[x^2/(2(2n+3))]`

에 대해 `a_(n+1)/a_n <= |x|/(2n+1)`이고, 항 n까지 합산한 뒤 q<1이면 남은 전체 양의 합은 `a_n q/(1-q)` 이하이다. 검토한 recurrence exponent와 geometric remainder는 이 식에 맞는다. 매우 작은 양의 값을 `MIN_POSITIVE`로 올리는 처리는 underflow를 0의 증명으로 오인하지 않게 하며, float evaluation은 interval certificate로 표시하지 않는다. unit initial norm에서 tail<=1, projected error<=2, whole error<=2인 fallback도 정합적이다.

새 bound API에 있던 `L<=2048` 제한은 계산 수학의 필요조건도 아니며, 명시된 no-fixed-angular-cap 정책과 충돌했다. 구현 담당에게 제거를 요청했고, checked arithmetic 및 계산량이 큰 경우의 unitary fallback으로 바꾸는 수정안을 확인했다. 이 계산 예산 fallback은 입력 angular order를 자르지 않고 유효하지만 덜 예리한 bound를 반환한다. 또한 `Delta_eta`를 `Delta_eta_conf`로 명시하도록 요청했다. 수정된 소스에서 cap 제거, checked arithmetic, 초기 double-factorial 합과 recurrence의 16,384-term 계산 예산, 큰 입력의 unitary fallback, conformal-clock 명시를 재확인했다. 원래 지적한 결함 외의 개선 범위는 추가하지 않았다. 실제 native gate 실행은 구현 담당 기록을 따른다.

## 실제 실행 근거의 위치

별도 `reviewed_checks`에서 기존 finite predicate를 가진 script 20개가 현재 실행에서 통과했고, optional VigilODE V1은 binary 부재로 SKIP이다. 원본 XII import failure와 원본 FAIL/exit-0 결함을 재현하고 교정본의 성공 import 및 FAIL/exit-1을 확인했다. 원본 36개 파일 hash는 바뀌지 않았다. IX의 7개 관측형 diagnostic은 이 실행의 PASS 수에 포함하지 않았다. 상세 argv·환경·로그 hash와 H7의 negative floating bracket width는 `reviewed_checks/REPRODUCE.md`와 `CHECK_RESULTS.json`에 있다.

이번 독립 검토는 발견된 결함과 해당 수정 범위에서 끝난다. 원 69개 task의 완료나 coverage 승격, 전체 nonlinear Einstein–Boltzmann 계산 또는 모든 dossier 문헌의 재검증을 뜻하지 않는다.

검토 종결: 지정된 수정 범위에 남은 차단 결함은 발견되지 않았다. 이는 전체 FBC, 모든 global harmonic domain 또는 전체 dossier 증명의 완료 판정이 아니다.
