# RKTE–BHIF → BASS 이론·구현 이관 검토

기준일: 2026-12-05, Asia/Seoul. 검토 대상은 최종 REVTeX 통합판과 그 판이 참조하는 실제 유도·유한 계산이다. 이 문서는 BASS의 이론 입력과 회귀시험 계약을 제공한다. BASS 코드의 현재 구현 상태는 별도 코드 조사와 연결하며, 아래 요구사항 자체를 새 코드의 실행 완료로 세지 않는다.

## 1. 판단

RKTE–BHIF에서 BASS에 바로 채택할 수 있는 것은 **기하·공간 정의역·관측자·물리적 측도·시간변수·표현 규약을 분리한 수송 계약**, 그 계약 아래의 유한 행렬 변환 법칙, 실제 moment/source readout, 그리고 입력이 고정된 회귀 fixture다. 이 구조는 Bianchi I만을 위한 구현으로 축소할 이유가 없으며 모든 Bianchi Lie algebra를 공통 입력 구조로 다룰 수 있다. 각 군의 전역 transform과 quotient occurrence는 해당 구현의 확보 범위를 별도로 표시한다.

최종 보고서의 조판 성공, 보존된 원문 수, A12의 accepted-scoped 개수는 BASS의 일반 공간 역변환이나 full CMB 계산 완료 근거가 아니다. 이 검토에서 실제 읽은 BASS 코드 기준은 이전 누적 tip `research/bass-spin-c2f-20261202`의 `1092dd41bee48553cad94c64752ec84510706bfe`다. 후속 권위 조사에서 최신 R166 branch `research/r166-bianchi-los-fbc-handoff-20261203`의 `4d27a99516a4efb2f348742b874cd50907856e00`가 이 기준보다 31 commits 앞서 있음이 확인되었다. 아래 19개 경로의 코드 분석은 읽은 이전 기준에 귀속하며, R166 계약 v1.3.0, spec/plan의 관련 절, DAG 69개 ID 및 `perturb/los.rs` 차이를 추가로 대조했다. R166 전체 코드의 독립 재심사로 확대하지 않으며 최신 개발 상태 판단은 최종 코드 조사·계약 갱신 결과를 따른다.

### 채택 수준

| 수준 | 이번에 사용할 내용 | 현재 근거 |
|---|---|---|
| 구현 계약으로 채택 | 아래의 기하·clock·Gram·basis·screen·weak-source 식 | 정의 및 명시된 조건 아래 유도 |
| 입력 고정 회귀시험으로 재사용 | Kasner radiation, Class B measure, 유한 IX moving frame, COVSPIN flat streaming, 지정 LOS 및 boost | 저장된 코드·입력과 수치 결과; 비교 범위별 상태 유지 |
| 후속 연구로 명시 | 일반 비콤팩트 coupled inversion/fusion, 임의 unbounded moving domain, 일반 collisional nonlinear Einstein–Boltzmann, 전 관측 CMB inference | U01–U11의 개별 unresolved/conditional/blocked 상태 |

## 2. 소스 권위와 추적성

- 최종 PDF SHA-256: `c27921611236c10444b1df956643af1a16df671232e0273ca8a83f132ecadf62`.
- 원 A12 소스 ZIP SHA-256: `6e013d0388d6015a53760c2223861f9eaaf6910eec57583adb72d93f3802d036`.
- 원 A12 체크포인트 SHA-256: `5a6b5efabc1dd550eb734787ff2466369500b7739ede3fc23924799199bc3919`.
- 공통 구현 식: `editorial/bhif.tex`, 본문 VI절, pp. 9–12.
- 상세 유도: `tex/bhif/c04_F12.tex`, §§11.8–11.18; 오류 분해는 `tex/bhif/F11_error_protocol.tex`, pp. 88–90.
- 복원된 각도 오차 제어: `editorial/covspin_controls.tex`, §11.21, pp. 95–98.
- quadrature 실패 대조군: `editorial/k10_controls.tex`, §22.4, p. 184.
- 과거 관측값과 범위: `provenance/current_edition/historical_A12_observables.json`.
- 현재 편집판의 미해결 의무 처리: `provenance/current_edition/obligation_dispositions.json`.

식 라벨, 최종 PDF 번호·페이지, 실제 파일 SHA-256은 동반 `THEORY_TRANSFER_REQUIREMENTS.json`에 기록한다. 소스는 이번 검토에서 수정하지 않았다.

## 3. 구현에 반영할 수학·물리 계약

### 3.1 기하, 관측자, 전역 정의역

입력은 적어도 구조상수 `C^k_ij`, 양의 공간 계량 `q_ij(t)`, 정규직교 frame `B q B^T=I`, 실제 cover/quotient와 경계조건, 관측자 `u`를 구분한다. Jacobi identity와 `q>0`, `|beta|<1`을 확인한다. 군 좌표가 무차원이면 `q`는 길이 제곱, `B`는 역길이다. tilted observer가 회전하더라도 공간 transform의 바탕이 되는 normal slice를 관측자의 비적분가능 rest distribution으로 바꾸지 않는다. 출처: `ed:homogeneous`, 식 (6.1), p. 9; `sec:f01geometryimporter`, §9.1.1, p. 34.

로컬 각도 `(j,m,s,multiplicity)`와 공간 표현 `(pi,alpha,beta,occurrence)`는 별도 인덱스다. 광자 coherency, spin state vector, spin endomorphism, 회전상수 flavour density의 표현을 각각 지정한다. 반정수 state의 spin lift와 전역 공간의 spin structure는 별도 입력이다. 두 단계 Parseval/역변환은 실제 공간 unitary transform과 common-fibre 비교가 주어진 경우에 성립한다. 출처: `ed:two-stage`, 식 (6.3), p. 9; `prop:bhifSuccessiveAnalysis`, 명제 11.5와 식 (11.59)–(11.60), p. 74.

공간 스펙트럼은 선택한 operator·measure·domain에 귀속된다. scalar Laplacian, connection-rough operator, Hodge operator를 동일 eigenvalue로 취급하지 않는다. `q^ij k_i k_j`는 flat Fourier branch에서 주어진 covector의 제곱 norm이고, 일반 Bianchi eigenvalue와 particle shell momentum 사이에 자동 대응은 없다. 이 구분은 type/tag 수준의 입력과 출력에도 보존한다.

### 3.2 Class B의 물리적 측도

`R² ⋊_M R`에서 `tau=tr M`, `chi_i=C^j_ij`, `V=sqrt(det q)`라 두면

\[
d\mu_L=e^{-\tau z}\,dz\,d^2y,\quad dV_q=Vd\mu_L,
\quad \operatorname{div}_{\mu_L}X_i=-\chi_i,
\quad X_i^\dagger=-X_i+\chi_i.
\]

이 adjoint는 compact support 또는 소멸하는 boundary pairing에서 사용한다. 실제 boundary flux가 있으면 그 항을 보존한다. half-density/해당 Plancherel convention에서는 `d pi(X_i)+chi_i/2`가 나타난다. 이것을 물리적 force나 관측자 acceleration으로 다시 추가하면 중복이다. 물리적 정규기저의 시간 연결은 `C_t+C_t†=-Theta_N I`; fixed-Haar 등거리로 옮겼다면 `C_t+Theta_N I/2`를 사용한다. 출처: 식 (6.4)–(6.6), p. 10; 식 (11.64)–(11.69), pp. 76–77.

최소 판별시험은 `tau!=0`인 하나의 compact-support/zero-boundary 함수쌍에서 weighted integration-by-parts를 확인하고, `chi/2`를 제거한 대조 구현이 같은 식에 실패하는지 확인하는 것이다. `tau=0` 비교만으로 Class B 구현을 검증할 수 없다.

### 3.3 Gram, observer clock과 움직이는 basis

비직교 trial basis에서 일반화 고유문제와 projector는

\[
KU=GU\Lambda,\quad U^\dagger GU=I,
\quad P_I=U_IU_I^\dagger G
\]

이다. analysis는 `U†G`, physical detector는 실제 적분 row이며, 같은 trial space의 test `Bv`에 대해서는 `v†Ga`다. derivative의 retained range 밖 성분을 stiffness를 만들기 전에 버리면 다른 quadratic form을 푼다. 출처: 식 (6.8), p. 10; `eq:f10dual`, 식 (11.93), p. 87.

observer-clock 변환은 streaming·connection·collision·injection에 같은 `c²/E` 인자를 적용한다. normal coordinate time에서

\[
M_\alpha\dot a+Ka=c_u[a]+s_u,\qquad
(M_\alpha)_{ij}=\langle B_i,\alpha B_j\rangle,
\quad \alpha=p_N^{\hat0}/p_u^{\hat0}>0.
\]

`M_alpha`와 비교 Gram `G`는 일반적으로 다르다. `a=S(t)b`에 대해서는

\[
S^\dagger M_\alpha S\dot b+
(S^\dagger KS+S^\dagger M_\alpha\dot S)b
=S^\dagger(c_u[Sb]+s_u).
\]

이 관계는 고정 단위기저만 검사하면 놓친다. 비직교·비단위·시간의존 `S`와 비상수 `alpha`를 갖춘 manufactured finite system이 필요하다. 출처: 식 (6.11), p. 11; 식 (11.90)–(11.91), p. 87.

full `G(t)`-orthonormal `U(t)`에 대해서는 `C=U†G Udot`이고 `C+C†=-U†Gdot U`다. 물리적 evolution을 instantaneous eigenvalue만으로 대체하지 않는다. gap closing에서는 더 큰 isolated cluster 또는 fixed representation을 사용한다. 일반 unbounded-domain 정리는 U03에 남는다. 출처: 식 (6.9), p. 10; 식 (11.84), p. 82.

### 3.4 편광과 관측량

통합판의 ordered-screen convention은

\[
J=\tfrac12\begin{pmatrix}I+Q&U-iV\\U+iV&I-Q\end{pmatrix},
\quad P_+=Q-iU\;(s=-2),\quad P_-=Q+iU\;(s=+2).
\]

수동 basis 변화 `E'=ER(psi)`에서는 `J'=R^TJR`, `P_s'=exp(-is psi)P_s`다. 초기 COVSPIN donor는 `Ptilde_+=Q+iU=P_-`이며 donor angle `chi=-psi`다. BASS가 다른 일관된 convention을 사용하면 그 정의를 보존하면서 명시적인 adapter를 둔다. 이름만 보고 signed B를 뒤집거나 맞춘 것으로 표시하지 않는다. `BB`는 B 부호 오류를 검출하지 못하므로 signed B/EB와 trace 보존을 함께 검사한다. 출처: 식 (6.13)–(6.14), p. 11; 식 (11.114), p. 91; `covspin_controls.tex`, pp. 96–97.

temperature-weighted full-sky polarization의 Doppler weight `d=1`과 bolometric `d=4`는 별도 observable이다. `I_v=D^4 I_u`, `domega_v=D^-2 domega_u`이므로 bolometric angular L² 비교는 보통 unitary가 아니다. 같은 physical momentum window, screen endpoint와 detector를 맞춰야 covariance 비교가 성립한다. `d=1` pure-boost E/B control을 Bianchi의 일반 anisotropic propagation에 대한 B=0 조건으로 확대하지 않는다. 출처: `F11_error_protocol.tex`, p. 90; `editorial/bhif.tex`, pp. 11–12; A11 archived boost fixture.

### 3.5 충돌·force·source의 weak balance

mass-shell tangency `p·K=0`와 phase-space measure preservation은 별도 조건이다. compressible force에는 divergence 항이 필요하다. 공통 shell force, 실제 testing measure 및 boundary data를 지정하고, 시간변수 변환을 collision/source에도 같이 적용한다. 물리적 moment는

\[
N_O^a=c\int p^a\operatorname{tr}(OF)dP,\quad
T_O^{ab}=c\int p^ap^b\operatorname{tr}(OF)dP,
\quad dP=\mathcal N d^3p/p^{\hat0}.
\]

count에 trace와 별도의 동일 multiplicity를 중복 적용하지 않는다. 선택 test의 변화, force, momentum-window 및 spatial boundary flux를 weak Ward 식에 포함한다. source의 각 exchange leg를 한 번씩 합치며, 외부 electron bath와 field는 반대쪽 stress/evolution을 실제로 추가했을 때 닫힌 Einstein source가 된다. balanced pair를 두 번 더하는 오류는 총합 Ward residual만으로 발견할 수 없으므로 leg identity와 개별 exchange량도 비교한다. 출처: 식 (6.10)–(6.12), p. 11; 식 (11.92)–(11.94), p. 87.

cold elastic Thomson angular gain은 두 번째와 네 번째 moment를 모두 요구한다. 회수된 K10의 continuum eigenvalues는 `1, 7/10, 1/2`이고 multiplicity는 `1,5,3`이다. six-axis rule의 가짜 단위 고유값을 잡는 대조군을 유지한다. 이 네 번째 차수 정확성은 큰 wave number의 streaming accuracy와 별개의 조건이다. 출처: §22.4, p. 184.

### 3.6 cutoff·오차·실제 CMB readout

flat source-free spin streaming의 기준은 `exp(-ix mu)`, `x=c k Delta eta`이고,

\[
\mu\,{}_sY_{\ell m}=A_{\ell+1}^{sm}{}_sY_{\ell+1,m}
-\frac{sm}{\ell(\ell+1)}{}_sY_{\ell m}
+A_\ell^{sm}{}_sY_{\ell-1,m},
\quad A_\ell^{sm}=\frac{\sqrt{(\ell^2-m^2)(\ell^2-s^2)}}{\ell\sqrt{(2\ell-1)(2\ell+1)}}.
\]

없는 lower term은 0으로 처리하며 singular endpoint에서 식을 계산하지 않는다. `ell=0` diagonal도 0이다. `s=2,m=2`를 포함해야 spin diagonal 누락을 검출한다. 같은 입력의 characteristic quadrature와 finite matrix propagation을 비교한다. source-free single-rank 초기조건의 tail/Duhamel bound는 식 (11.125)–(11.126), p. 95에 있다. `L=6,x=14`에서 unit norm과 큰 실제 오차가 함께 나오는 대조군이 norm-only 통과 기준을 막는다.

field error는 unresolved content, retained dynamical error, reconstruction bias로 분해한다. 보존량 residual, 두 cutoff의 차이, stochastic uncertainty와 certified bound는 별도 필드다. time-dependent mass adjoint는 `-d(M†z)/dt+K†z=ell`; covector `q=M†z`를 사용하면 `qdot=K†M^-†q-ell`이다. 전자를 구현하면서 `Mdot`를 생략하거나 후자에 다시 추가하면 다른 방정식이 된다. 출처: 식 (11.99)–(11.109), p. 89.

stress의 instantaneous readout은 scalar angular rank 0–2로 구성할 수 있지만 그 순간식이 rank-2 dynamical closure를 뜻하지 않는다. angular L²만으로 unbounded momentum shell의 stress를 제어하려면 추가 weighted-tail 근거가 필요하다. CMB 출력을 `a_lm`, deterministic one-sky pseudo-power, ensemble covariance/C_l, likelihood로 구분하고 observable weight·recombination history·source/endpoint convention을 각각 선언한다. A11 full-CMB 항목은 unresolved 상태다.

## 4. 최소 회귀시험 묶음

아래는 실제 BASS 구현에서 연결할 시험 계약이다. 이번 이론 검토에서 BASS executable에 대해 수행한 결과로 표시하지 않는다. 자료에 없는 tolerance를 새 과학적 정확도 목표로 만들지 않는다.

| 시험 | 입력과 독립 비교 | 검출하는 오류 |
|---|---|---|
| 기하 adapter | I, II, V, IX의 실제 구조상수, Jacobi와 frame metric 비교 | 고정 flat/diagonal 가정, metric/frame 혼동 |
| Class B measure | `tau!=0`, zero-boundary 함수쌍, weighted integration by parts | modular sign/half-density 누락 |
| 비직교 moment | 양의 비단위 Gram, 직접 field 적분 vs `v†Ga` | coefficient를 moment로 오인 |
| tilted clock | 같은 physical distribution, 비상수 alpha와 momentum-window 변환 | `M_alpha=G` 가정과 source scaling 누락 |
| moving basis | 시간의존 비단위 S의 두 방식 evolution 비교 | `S†M Sdot` 누락/중복 |
| moving Gram | `U†GU=I` 및 그 도함수, fixed/moving detector 비교 | Gdot 항 오류, eigenvalue-only evolution |
| screen | 실제 2×2 coherency 회전 vs spin phase; signed B/EB | P± 이름 혼동과 angle 부호 오류 |
| observable boost | 동일 full-sky pure E 입력을 d=1과 d=4로 각각 전달 | bolometric과 temperature map 혼동 |
| spin recurrence | s=m=2, l0=2; characteristic quadrature vs Hermitian finite matrix | spin diagonal·endpoint·phase 오류 |
| norm negative control | L=6,x=14에서 norm과 state error를 각각 기록 | norm 보존을 정확도로 승격 |
| Thomson spectrum | six-axis와 GL×azimuth rule, eigenvalue/multiplicity 비교 | 가짜 collision invariant |
| Kasner stress | A01-K3의 같은 초기 데이터, 독립 ray/angle 적분 | shear redshift, Jacobian, stress 단위 오류 |
| weak exchange | 각 physical exchange leg와 total Ward residual; 고의 중복 대조 | 보존되는 이중계수/누락 reservoir |
| goal adjoint | 비상수 M의 manufactured finite trajectory | Mdot 위치/adjoint 부호 오류 |

Kasner A01-K3의 원래 비율은 `(0.2903108358732923, 0.21424389850783238, 0.03803346868272996)`이고 순서는 `(rho,Pz,Px)/rho0`다. 이는 prescribed vacuum Kasner에서 isotropic initial test radiation을 진화시킨 값이다. 후속 coupled I/V/IX fixture는 서로 다른 초기 공간기하를 사용하므로 같은 초기 총밀도만 맞춰 이 비율과 직접 빼지 않는다.

## 5. 개발계획의 변경 방향

현재 BASS 기능을 삭제하거나 새 틀로 전면 교체할 근거는 없다. 먼저 활성 API와 문서가 각 식의 convention/범위를 드러내도록 연결하고, 이미 있는 기능에 위 판별시험을 붙인다. 실제 코드에서 발견한 식·부호·normalization 불일치를 수정한 다음 해당 의존성만 재검증한다.

첫 묶음은 기하/관측자/측도 및 screen/observable 계약과 회귀시험이다. 공간 표현이나 움직이는 기저를 실제로 도입하는 경로에서만 nontrivial Gram·clock·moving-basis 계약을 해당 evolution consumer에 연결한다. 고정 orthonormal 각도 경로의 현재 specialization은 유지한다. 그 뒤 지원하는 Bianchi family별 실제 readout과 error budget을 확장한다. 기존에 지원하는 scientific route의 입출력과 효과를 보존하며, generic inversion·nonlinear collision·full CMB 목표는 필요한 구체적 연산자와 cosmological history를 갖춘 개별 연구 작업으로 유지한다.

## 6. 직접 읽은 BASS 구현과의 대응 (1092dd41 기준)

이번 검토에서 `intake_code/tip_files`의 SHA-검증된 `1092dd41` 소스를 읽었다. 상세 대조한 것은 `geom/lie.rs`의 LieData·canonical family 입력, `kinetic/spin_sht.rs`의 정의·analysis/synthesis·Stokes 변환, `kinetic/lie_hierarchy.rs`의 입력 계약·Gaunt coupling 생성·RHS, `kinetic/sky_spectrum.rs`의 도착방향·E/B 정의·Wigner recursion, `perturb/los.rs`의 source/receiver·tail 계산 경로, `research/bass_spin_c2f_20261202/{THEORY,CODING,DAG}` 및 R160 이론 문서의 범위·상태다. 모든 BASS 파일의 독립 코드심사를 수행한 것으로 세지 않는다.

| 1092dd41에서 읽은 실제 구현 | 이번 이관의 최소 변경 |
|---|---|
| `geom/lie.rs`는 대칭 N, STF shear, Jacobi `NA=0`와 13개 family 명칭을 이미 다룬다 | 공통 Lie 구조를 보존하고, 별도의 전역 spatial-domain·representation 계약과 연결한다 |
| `spin_sht.rs`는 고정 orthonormal local S² basis를 사용한다 | 현재 `G=I` specialization을 유지한다. moving-spatial Gram 항을 이 angular RHS에 새로 넣지 않는다 |
| `lie_hierarchy.rs`는 homogeneous bolometric carrier=4 및 실제 Class B angular drift를 포함한다 | `chi/2` global half-density 항을 중복 추가하지 않는다. 향후 spatial block에서만 그 convention에 맞춰 적용한다 |
| native `+2=Q+iU`, `−2=Q−iU`이며 Fourier pair는 독립 complex 값이다 | RKTE `P+=native_minus`, `P−=native_plus`를 같은 screen·direction에서 변환한다. conjugation은 일반 Fourier pair의 대체가 아니다 |
| `los.rs`는 propagation→arrival antipode에서 이미 helicity exchange를 수행한다 | convention adapter와 antipodal exchange를 구분해 중복 적용을 막는다 |
| `SkyResponse.tail`은 retained high-band power/total power 비율이다 | 진단량의 의미를 명시하고, flat Bessel/Duhamel bound와 별도 출력으로 다룬다 |
| 1092dd41의 spin DAG는 original node admission `+0`, state0 `27/459`, 나머지 세 상태 각각 `24/459`로 기록한다 | 새 조사·편집으로 원래 R118-C2F 완료 상태를 바꾸지 않는다. 미실행 432-family 계산이나 E6 temporal gauge 연구를 자동 착수하지 않는다 |

R166 후속 대조: `intake_r166/_rustcore/src/perturb/los.rs`의 SHA-256은 `7a58062999f3ba1c0337216fa91b454aae64757d44a9187296040b48bfd5d210`다. 1092dd41와의 직접 diff에서 차이는 tests/examples의 `BackgroundSettings.collisions` 및 rotation test의 fixed-step 경로 설정, 말미 newline에 한정되며 production receiver·source·tail 계산은 같다. GitHub compare 기록은 `4d27a995`가 31 commits 앞선 상태와 변경 123개 경로를 보여 준다. `geom/lie.rs`, `geom/group.rs`, `kinetic/spin_sht.rs`, `kinetic/lie_hierarchy.rs`, `kinetic/sky_spectrum.rs`는 그 변경 목록에 없다. 반면 `perturb/mode.rs`, `background.rs`, `algebra.rs`, `qevolve.rs` 및 IMEX 구현은 바뀌었으므로 해당 변경 전체를 이 이전 tip 검토로 인증하지 않는다.

기존 코드는 bolometric brightness의 `g^4`와 temperature `g`의 차이를 이미 서술하며, high-rank polarized initial boundary와 양쪽 helicity를 보존한다. 따라서 이번 변경은 그 성과를 보존하고 새로운 외부 규약과의 대응 및 정확도 출력의 의미를 분명히 하는 데 집중한다.

## 7. Dossier XI와 최종 RKTE의 관계

R165 Dossier XI는 일부 주장을 최종 RKTE의 요약보다 더 전개한다. 이전 RKTE의 unresolved 목록만으로 그 후속 유도를 무효화할 수 없다. 실제 `Dossier_XI_Bianchi_Harmonics_Plancherel.tex`의 §§1–6 및 Plancherel 절을 읽고 아래를 구분했다.

- `H=|a|²−sum Y_b²`의 **tensor connection-rough lower bound**는 공통 skew-adjoint form/domain과 실제 invariant connection을 전제로 보존할 수 있다. 이를 scalar-only 요약에 맞추려고 삭제할 이유는 없다. Hodge operator와는 구분한다.
- VIII 식은 universal cover의 `tau∈[0,1)`와 연속 discrete-series parameter를 실제로 포함한다. 단순히 정수/반정수 finite-cover 공식을 universal cover로 잘못 썼다고 판단할 근거는 없다.
- **실제 수정이 필요한 반례:** Catalogue의 모든 class B fibre가 one-sided confining이고 spectrum이 `|a|²`부터 연속이라는 문장은 자체 fibre 식과 충돌한다. `M=diag(2,−1)`, `q=(1,1)`이면 `tr M=1!=0`인 class B이고 `V(t)=1/4+exp(4t)+exp(−2t)`는 양쪽 무한대에서 발산한다. 최소값도 `1/4+3·2^(−2/3)>1/4`다. 이 1D Schrödinger fibre는 양측 confining branch이며, 원문의 보편적인 연속 스펙트럼 문장을 eigenvalue sign 및 nonzero q-component에 따른 구분으로 바꿔야 한다.
- 일반 unbounded operator의 common spectral representation에는 strong commutation과 domain 조건이 필요하며, 연속 스펙트럼에서는 common normalizable eigenvector basis가 존재하지 않을 수 있다. finite IX의 동시 대각화 결과는 유지한다.
- `bounded P`만으로는 `P(−Delta)(e,e)`가 유한한 diagonal kernel로 정의되지 않는다. `P=1`이 직접 반례다. heat kernel 등의 smoothing/적분가능 조건 또는 distributional 해석을 명시한다.

후자의 source 수정과 외부 문헌 전제 검토는 dossier 담당자가 맡는다. 이 보고서는 구체적인 이관 조건과 직접 반례를 전달하며 새로운 독립 전수심사를 추가하지 않는다.

## 8. 남은 의무와 근거 상태

U01은 일반 비콤팩트 coupled inversion/fusion, U02는 arbitrary quotient/spin lift, U03은 unbounded moving domains와 crossings, U04는 tilted vortical rest-space의 전역 문제다. U05–U07은 실제 collision/field stress, nonlinear non-LRS Einstein–Boltzmann, full polarized Class B LOS와 높은 cutoff를 다룬다. U08은 exact-V 외부 API의 특정 실행 실패, U09는 실제 recombination/full CMB/inference, U10은 일반 continuum certificate, U11은 옛 A10 raw input 미회수다. 이들은 각각의 범위를 유지하며 BASS 일반 기능의 실패나 불가능성으로 확대하지 않는다.

위 U번호는 RKTE 계보의 의무이며, 더 최근 BASS dossier가 별도 증거로 확보한 결과를 무시하거나 되돌리는 규칙이 아니다. 각 범위·조건에 맞춰 대조한다. U12의 편집 가능한 통합 소스와 빌드는 이번 최종판에서 확보됐고, U13의 전체 M12 독립 proof/campaign review는 여전히 미완료다. 이번 이론 검토는 소스의 식과 finite evidence를 구현 계약으로 이관한 `audited, not executed` 결과이며, 실제 BASS 시험 결과는 코드 담당자의 실행 기록으로 연결한다.

후속 실행 분리: 이론 이식 문서 자체의 BASS executable 검증 상태와 별개로, Dropbox dossier check 사본의 실행경로·종료코드를 교정하고 원래 finite predicate 20개 script를 재현했다. optional V1은 binary 부재로 SKIP, IX 7개 관측 진단은 이번에 미실행이다. `reviewed_checks/REPRODUCE.md`와 `CHECK_RESULTS.json`이 이 별도 실행의 권위이며, original DAG admission을 변경하지 않는다.
