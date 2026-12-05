# BASS dossier 개정 기록 — 2026-12-05

## 개정 기준과 산출물

이번 개정은 VIII, IX_R164, X, XI, XII의 native TeX 본문을 직접 수정했다. 기존 본문의 구체적인 식, 가정, 증명, 적용범위, 상태 표와 초록을 함께 맞췄으며, 교차참조 문단만 덧붙여 기존 충돌을 남기는 방식은 사용하지 않았다. 원래의 유효한 결과는 보존했다. I–VII는 전체 본문을 읽고 최신 이관 조건과 대조했으나 새 명백한 오류가 발견되지 않았으므로 원본 PDF를 유지한다. 초기 Integrated의 아홉 장은 I–VII 대응 본문과 번호 정규화 후 정확히 일치한다. 전체 읽기·파일별 적용 범위는 `DOSSIER_REVIEW_COVERAGE.md`와 JSON에 분리해 기록했다.

native 기준은 GitHub `cosmosapjw-quantum/BASS`의 정확한 commit `4d27a99516a4efb2f348742b874cd50907856e00`이다. 이 기준의 VIII와 X에는 Dropbox 사본에 없었던 R165 후속 addendum이 포함된다. 이를 복원하고 본문에 반영했다. IX_R164, XI, XII의 native는 해당 Dropbox 사본과 byte-identical이었다. 전체 다섯 기준 파일의 Git blob identity를 connector metadata와 대조했다. Git blob SHA와 파일 SHA-256은 서로 다른 알고리즘·대상이므로 구별한다.

수정 사유는 RKTE–BHIF 2026-12-05 통합본, 각 dossier 자체의 정의·증명, 실제 체크 소스, 확인한 원전에서 가져왔다. RKTE 통합본이 어떤 과거 성과를 요약에서 생략했다는 이유만으로 그 성과를 낮추지 않았다. 특히 XI의 scalar 및 connection-rough Laplacian 하한과 VIII의 Plancherel normalization은 각각 유효한 유도와 명시적 문헌 근거를 유지했다.

## 원본과 내용 개정본 identity — 최종 조판 전

160건은 정확한 문자열 치환 작업의 개수다. 정리 수, 독립 물리 오류 수, 테스트 수 또는 BASS task 완료 수를 뜻하지 않는다. 각 치환의 원문, 수정문, 이유, 근거는 `DOSSIER_REVISION_MANIFEST.json` 및 권별 `*_changes.json`에 모두 들어 있다. `.tex.diff`는 정확한 R166 기준과의 unified diff다. 아래 output hash는 **content revision before final typesetting**을 식별한다. 이후 xurl, SHA 줄바꿈, 긴 수식의 동치 display 전환 등 조판 수정은 별도 `FINAL_LAYOUT_MANIFEST`의 before/after hash와 최종 build manifest를 따른다.

| 권 | 기준 SHA-256 | 개정 SHA-256 | 치환 수 |
|---|---|---|---:|
| VIII | `401fa706a09dd46cda68f4e8c1448792d688c09382e485e6c551d17108472714` | `100842da21ff80df609a73e9a3409ed77baa9e6f41dce0b28dd44714336f9b30` | 32 |
| IX_R164 | `d96c82e9e0379bee89a854c03254f5febdf6a7319726c454821ba43c717ed658` | `508b3cfda385a839427c2849e7b4e4ee2b8f06a3f56dd1903bb0ff2a4ed3f4d4` | 34 |
| X | `238844c752dff858df4818b981c952d800224ae3122ae49057aa7e99a438d519` | `d58da2e486d1e963d48f22a265f655935c7423777789f715e45b3947d0dd975d` | 32 |
| XI | `f4f884290b5a2ceb072e7d16e0065e0b8df79248ec48710e89f2a3a42896c150` | `ad94328da4464298bcc0d97ed0394ce4beb96bc3a39e98f4e714c1e2d2be8de2` | 34 |
| XII | `e8c57006f7af59cd31ebe2752bf93c532b594df37782b1f517840383fd6c5df1` | `b3e58e34dbece7186f976326b60fd2afc3414bb707935f08dcdd68ea4a382f3a` | 28 |

기준 소스 경로는 순서대로 `research/r162_full_boltzmann_completion/theory/volume_VIII.tex`, `research/r163_fully_nonlinear_1p3/theory/volume_IX.tex`, `research/r164_generalized_harmonics_frg/theory/volume_X.tex`, `research/r165_bianchi_covariant_harmonics/theory/volume_XI.tex`, `research/r166_bianchi_los_handoff/theory/volume_XII.tex`이다. 개정본은 Dropbox 원래 명명법을 유지하며 IX에는 `_R164`를 붙인다.

## VIII — 공간 조화해석, 섭동과 광선

공간 표현과 관측자 변환의 정의역을 분리했다. Bianchi group, cover 또는 quotient는 normal slice에 속한다. 일반 tilted observer의 에너지·screen·clock 변환이 이 spatial domain을 바꾸지는 않으며, vortical observer의 비적분가능 rest distribution을 새 Fourier 공간으로 취급하지 않는다. Haar/물리 측도, 경계, multiplicity 및 occurrence는 역변환·공분산의 입력이다. Class-B shifted derivative라는 대수적 항등식만으로 unweighted Hilbert–Schmidt Plancherel theorem을 주장하지 않는다. [S1, S2]

스펙트럼 하한은 quadratic-form domain 위의 자기수반 realization으로 서술했다. `H >= |a|^2`를 모든 class-B fibre의 정확한 연속스펙트럼 시작점과 동일시하던 문구를 제거했다. VIII의 K-type block은 무한차원이고 IX의 고정 j block은 유한차원이라는 차이도 본문에 반영했다. R166 addendum의 VIII density normalization `c1 c2 c3/(4 pi^2)`를 본문에 올리고 XI의 원전·유한 검산으로 연결했다. [S2, S3]

SU(2) ladder에 대한 비균일 근사를 고쳤다. `|m/j| <= 1-epsilon`인 bulk에서 계수는 `j sqrt(1-(m/j)^2)+O(1)`이며, 이를 `j+O(1)`로 바꾸려면 `m^2=O(j)`가 필요하다. 단순히 `|m| << j`라는 조건으로 `O(1)` 절대오차를 주장할 수 없다. derivative commutator의 `|C|/|kappa|` 규모는 localized packet과 안정성 없이 곧바로 field 또는 observable error bound가 되지 않는다. [S2]

열핵 sum rule에는 non-unimodular irreducible 표현에서 필요한 Duflo–Moore weight를 명시했다. flat Cartesian Fourier limit은 Bianchi I와 flat FLRW에 적용하고 curved FLRW에는 해당 공간 조화함수를 사용한다. 유한 heat coefficients는 정해진 analytic density family의 normalization을 검사하지만 unrestricted spectral measure를 유일하게 복원하지 않는다. [S2, S3]

canonical group-coordinate ray 방정식의 부호를 수정했다. `g^{-1} dot g = ((1-exp(-ad_X))/ad_X) dot X`와 forward propagation direction `+e`를 함께 쓰면 `dot X = +(ad_X/(1-exp(-ad_X))) epsilon`이다. 과거 광선은 이 방정식을 더 작은 normal time으로 적분한다. 과거 방향이라는 이유로 우변 부호를 다시 뒤집지 않는다. 이 convention은 기존 적분의 commutator `-1/2` 항과 일치한다. logarithmic chart의 비특이성도 조건에 넣었다. [S2]

FLRW에서 모든 solvable-group exponential 좌표의 ray defect가 영이라는 문구는 flat Cartesian 또는 적절한 round IX radial basis로 범위를 제한했다. shear displacement는 차원이 맞는 `r integral ||sigma|| ds`로 바꿨다. 수치 ray 적분 오차를 무조건 roundoff로 부르지 않는다. causality는 local hyperbolic evolution과 일관된 초기·경계 조건 아래에서 적용하며, elliptic constraints/lapse와 initial covariance는 별도의 전역 의존성을 갖는다. [S2]

top-band share와 two-cutoff difference는 indicator로 분류하고 continuum omitted tail의 인증과 구분했다. source/readout가 low-rank라는 사실은 dynamics closure를 제공하지 않는다. 물리 Gram norm, moving basis connection, clock mass matrix, 재구성·필터·quadrature·output error를 각각 표시하도록 본문에 연결했다. Hubble normalization은 `H != 0` 구간에서만 적용하고 regular maximum expansion에서는 정상적인 normal-length 방정식을 유지한다. [S1, S2, S4]

## IX_R164 — 완전 비선형 방정식과 실제 구현 범위

기하와 collisionless/free-radiation의 polynomial sector는 보존했다. 일반 matter/collision의 비다항 함수가 존재한다는 사실을 명시하고 전개를 일관되게 정의했다. 전체 우변을 `F=P+A`로 두면 선형 연산자는 `J = D(P+A)|barU`이다. 잔여 비다항 항은 `R(Delta)=A(barU+Delta)-A(barU)-DA|barU Delta`로 정의한다. 이에 따라 `Delta` 식, JVP 식, 증명의 polynomial 항을 함께 수정했다. polynomial Taylor 항에는 `DP`가 들어가며 full `J`를 다시 넣어 선형 collision을 이중 계산하지 않는다. [S2]

독립 검토에서 발견한 proof의 잔여 `P(barU+Delta)=P(barU)+J Delta+Q`도 `DP|barU Delta`로 정정했다. 이는 새로운 연산자 정의를 형식만 바꾸고 실제 증명을 그대로 두는 충돌을 제거한다. 이 변경과 VIII ray sign, SU(2) asymptotic 조건은 별도 담당자가 직접 대조했다.

정상 clock을 `N dt=ds=c dt_n`으로 명시하고, 실제 물리 속도를 `c`로 나눈 dimensionless velocity를 사용했다. 모든 reaction leg, radiation/matter/field exchange는 같은 clock과 measure에 한 번씩만 들어간다. total Ward sum만으로 서로 상쇄되는 중복 leg는 검출되지 않으므로 개별 교환량을 유지한다. number/energy 두 moment만으로 일반 spectral distortion을 복원하지 않는다. [S1, S2, S4]

CMC lapse의 fixed-slice uniqueness와 전역 CMC foliation의 존재·유일성을 구별했다. 선언된 CMC solve가 실패했을 때 한 단계만 fixed lapse로 몰래 전환하는 동작을 허용하지 않고, fixed-lapse route는 별도 비교 계산으로 취급한다. elliptic lapse `N[U]`를 제거하면 reduced evolution은 비국소 함수가 되므로 그 상태까지 finite quadratic/cubic polynomial이라고 주장하지 않는다. `H=0` chart degeneracy는 양의 coercivity margin이 있는 CMC elliptic operator의 실패와 동일하지 않다. [S2, S4]

homogeneous initial data와 이미 선택한 background solution은 서로 다르다. `Delta=0`은 모든 initial state가 그 background와 같을 때 유지된다. symbolic equation generator의 설계는 실행된 nonlinear consumer의 존재를 증명하지 않는다. 원래 gate table의 유도·open 항목을 유지하면서 실제 일반 collisional Einstein–Boltzmann solver acceptance와 분리했다. [S2]

VIII compact quotient의 R164 correction을 본문에도 반영했다. wavelength/grid conversion은 `k=2 pi/(N_cells Delta x)`로 고쳤다. second-order field로 `P22`를 계산하는 것과 `P13`까지 포함하는 complete one-loop power를 구별했다. LoS comparison은 source뿐 아니라 initial boundary, geometry, rays, quadrature를 포함한다. H/Q 비교는 물리 Gram norm과 차원이 있는 absolute floor를 사용하며, finite angular sampling의 aliasing·누락오차를 별도로 다룬다. [S1, S2]

## X — generalized harmonics, positive filters와 관측량

collision/detector가 angular rank에 block diagonal인 조건을 rotational equivariance와 해당 rest frame으로 한정했다. native BASS `p_{+2}=Q+iU`, `p_{-2}=Q-iU`, passive phase `exp(-is psi)`는 유지했다. RKTE ordered-screen 변수와의 label map은 `P_+=p_{-2}`, `P_-=p_{+2}`이다. propagation-to-arrival antipode와 helicity exchange는 이 map과 다른 단계이며, 일반 complex Fourier pair 전체를 복소켤레하는 동작으로 대체하지 않는다. signed B 및 EB를 sign control로 사용하고 BB만으로 부호를 검사하지 않는다. [S1, S2]

`d=1` thermodynamic polarization과 `d=4` bolometric field를 구별했다. 후자의 boost는 보통 angular L2에서 unitary가 아니다. 물리 Gram, clock matrix, adjoint covector 및 moving basis의 `dot S`와 `dot W` 항을 포함했다. complex 데이터의 adjoint에는 Hermitian transpose를 사용한다. [S1, S2]

positive filter가 positivity를 유지한다는 정리와 필터가 만드는 reconstruction bias를 구별했다. static moment extension이 dynamical cone invariance를 자동 보장하지 않는다. support atoms 자체가 unknown인 일반 moment problem을 곧바로 finite SDP라 부르지 않고, fixed grid에서 얻는 feasible inner approximation을 명시했다. [S2]

`exp(-tau |i-j|)` Schur taper는 PSD이지만 모든 거리에서 양수이므로 **dense**다. 이를 정확한 finite bandwidth라고 부르던 문구를 고쳤다. 실제 finite PSD taper로 `T_ij=max(1-|i-j|/(B+1),0)`를 제시하고 normalized shifted rectangular vectors의 Gram matrix라는 직접 증명을 넣었다. 기존 C5는 exponential taper를 검산한 것으로 보존하며 새 Bartlett taper를 이미 실행했다고 주장하지 않는다. [S2, S5]

linear propagator error identity는 generator, domain, initial data, source residual을 명시하는 조건부 항등식이다. boosted collision의 all-rank defect와 closure modification도 residual에 들어간다. 검사항목의 목록은 모든 공유 오류를 배제하는 kernel-inclusion theorem이 아니다. local uniqueness만으로 window restriction의 surjectivity, Mittag–Leffler condition 또는 derived inverse limit의 소멸을 증명하지 않는다. [S2]

SU(2)의 고정 radial j block에는 `ell=0,...,2j`가 포함되므로 radial label 하나가 sky multipole 하나를 뜻하지 않는다. round IX의 무차원 class angle과 physical radius의 관계를 구별했다. signed covariance에는 absolute `6j` 값만으로 부족한 phase와 projection coefficient를 유지한다. `H^{-3/2}` claim의 `j>0` 조건, convex functional의 실제 domain, cover/quotient의 local deterministic observation과 ensemble covariance의 차이를 명시했다. XI 후속 normalization 및 trace 결과가 반영된 R166 addendum을 보존하고 superseded open wording을 본문에서 정리했다. [S2, S3]

## XI — Plancherel, 연산자 domain과 trace bounds

`c_M=tr M/2`는 signed quantity이고 `|a|=|c_M|`임을 명시했다. scalar 및 connection-rough operator의 하한 `H>=|a|^2`는 quadratic form과 Friedrichs realization 아래에서 유지한다. 이를 Hodge Laplacian의 curvature terms까지 포함하는 명제로 확장하지 않는다. finite matrices의 common eigenbasis는 commuting 조건 아래의 결과이고 unbounded operators는 strong spectral commutation 및 연속 generalized spectrum을 구별한다. [S2]

모든 class B potential이 한쪽만 confining이고 spectrum이 `|a|^2`부터 continuous라는 문장은 자체 방정식과 충돌한다. 반례는 `M=diag(2,-1)`, `q=(1,1)`이다. 이때 `tr M=1!=0`이므로 class B이고

`H_q=-d^2/dt^2 + 1/4 + exp(4t) + exp(-2t)`

의 potential은 양쪽 무한대에서 발산한다. 해당 one-dimensional fibre는 two-sided confining/discrete이며 최소 potential은 `1/4+3*2^(-2/3)`이다. 본문은 exponent의 부호와 실제 nonzero q component에 따라 two-sided, one-sided, flat branch를 나눈다. 기존 하한 자체는 이 반례와 양립한다. [S2]

VIII Plancherel normalization은 원전을 확인하여 근거를 강화했다. Kitaev의 universal-cover `SL(2,R)` notes §4.4, 식 (76)–(79)는 사용한 Haar/K-type normalization에서 discrete `(2 pi)^(-2)(lambda-1/2)`와 principal `(2 pi)^(-2) s sinh(2 pi s)/(cosh(2 pi s)+cos(2 pi mu))` density를 명시한다. 기저와 Haar scaling을 dossier convention에 연결했다. 따라서 기존 heat test만으로 이를 유도했다고 하지 않고 imported theorem과 finite normalization check를 각각 유지한다. [S3]

streaming은 core에서 formal skewness를 증명한 후 complete flow realization의 조건을 붙인다. 하나의 Lanczos chain은 주어진 seed의 cyclic subspace를 다루며 모든 source와 전체 hierarchy를 자동 포함하지 않는다. bounded spectral multiplier라는 사실만으로 pointwise diagonal kernel가 존재하지 않으며 identity multiplier가 반례다. [S2]

Gauss depth n에 대응하는 Radau upper bound는 해당 조건 아래 n+1-node rule이다. moments와 operator domain을 명시했다. exact-arithmetic bracket theorem과 float64 check를 구별한다. 기존 H7(c)의 width `-2.4e-15`는 다시 관측되었으며 outward-rounded interval이라고 다시 이름 붙이지 않았다. 유한 heat coefficients가 특정 두-상수 density family를 식별하는 것과 전체 spectral measure의 uniqueness도 구분했다. [S2, S5]

## XII — 광선 적분, 관측자와 spectral mixing

observer까지 남은 optical depth가 `tau'=-alpha`일 때 integrating factor는 `exp(-tau)`이다. 원문의 proof에 있던 `exp(+tau)`를 고쳤으며 `d(exp(-tau) f)/dlambda=exp(-tau) J`를 직접 적었다. scattering gain이 full angular field에 의존하므로 이 Duhamel 표현은 controlled source identity이고 autonomous scalar closure는 아니다. [S2]

electron tilt가 source/opacity에만 들어간다는 명제는 prescribed fixed metric에서 유지한다. self-consistent Einstein–Boltzmann family에서는 tilted stress가 metric과 rays를 바꿀 수 있다. 하나의 background ray map을 여러 linear mode에 재사용하는 정리도 그 범위에 한정했다. 일반 nonlinear realization마다 달라진 geometry에는 그 geometry의 rays가 필요하다. [S2]

historical `c=1` 식에서 normal proper length `s=c t_n`로 units를 복원하는 절차를 제시했다. proper-second 모든 우변 rate에 공통 c가 붙고, optical depth와 Fourier phase가 dimensionless라는 것을 명시했다. `H=0`에서는 proper-time ray/opacity equation을 유지한다. equilibrium amplitude `c`는 speed of light와 혼동하지 않도록 `J_*`로 바꿨다. [S1, S2, S4]

flat FLRW의 phase는 `integral k_phys dt = q(eta_c,o-eta_c)`이다. 여기서 eta_c는 conformal time/length이며 e-fold eta와 다르다. fixed physical k fixture를 제외하고 proper-time interval에 상수 k를 곱한 `k Delta t`를 쓰는 식을 초록, 명제, 증명에서 고쳤다. spherical Bessel 표현의 범위도 flat FLRW라고 명시했다. [S2]

일반 `M_alpha dot F+K F=g`의 adjoint는 covector `q`에 대해 `dot q=K^dagger M_alpha^{-dagger} q`이고 source pairing은 `q^dagger M_alpha^{-1}g`다. detector terminal covector, physical Gram 및 moving basis connection을 함께 명시했다. H/Q 두 finite evaluator가 일치하는 것과 continuum convergence를 구별하고, 후자에는 stability, consistency, source regularity, quadrature 및 omitted-tail control을 요구한다. [S1, S2]

class-B harmonic을 실제 endpoint g에서 평가하면 `Q(g)=Delta(g)^(-1/2)<pi(g)psi,u>`이다. `+1/2`는 inverse endpoint를 사용할 때만 동치이므로 방향 convention을 명시했다. native screen label, arrival antipode, d1/d4 변환은 X와 동일하게 연결했다. [S1, S2]

blackbody mixing의 general-mean 해석을 수정했다. fixed reference template의 두 번째 coefficient와 fitted blackbody를 뺀 물리 y distortion은 다르다. 후자는 `y=Var(Theta)/2+O(Theta^3)`이며 uniform temperature shift에서는 영이다. 기존 L6의 mean-zero fixture에서는 `Var(Theta)=<Theta^2>`이므로 원래 numerical check는 그대로 유효하다. all-rank source의 문구도 zero perturbation과 symmetry cancellations를 배제하는 generic coupling statement로 맞췄다. [S2, S5]

## PDF identity 결함과 사용자 추가 XII

원래 `/dossier/Dossier_XI_Bianchi_Harmonics_Plancherel.pdf`는 파일명과 달리 실제 제목이 **BASS Research Dossier XII**이며, 원래 XII PDF와 byte-identical이었다. 2026-12-05 사용자가 추가한 `/dossier/volume_XII.pdf`도 실제 byte 비교에서 같은 파일이다. 세 파일은 모두 363,473 bytes, 10 pages, SHA-256 `0aab56f876c924f26b50d4aac80beb3522d70ede41a0155569ef49a7d2d6a9b7`이다. 파일 크기만으로 동일성을 추정하지 않았다.

새 파일의 Dropbox id는 `id:BSpOijBcT10AAAAAAEnlkg`, rev는 `661d7b6f2e3160af03d47`, server timestamp는 `2026-12-05T00:02:55Z`다. Dropbox content hash `5ad19dc3bcc70816b01bfb75b49766ab8f1cda497e2749a8bd8ef2611e770b7b`도 재계산하여 맞췄다. 새 원본은 별도 snapshot으로 보존했다. 따라서 필요한 조치는 XI native로 XI PDF를 새로 빌드하는 것이며, 제공된 실제 XII를 다른 내용으로 오인하지 않는다. 자세한 증거는 `intake_dropbox/pdf_identity_comparison.json`과 `newly_uploaded_XII_identity.json`이다.

## 실행 증거와 미실행 범위

`reviewed_checks/results/run_20261205/CHECK_RESULTS.json`에 실제 argv, cwd, dependency versions, input/log hashes 및 exit code가 있다. C1–C7 일곱 script, H1–H9 아홉 script, L1–L2/L3/L4/L6 네 script가 원래 predicate와 tolerance로 통과했다. V1은 optional binary 부재로 SKIP이다. IX의 일곱 script는 관측형 diagnostic이며 이번 PASS 수에 넣지 않았다. L5는 source에서 계획 항목이고 실행 script가 없다. [S5]

실행 사본의 변경은 XII helper의 portable import와 false predicate를 nonzero exit로 전달하는 수정이다. 과학식·grid·reference 값·tolerance를 변경하지 않았다. 강제 실패 대조는 원본 H4가 `FAIL`과 exit 0을 동시에 내고 교정 H4는 `FAIL`과 exit 1을 내는 결함을 재현했다. 이 대조는 물리 실패 관측값이 아니다. [S5]

위 결과는 finite numerical checks다. 일반 continuum completeness, 모든 quotient에서의 inverse transform, full nonlinear collisional consumer, 물리 reionization history, 전체 BASS DAG admission을 추가로 인증하지 않는다. I–VII의 기존 원자·핵·재이온화 numerical values를 이번 dossier 본문 검토가 새로 재실행한 것으로 표시하지 않는다. 모든 개정 TeX의 PDF 빌드 및 최종 출판 결과는 별도 build manifest가 최종 authority이며, 이 소스 변경로그 자체로 build PASS를 주장하지 않는다.

## 근거 파일

- [S1] `RKTE_BHIF_REVTeX_20261205/editorial/bhif.tex`, `tex/bhif/c04_F12.tex`, `tex/bhif/F11_error_protocol.tex`, `editorial/covspin_controls.tex`. 최종 report PDF SHA-256: `c27921611236c10444b1df956643af1a16df671232e0273ca8a83f132ecadf62`. 핵심 연결은 VI (6.1)–(6.15), 11.8–11.21, physical Gram/moving-basis/clock 및 COVSPIN finite negative controls다.
- [S2] 정확한 R166 commit의 다섯 native TeX, `intake_r166/native_dossier/`, 그리고 각 권 자체의 식·증명. 각 변경의 더 좁은 anchor는 `DOSSIER_REVISION_MANIFEST.json`에 들어 있다.
- [S3] A. Kitaev, *Notes on SL(2,R) representations*, arXiv:1711.08169v2 (2018), §4.4, (76)–(79), <https://arxiv.org/pdf/1711.08169>. 실제 해당 본문을 읽었다. Pukanszky DOI landing metadata를 전체 원문 proof 열람으로 세지 않았다.
- [S4] Dropbox I–VII 전체 PDF와 Integrated 본문. `intake_dropbox/pdf_text/`, `integrated_chapter_comparison.json`, `document_metadata_revisions.json`.
- [S5] `reviewed_checks/REPRODUCE.md`, `REPAIR_MANIFEST.json`, `results/run_20261205/CHECK_RESULTS.json`, `results/failure_exit_control/RESULTS.json`. 원본 checks는 `intake_dropbox/originals/dossier/`에 보존된다.
- 교차 검토: `THEORY_TRANSFER_REVIEW.md`. 수학적 변경의 근거와 별도 code/contract acceptance를 연결하되 서로 대체하지 않는다.
