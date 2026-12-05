# Dossier XIII 지정 수식 검토

검토일: 2026-12-05. `Dossier_XIII_RKTE_BHIF_Integration.tex` 전체 458 lines를 읽고, 요청된 새 유도·표기와 `FULL-BOLTZMANN-CONTRACT.md` §4만 대조했다. 원문은 직접 수정하지 않았다. 읽은 파일 hash와 finite symbolic 결과는 `DOSSIER_XIII_REVIEW.json`에 있다.

## 필요한 교정

계약 §4의 structure constants 설명에 아직 `+ 2 delta^c_[a a_b]`가 남아 있었다. 이는 표준 antisymmetrization으로 읽으면 `a_b delta^c_a - a_a delta^c_b`다. 이미 교정된 JSON, XIII 식 `xiii:eq:structure`, native code의 `a_a delta^c_b - a_b delta^c_a`와 반대다. §4도 다음 explicit expansion으로 맞춰야 한다.

```text
C^c_ab = eps_abd n^dc + a_a delta^c_b - a_b delta^c_a
```

XIII의 해당 구조상수 식은 올바르다. 이 잔여 문제는 계약 Markdown에 있는 중복 전사 오류다.

## XIII 공식의 독립 확인

**Bessel majorant와 나머지.** `a_n=|x|^n/(2n-1)!! exp[x^2/(4n+6)]`이면, `|x|>0`에서

\[
\frac{a_{n+1}}{a_n}
=\frac{|x|}{2n+1}\exp\!\left[-\frac{x^2}{(2n+3)(2n+5)}\right]
\le\frac{|x|}{2n+1}.
\]

항 K까지 합산했을 때 생략된 첫 항은 `a_(K+1)`이다. 이후 모든 비율이 `r=|x|/(2K+3)` 이하이므로 `r<1`에서 나머지 `a_(K+1)/(1-r)`는 올바르다. 코드에서 사용한 `a_K q/(1-q)`, `q=|x|/(2K+1)`와는 기준 항이 다른 유효 upper bound다. 두 표현의 index를 서로 섞지 않으면 된다. Exact-operator tail 및 projected-generator Duhamel bound도 stated single-rank scope에 맞는다.

작은 명시 보완은 ratio 문장 앞에 `|x|>0`를 넣고, `x=0`에서는 모든 오차가 정확히 0이라고 적는 것이다. 현재 ratio를 문자 그대로 x=0에 대입하면 0/0이지만 bound와 code의 ExactZero 분기는 문제가 없다.

**광학깊이.** `tau(t)=integral_t^to alpha`이면 `taudot=-alpha`이고 `d(exp(-tau))/dt=alpha exp(-tau)`다. 따라서 `ydot+alpha y=s`의 적분인자는 `exp(-tau)`이며, t에서 관측시각까지의 attenuation도 `exp(-tau)`다. XIII는 endpoint convention을 정확히 설명한다. 일반 matrix propagator의 부호와 초기 boundary 항도 맞다.

**Doppler.** `D_o=E_obs/E_N`에서 `I_obs=D_o^4 I_N` 및 `dOmega_obs=D_o^-2 dOmega_N`는 서로 일관된다. Electron collision 식의 `D_e=E_N/E_e`를 별도로 정의하므로 inverse-ratio 혼동도 없다. `d=1` thermodynamic control과 `d=4` bolometric transport를 구분한 범위도 맞다.

**Moving Gram, mass와 adjoint.** `U^dagger G U=I`를 미분하면 `C+C^dagger=-U^dagger Gdot U`, `C=U^dagger G Udot`가 된다. `a=S b` 대입에서 `S^dagger M Sdot`가 나타나는 위치도 맞다. 제시된 2×2 witness는 SymPy 1.14.0에서 정확히 `Gdot+A^T G+G A=0`, `Gdot(0)=[[2,1],[1,-2]]`를 주었다. `-d(M^dagger z)/dt+K^dagger z=ell`과 invertible M에서의 covector 식 `qdot=K^dagger M^(-dagger)q-ell` 역시 정합적이다. 이 계산은 finite algebra 확인이며 unbounded operator 문제의 검증이 아니다.

**오차 이름.** L=6, x=14 예의 `0.8054318`은 donor에서 projected-state L² error다. XIII의 `state error`를 `projected-state L² error`로 명시하면 whole-state error와 혼동되지 않는다. 수치값을 바꿀 필요는 없다.

## 종결

지정된 XIII 수식에 새 부호·index·행렬항 오류는 발견되지 않았다. 교정이 필요한 잔여 항목은 계약 §4의 옛 structure-constant shorthand이며, XIII에는 x=0 domain과 오차 종류를 더 명시하는 두 가지 작은 보완을 제안했다. 전체 audit나 새 수치 캠페인은 수행하지 않았다.
