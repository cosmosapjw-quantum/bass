# R161-CLOUD 요약 (한국어)

브랜치 `research/r161-cloud-approxfree-dual-20261202`, 기반 1092dd41
(spin-c2f, R160 섭동 엔진 포함). 이론 10단계(T1-T10)와 코딩 10단계(C1-C10)를
단계마다 커밋·푸시했다. 상세는 THEORY.md, CODING.md, STATE.md.

## 핵심 결과

1. 기존 세 경로(H 배경, H 모드, Q)는 모두 정확 충돌 Strang 분할을 썼다. 이
   분할의 Chapman-Enskog 전달함수는 R_S(z) = (z/2) coth(z/2), z = 충돌률 x
   스텝으로 닫힌 형태로 유도되었다(명제 2). 강결합에서는 물리적 이완시간
   1/(f_2 nu) 대신 h/2 의 수치 점성이 들어간다.
2. 등가 횡좌표(c^E = c^I)를 가진 IMEX 쌍은 모든 nu h 에서 느린 율이 정확하다
   (명제 3). Kennedy-Carpenter ARK3(2)4L[2]SA 를 기본으로 Rust 공통 모듈
   `ode::imex` 를 만들었고, 암시 단계는 닫힌 형태(Thomson 블록, 바리온 끌림,
   Q 의 Woodbury)로 풀린다. TCA/FSA/RSA 나 시대 전환은 없다.
3. 순수 이론 P1: Bianchi 배경에서 편광 Thomson 의 1차 Chapman-Enskog 점성
   Pi = -(8/5)(Omega_gamma/(f_2 nu)) Sigma, f_2 = 3/4(편광), 9/10(비편광).
   BASS 와 무관한 독립 Legendre 코드로 2e-6 까지 확인.
4. 두 해법의 일관성: 같은 균질 문제에서 분해 계층(H)과 비섭동 full Boltzmann(Q)이
   충돌 없음부터 nu = 1e5 까지, 강한 전단(s = 0.25)까지 Q 각도 해상도 한계
   (1e-8 수준)까지 일치하고, 차이는 H 절단 L 을 늘리면 줄어든다. Bianchi VII_0
   에서는 4e-5 까지 수렴. 기존 Strang 경로에서는 H 와 Q 가 똑같은 수치 점성
   (비율 7.106966)을 공유하고 있었다.
5. 섭동 모드: k = 0.05/Mpc 에서 기존 Strang 은 재결합 시기 광자 소스를 O(1)
   틀렸고, IMEX 는 허용오차에 따라 수렴한다. FLRW C_l (l = 2-30) 은 CAMB 대비
   TT 0.26%, EE 0.18% (기존 0.78%, 0.33%). 비용은 기존의 4.6 배.
6. 분리 우주(P2): k = 0 모드가 전단 섭동된 두 Bianchi I 배경의 유한차분과
   전단·중성미자 사중극 수 1e-6, 광자 사중극 4e-4(배경 선형보간 한계)로 일치.
7. P3: Bianchi IX 스칼라 라플라시안 = 비대칭 강체 회전자. 평평 기호는 스펙트럼
   평균을 정확히, 분산을 1 - 3/(4j(j+1)) 까지 재현(트레이스 수준 2차 결함).
8. E6 은 메커니즘만 유도(HOLD), E7 가드는 기존 구현 유지 + 이론 보강.

## 정리

로컬 브랜치 21개(원격에 동일/포함 확인 후), /home/claude/work 의 R160 번들
207 MB 와 끝난 실행물 삭제. 워크트리는 main 만 남음. 복구: `git fetch origin <branch>`.

## 다음

Q IMEX 의 Python 바인딩, Q 잔여 곡률 재매핑의 명시부 편입, Mode B 암시 충돌,
모드 비용 절감, E6 의 G_v 명시 유도, 고차 l 의 CAMB 비교.
