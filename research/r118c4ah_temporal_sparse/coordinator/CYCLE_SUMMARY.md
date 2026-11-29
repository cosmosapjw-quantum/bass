# R118-C4AH 통합 연구 결과 — 2026-11-30 KST

이 회차는 각 프로젝트의 이론 R1–R10을 모두 push한 후 전역 이론 장벽을 확인하고 코딩 C1–C10으로 진행했다. 이 문서의 과학적 검토 기준은 C9이다. C9_RECEIPT.json은 57개 단계의 commit/tree/원격 일치와 순서를 검증한다. C10까지의 60개 최종 영수증은 최종 외부 보존 묶음 FINAL_RECEIPT.json에 별도로 기록한다. Git 영수증은 과학적 수용 판정과 구분된다.

## BASS

- 원 DAG 노드: R118-C2F-SOURCE-STATE-CALIBRATED-LIVE-RESONANCE-EVOLUTION-01. 상태는 partial이며 원래 수용 기준을 변경하지 않았다.
- 실제 source 구간 적분을 유지한 n4/n8 및 q1/q2/q4 시간 세분화와 압축 실험 총 8개를 완료했다. q1 상태/ledger는 C4AG와 정확히 일치한다.
- n8 광자 충돌 에너지 E_gamma (eV/H): q1 3.936833640977606e-7, q2 3.936799648060792e-7, q4 3.9367825803239715e-7. q2→q4 상대 차이 4.33545324699812e-6, 연속 차이 비 1.9916475846410246이다. q4에서 n4/n8 상대 차이는 0.011739895872216351이므로 이 관측량의 주파수 오차가 시간 오차보다 크다.
- 별도 연구: 양의 긴 edge를 단조 경로로 치환하는 압축. D=L_sparse-L은 양의 준정부호이고 D1=Dx=0이다. ker(L) subset ker(D) 조건 및 trace(L^+ D) 예산에서 L <= L_sparse <= (1+epsilon)L을 얻는다. 이는 실수 산술의 조건부 정리이며 float 저항 예산은 interval certificate가 아니다.
- 17행렬×3예산에서 에너지 행 상대 결함 최대 1.9473688169466332e-16. n8 snapshot, epsilon=.01에서 edge 29044→21088. 실제 q2 진화에서 충돌 에너지 변화 3.9358798400023165e-8 상대값이다.
- 극단적 degree 범위에 대한 degree-normalized solve, 양의 경로 항 직접 누적, disconnected kernel guard를 실제로 적용했다.
- 남은 과제: 주파수 수렴, source/gas 자체 진화의 물리적 closure. 현재 시간 시험은 prescribed source와 gas 조건이다.

## REC

- 원 DAG 노드: PR-05C2C1B2B1E1C. 상태 PARTIAL_ADVANCE_NOT_ADMITTED; 완료 노드 증가 0.
- 입자 수가 변하는 가스 에너지의 정확한 유한 차분 항을 포함했다. U_g=K_T C theta, Delta U_g=K_T C_mid Delta theta+K_T theta_mid Delta x.
- 광자 충돌 에너지 E_gamma>0은 광자 이득이며 가스 반작용은 -E_gamma이다. 실행한 kinetic_recoil 모델은 명시적 평균 입자 운동에너지 공급 E_kin=K_T theta_mid Delta x를 둔다. 이 항은 미시적 재결합 냉각률이 입증된 것이 아니다.
- 보정된 무공급 열 분기에서는 초기 Newton의 허용영역 이탈을 no-go로 선언하지 않고 허용 온도 5곳의 HII root를 조사했다. 첫 셀의 표 경계에서 남는 열 잔차가 측정되었으며 이 경로는 unresolved다. 원자율 표의 T_m/T_r 범위 [0.1,1]을 확장하거나 clamp하지 않았다.
- 총 6개 suite 실행 완료: 1773-cell full 5개와 256 원 구간의 512-step 시간 세분화 1개. kinetic_recoil의 n2/n4 E_gamma는 각각 2.1237641874050716e-6 / 2.1594271681779285e-6 eV/H, 최종 x는 .13893670586090337 / .13893796474097247이다.
- 독립 재계산의 full kinetic 가스 셀 에너지 절대 결함 최대 9.428911778585081e-16 eV/H; 누적 결함 약 7.16e-14 eV/H; 가스/광자 공유 증분 차이 최대 2.0578541117957402e-25 eV/H.
- kinetic_zero는 가스 recoil을 의도적으로 끈 대조군이며 2.1237641996463354e-6 eV/H가 가스 쪽에서 대응되지 않는다. 닫힌 총 에너지 모델로 판정하지 않았다.
- 온도 recoil on-minus-off 효과 -1.0767803814815124e-5 K는 n2→n4 온도 차이 -3.42306520906277e-8 K보다 크다. 광자 충돌 에너지와 x의 주파수 차이에 대한 결론을 온도에 일반화하지 않는다.
- retain-minus-cut E_gamma가 n2에서 +8.552156958066572e-8, n4에서 -6.19475493903744e-8 eV/H로 부호가 바뀐다. 최종 x 차이도 커져 물리적 ownership의 수렴은 성립했다고 볼 수 없다.
- 별도 연구: 실제 고정 기하 지연 이력 연산자 H 및 H^T. 55 target cells, 3 rays, 9 incoming/source channels, 모든 7 source coefficients; shape 7425×335097, nonzeros 81710. 기존 forward 상대 차이 2.410948755324702e-16, 전치 내적 gross 잔차 1.8570278686559604e-17, FD 상대 차이 최대 5.066886472507341e-11. 실제 선택된 채널은 중복 source가 없으며 270→312, 312→271의 비단조 대응이다. 예전 중복-channel 설명은 C10에서 명시적으로 교정한다.
- VigilODE의 pinned damped-moment ABI를 실제로 호출했으며 full kinetic 실행별 약 71,000회, 거부 0이다.
- 남은 과제: centre/exterior 전달량의 물리적 정규화, capture-weighted kinetic/binding provider, n8 및 full-clock 시간 수렴, nonlinear gas/limiter까지 합성한 이력 미분.

## REI

- 원 DAG AX11은 기존 바이너리로 ZERO/PLUS 각각 65536 accepted step을 추가했다. 각각 accepted 676208 / 675908, a=.06269214184351121 / .06268447721974202이다. a=.2에 미도달하므로 노드는 partial. 원 DAG 10/17, 확장 28/88 완료 수는 유지한다.
- 고정 스펙트럼의 EOS, native CI/RR/DR/CE/FF 및 두 Compton half-step을 합성한 nonphoto JVP를 구현했다. 4 native states×5 directions 중 18 nonzero (16 binary64 FD, 2 독립 MP80), 2 zero control을 확인했다. 작은 HeIII coupling은 binary64 차분 상쇄 실패를 보존한 뒤 고정밀 primal 차분으로 확인했다.
- full source 값 비교 gross 최대 5.658746505673724e-16, 3 spectral channel 비교 최대 1.3434993987748741e-15. native accepted output 5종은 이전 회차와 byte-identical이다.
- branch guard와 Gaunt knot의 적용 한계를 기록했다. y=z=0의 boundary-preserving H/thermal 방향은 e,I,w>0에서 검증했지만 full boundary Jacobian이나 high-temperature/clipped/thick branch의 포괄 검증은 아니다.
- 별도 연구: 고정 노드 mean-tilt curvature. t_i=v_i-mu, V=E[t^2], kappa3=E[t^3]에서 p_i''=p_i[(t_i^2-V)/V^2-t_i*kappa3/V^3]. 36 실제 노드 집합의 MP80 대조와 정규화/평균 제약을 확인했다.
- production Newton 교체나 속도 향상은 주장하지 않는다. AX11 exit10은 저장된 segment 경계이고 과학적 endpoint 수용이 아니다.

## 근거와 방법

식, 코드, 결과의 상세 연결은 각 scope의 THEORY/README/R1–R10/C1–C10/검증 JSON에 있다. PARENT_RESEARCH.json과 PARENT_R6.json은 문헌·CAS·도너 검토를 보존한다. PARENT_C9.json은 실제 구현과 수치 결과에 대한 통합 검토다.

VigilODE의 안정한 감쇠 모멘트, degree scaling/양의 누적, htt_base의 source owner와 증분 보존 및 안정한 증분 미분 아이디어를 문제별로 적용했다. 도너 저장소는 변경하지 않았다. 미시적 재결합의 rate weighting과 energy weighting 구분은 LaMothe & Ferland (2001), PASP 113, 165–168, DOI 10.1086/318623을 참고했으며, 해당 원전과 직접 유도는 PARTICLE_ENERGY.md에 있다.

## 보존 및 정리

REI의 정확한 바이너리와 체크포인트·출력을 pushed 분할 archive로 검증한 뒤 이번 회차의 생성 디렉터리 2개, 4005파일, 1493039784바이트를 제거했다. REC는 고유 checkpoint 계수 파일이 C9 Git tree에 없음을 root의 사전 검사에서 발견하여 삭제를 중단했다(삭제 0). C10에서 ignore 규칙에 걸리지 않는 이름으로 고유 계수를 push한 뒤 최종 root 검증과 정리를 수행한다. 이는 compressed NPZ container identity가 아니라 dtype/shape/배열 byte payload 보존이다.

기존 사용자 변경과 REI의 이전 untracked 디렉터리 4개는 보존한다. worktree prune dry-run은 삭제 후보 0개다. 중복 backup은 immutable Git blob과 byte-identical인 항목만 제거하고 미일치 항목은 유지한다. 최종 실제 정리 수치는 REI_CLEANUP.json, REC_CLEANUP.json, BACKUP_CLEANUP.json 및 최종 보존 manifest를 따른다.
