# R118-C4AT: wing reference budget and regular-mode memory

Status: scoped implementation and finite calculations verified; original live resonance node remains **PARTIAL_ADVANCE_NOT_ADMITTED**. Baseline BASS4f429764 includes R153/R154. Current numerical closure is prescribed-owner, dilute linear-activity scalar COM; source feedback has not been activated.

## Wing quadrature

For identical offdiagonal frequency nodes within each angular group, sum positive kernel density over angle before common-quantile projection. This is an exact finite-sum rearrangement; same-cell angle-dependent nodes are explicitly refused. Full positive graphs and independent energy rows are retained alongside direct signed goals. New parents are434/416 for state0,1329,1773 and434/50 for886; all are disjoint from the previous6, giving8 of459 corrected parents per source.

The actual state0 parent434 control uses10,420,144 identical density samples. High/low n8/n16 edgeL1 differences≤5.46e-16 and energy-row differences≤9.28e-16. Projected samples fall20,840,288→400,232 (52.07×); observed parent CPU17.599→12.465s. This is one matched-rule observation on a shared host, not a universal speed claim.

Conditional holdout state1329 parent434 has old/new edgeL1 differences2.34%(n8),5.92%(n16). New order7→15 differences are5.13e-12/1.10e-11; angle1→2 at order15 differs~2.06e-14. These are finite quadrature discrepancies, not outward error bounds.

## Actual owner-clock trajectories

|n|prior C4AS recoil (eV/H)|C4AT recoil|increment|coarse-dual prediction|response mismatch|
|---|---:|---:|---:|---:|---:|
|8|3.937475192583951e-07|3.937535492990577e-07|6.030040663e-12|5.954794829e-12|7.524583387e-14|
|16|3.923017093210147e-07|3.923086502744419e-07|6.940953427e-12|1.251957252e-11|-5.578619090e-12|

Both trajectories complete3546 steps with positive stocks. Max number and energy ledger defects are3.284e-14 and6.044e-9; direct energy-row gross discrepancy≤9.674e-10. Original acceptance is unchanged. These histories use fixed owner gas/geometry/source and responsive linear absorption, not new self-consistent gas or Bose nonlinear dynamics.

The n16 coarse-dual prediction differs from its measured increment by44.56% of the prediction (about1.422e-5 of total recoil). The coarse dual is evaluated at another reference operator; this mismatch includes that change of linearization point and finite state response. It is not a pure second-order remainder. Refreshing the dual on the current reference is the next constructive step. All8-parent absolute and signed discrepancy budgets are in REFERENCE.json; the451 untested parents are not covered.

## Independent regular-mode result

For the R153 leading-curvature massless-neutrino scalar equation, radiation roots are(-1±sqrt(1−32f/5))/2. The familiar5/2 relative shear envelope applies above f=5/32; the critical root has a logarithm, and0<f<5/32 has a slower branch. At f=0 constant neutrino memory carries no shear. Generic matter-era memory gives delta_sigma≈−(16/5)f Psi_infinity/y, hence a relative y^-2 tail; only the zero-memory branch retains y^-5/2.

The exact scalar transfer is built from y^lambda2F1(lambda,lambda+3/2;2lambda+2;−y), its parameter derivative at the critical root, and an analytic f=0 basis. A60-digit analytic reference constructed independently of the ODE integrator and DOP853 agree within5.011e-12 over7 fractions/29samples. Five new generic matter cases from y100 through1e7 agree within2.528e-14; the last-decade relative exponents1.996996–1.997059 approach2. RK4 refinement gives orders4.084,4.044,4.023. These are statements about the prescribed scalar model. R153 D2.4 and native comments were corrected; all non-comment native source lines and all prior empirical CMB results are preserved.

## Reproduction and provenance

SOURCES.json, DONORS.json and IMPLEMENTATION_BASELINE.json bind sources. The VigilODE conservative restriction/signed-adjoint/physical-error-budget distinctions are reused as methods; no production ODE integrator is imported. Exact commands, exit codes, timings and log hashes are in COMPILE.json, RUNS.json and *_RUN.json. Outputs already exist; preserve them or choose a fresh scope before regenerating compiler output paths.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 run.py compile
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 run.py equivalence
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 run.py assemble
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 run.py replay
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 run.py regular
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 audit.py science
```

Theory is in THEORY.md, actual assertions in SCIENCE_AUDIT.json and RESULTS.json, original/independent DAG deltas in their JSON files. Parent C9 completed with scoped acceptance and the original scientific node open. R1–R10 and C1–C10 close this bounded cycle; no next cycle is started. Parent handles the verified backup and cleanup separately.
