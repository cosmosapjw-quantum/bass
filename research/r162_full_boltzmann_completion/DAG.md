# FBC DAG — human view

Machine authority: `DAG.yaml` (schema `bass.fbc_dag/v1`). Each node is one task of
`docs/superpowers/plans/2026-12-02-full-boltzmann-completion.md`. Lanes: X shared,
H hierarchy decomposition, Q direction grid without decomposition, B exact bases.
Dashed edges are soft dependencies (the node starts; a named upgrade waits).
Nodes marked (T) are theory-gated, (U) need a user answer.

```mermaid
flowchart TD
  subgraph M0[M0 foundations]
    X01[X0.1 baseline] --> X02[X0.2 contract loaders]
    X02 --> X03[X0.3 traceability and lint]
    X02 --> X11[X1.1 coverage]
    X11 --> X12[X1.2 problem and product]
    X12 --> X21[X2.1 initial data]
    X21 --> X31[X3.1 ionization handshake]
  end
  subgraph M1[M1 homogeneous parity, untilted]
    Q11[Q1.1 Q IMEX in Python] --> Q21[Q2.1 residual transport explicit]
    Q21 --> Q31[Q3.1 polarized Q]
    Q31 --> Q41[Q4.1 Q species]
    H11[H1.1 H matrix and indicator] --> H12[H1.2 closure policy]
    H12 --> X41[X4.1 H-Q background matrix]
    Q41 --> X41
    X41 --> X51[X5.1 mean sky both]
  end
  subgraph M2[M2 tilt and boost]
    H21[H2.1 tilted fluids] --> H22[H2.2 H moving electrons]
    H21 --> Q51[Q5.1 Q moving electrons]
    H22 --> X42[X4.2 H-Q tilted]
    Q51 --> X42
    X52[X5.2 observer boost]
  end
  subgraph M3[M3 perturbation core]
    X62[X6.2 shared sector] --> X61[X6.1 basis and guard]
    X62 --> H31[H3.1 mode cost]
    X62 --> H41[H4.1 E6 gauge-safe sources T]
    H41 --> H42[H4.2 polarized velocity term]
    X62 --> Q71[Q7.1 Q-pert transport]
    Q71 --> Q72[Q7.2 gravity, matter, Thomson]
    X61 --> Q72
    Q72 --> Q73[Q7.3 polarization, neutrinos]
    Q73 --> Q74[Q7.4 band limit, k-domain]
    Q74 --> Q75[Q7.5 record, LoS, direct]
    Q75 --> X71[X7.1 H-Q mode matrix]
    H31 --> X71
  end
  subgraph M4[M4 sky and covariance]
    H51[H5.1 high-l FLRW vs CAMB] --> H52[H5.2 H covariance]
    H52 --> Q81[Q8.1 Q covariance]
    Q81 --> X81[X8.1 H-Q covariance]
  end
  subgraph M5[M5 extensions]
    Q61[Q6.1 Q Mode B]
    H61[H6.1 tilted pert H T] --> Q91[Q9.1 tilted pert Q T]
    B11[B1.1 exact VII0 T] --> B12[B1.2 exact IX T]
    B21[B2.1 Q integral form U T]
  end
  subgraph M6[M6 release]
    X91[X9.1 performance] --> X101[X10.1 API and docs] --> X111[X11.1 closeout]
  end
  X02 --> Q11
  X21 --> H11
  X41 --> H21
  Q41 --> Q51
  X51 --> X52
  X41 --> X62
  Q31 --> Q71
  Q31 --> H42
  H31 --> H51
  X61 --> H52
  H41 -.-> H52
  H42 -.-> H52
  H41 -.-> Q75
  Q75 --> Q81
  Q51 --> Q61
  H22 --> H61
  H52 --> H61
  Q75 --> Q91
  Q51 --> Q91
  X61 --> B11
  Q75 --> B21
  X81 --> X91
```

## Milestones and gates

| milestone | nodes (serial order) | gate rows run at the end |
|---|---|---|
| M0 foundations | X0.1, X0.2, X0.3, X1.1, X1.2, X2.1, X3.1 | SW1, SW2, SW3, SW4, SW7, REP2, REP3, SCI3 |
| M1 homogeneous parity, untilted | Q1.1, H1.1, Q2.1, H1.2, Q3.1, Q4.1, X4.1, X5.1 | XB1, XB2, XB3, XB5, XS1, SCI1, SCI2, SCI6, SCI9, SCI10, NUM2, NUM3, NUM7, XNP1 |
| M2 tilt and boost | H2.1, H2.2, Q5.1, X4.2, X5.2 | XB4, SCI13, SCI14, XS1 |
| M3 perturbation core | X6.2, X6.1, H3.1, H4.1, Q7.1, Q7.2, H4.2, Q7.3, Q7.4, Q7.5, X7.1 | XM1, XM2, SCI7, SCI8, SCI12, SCI15, SCI16, NUM4, NUM5, NUM8 |
| M4 sky and covariance | H5.1, H5.2, Q8.1, X8.1 | SCI11, NUM6, REP1, XC1, SCI5 |
| M5 extensions | Q6.1, B1.1, B1.2, H6.1, Q9.1, B2.1 (optional) | rows of each node |
| M6 release | X9.1, X10.1, X11.1 | PERF1, PERF2, REP4, SW1, SW3 |

The serial order interleaves H and Q so that each family advances with the other and the
cross-checks (X4.1, X5.1, X4.2, X7.1, X8.1) run as soon as both sides exist.

## Critical path

X0.1, X0.2, X1.1, X1.2, X2.1, H1.1, H1.2, X4.1, X6.2, X6.1, Q7.2, Q7.3, Q7.4, Q7.5, Q8.1,
X8.1, X9.1, X10.1, X11.1.

Two kinds of gate sit beside it. H4.1 (E6, explicit G_v) decides whether the anisotropic
H covariance leaves fail-closed, and with it whether XM2 can be asserted. H6.1, Q9.1
(tilted perturbations) and B1.1, B1.2 (exact bases) need derivations that do not exist
yet. A blocked theory gate never stops the serial order: the controller records the
block, writes the to-research handoff, and moves to the next node whose hard
dependencies hold.

## What "done" means per lane

- H done: H1.1, H1.2, H2.1, H2.2, H3.1, H4.1, H4.2, H5.1, H5.2 and H6.1 complete, with
  their rows passing and coverage rows upgraded, and every theory-gated node either
  complete or recorded as blocked with a handoff.
- Q done: Q1.1 to Q8.1 and Q6.1 complete, Q9.1 complete or blocked with a handoff, B2.1
  decided by the user.
- Consistency done: X4.1, X4.2, X5.1, X5.2, X7.1 and X8.1 complete with the XB, XS, XM,
  XC and XNP1 rows passing.

## R162b update (user decisions of 2026-12-02 15:15 KST; dossier Volume VIII)

This section supersedes the milestone table, the critical path and the gate notes above
where they differ; `DAG.yaml` is updated accordingly and stays the machine authority.
New nodes: X3.2, X3.3, X5.3, X9.0, H3.2, H5.3, Q8.2, X8.2, B0.1, B1.3, B1.4, B1.5, X9.2.
Changed: B1.1 (VII0 and VI0), B1.2 (depends on B0.1), B2.1 (required, M4, theory gate),
X9.1, X10.1 and X11.1 (dependencies). Theory references point to dossier Volume VIII
(`theory/volume_VIII.tex`): D means derived there, O means open.

```mermaid
flowchart TD
  X31[X3.1 ionization handshake] --> X32[X3.2 exchange schemas]
  X32 --> X33[X3.3 ionization loop, external]
  X41[X4.1 H-Q background matrix] --> X33
  X52[X5.2 observer boost] --> X53[X5.3 mean sky to l_max, VIII s6 D]
  H31[H3.1 mode cost] --> X90[X9.0 PERF2 tracking]
  H31 --> H32[H3.2 wave-aligned frame]
  X61[X6.1 basis and guard] --> H32
  Q75[Q7.5 Q ModeRecord and LoS] --> B21[B2.1 Q characteristic form, VIII s8]
  H52[H5.2 H covariance] --> H53[H5.3 high-l covariance H, VIII s7]
  H32 --> H53
  B21 --> Q82[Q8.2 high-l covariance Q]
  H53 --> Q82
  Q81[Q8.1 Q covariance] --> Q82
  Q82 --> X82[X8.2 H-Q covariance to l_max]
  X81[X8.1 H-Q covariance] --> X82
  X61 --> B01[B0.1 exact-basis framework, VIII s1 s3 D]
  B01 --> B11[B1.1 VII0 VI0, D]
  B01 --> B12[B1.2 IX SU2, D]
  B01 --> B13[B1.3 II, D]
  B12 --> B14[B1.4 VIII, D and R]
  B01 --> B14
  B11 --> B15[B1.5 IV V VIh VIIh, D]
  B01 --> B15
  X82 --> X91[X9.1 parallel performance]
  X91 --> X92[X9.2 PERF2 campaign]
  X92 --> X101[X10.1 run API]
  X101 --> X111[X11.1 closeout]
  H22[H2.2 moving electrons H] --> H61[H6.1 tilted H, VIII s9 O]
  H61 --> Q91[Q9.1 tilted Q, O]
```

| milestone | serial order | gate rows |
|---|---|---|
| M0 foundations | X0.1, X0.2, X0.3, X1.1, X1.2, X2.1, X3.1, X3.2 | SW1, SW2, SW3, SW4, SW7, REP2, REP3, SCI3, SCI17 |
| M1 homogeneous parity, untilted | Q1.1, H1.1, Q2.1, H1.2, Q3.1, Q4.1, X4.1, X5.1 | as before |
| M2 tilt, observer boost, mean sky, ionization loop | H2.1, H2.2, Q5.1, X4.2, X5.2, X5.3, X3.3 | XB4, SCI13, SCI14, XS1, SCI6, NUM6 |
| M3 perturbation core | X6.2, X6.1, H3.1, X9.0, H3.2, H4.1, Q7.1, Q7.2, H4.2, Q7.3, Q7.4, Q7.5, X7.1 | as before |
| M4 sky and covariance to l_max | H5.1, H5.2, Q8.1, X8.1, B2.1, H5.3, Q8.2, X8.2 | SCI11, NUM6, REP1, XC1, SCI5, XHL1, XM1 |
| M5 extensions | Q6.1, B0.1, B1.1, B1.2, B1.3, B1.4, B1.5, H6.1, Q9.1 | SCI18, XFS1, SCI3 |
| M6 release | X9.1, X9.2, X10.1, X11.1 | PERF1, PERF2, REP4, SW1, SW3 |

Critical path (hard dependencies): X0.1, X0.2, X1.1, X1.2, X2.1, H1.1, H1.2, X4.1, X6.2,
Q7.1, Q7.2, Q7.3, Q7.4, Q7.5, B2.1, Q8.2, X8.2, X9.1, X9.2, X10.1, X11.1.

Gates after R162b. Theory gates whose derivation is now written (status D in Volume VIII):
H4.1 (transverse sector decided by the pure-gauge test VT9), X5.3, B0.1, B1.1, B1.2, B1.3,
B1.4 (Plancherel constants fixed by the sum rule), B1.5, and the Bianchi I and semidirect
parts of H5.3 and B2.1. Still open (status O): tilted perturbations (H6.1, Q9.1), the
high-l projection and the high-k characteristic kernels for IX and VIII, and the bandwidth
bound of the semidirect covariance kernel. External gate: X3.3 waits on rec_bianchi and
rei_bianchi. The controller records every blocked node with its handoff and continues.

## R166 update (2026-12-03; contract section 16, spec D22-D28, dossier Volume XII)

This section supersedes the R162b tables where they differ; `DAG.yaml` (69 nodes) stays the
machine authority. New lanes: L (shared line of sight) and V (VigilODE). New nodes: V0.1,
V1.1, V1.2, V1.3, V1.4, V2.1, L1.1, L1.2, L1.3, L1.4, L1.5, L1.6. Changed: X5.3 (hard
dependency on L1.1), H4.1 and Q7.5 (soft dependency on L1.3), H6.1 and Q9.1 (theory
references IX sections 8.1-8.3 and XII section 3), B1.4 (Plancherel constants derived, XI
Proposition 7.3), X9.0 (CPU-only report instead of the GPU question), X11.1 (dependencies).

```mermaid
flowchart TD
  X02[X0.2 contract loaders] --> V01[V0.1 VigilODE adapter, fixed methods]
  V01 --> V11[V1.1 H on RODAS5P banded]
  H11[H1.1 H background matrix] --> V11
  V01 --> V13[V1.3 Q grids on VigilODE]
  Q41[Q4.1 Q species in Rust] --> V13
  V01 --> V14[V1.4 rays on Dopri5Ensemble]
  V11 --> V12[V1.2 tilted on VigilODE]
  H22[H2.2 moving electrons H] --> V12
  X41[X4.1 H-Q background matrix] --> L11[L1.1 RayMap, XII s3 s4 D]
  V14 --> L11
  L11 --> X53[X5.3 mean sky by characteristics]
  X52[X5.2 observer boost] --> X53
  L11 --> L13[L1.3 shared LoS, two evaluators, all-rank sources, XII s4 s5 s9 D]
  X62[X6.2 shared perturbation sector] --> L13
  L13 -.soft.-> H41[H4.1 E6 sources]
  L13 -.soft.-> Q75[Q7.5 Q ModeRecord]
  L13 --> L14[L1.4 tilted LoS, XII s3 D, s7 I]
  H22 --> L14
  Q51[Q5.1 Q moving electrons] --> L14
  L13 --> L15[L1.5 observer boost of perturbation sky]
  X52 --> L15
  L11 --> L12[L1.2 RayMap on exact bases, class B I]
  B01[B0.1 exact-basis framework] --> L12
  Q61[Q6.1 Q Mode B] --> L16[L1.6 spectral diagnostic, user Q16]
  V11 --> V21[V2.1 route review for PERF2]
  V13 --> V21
  X90[X9.0 PERF2 tracking] --> V21
```

| milestone | serial order | gate rows |
|---|---|---|
| M0 foundations | X0.1, X0.2, V0.1, X0.3, X1.1, X1.2, X2.1, X3.1, X3.2 | R162b rows, VG2, VG3 |
| M1 homogeneous parity, untilted | Q1.1, H1.1, V1.1, Q2.1, H1.2, Q3.1, Q4.1, V1.3, V1.4, X4.1, X5.1 | as before, VG1, VG4, LOS-RAY |
| M2 tilt, boost, mean sky, ionization | H2.1, H2.2, V1.2, Q5.1, X4.2, X5.2, L1.1, X5.3, X3.3 | R162b rows, LOS-HQ, LOS-TILT |
| M3 perturbation core | X6.2, X6.1, L1.3, H3.1, X9.0, H3.2, H4.1, Q7.1, Q7.2, H4.2, Q7.3, Q7.4, L1.4, Q7.5, X7.1 | as before, LOS-HQ, LOS-ALLRANK, LOS-P2 |
| M4 sky and covariance to l_target | H5.1, H5.2, L1.5, Q8.1, X8.1, B2.1, H5.3, Q8.2, X8.2 | R162b rows, LOS-BOOST, LOS-P1 |
| M5 extensions | Q6.1, L1.6, B0.1, B1.1, B1.2, L1.2, B1.3, B1.4, B1.5, H6.1, Q9.1 | R162b rows, LOS-B, LOS-SPEC |
| M6 release | X9.1, V2.1, X9.2, X10.1, X11.1 | R162b rows, VG4 |

Critical path unchanged. Gates after R166: L1.1, L1.3 and L1.4 are theory-gated on dossier XII
sections marked D (open for the cases listed there); L1.2 carries the class B twist (I, row
LOS-B); L1.6 waits for the user's answer to Q16; H6.1 and Q9.1 now have a derivation route
(IX sections 8.1-8.3) and return NEEDS_CONTEXT only for steps that do not map to the engine.
The VigilODE lane has no theory gate; its pin is PROVISIONAL (Q15) and automatic selection
stays out of product paths (Q14).
