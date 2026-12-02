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
