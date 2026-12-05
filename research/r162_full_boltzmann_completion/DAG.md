# FBC DAG — current human view

Revision 2026-12-05 / FBC 1.3.1. Machine authority: `DAG.yaml`. The 69 R166 IDs, hard/soft edges and execution order are preserved. The seven broken flow-map titles are corrected.

## Milestones

| Milestone | Execution order | Gate rows |
|---|---|---|
| M0 | X0.1, X0.2, V0.1, X0.3, X1.1, X1.2, X2.1, X3.1, X3.2 | SW1, SW2, SW3, SW4, SW7, REP2, REP3, SCI3, SCI17, VG2, VG3 |
| M1 | Q1.1, H1.1, V1.1, Q2.1, H1.2, Q3.1, Q4.1, V1.3, V1.4, X4.1, X5.1 | XB1, XB2, XB3, XB5, XS1, SCI1, SCI2, SCI6, SCI9, SCI10, NUM2, NUM3, NUM7, XNP1, VG1, VG4, LOS-RAY |
| M2 | H2.1, H2.2, V1.2, Q5.1, X4.2, X5.2, L1.1, X5.3, X3.3 | XB4, SCI13, SCI14, XS1, SCI6, NUM6, LOS-HQ, LOS-TILT |
| M3 | X6.2, X6.1, L1.3, H3.1, X9.0, H3.2, H4.1, Q7.1, Q7.2, H4.2, Q7.3, Q7.4, L1.4, Q7.5, X7.1 | XM1, XM2, SCI7, SCI8, SCI12, SCI15, SCI16, NUM4, NUM5, NUM8, LOS-HQ, LOS-ALLRANK, LOS-P2 |
| M4 | H5.1, H5.2, L1.5, Q8.1, X8.1, B2.1, H5.3, Q8.2, X8.2 | SCI11, NUM6, REP1, XC1, SCI5, XHL1, XM1, LOS-BOOST, LOS-P1 |
| M5 | Q6.1, L1.6, B0.1, B1.1, B1.2, L1.2, B1.3, B1.4, B1.5, H6.1, Q9.1 | SCI18, XFS1, SCI3, LOS-B, LOS-SPEC |
| M6 | X9.1, V2.1, X9.2, X10.1, X11.1 | PERF1, PERF2, REP4, SW1, SW3, VG4 |

## Tasks

| ID | Title | Hard prerequisites | Gate | RKTE requirements |
|---|---|---|---|---|
| X0.1 | Baseline receipt | none | none | BASS-RKTE-15 |
| X0.2 | Contract registry loaders | X0.1 | none | inherited |
| X0.3 | Traceability check and family lint | X0.2 | none | BASS-RKTE-15 |
| X1.1 | Coverage table with fail-closed checks | X0.2 | none | inherited |
| X1.2 | Problem, product and run skeleton | X1.1 | none | inherited |
| X2.1 | Shared constraint-satisfying initial data | X1.2 | none | BASS-RKTE-01 |
| X3.1 | Ionization provenance and expansion handshake | X2.1 | none | inherited |
| X3.2 | Ionization exchange with rec_bianchi and rei_bianchi | X3.1 | none | inherited |
| Q1.1 | Q Mode A IMEX in Python | X0.2 | none | inherited |
| H1.1 | H background matrix and truncation indicator | X2.1 | none | BASS-RKTE-11 |
| H1.2 | H closure policy on non-FLRW backgrounds | H1.1 | none | BASS-RKTE-11, BASS-RKTE-13 |
| Q2.1 | Residual-curvature transport in the explicit right-hand side | Q1.1 | none | inherited |
| Q3.1 | Polarized Q Mode A on IMEX | Q2.1 | none | BASS-RKTE-08, BASS-RKTE-12 |
| Q4.1 | Q species in Rust | Q3.1 | none | BASS-RKTE-10, BASS-RKTE-14 |
| X4.1 | H-Q background matrix, untilted | H1.2, Q4.1 | none | inherited |
| X5.1 | Mean sky in both families | X4.1 | none | inherited |
| H2.1 | Tilted fluids and Codazzi balance | X4.1 | none | inherited |
| H2.2 | Moving-electron Thomson in the H hierarchy | H2.1 | none | BASS-RKTE-12 |
| Q5.1 | Q moving electrons on IMEX | Q4.1, H2.1 | none | BASS-RKTE-12 |
| X4.2 | H-Q background matrix, tilted | H2.2, Q5.1 | none | inherited |
| X5.2 | Exact observer boost of the mean sky | X5.1 | none | BASS-RKTE-08, BASS-RKTE-09 |
| X5.3 | Mean sky to l_max by exact characteristics | X5.2, L1.1 | theory | inherited |
| X3.3 | Self-consistent ionization from rec_bianchi and rei_bianchi | X3.2, X4.1 | external | inherited |
| X6.2 | Shared perturbation sector | X4.1 | none | inherited |
| X6.1 | Mode basis and guard enforcement | X6.2 | none | inherited |
| H3.1 | Mode cost and cubic background interpolation | X6.2 | none | inherited |
| X9.0 | PERF2 tracking from M3 on | H3.1 | none | inherited |
| H3.2 | Wave-aligned frame with azimuthal truncation for H modes | H3.1, X6.1 | none | BASS-RKTE-07 |
| H4.1 | E6 gauge-safe sources on an anisotropic background brightness | X6.2 | theory | inherited |
| H4.2 | Polarized moving-electron term on an anisotropic background | H4.1, Q3.1 | none | BASS-RKTE-10 |
| Q7.1 | Q-perturbation transport | X6.2, Q3.1 | none | inherited |
| Q7.2 | Gravity, matter and Thomson in the Q-perturbation engine | Q7.1, X6.1 | none | BASS-RKTE-10, BASS-RKTE-12 |
| Q7.3 | Polarization and neutrinos in the Q-perturbation engine | Q7.2 | none | inherited |
| Q7.4 | Band-limit filter, indicator and k-domain | Q7.3 | none | BASS-RKTE-11 |
| Q7.5 | Q ModeRecord, line of sight and direct evolution | Q7.4 | none | inherited |
| X7.1 | H-Q mode agreement matrix | Q7.5, H3.1 | none | BASS-RKTE-13 |
| H5.1 | High-l FLRW validation against CAMB | H3.1 | none | inherited |
| H5.2 | Anisotropic covariance product in H | X6.1, H5.1 | none | BASS-RKTE-14 |
| Q8.1 | Q covariance product | Q7.5, H5.2 | none | BASS-RKTE-14 |
| X8.1 | H-Q covariance agreement | Q8.1 | none | inherited |
| B2.1 | Q characteristic form for every k | Q7.5 | theory | BASS-RKTE-11 |
| H5.3 | High-l anisotropic covariance in H | H5.2, H3.2 | theory | inherited |
| Q8.2 | High-l covariance in Q | B2.1, H5.3, Q8.1 | none | inherited |
| X8.2 | H-Q covariance agreement up to l_max | Q8.2, X8.1 | none | BASS-RKTE-13 |
| Q6.1 | Q Mode B on IMEX | Q5.1 | none | inherited |
| H6.1 | Tilted perturbations in H | H2.2, H5.2 | theory | BASS-RKTE-06 |
| Q9.1 | Tilted perturbations in Q | Q7.5, Q5.1, H6.1 | theory | BASS-RKTE-06 |
| B0.1 | Exact-basis framework | X6.1 | theory | BASS-RKTE-01, BASS-RKTE-02, BASS-RKTE-03, BASS-RKTE-04, BASS-RKTE-05, BASS-RKTE-07 |
| B1.1 | Exact mode bases for VII0 and VI0 | B0.1 | theory | BASS-RKTE-01, BASS-RKTE-02 |
| B1.2 | Exact mode basis for IX on SU(2) | B0.1 | theory | BASS-RKTE-01, BASS-RKTE-02, BASS-RKTE-04 |
| B1.3 | Exact mode basis for II (Heisenberg) | B0.1 | theory | BASS-RKTE-01, BASS-RKTE-02 |
| B1.4 | Exact mode basis for VIII | B0.1, B1.2 | theory | BASS-RKTE-01, BASS-RKTE-02, BASS-RKTE-04 |
| B1.5 | Exact mode bases for IV, V, VIh and VIIh | B0.1, B1.1 | theory | BASS-RKTE-01, BASS-RKTE-02, BASS-RKTE-03, BASS-RKTE-04 |
| X9.1 | Parallel performance and deterministic reductions | X8.2 | none | inherited |
| X9.2 | Profiling campaign and cost model for PERF2 | X9.1 | none | inherited |
| X10.1 | Run API, coverage document and usage notes | X9.2 | none | BASS-RKTE-14 |
| X11.1 | Final review, closeout and pull request | X10.1, X0.3, X3.2, X4.2, X5.3, X7.1, X8.2, Q6.1, V0.1, L1.3, L1.4, L1.5 | none | BASS-RKTE-15 |
| V0.1 | VigilODE adapter with fixed-method routes | X0.2 | none | inherited |
| V1.1 | H hierarchies on VigilODE RODAS5P | V0.1, H1.1 | none | inherited |
| V1.3 | Q direction grids on VigilODE | V0.1, Q4.1 | none | inherited |
| V1.4 | Ray families on Dopri5Ensemble | V0.1 | none | inherited |
| V1.2 | Tilted hierarchies on VigilODE | V1.1, H2.2 | none | inherited |
| L1.1 | RayMap from the observation event | X4.1, V1.4 | theory | inherited |
| L1.3 | Shared line of sight: two evaluators and sources of every rank | L1.1, X6.2 | theory | BASS-RKTE-05, BASS-RKTE-06, BASS-RKTE-13 |
| L1.4 | Tilted line of sight | L1.3, H2.2, Q5.1 | theory | BASS-RKTE-08 |
| L1.5 | Observer boost of the perturbation sky | X5.2, L1.3 | none | BASS-RKTE-08, BASS-RKTE-09 |
| L1.2 | RayMap on exact bases | L1.1, B0.1 | theory | BASS-RKTE-02, BASS-RKTE-03, BASS-RKTE-05, BASS-RKTE-07 |
| L1.6 | Spectral diagnostic and the reported temperature | Q6.1 | user:Q16 | BASS-RKTE-09, BASS-RKTE-14 |
| V2.1 | VigilODE route review for PERF2 | V1.1, V1.3, X9.0 | none | inherited |

This graph is a schedule, not a completion record. Soft dependencies permit independent work, not premature coverage claims. Theory/external gates require the actual equation mapping or input. The inherited critical-path candidate is not a measured timing estimate. B2.1 is required; exact bases are required for every curved family. Current entry: `PLAN-NEXT.md`.
