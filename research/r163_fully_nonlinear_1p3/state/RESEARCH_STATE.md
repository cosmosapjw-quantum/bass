# R163 Research State

Version: R163-v1, 2 December 2026. Intensity: deep (one full cycle in one session).
Branch: `research/r163-fully-nonlinear-1p3-20261202` (from R162b `3f5332dd`).

## Goal (user, verbatim)
"다음 연구 라운드를 진행해줘. 그리고 1,2치 섭동 외에 n차항에서 끊지 않는 fully nonlinear
perturbation을 이식하는게 최종 목적이야. 1+3 covariant PSTF tetrad-based formalism을 사용할거야."

Final goal: implement (port) fully nonlinear perturbations, not truncated at any order, in BASS,
using the 1+3 covariant PSTF tetrad formalism. This round delivers theory and plans; code is for
later rounds.

## Central question
Which formulation evolves inhomogeneous departures from a Bianchi background with no truncation
in perturbation order, inside the 1+3 orthonormal-frame PSTF formalism, and reduces exactly to the
homogeneous (Vols I, II) and linear (R160, Vol VIII, FBC) solvers?

## Answer reached (provisional)
Normal orthonormal frame (vorticity-free normal congruence), zero shift, background triad rotation,
CMC slicing as production gauge and fixed background lapse as verification twin. With prescribed
gauge sources the geometric and free-radiation system is a polynomial of degree two, so the
departure Delta from a Bianchi solution obeys an exact equation
dDelta/dt = N̄[J Delta + Q(Delta, Delta) + R(Delta)] (R from fluid and Thomson maps, evaluated
exactly). Direct time stepping of this equation is "all orders". Theory: dossier Volume IX
(`theory/volume_IX.tex`).

## Verified this round (scripts in `theory/checks/`)
- full normal-frame gravitational system (constraints and evolution), Omega sign mapped to the dossier;
- photon geodesic flow R, V; V = g x e; rigid co-rotation of direction and screen; omega_s = g.e;
- fully nonlinear PSTF intensity hierarchy, all coefficients for any k (checked for k = 3, 4, l <= 5);
- L = 0, 1 of the hierarchy reproduce energy and momentum conservation exactly (algebra).

## Active assumptions
- A1 Fixed lapse or CMC lapse; triad rotation prescribed; zero shift.
- A2 CDM as single-stream dust until shell crossing (detector stops the run).
- A3 Thomson operator of Vols II and VIII applies pointwise with local electron velocity and x_e.
- A4 Domain: compact quotients for I, II, VI0, VII0, IX; causal windows for VIII and class B.
- A5 Hardware for first implementation: one 8 GB GPU (RTX 3060 Ti class).

## Blockers and open items
- O1 PSTF E/B polarization couplings (R164-P1).
- O2 ONF form of the conformal initial-data method; MEMORY references M1–M4 to be checked.
- O3 Well-posedness proof for the coupled CMC + ONF + PSTF system (operational gate VN5).
- O4 Gauge dictionary between normal-frame CMC variables and the R160/FBC linear variables (NL4).
- O5 Cell-wise interface to rec_bianchi / rei_bianchi for local x_e.
- O6 IX/VIII high-l banded covariance (unchanged from Vol VIII).
- O7 Massive geodesic flow for Vlasov CDM and massive neutrinos (scope-dependent).

## User decisions needed
See `QUESTIONS.md` (Q1 physics scope and tiers; Q2 slicing; Q3 domains; Q4 CDM model;
Q5 statistics; Q6 hardware and l target; Q7 contract placement).

## Next minimal action
R164: (a) derive and check the PSTF E/B polarization couplings (same projection method);
(b) write the symbolic generator specification (NL0) and port the R163 checks to double precision
as its unit tests; (c) check MEMORY references M1–M4.

## R163b update (version R163-v2, 2 December 2026)

User decisions (19:06 KST): CPU only with classical optimization; no hard-coded multipole bounds,
L_max decided adaptively against the direction-grid solver; VigilODE used actively alongside IMEX;
Dropbox mirror of Volume IX and its checks approved.

Changes: Volume IX Addendum A (adaptive multipole rule I_HQ; factorized sparse photon operator,
Prop. 16.1, checked by `check_factor_sparsity.py`; exact JVP, Prop. 16.2; CPU layout; VigilODE roles
V1–V5; VN13–VN15); Section 12 table of accelerator configurations replaced by a scaling relation.

Assumption A5 is replaced: CPU only (tile sizes, threads and vector widths measured at start-up).

New open items: O8 tolerances tau_HQ, tau_L and the hysteresis factor; O9 VigilODE requests VX1–VX3;
O10 runtime budget (Q6 remainder).

Next minimal action (R164) adds: (d) prototype V0 (VigilODE adapter with exact JVP) on the R161
stiff-relaxation model and on a G2 toy, as the first VN13 measurement.
