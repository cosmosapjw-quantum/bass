# R163 Roadmap: porting fully nonlinear perturbations into BASS

Theory: dossier Volume IX (`theory/volume_IX.tex`). Status: plan, not started. Milestones are
ordered by dependency; each closes only when its VN tests pass (Vol IX section 14). Nothing here
edits the Full Boltzmann contract (FBC) or the R162 DAG; proposals P1–P4 below need the user's
decision (QUESTIONS Q7).

## Theory tasks before code (R164)

| id | task | output | depends |
|---|---|---|---|
| R164-P1 | PSTF E/B polarization couplings to sigma, u̇, a, n, Omega | Vol IX addendum + `check_pstf_polarization.py` (spin-2 projection, same method as `check_pstf_hierarchy.py`) | — |
| R164-P2 | ONF form of the conformal method on CMC slices (triad rescaling, induced a, n) | Vol IX addendum + check on a conformally flat test metric | check M1 (York, Cook) |
| R164-P3 | Gauge dictionary: normal-frame CMC variables to R160/FBC linear variables | Vol IX addendum; feeds VN4 | — |
| R164-P4 | Check MEMORY references M1–M4 of the evidence ledger | ledger update | — |
| R164-P5 | Massive geodesic flow in the normal frame (Vlasov CDM, massive neutrinos) | only if QUESTIONS Q4 asks for it | Q4 |

## Implementation milestones

| id | milestone | content | acceptance | depends |
|---|---|---|---|---|
| NL0 | generator | one symbolic source (sympy) for P, J, Q of Vol IX (2.3), (3.3)–(3.12), (5.9); emits Rust kernels; the R163 scripts ported to double precision as unit tests | VN1 | R164-P1 for polarization terms |
| NL1 | homogeneous recovery | nonlinear kernels with Delta = 0 against the BASS background solver for all supported types | VN2 | NL0 |
| NL2 | G2 gravity and fluids | 1+1 code on a periodic interval: E, sigma, a, n, H or N, dust and baryon fluids; fixed lapse and CMC | VN3, VN5, VN6, VN12 | NL1 |
| NL3 | G2 photons | H family (PSTF intensity) and Q family (direction grid, polarization); Thomson via Vol II kernels; k = 3, 4 | VN7, VN9, VN10, VN11 | NL2 |
| NL4 | linear limit | Q switched off reproduces the FBC linear solvers through the R164-P3 dictionary; tilted backgrounds | VN4 | NL3, R164-P3 |
| NL5 | 3+1 compact class A | I on T^3 first, then II, VI0, VII0, IX; low resolution (<= 128^3), L_max <= 6, float32 storage | VN5, VN8 | NL4 |
| NL6 | observables | exact ray tracing (Vol IX (5.5)), line of sight (13.1), observer boost (X5.2), low-l maps and ensemble C_l | VN8, comparison with FBC at l <= 100 | NL5 |
| NL7 | performance | GPU kernels; memory plan for 8 GB; IMEX step control | budget set by QUESTIONS Q6 | NL5 |
| NL8 | causal-window domains | VIII and class B with boundary data from Vol VIII exact modes | VN5, domain-of-dependence check | NL5 |
| NL9 | Picard statistics | second Picard step against published second-order results; error bounds for the linear families (tier T3) | VN4 extension | NL4 |

## Indicators proposed for the contract

| indicator | meaning | fail-closed rule (to be set) |
|---|---|---|
| I_E | cond(E)/cond(Ē): coordinate distortion under zero shift | TBD |
| I_CMC | min V / max V and discrete condition number of -D^2 + V | fall back to fixed lapse for the step; report |
| I_Pic | Picard contraction estimate (only when Picard iteration is used) | TBD |
| I_grid | spatial-resolution convergence of the observed sky | TBD |
| I_SC | shell crossing of the dust fluid | stop the run |

Existing indicators I_L, I_mu, I_khat, I_rep, I_Delta, I_src keep their meaning.

## Proposals to the Full Boltzmann contract (not applied)

- P1. H6.1 and Q9.1 (tilted perturbations): mark the theory gate as closed by Vol IX
  sections 8.1–8.3 (Jacobian of the generated right-hand side about a tilted background in CMC
  slicing) and re-scope the implementation to "generate J at a tilted background" (NL0, NL4).
- P2. H4.1 transverse sector: keep open for the synchronous route; add VN8 as the pure-gauge test
  of the normal-frame route.
- P3. Register the indicators I_E, I_CMC, I_Pic, I_grid, I_SC.
- P4. Placement: either a third solver family "N" inside the FBC or a separate nonlinear contract
  that depends on FBC families H and Q for verification (QUESTIONS Q7).

## Risks and fallbacks

| risk | trigger | fallback |
|---|---|---|
| ill-posed free evolution | VN5 kill criterion | constraint damping; if still failing, F3 (BSSN-type gravity) with ONF photons |
| CMC non-invertible near IX | I_CMC | fixed lapse for affected steps |
| shell crossing | I_SC | stop; Vlasov or particles only if Q4 asks |
| memory | NL5 at 128^3 exceeds 8 GB | float32 storage, L_max 4, or 96^3 |
