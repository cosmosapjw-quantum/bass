# R163 Evidence Ledger

Round: R163 (deep research run), 2 December 2026.
Question: route to fully nonlinear (no truncation in perturbation order) inhomogeneous
Einstein–Boltzmann dynamics on Bianchi backgrounds in the 1+3 covariant orthonormal-frame
(tetrad) PSTF formalism.

Status codes: VERIFIED-NUM (checked by a script in `theory/checks/`), RETRIEVED (primary or
abstract-level source retrieved by search in R163), RETRIEVED-PRE (retrieved in the R163
searches made before the context compaction of this session; bibliographic details as recorded
then), MEMORY (recalled, not re-checked in R163; must not be used as a premise until checked),
INTERNAL (BASS dossier or earlier round).

## A. Internal evidence

| id | claim | source | status |
|---|---|---|---|
| I1 | Normal-frame (omega = 0) 1+3 ONF identities: Gauss, Codazzi, Raychaudhuri, energy, momentum, shear, a, n evolution, spatial Jacobi constraint, lapse relation u̇ = e(ln N) | `theory/checks/check_onf_identities.py`, `fit_onf_evolution.py`, `check_generic_evolution.py`, `check_spatial_jacobi.py` on a generic inhomogeneous metric (lapse and triad depend on all four coordinates) | VERIFIED-NUM, residuals 1e-17 to 1e-42 (finite-difference floor 1e-17 to 1e-27) |
| I2 | Generic index-form evolution: Jacobi identity for gamma^d_ab, Ricci evolution of K_ab = Gamma^0_ab | `check_generic_evolution.py` | VERIFIED-NUM (1.6e-27, 1.3e-41) |
| I3 | Photon geodesic flow in the normal frame: R = -H - sigma:ee - u̇.e; V = g x e with g = Omega + (a + u̇) x e + n e - (1/2) tr(n) e - e x sigma e (dossier Omega) | `check_onf_identities.py`, `check_spatial_jacobi.py` | VERIFIED-NUM (4e-18 FD floor; V = g x e at 6e-42) |
| I4 | Screen (polarization basis) transport is the rigid rotation db = g x b; screen rotation rate omega_s = g.e = Omega.e + n:ee - tr(n)/2 (dossier Omega) | `check_screen_rotation.py`, `check_spatial_jacobi.py` | VERIFIED-NUM (5e-42, 4e-41) |
| I5 | PSTF couplings of the operator -kR + V.grad_S for ranks l = 1..5, k = 3 and 4 (shear l+2, l, l-2; acceleration l+1, l-1; a l+1, l-1; n l+1, l-1; Omega preserves l) | `check_pstf_hierarchy.py` | VERIFIED-NUM (relative mismatch <= 4e-14) |
| I6 | Sign map: check scripts use Omega_chk = -Omega_dossier; dossier Vol II (2.25)-(2.26) has V containing W e = Omega x e and g = Omega + ... | Dossier Vol II (2.25)-(2.27); `check_onf_identities.py` output "-Omega x e" fits | VERIFIED-NUM + INTERNAL |
| I7 | Momentum constraint operator of Vol I (1.7) equals the homogeneous limit of the verified Codazzi equation | Dossier Vol I (1.7); I1 | INTERNAL + algebra |
| I8 | Vol VIII section 9 open items: (1) linearized equations with background q != 0 on the homogeneous slicing, (2) a gauge on that slicing with residual freedom and pure-gauge test, (3) constraint-satisfying initial data; E6 transverse sector open (VT9 decides); IX and VIII high-l banded covariance open | `research/r162_full_boltzmann_completion/theory/volume_VIII.tex` sections 5, 8, 9, 11 | INTERNAL |
| I9 | Vol I (1.6): 3R = -6a^2 - tr(N^2) + (1/2)(tr N)^2 for homogeneous slices; positive only in IX among class A types | Dossier Vol I (1.6); algebra for I, II, VI0, VII0, VIII, IX | INTERNAL + algebra |

## B. External literature

| id | source | claim used | status |
|---|---|---|---|
| L1 | H. van Elst, C. Uggla, CQG 14 (1997) 2673 | 1+3 orthonormal-frame equations; commutator convention [e_0,e_a] = u̇_a e_0 - (H d_ab + sigma_ab + eps_abc(omega^c + Omega^c)) e_b | RETRIEVED-PRE |
| L2 | R. Maartens, T. Gebbie, G. F. R. Ellis, PRD 59 (1999) 083506 | nonlinear covariant multipole equations for CMB brightness | RETRIEVED-PRE |
| L3 | G. F. R. Ellis, R. Treciokas, D. R. Matravers, Ann. Phys. 150 (1983) 455, 487 | covariant moment hierarchy of kinetic theory | RETRIEVED-PRE |
| L4 | K. S. Thorne, MNRAS 194 (1981) 439 | STF moment formalism for radiative transfer | RETRIEVED-PRE |
| L5 | C. Uggla, H. van Elst, J. Wainwright, G. F. R. Ellis, PRD 68 (2003) 103502 | scale-invariant ONF variables for generic inhomogeneous cosmology | RETRIEVED-PRE |
| L6 | H. van Elst, C. Uggla, J. Wainwright, CQG 19 (2002) 51 | G2 cosmologies in ONF dynamical-systems form | RETRIEVED-PRE |
| L7 | D. Garfinkle, PRL 93 (2004) 161101; 2005 follow-up | numerical evolution of scale-invariant tetrad equations without symmetry | RETRIEVED-PRE |
| L8 | H. van Elst, G. F. R. Ellis, PRD 59 (1999) 024013 | first-order symmetric hyperbolic form of the 1+3 ONF Einstein–fluid equations for suitable gauge choices | RETRIEVED-PRE |
| L9 | D. Langlois, F. Vernizzi, PRL 95 (2005) 091303; PRD 72 (2005) 103501 | nonlinear covariant curvature perturbation zeta_a, conserved on large scales for adiabatic fluids | RETRIEVED-PRE |
| L10 | C. Y. Cardall, E. Endeve, A. Mezzacappa, PRD 87 (2013) 103004 | conservative 3+1 general-relativistic Boltzmann equation | RETRIEVED-PRE |
| L11 | M. Shibata, H. Nagakura, Y. Sekiguchi, S. Yamada, PRD 89 (2014) 084073 | conservative GR Boltzmann formulation for numerical relativity | RETRIEVED-PRE |
| L12 | R. Akaho et al. (2021) | full Boltzmann radiation transport coupled to numerical relativity (method contrast) | RETRIEVED-PRE |
| L13 | T. Gebbie, G. F. R. Ellis, Ann. Phys. 282 (2000) 285 | 1+3 covariant CMB anisotropy formalism | RETRIEVED-PRE |
| L14 | C. G. Tsagas, A. Challinor, R. Maartens, Phys. Rep. 465 (2008) 61 | review of 1+3 relativistic cosmology | RETRIEVED-PRE |
| L15 | G. W. Pettinari et al., arXiv:1302.0832 (JCAP 2013), SONG | second-order Einstein–Boltzmann code; quadratic sources give mode coupling at second order; compared with CMBquick and CosmoLib2nd | RETRIEVED (R163) |
| L16 | C. Fidler et al., arXiv:1401.3296 | intrinsic B modes from second-order effects at recombination | RETRIEVED (R163) |
| L17 | arXiv:1409.2461 | second-order treatment becomes invalid at late times; dominant late-time effect is lensing | RETRIEVED (R163) |
| L18 | Z. Huang, F. Vernizzi, arXiv:1212.3573, CosmoLib2nd | second-order Poisson-gauge Einstein–Boltzmann code | RETRIEVED (R163) |
| L19 | H. J. Macpherson, P. D. Lasky, D. J. Price, PRD 95 (2017) 064028 | 3D numerical-relativity cosmology (Einstein Toolkit), fourth-order convergence, 1e-3 agreement with linear theory, fluid matter | RETRIEVED (R163) |
| L20 | J. B. Mertens, J. T. Giblin, G. D. Starkman, PRD 93 (2016) 124059, CosmoGRaPH | BSSN cosmological simulations in full GR | RETRIEVED (R163) |
| L21 | E. Bentivegna, PRD 95 (2017) 044046; E. Bentivegna, M. Bruni, PRL 116 (2016) 251302 | automatically generated NR cosmology code; perfect-fluid inhomogeneous NR | RETRIEVED (R163) |
| L22 | A. Ashtekar, J. Samuel, CQG 8 (1991) 2191 | class B Bianchi models cannot occur with closed topologies | RETRIEVED (R163, abstract) |
| L23 | T. Koike, M. Tanimoto, A. Hosoya, J. Math. Phys. 35 (1994) 4855 (gr-qc/9405052) | with the Bianchi group: no compact quotients for class B and for type VIII; IX admits lens and prism quotients; class B metrics may compactify only when the isometry group is larger | RETRIEVED (R163, full-text summary) |
| L24 | J. D. Barrow, H. Kodama, gr-qc/0012075 | compact Bianchi V and VII_h universes must be exactly isotropic | RETRIEVED (R163, abstract) |
| L25 | H. V. Fagundes, gr-qc/9805103 | restates KTH: class B compactifiable only if the isometry group has dimension > 3 | RETRIEVED (R163) |
| M1 | J. W. York, PRL 82 (1999) 1350; G. B. Cook, Living Rev. Relativ. 3 (2000) 5 | conformal method; on CMC slices the momentum constraint decouples from the Hamiltonian constraint | MEMORY |
| M2 | L. Andersson, V. Moncrief, Ann. Henri Poincaré 4 (2003) 1 | local well-posedness of Einstein equations in CMC spatially harmonic gauge (elliptic–hyperbolic) | MEMORY |
| M3 | Y. Choquet-Bruhat, Ann. Inst. Fourier 21 (1971) 181 | local Cauchy problem for Einstein–Liouville (Vlasov) | MEMORY |
| M4 | A. Challinor, CQG 17 (2000) 871 | covariant E/B tensor-multipole expansion of linear polarization | MEMORY |

## C. Conflict matrix

| topic | sources | conflict | resolution |
|---|---|---|---|
| sign of Omega | dossier Vol II (Omega via W = [Omega x]) vs R163 check scripts | opposite signs | Vol IX uses the dossier sign; scripts keep Omega_chk = -Omega and say so (I6) |
| meaning of "nonlinear" | SONG/CosmoLib2nd (second order) vs NR cosmology (all orders, fluids only) | different targets | Vol IX defines "fully nonlinear" as solving the exact Delta-form without expansion; second order is one Picard step of the same equation |
| compactness of VIII | cocompact lattices exist in the universal cover of SL(2,R) as a Lie group vs KTH statement that compact quotients with the Bianchi group are excluded for VIII | apparent | KTH is used as the operative statement (L23); the general-VIII compact-domain route is not taken; causal-window domains are planned instead. The group-theoretic reason is not re-derived here (note N7 in NEGATIVE_RESULTS) |

## D. Gaps

1. No retrieved source couples fully nonlinear GR to a full photon Boltzmann hierarchy with
   polarization on anisotropic Bianchi backgrounds. The search was limited (three R163 queries
   plus the earlier seven); absence is not established.
2. MEMORY items M1–M4 need checking before the initial-data and well-posedness sections are
   used as premises.
3. Nonlinear PSTF couplings of the E/B polarization multipoles are not derived (R164).

## E. R163b additions

| id | claim | source | status |
|---|---|---|---|
| I10 | BASS IMEX core: additive IMEX with closed-form implicit solves; exact-collision Strang has transfer (z/2)coth(z/2), IMEX pairs with equal abscissae keep the collisional slow manifold (R161 Propositions 2, 3); FBC allowed numerics ARK3(2)4L[2]SA default, Strang only as control | `_rustcore/src/ode/imex.rs`; `research/r161_cloud_approxfree_dual/THEORY.md`; `docs/FULL-BOLTZMANN-CONTRACT.md` section 6 | INTERNAL |
| I11 | VigilODE interface at commit 8d0c791: `OdeProblem` (rhs, optional batch rhs, dense Jacobian or JVP required, partial_t, dense mass matrix); matrix-free RODAS5P path; Krylov GMRES, LGMRES, GCRO-DR; BDF, Radau, exponential candidates; preconditioners None/Jacobi/Direct (last two need explicit W); outputs at scheduled times; README: active method switching is a research target | github.com/cosmosapjw-quantum/vigilode (`crates/rodas5p-integrators/src/problem.rs`, `integrate.rs`, `sequential.rs`; `crates/rodas5p-core/src/solver_types.rs`, `operator.rs`; README) | RETRIEVED (R163b, repository read) |
| I12 | Factorized photon operator: no coupling outside the selection rules; at most 6 (shear), 6 (n), 4 (u-dot, a, S_1, S_2), 2 (S_3, Omega), 1 (H) nonzeros per row; central-difference JVP exact to 2e-13 for s from 1e-3 to 1e3 | `theory/checks/check_factor_sparsity.py` | VERIFIED-NUM |
