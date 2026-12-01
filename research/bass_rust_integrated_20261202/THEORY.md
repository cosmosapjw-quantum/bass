# Five bounded theory/coding routes

All calculations use explicit source and receiver definitions. These are distinct
physical levels; do not compose a synthetic homogeneous geometry with the
linear FLRW perturbation transfer or the frozen REC line as if they were a
single solved cosmology. Metric signature (-,+,+,+). No new production admission.

## R1/C1: slow-fast hierarchy and structure preserving integrator

Use conformal length c eta in Mpc, Hc=aH/c, k in Mpc^-1, v=theta/k,
K=a ne sigma_T in Mpc^-1, R=3 rho_b/(4 rho_gamma). In the controlled flat
no-neutrino photon-baryon-CDM model R'=Hc R. In terms of
v=(vg+R vb)/(1+R), s=vg-vb, drag cancels from the momentum sum:
v'=[k(delta_g/4-F2/2)-Hc R v]/(1+R)+k psi.
s'=k(delta_g/4-F2/2)+Hc[v-s/(1+R)]-K(1+1/R)s.
The photon F2 and linear polarization P0,P2 collision block is
-K (I-u 1^T) z, u=(.1,.5,.1); 1^T u=.7. The inverse is
K^-1 (I+u 1^T/.3). Leading F2=32 k v/(45 K),
P0=5 F2/4, P2=F2/4. Slip at leading order
s=(k delta_g/4+Hc v)/(K(1+1/R)).
Writing u_time=log a, z_fast=Z1(q,t), the second-order correction
is D^-1 [f_fast(q,Z1)-d Z1/du_time], where D is the positive fast
collision block in this clock, and the derivative is along the slow flow.
The implemented directional centered difference has step 2e-5.
This is an asymptotic closure, not an exact invariant manifold. Switch using
max(k,Hc,|d log K/du_time| Hc)/K, with derivative term separately toggleable.
All modes use the same initial phi=1, first-order polarization/slip,
and Hamiltonian and initial phi' constraints. This is not exact
superhorizon initial data to all orders.

Each stage of the L-stable two-stage SDIRK with gamma=1-1/sqrt(2)
solves (I-gamma h A)y=b. Full hierarchy has one dense 11-variable
low-mode core plus two tridiagonal tails (ell>=3), each connected to the
core by one scalar link. Eliminate tails by Thomas factorization, then
solve the core and recover both tails. In exact arithmetic the Schur
complement gives the identical full stage. Check uneliminated residual.
Step doubling controls local errors; no claim of rigorous global error bound.
VigilODE source_owned_graph_schur and physical_error_budget provide the
structure/source-aware design; the new method is SDIRK2, not RODAS5P.
The six independent BDF controls use original vb/vg equations and common
opacity/IC/grid. LOS TT is sampled on the previous 1201 points ending z=500
and eight ell values, not a complete C_ell integral or CMBFAST/CLASS parity.

## R2/C2: non-diagonal finite Bianchi I

Fermi-propagated orthonormal frame, homogeneous non-tilted dust and radiation,
dimensionless units 8 pi G/3=1, c=1, H_initial=1. S is symmetric tracefree
physical shear. At u=ln a, D'=-S D/H and det D=1. Conserved comoving
covector labels n0, r=|D n0|, n=D n0/r; dOmega/dOmega0=det D/r^3.
Free streaming scales a^4 bolometric coherency by (r_new/r_old)^4.
The screen vector satisfies e'=n(e dot S n)/H and stays tangent and
normalized. Two successive minimum rotations through a midpoint ray
approximate this equation at second order. Geometry is propagated by
explicit midpoint and a matrix exponential of the midpoint S/H,
using a converged short-step Taylor series, not a projection of H.

With rho= rho_m+rho_r, pi=tracefree spatial photon stress, the system is
H^2=rho+S:S/6; H'=-(3 rho_m/2+2 rho_r+S:S/2)/H;
S'=-3S+3 pi/H; rho_m=rho_m0 exp(-3u).
The matter and radiation terms are computed from the transported positive
measure. H evolves independently; the Gauss residual is checked and
not set to zero by construction. RKTE's Einstein-Vlasov witness is
generalized here to nonaligned shear/pressure and real polarization.
Dynamical class B requires momentum constraints and spatial curvature,
not supplied by these equations.

For the prescribed Lie-frame direction equation (same original convention),
n'=-Sn+(n.Sn)n+Omega cross n+(Nn) cross n-A+(A.n)n;
(log r)'=-n.Sn; (log J)'=3 n.Sn+2 A.n.
Then rho'= -S:P+2 A.q for the expansion-factored energy,
where q is the angular flux and P the stress. This follows by differentiating
r^4 J and the angular measure. The 12 representatives use prescribed
constant S,N,A,Omega, not constraint-solved dynamical Bianchi cosmologies.
Omitting the 2 A.q term is demonstrably incorrect on class-B examples.

## R3/C3: discrete positive polarization and finite tilt

Represent real symmetric coherency B_i on an orthonormal screen E_i.
For positive angular weights w_i, define P_i=E_i E_i^T,
A=sum_i w_i E_i B_i E_i^T, L_i=(3/2) E_i^T(sum_j w_j P_j)E_i.
Use C_i=(3/2)E_i^T A E_i - {L_i,B_i}/2. The discrete gain maps positive
matrices to positive matrices; loss is a positive-screen anticommutator.
Taking the weighted trace gives exact cancellation of gain and loss.
For isotropic exact quadratic quadrature sum w P=2I/3, the loss is -B.
On deformed quadrature use the actual sum wP, not continuum substitution.
Backward Euler solves the 3-component per-screen Lyapunov block,
and the global A through a six-dimensional Schur system. For positive
semigroup the backward Euler resolvent is its Laplace average, hence
positive. The code checks finite positivity and conservation directly.
This collision step is first-order; the free geometry split being second
order does not imply second order for the combined solution.
The dense 96-dimensional assembled solve is an independent algebra oracle.

The RKTE moving_thomson.cpp donor is transcribed in tilted.rs, including
circular polarization, distinct bolometric B and photon-number N, and
moving electron momentum. For beta=v/c, D=gamma(1-beta.n), use Lorentz
screen pushforward L and the distinct Doppler powers: B gain D^-3
and source integral D'^2, N gain D^-2 and source integral D'.
Loss D B or D N. Lab electron count time divides by gamma.
The material force is independently computed from the full lab stress
G^mu=-(T^{mu nu}u_nu+(u_alpha T^{alpha beta}u_beta)u^mu)/gamma
in the donor dimensionless convention. The integral of radiation collision
four-momentum is checked against -G, not used to define G.
This cell is Minkowski, elastic cold Thomson, not a cosmological
tilted Bianchi background or frequency-resolved Compton scattering.
The BASS spin harmonic analyzer is copied into the independent crate,
preserving the arrival-sky dyad convention. The deterministic sky
T label denotes relative bolometric brightness, not a thermodynamic
CMB temperature or stochastic covariance; circular omitted in the
non-diagonal geometry experiment.

## R4/C4: exact discrete memory and receiver-dependent truncation

QF-QK NP5 run_rom.py and run_source_memory.py use protected preparations,
receiver enrichment and explicit unequal-time representation loss. Those
quantum CAR operators are not BASS operators. Adapt the principle to the
actual SDIRK step matrices M_n (constructed by applying the implemented
linear step to basis vectors). With retained x of dimension 6 and fast
z, write x_{n+1}=A_n x_n+B_n z_n; z_{n+1}=C_n x_n+D_n z_n.
Unroll:
z_n=D_{n-1}...D_0 z_0 + sum_{j<n} D_{n-1}...D_{j+1} C_j x_j.
Both terms are required; the first is a preparation term. This is exact
for the declared discrete map, regardless of time-dependence. Implement
using explicit finite histories, compare to direct SDIRK evolution on
same step sequence and true prepared fast state. Then truncate driven
terms by window size while retaining preparation, compare the slow state
and integrated polarization receiver Pi. The discarded vector norm is a
local diagnostic, NOT a bound on a later receiver. No computational speedup
from exact elimination is claimed. Resetting to second-order TCA over the
entire decoupling window is deliberately an adversarial out-of-domain
comparison, not an admissible TCA choice.

## R5/C5: actual positive resonance graph, rank-ten solve, discrete dual

For an undirected conductance C_ij>=0, flux_i=sum_j C_ij(a_j-a_i),
S=-C off-diagonal, S_ii=sum_j C_ij. Number conservation is pairwise,
x^T S x=sum_{i<j} C_ij (x_i-x_j)^2. Detailed balance is with respect
to the supplied positive phase weights pi. Replace exactly three
previously unrefined parents in each of four physical states by nested
high-order quadrature (read-only original REC microscopic kernel).
Check energy row and second jump moment against independent per-parent
moments; reject significant negative conductance. Previous dual weights
give signed and gross projections, not a rigorous remainder bound.
State1329 is held out, not a live interpolated temperature node.

In the 561-node native frozen prefix the operator is
M=I-dt(L_scatter+L_adv+P F1 V/scale), with exact number-balance row.
Let A=I-dt(L_scatter+L_adv). The nine population directions and replacement
row express M=A+U Vtilde (rank <=10). With Z=A^-1 U,
K=I+Vtilde Z, y=A^-1 b-Z K^-1 Vtilde A^-1 b.
Transpose follows by transposition, with K^T and A^T.
Compare independently to full dense row-replaced solve; refine via
original flux residual. This is source-owned Schur structure, not a
claim of fast banded scattering factorization. Both paths factor dense A/M.

For fixed gas, history and geometry, each step is M_i y_i=B_i y_{i-1}+f_i,
B_i=identity with the number row replaced by all ones. A fixed linear
cumulative recoil objective G=sum(c_i^T y_i+g_i).
Reverse old-system lambda_i=M_i^-T(c_i+B_{i+1}^T lambda_{i+1}).
Exact mixed finite difference in exact arithmetic is
Delta G=sum[delta c_i^T y_new,i+delta g_i+
lambda_i^T(delta f_i-delta M_i y_new,i)].
The graph-only residual delta f-delta M y is evaluated in edge-flux form
and vanishes in the replacement number row. Compare with stable direct
difference and first-order contraction at y_old. The nonzero mixed defect
is numerical, not a theorem about the nonlinear coupled owner.
The exported immutable source factors replay actual 13 canonical and
16 finite20 accepted steps. This neither resolves step14 thermal failure
nor certifies the unrefined parents, causal history, or continuum source.
The 8-level graph is checked as a graph; only 16-level 561-node mesh is
replayed in the native receiver. No cross-mesh live parity claim.

## Literature and donor provenance

Primary background: C. Pitrou, tight coupling approximation (arXiv:1012.0546);
P. Fleury, C. Pitrou, J.-P. Uzan, Bianchi I light propagation
(arXiv:1410.8473); A. Pontzen and A. Challinor, Bianchi CMB polarization
(arXiv:0706.2075). The finite-shear nonlinear and numerical claims above
are derived/tested within this research, not quoted as literature theorems.
SciSpace, Exa, Parallel and Wolfram were used for source discovery and
symbolic checks. DONORS.txt records actual donor Git/blob/archive hashes,
and GRAPH_INPUT.json / SCALAR_INPUT.json bind the compiled fixtures.
