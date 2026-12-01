# C4AT: positive angular reduction and regular-mode memory

## Main construction: one fixed source and parent rectangle

Use the existing REC positive conditional kernel, its physical constants, actual
gas temperature and neutral density; no Fokker–Planck replacement. Frequencies
are nu=nu_abs+dnu*x with dnu=nu_int*sqrt(2 k_B T/M)/c. All coordinates x and
mu=cos(theta) are dimensionless; normalization, h, c and k_B remain in the
existing kernel. Metric signature in the gravitational independent lane is
(-,+,+,+). The main source problem is the finite positive measure on the
published parent support, with the same phase factor 8 pi dnu/c^3 and dipole
factor 3(1+mu^2)/4 as C4AS.

In each angular group g, frequency nodes (x_tq,x_sq) and positive high/low
weights v_q^H,v_q^L are independent of the angular index alpha. The group
partition selects the existing u,v or tensor rule. Write

  dbar_q = sum_{alpha in g} w_alpha K(x_tq,x_sq,mu_alpha) >= 0.

For each n=8,16 grid, a,b are the bracketing cell indices and p,q the two upper
barycentric weights. The positive common-quantile couplings are

  P00=min(1-p,1-q), P01=max(q-p,0),
  P10=max(p-q,0), P11=min(p,q).

They have the specified one-dimensional marginals. Monotonicity of quantile
coupling gives (x_i-x_j)(x_t-x_s)>=0 for every nonzero off-diagonal transition.
For d_ij=x_i-x_j !=0 the projected conductance coefficient is

  B_ij(x_t,x_s)=P_ij*abs((x_t-x_s)/d_ij) >= 0.

Then the frequency-projected conductance is exactly

  g_ij^H = sum_q v_q^H B_ij(q) dbar_q
          = sum_alpha sum_q w_alpha v_q^H B_ij(q) K(q,alpha).

This is distributivity of a finite sum; positivity also permits Tonelli's
interchange in an integrable continuum version. The executable contract is
only the finite-sum identity. It fails if the projection coefficients or nodes
depend on angle within a group; hence collapse is performed separately for
each existing rule group. No angular approximation is added.

For an unordered edge, S_ij=-g_ij, S_ii=sum_{j!=i}g_ij. Thus S1=0, S is symmetric,
and v^T S v=sum_{i<j}g_ij(v_i-v_j)^2>=0. Number conservation and the existing
reversible activity equilibrium are retained. Energy row E=x^T S is built
from the same edges, and x^T S x integrates the second jump moment because

  sum_{ij} P_ij abs(dx/d_ij) d_ij^2
    = dx sum_{ij} P_ij d_ij = dx^2.

The diagonal contribution vanishes; marginal preservation supplies the final
equality. With the existing scalar prefactors, physical recoil/energy signs
and eV/H conversion are unchanged.

For a stored coarse-trajectory dual W_ij, define

  F_W(q)=sum_{i<j} W_ij B_ij(q),   J_parent=sum_q v_q dbar_q F_W(q).

Direct signed contraction and projection-then-contraction are equal in exact
arithmetic. Numerically compare them with a scale based on the sum of absolute
contributions, so a near-zero signed goal cannot disguise cancellation.
Store full positive edge arrays and E for nonlinear history rebase; a small
goal discrepancy alone does not imply a small operator error.

## Error interpretation and selection

The selection uses max_n |J_joint,parent-J_coarse,parent| on the archived
trajectory and excludes all six previously replaced parents per source.
This is an economical experiment ranking; the older joint quadrature is not
certified truth. For each selected block separate high/embedded frequency,
frequency-enriched, angular-enriched and old-reference discrepancies. Their
absolute sums give a finite estimated budget over the actually tested set.
No global bound follows without all untested parents and analytical error
control. Numerical grouping error, quadrature error, state/trajectory linear
response error and live source feedback remain distinct.

VigilODE's conservative-remap, signed-adjoint and physical-error-budget modules
supply these methodological distinctions. This construction imports no ODE
integrator from VigilODE.

## Independent result: homogeneous perturbations of the regular scalar ODE

The R153 initial-data calculation uses eta=ln a, y=rho_m/rho_r proportional to a,
constant massless free-streaming fraction 0<=f<=1 of radiation, q0=1-y/[2(1+y)]
and k=y^2/(1+y), at leading curvature order. Tightly coupled photons,
neglected higher curvature order and massive relic corrections delimit the model.

  sigma'=(q0-2)sigma-k-(8/5)f psi/(1+y),   psi'=sigma.

The difference between any two solutions at fixed f and geometry amplitude
has no k forcing. Calling it (s,p),

  p'' + [(2+3y)/(2(1+y))] p' + [8f/(5(1+y))] p=0,    s=p'.

The equation is exact for differences within this prescribed scalar model;
it is not the complete nonlinear Einstein–Boltzmann perturbation equation.

### Radiation limit and critical fraction

For y->0, seek p=exp(lambda eta). The characteristic polynomial is

  lambda^2+lambda+8f/5=0,
  lambda_±=(-1±sqrt(1-32f/5))/2.

The regular sigma grows as a^2. Therefore:
* 0<f<5/32: the generic slow relative shear decay exponent is
  p_slow=2-lambda_+=(5-sqrt(1-32f/5))/2, between 2 and 5/2.
  The fast exponent is (5+sqrt(1-32f/5))/2.
* f>5/32: oscillatory homogeneous shear has envelope a^-1/2, hence relative
  envelope a^-5/2. This is an envelope, not a pointwise monotone error bound.
* f=5/32: a repeated root gives p=a^-1/2(A+B ln a); generic relative shear
  includes the logarithm multiplying a^-5/2.
* f=0: p=A+B a^-1, but the constant p mode has s=0. The nonzero shear
  component decays as a^-1, relatively as a^-3.

A finite start mismatch must specify both s and p. No universal 5/2 law exists
for every f>0. The physical R153 f~0.4089 is in the oscillatory radiation regime,
so this correction does not invalidate its empirical initial-time experiment.

### Matter limit and the memory tail

In y coordinates the homogeneous equation is

  2 y^2(1+y) p_yy + y(4+5y) p_y + (16/5) f p=0.

Set z=1/y. It becomes

  2 z^2(1+z) p_zz - z p_z + (16/5)f z p=0.

At z=0 the indicial roots are 0 and 3/2. Their difference is nonintegral, so
two local Frobenius solutions exist without a resonant logarithm. For the
analytic memory branch let p=P+c1 z+...; the constant coefficient after
division by z gives c1=(16/5)f P. Consequently

  p=P+(16/5)f P/y+O(y^-3/2),
  s=-(16/5)f P/y+O(y^-3/2).

The second branch has p=C y^-3/2[1+O(1/y)],
s=-(3/2)C y^-3/2[1+O(1/y)]. Since regular sigma~-2y/5,
the generic memory contribution is relatively O(y^-2); if fP=0,
the remaining nonzero fast-shear contribution is relatively O(y^-5/2).
For f=0 the exact homogeneous shear is s=C/[y sqrt(1+y)], confirming both
its a^-1 radiation limit and a^-3/2 matter limit.

These are leading asymptotics of the same scalar source model. They are not
a uniform high-curvature late-time Bianchi theorem, nor an extrapolation of
a finite CMB error measurement. Future start-error budgets should propagate
the two-component transfer matrix or distinguish memory and fast modes.

## Exact full-transition comparison

With lambda satisfying lambda^2+lambda+8f/5=0, the homogeneous equation has

  p_lambda(y)=y^lambda 2F1(lambda,lambda+3/2;2lambda+2;−y).

Substitution reduces the equation to Gauss's hypergeometric equation. The two
root branches give a fundamental matrix B_f(y) with rows (p,s=y dp/dy), so
the exact scalar-model transfer is B_f(y) B_f(y0)^−1. At f=5/32 the second
column is the parameter derivative with respect to lambda at−1/2; because
f(lambda)=−5(lambda^2+lambda)/8 has zero derivative there, it satisfies the
same homogeneous equation. At f=0 use p1=1,s1=0 and
p2=atanh(1/sqrt(1+y))−sqrt(1+y)/y, s2=1/[y sqrt(1+y)].
Parent independent Wolfram substitution returns zero residual. The companion
60-digit reference was compared with DOP853 for seven fractions including
the repeated root; raw source, failure/repair and final result are retained.
No original CMB measurement is modified by this analytical comparison.
