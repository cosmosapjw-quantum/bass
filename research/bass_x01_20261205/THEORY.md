# X0.1 and finite-basis transport defect

The 90-task development DAG at e95b6bea7d5debe16087a0b3cbdbb139edfee6a7 assigns X0.1 to BASS. Dossier XVI, DEVELOPMENT-DAG.md, PLAN-NEXT.md and the generated X0.1 packet agree. The last coordinator selected narrow suites only. SW1 requires both complete suites, REP3 a machine receipt, NUM1 three named IMEX checks and X0.1 five individually identified diagnostics. R118-C2F admission and its temporal gauge remain separate under BASS-RKTE-15.

Independent question: given a finite transported signed brightness vector and a time-dependent component metric, what residual bounds a method's trajectory error? The experiment compares temporal integrators on identical retained physical moments. Temporal and angular approximation errors are tracked separately.

## R2. Source-to-equation map

bianchi/matter/collision.py::collision_term acts on each multipole with $-\nu(1-\lambda_\ell)J_\ell$. For electrons at rest its retained scalar monopole is conserved, its dipole damping is $\nu$, and its unpolarized quadrupole damping is $0.9\nu$. These are collision-subsystem coefficients. R161 _rustcore/src/ode/imex.rs separates explicit geometry from the stiff collision solve without changing the combined equation. Volume XVI places native scalar histories before spectral and feedback exchange.

VigilODE 2b479928d24ef4cff9a3bb325191af7ab9140618, crates/vigilode/src/selection/frontend.rs, admits an opt-in method plan with work and status evidence. Its declaration-based registry and within-interval switching solver are separate paths. Adapt this separation to same-operator numerical routes. SymBoltz (arXiv:2509.24740, section 2.2 and Appendix A.5) supports symbolic RHS/Jacobian construction. Its hierarchy end condition belongs to its own background. Neither donor supplies a Bianchi closure here.

## R3. Finite problem

Let $x'=A(t)x+q(t)$ on a compact interval of future-directed time. The matrix $A$ and source $q$ are continuous, and $G(t)$ is a continuously differentiable positive-definite Hermitian form, with a uniformly positive smallest eigenvalue. Complex signed multipoles are allowed. Time is expressed in a consistent clock unit; $A$ has inverse-clock units, $G$ supplies the chosen squared state norm. The result applies to thermal or collision units after converting time and rate together. Reconstruction $z$ is continuous and piecewise differentiable. Define $e=z-x$ and $r=z'-Az-q$. Absolute error is measured as $u=(e^*Ge)^{1/2}$. Reconstructed jumps require explicit jump impulses.

## R4. Two independent scales

For $A=-\nu I+K$ with $K^*G+GK=0$ and fixed $G$, the norm amplifies exactly by $e^{-\nu t}$ however rapidly $K$ rotates the phase. A small stability region can still make an explicit integrator expensive. For the triangular matrix $A=[[-1,4],[0,-1]]$ and $G=I$, all eigenvalues are -1 but the largest symmetric-part eigenvalue is +1. In the direction $(1,1)/\sqrt{2}$ the instantaneous norm growth is +1. The defect amplifier below and the stiffness/work observations carry different information. A numerical method switch must keep state, forcing, clock, rank and angular boundary fixed.

## R5. Energy identity and bound

Set $B=G'+A^*G+GA$, $\mu=\tfrac12\lambda_{\max}(G^{-1/2}BG^{-1/2})$. Then $(u^2)'=e^*Be+2\operatorname{Re}(e^*Gr)\le 2\mu u^2+2u\|r\|_G$. Divide at $u>0$. At zero the upper right norm derivative is at most $\|r\|_G$ by the error equation. Multiplication by $\exp(-\int_a^t\mu)$ and integration gives

$$u(b)\le e^{\int_a^b\mu}u(a)+\int_a^b e^{\int_s^b\mu}\|r(s)\|_{G(s)}\,ds.$$

For a jump add $e^{\int_{t_j}^b\mu}\|z(t_j^+)-z(t_j^-)\|_{G(t_j)}$ for each restart. A continuous checkpoint incurs no jump term. $G'$ is required even for conserved physical amplitudes represented in time-dependent components.

## R6. Independent verification in moving coordinates

Write $x=T(t)y$. Then $A_y=T^{-1}AT-T^{-1}T'$, $q_y=T^{-1}q$, $G_y=T^*GT$. Expanding $G_y'+A_y^*G_y+G_y A_y$ cancels each $T'$ term, giving $T^*BT$. The generalized Rayleigh quotient, residual norm and bound are invariant. For constant $A=-\nu I$, $G=I$, error aligned with a fixed nonnegative residual, direct convolution gives equality. For $A=0$, $T=e^{at}$, transformed $A_y=-a$ and $G_y=e^{2at}$ cancel, so the measured norm has zero growth. Omitting $G_y'$ would produce spurious decay. These checks also fix the sign of $r$.

Independent Wolfram verification used the inverse coordinate convention with B=[[1,t],[0,1]], G=[[2+t^2,t],[t,3]], A=[[-q,k],[-k,-p]]; B^T S_tilde B-S vanished identically, det G=2(3+t^2), det B=1.

## R7. Symbolic discriminating controls

R7_symbolic.txt records an exact SymPy substitution on a time-dependent nonorthogonal shear of components, retaining a positive exponential metric. The transformed energy form satisfies the congruence identity in every entry. The triangular example has spectral abscissa -1 and numerical abscissa +1. Differentiating its explicit propagator's squared norm in the selected unit direction gives 2 at time zero.

## R8. Finding

The bound is derived for the finite retained system in a specified norm. A truncated infinite hierarchy evolving projected exact data adds a forcing $P A (I-P)x$ for a constant projector (and an additional $P'x$ term for evolving projection). Thus a small temporal residual can coexist with real truncation error. Zero collision source on the monopole plus strictly damped higher collision moments supplies a separate signed-state conservation check. Finite histories from REC/REI and arbitrary closure claims lie outside X0.1. No novelty or universal performance claim is assigned to the classical energy estimate.

## R9. Coding contract

Test the native finite unpolarized Thomson diagonal block for $\ell=0,1,2$, with signed initial components. Use a common fixed screen basis, piecewise constant rest-frame optical rates and no electron velocity. Keep the physical collision term for all intervals. The reference is $J_\ell(t)=J_\ell(a)\exp[-(1-\lambda_\ell)\int_a^t\nu(s)ds]$. A locally rotating dipole can introduce a skew transport term; for commuting constant rotation and scalar dipole damping, the exponential remains an independent reference. Compare fixed nonstiff and stiff routes and a declared route plan; publish actual error and method work. A sampled residual is a diagnostic only unless its between-sample supremum or integral is bounded. Preserve product solver settings and source pins.

## R10. Release for coding

Produce the X0.1 original receipt for the coordinator source revision, release build with Rust 1.94.1, native extension 0.1.0 and locked Python packages. Compare against R161's 42 suites/358 passed/12 ignored. Capture the five exact diagnostic names and observed outputs. Count tests only when executed. Independent research compares same-RHS temporal routes against R9's closed form. The next core node X0.2 requires an accepted X0.1 in the coordinator. Every unresolved baseline failure retains its module-specific dependency.
