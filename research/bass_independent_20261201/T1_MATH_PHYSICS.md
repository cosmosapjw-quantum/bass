# T1. Mathematical physics: controlled derivation of the Seljak two-fluid benchmark

Status: derived within linear flat FLRW, numerically checked by C1. Not a derivation of scalar perturbations on arbitrary Bianchi geometry.

Sources: U. Seljak, ApJ 435, L87 (1994), https://arxiv.org/abs/astro-ph/9406050 (two-fluid treatment, Eq. 4-9 and thin surface projection); Seljak & Zaldarriaga (1996), https://arxiv.org/abs/astro-ph/9603033 (line of sight); Ma & Bertschinger (1995), https://arxiv.org/abs/astro-ph/9506072 (hierarchy). Seljak's two fluids are tightly coupled gamma+baryons and CDM, not gamma and baryons as separately decoupled fluids.

Convention: signature (-,+,+,+); Newtonian gauge ds^2=a^2[-(1+2psi)d(c eta)^2+(1-2phi)dx^2]; x=c eta in Mpc; dot below means d/dx; Hc=aH/c in Mpc^-1, k in Mpc^-1, velocities v=theta/k in units c. rho denotes energy density; R=3 rho_b/(4 rho_gamma), K=a n_e sigma_T, positive. Baryon thermal pressure, neutrinos, spatial curvature, late ISW/reionization/lensing omitted in the independent controlled comparator. Photon scalar shear sigma_gamma=F2/2. CDM pressureless. Adiabatic initial perturbations.

Conservation plus cold electron Thomson drag:
  delta_g_dot = -(4/3) k v_g + 4 phi_dot
  delta_b_dot = -k v_b + 3 phi_dot
  delta_c_dot = -k v_c + 3 phi_dot
  v_g_dot = k(delta_g/4-F2/2+psi) - K(v_g-v_b)
  v_b_dot = -Hc v_b + k psi + (K/R)(v_g-v_b)
  v_c_dot = -Hc v_c + k psi.
These follow by projection of stress-energy conservation along and perpendicular to the FLRW rest frame; the pressure term is delta p_gamma/(rho_gamma+p_gamma) = delta_g/4. Collision forces are opposite once the inertial densities 4 rho_g/3 and rho_b are restored.

Define v=(v_g+R v_b)/(1+R), S=v_g-v_b. For the derivative of v the term R_dot(v_b-v)/(1+R) must be kept. Since R_dot=Hc R, the slip contribution from baryon Hubble drag cancels that term exactly:
  v_dot = [k(delta_g/4-F2/2) - Hc R v]/(1+R) + k psi.
  S_dot + [K(1+1/R)+Hc/(1+R)] S = k(delta_g/4-F2/2)+Hc v.
Thus stable fast mode eigenvalue -K(1+1/R) in the collision-only subsystem and a zero common-momentum mode. Wolfram symbolic check: weighted drag numerator=0; determinant det(C-lambda I)=lambda(lambda+K+K/R). Formal S=O(K^-1) after initial layer when coefficients and source vary slowly. At leading order S=F2=0 and adiabatic delta_b=3 delta_g/4 remains invariant. For D=delta_g/4-phi one obtains D_dot=-kv/3 and
  D_ddot + Hc R/(1+R) D_dot + k^2 D/[3(1+R)]
      = -k^2 [phi/(1+R)+psi]/3.
Hence c_s=c/sqrt(3(1+R)), photon-baryon acoustic oscillator, with CDM and metric sourcing retained. This is not a universal fluid closure.

With g_i=4 pi G a^2 rho_i/c^4 (with distance units converted consistently), the independent constraint/evolution system in the code reads
  k^2 phi + 3 Hc M + sum_i g_i delta_i=0,
  phi_dot=-Hc psi+M,
  M=((4g_gamma/3)v_gamma+g_b v_b+g_c v_c)/k,
  psi=phi-2g_gamma F2/k^2.
Signs match the chosen metric convention. Initial phi=1 is a linear transfer normalization, not an order-unity physical perturbation; initial velocities/density satisfy the constraints with zero initial F2. This superhorizon approximate preparation and cancellation set a numerical limitation. FLRW no-neutrino background intentionally fixed, not the original paper's entire model.

LOS: integrate the first-order photon transport along unperturbed rays using e^-tau, tau(x)=int_x^x0 K dx, g=K e^-tau. The Fourier plane-wave projection yields j_l(k chi) and the Doppler derivative j'_l; P2 projection yields the corresponding j'' and j terms. In the F/P normalization implemented by C1:
  Delta_l = int dx {g[(delta_g/4+psi)j_l+v_b j'_l
            + (F2+P0+P2)(3j''_l+j_l)/16]
                   + e^-tau (phi_dot+psi_dot)j_l}.
Thin screen and negligible shear/ISW across the surface reduce this to (delta_g/4+phi)_* j_l+v_* j'_l, with phi=psi when anisotropic stress neglected. C_l=4 pi int dln k P_initial(k) |Delta_l|^2 holds for statistically isotropic ensemble and isotropic transfer only. The numerical C1 source ends at z=500; it is deliberately not a full LOS to today. The thin diagnostic finite band k=[.002,.22] Mpc^-1 omits late ISW and uses unit scale-invariant primordial potential power. Do not treat a low-ell discrepancy with CAMB as a physics error by itself.

C1 outputs: CLASSICAL.npz, C1_RESULT.json, TCA_SWITCH.json, CAMB_RESULT.json. Actual constrained hierarchy integrated for six sampled k; 72 TCA modes for the thin diagnostic. More complete benchmark than a comparison of peak positions only, but not a precision cosmology solver or absolute C_l comparison.
