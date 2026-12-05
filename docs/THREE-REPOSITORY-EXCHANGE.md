# BASS–REC–REI physical exchange contract

5 December 2026. **Design contract; native adapters remain planned.** The current machine entry is `DEVELOPMENT-DAG.json`. Source equations, exact finite witnesses and inspected native paths are in `research/tri_repo_rkte_20261205/COMMON_THEORY_INTERFACES.md`. This file fixes the meaning of future payloads before their implementation; it is not a claim that a JSON file already supplies a coupled physical solver.

## 1. Ownership and capability levels

| Owner | Evolves | Consumes | Returns |
|---|---|---|---|
| BASS | Geometry, transport, perturbations, observed products | Provenance-bound matter histories; qualified spectral or stress feedback | Geometry history and, where implemented, radiation/stress input |
| REC | Recombination, atomic populations, early thermal and radiation state | Prescribed geometry and explicitly supported radiation inputs | Own early histories, a qualified initial donor and source diagnostics |
| REI | Reionization, late thermal/radiation state and source/absorption histories | Geometry and the qualified REC **initial** donor | Own late histories, optical/thermal readout and qualified reaction legs |

The three capabilities are `history`, `spectral_feedback` and `dynamical_feedback`. The first exchanges electron/thermal histories. The second supplies actual frequency/angle information to photoionization, excitation and heating receivers. The third includes both sides of stress and reaction exchange in a background iteration or coupled solve. A receipt for one capability never implies the others. REI retains the integrated CR/He work; no retired auxiliary repository is recreated.

## 2. Common envelope

Each payload binds the following physical information. The concrete schema and native parsing are JOINT.C1, REC.R2, REI.R2 and X3.2 work.

| Field | Meaning and validation |
|---|---|
| `schema`, `capability`, `provider_kind` | Version and precise capability. Provider distinguishes independently evolved native state, supplied-table control and equilibrium control. |
| `producer` | Repository, actual commit, relevant input identity and method/settings; do not substitute branch name for a commit. |
| `geometry` | Bianchi family/parameters, frame, convention, normal-clock history identity and supported interval. No downstream implicit replacement of background. |
| `clock` | Kind, unit, origin, monotonic interval and mapping to normal/material proper time. `eta` alone is invalid. |
| `composition` | Proper H/He inventory, helium-to-hydrogen number ratio and mass convention; species denominators explicit. |
| `fields` | Per-field units and frame, ordered independent coordinate, interpolation and supported domain. |
| `boundary` | Initial/terminal orientation, epoch, interpolation or interface convention; no silent extrapolation. |
| `scope` | Actual species, tilt, geometry, spectral range and finite resolution. Negative evidence and absent capabilities remain explicit. |

Byte identity establishes the selected input file. Semantic identity establishes the same physical background, inventory, epoch and field definitions. An intentional conversion names its formula and both identities; matching a hash alone is not a physical compatibility proof. Only relevant inputs are bound, not every historical artifact in a repository.

## 3. Clock, density and composition

Use metric signature \((-+++ )\) with physical \(c,\hbar,k_B\). The current BASS homogeneous consumer and REI `bass_ionization` use an e-fold coordinate

\[
N=\ln(a/a_{\rm ref})=\ln[(1+z_{\rm ref})/(1+z)],\qquad dN=H\,dt_n.
\]

Here \(t_n\) is normal proper time in seconds. Conformal time is a separate coordinate, \(d\eta_{\rm conf}=dt_n/a\); the phase length is \(c\int dt_n/a\). The scale-factor normalization and reference event are physical metadata. A chart that divides by \(H\) is invalid at a turnaround; the adapter must use a qualified proper-time chart or refuse that interval.

Let \(n_H,n_{He},n_e\) be proper rest-frame densities in \(\mathrm{m}^{-3}\), \(f_{He}=n_{He}/n_H\), \(x_{HII}=n_{HII}/n_H\), and helium ion fractions be per helium nucleus. Then

\[
x_e=\frac{n_e}{n_H}=x_{HII}+f_{He}(x_{HeII}+2x_{HeIII}).
\]

Require \(0\leq x_{HII}\leq1\), nonnegative helium fractions with sum at most one, and charge consistency. **Do not cap \(x_e\) at one.** Use Kelvin for matter temperature, \(\mathrm{s}^{-1}\) for physical \(H\), and field-specific energy/rate units. REC's internal SI/eV/s/K and REI's cgs/eV-per-H conventions need explicit conversion: \(1\,\mathrm{cm}^{-3}=10^6\,\mathrm{m}^{-3}\) and \(1\,\mathrm{cm}^3\mathrm{s}^{-1}=10^{-6}\,\mathrm{m}^3\mathrm{s}^{-1}\).

For \(\dot n_i+\theta_m n_i=R_i\), conserved reference nuclei give \(\dot X_i=R_i/n_H\) for **per-H stocks** \(X_i:=n_i/n_H\). The declared per-He fractions instead obey \(\dot x_{\rm HeII}=R_{\rm HeII}/n_{\rm He}\) and \(\dot x_{\rm HeIII}=R_{\rm HeIII}/n_{\rm He}\). Adding dilution again to a per-H stock is wrong. Under homogeneous scalar evolution the conversion to normal time has factor \(1/\gamma\); a photon ray collision instead has \(D=\gamma(1-\boldsymbol\beta\cdot\mathbf e)\). The latter is a relative-flux factor and cannot replace every scalar reaction clock. The exact species/current convention must be derived at the adapter.

## 4. Geometry and history payloads

The planned BASS geometry schema extends existing X3.2/D18 fields: coordinate, redshift, \(H\), shear, Lie data, matter components, photon temperature and supported anisotropy, baryon tilt, frame and interval. A field absent from the native supplier is an absent capability, not zero by default.

The history payload carries \(x_e,T_b\), explicit ion fractions where evolved, proper density or enough matched inventory to reconstruct it, and method/interpolation metadata. It binds the exact producing background. BASS's legacy `homogeneous_sky::Ionization` consumes `eta xe_per_H`, first eta zero and positive emitting \(n_H,H\); the newer z/xe/Tb route is a different consumer. The divergent REC R160 `--columns z` exporter must be ported and qualified explicitly before it is advertised on the selected cumulative REC branch.

At the recombination–reionization boundary, REI's existing independent runtime consumes a REC initial slice. Later donor samples must not impose REI evolution. Preserve the original C2G H-only+temperature, neutral-He, zero-ionizing-stock onset assumptions as their narrow capability. Preserve the historical source-conditioned HyRec comparison schema, its two distinct helium ratios and `activation=DISABLED`; it is not the generic boundary schema.

For untilted proper density, cumulative optical depth has \(d\tau/dt_n=c\sigma_Tn_e\). Backward optical depth to a fixed observer has the opposite derivative sign. Store endpoint and orientation. An uncovered low-redshift interval requires an actual donor or an explicit separately scoped continuation; no automatic tail completion.

## 5. Spectral feedback and physical receivers

Let \(u_{\nu\Omega}\) be energy density per frequency/solid angle in the absorber rest frame, \(\sigma_i\) a cross section and \(I_i=h\nu_i\). The per-target photoionization rate and primary excess-energy heating per volume are

\[
\Gamma_i=\int_{\nu_i}^{\infty}d\nu\,d\Omega\,\frac{c\sigma_i(\nu)u_{\nu\Omega}}{h\nu},\qquad
\mathcal H_i=n_i\int_{\nu_i}^{\infty}d\nu\,d\Omega\,c\sigma_i(\nu)u_{\nu\Omega}\frac{h\nu-I_i}{h\nu}.
\]

Their units are \(\mathrm{s}^{-1}\) and \(\mathrm{J}\,\mathrm{m}^{-3}\mathrm{s}^{-1}\). Secondary deposition has its own energy- and state-dependent partition, not an implicit fixed fraction. Payloads must therefore bind frequency coordinate and unit, frame/angle basis, quadrature or representation, threshold and cell ownership, finite range/tail policy, boundary fluxes and supported receiver moments. A source injection count is not already \(\Gamma_i\).

For the manufactured kernel \(\sigma(E)=\sigma_0(I/E)^3\), one photon per H at \(2I\) and half at each of \(I,3I\) both have \(N=1\) and \(U=2I\). Yet their dimensionless ionization rates are \(1/8\) and \(14/27\), and heating rates \(1/8\) and \(1/27\). Exact rational arithmetic verifies this finite counterexample. REI's native \((N,Q)\) stock with physical energy \(QD\) therefore needs receiver-based refinement tests, in addition to number/energy conservation. It is a controlled closure task, not an exact spectrum reconstruction.

## 6. Reaction legs, memory and coupled dynamics

Each event records emitting/receiving reservoir, process leg, interval and counted amount. Ground-continuum emission is a disjoint part of REI's Case-A ledger, not another full recombination. Check events and state increments as well as

\[
\Delta E_\gamma+\Delta E_{th}+\Delta E_{chem}+\Delta E_{other}=0
\]

after separating geometric work and boundary flux. A duplicated balanced pair still sums to zero; a Ward residual alone cannot detect that error. For a closed represented stress system, \(\nabla_aT_A^{ab}=Q_A^b\) and \(\sum_AQ_A^b=0\); an externally prescribed bath remains an external source.

Eliminating a finite hidden block \(\dot y=Cx+Dy+g\) gives an initial term \(B(t)U_D(t,t_0)y_0\) and retarded integral \(\int B(t)U_D(t,s)[C(s)x(s)+g(s)]ds\) in the retained equation. General restart/epoch transfer must retain the relevant hidden preparation or provide a scoped receiver-insensitivity bound. A frozen-history local Jacobian is not the derivative of the full delayed trajectory. Accepted history is appended once; rejected steps append nothing; rollback/restart preserve the same history owner.

For finite goal error \(M\dot e+Ke=r\), the adjoint is \(-d(M^*z)/dt+K^*z=q\), with \(M^*z(T)\) fixed by the terminal detector. Include \(\dot M\), initial error, all residual terms and history boundaries. A finite identity needs additional residual and stability control to become a continuum certificate. REC.R6 and REI.R6 develop this branch alongside forward coupling.

Inside X3.3/JOINT.C4, execute \(B^{k+1}=\Phi(B^k)\) with matched source inputs and existing SCI19 criteria. This runtime iteration is not a cycle in `DEVELOPMENT-DAG.json`. A shrinking finite residual is not a general contraction theorem. Exhausted budget is retained as a numerical/resource outcome; it does not justify changed tolerances or a statement of impossibility.

## 7. Acceptance ownership

JOINT.C1 defines and exercises manufactured interface fixtures; REC.R2 and REI.R2 implement their native sides; X3.2 implements BASS. JOINT.C2 checks the initial boundary and history product. JOINT.C3 adds qualified spectral receivers; JOINT.C4 adds full represented dynamic exchange. JOINT.C5 prepares history-qualified dependency adoption; JOINT.C6 closes only the stated advanced scope. The 70 FBC tolerance records, 83 validation rows, required families and existing native criteria remain. Undefined scientific thresholds remain unresolved under their existing owner; this plan introduces none.
