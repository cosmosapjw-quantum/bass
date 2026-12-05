# RKTE–BHIF transfer to REC, REI and the BASS integration DAG

Date: 2026-12-05, Asia/Seoul. Scope: common theory and interface design for the explicitly requested three-repository development plan. This document supplies derived finite identities, concrete source bindings and open implementation obligations. It does not execute a recombination, reionization or coupled BASS production campaign.

## 1. Source authority and the objects being coupled

The current BASS integration is based on R166 and the RKTE–BHIF revision at 63c9df815a2e7e6b02462c61698128e3140eccf9. The source equations and their original labels are in the earlier THEORY_TRANSFER_REVIEW.md, particularly sections 3.3, 3.5 and 3.6. The precise BASS graph includes X3.1 (provenance/expansion), X3.2 (ionization exchange) and X3.3 (self-consistency).

REC evidence read here is bound to the 72ff20db50548eb7b2717eecc57ab0bd220b98fc intake. The standalone R160 table exporter is a divergent feature, not an ancestor to be assumed present in that source tree. REC's opt-in integrated module declares SI densities, eV energies, seconds and Kelvin. Its production ownership remains population, thermal and radiation evolution. Primitive atomic-rate provenance remains protected.

REI evidence read here is the 24110a1bd1d50ea480453bef012ee9eb1e80725b intake; the REI investigator reports that the later publication correction 0fbf72… does not change these inspected native files. The actual native components include Model and Point in transport.rs, Stock and CellState in receiver_cells.rs, and ground/audit in atomic_feedback.rs. REI's independent-runtime document says that it evolves its own H/He, thermal variable, radiation groups, sources and absorption; an independently generated REC donor supplies an initial slice, not a later imposed history.

These native contracts use different internal units and finite representations. A shared development controller must transport explicit physical quantities and their provenance; it must not equate arrays by field name or infer implementation from a general RKTE theorem.

### Concrete consumer map

| Interface function | Existing source or consumer | Required extension |
|---|---|---|
| Prescribed geometry into local evolution | REC rec_integrated geometry; REI Model/Point and background interval increments | Bind geometry history, clock and frame to a common BASS export |
| REC initial state into REI | REC_REI_INDEPENDENT_BOUNDARY.md; REI_RUNTIME_OWNERSHIP.md and REC_HMLA donor identity | Generalize the typed boundary only after preserving the admitted initial-only mode |
| Electron history into BASS | BASS X3.2; REI bass_ionization Knot/merge family reported by the REI investigator | Resolve the divergent REC exporter and exact imported table schema before activation |
| Frequency-dependent radiation into matter | REI Model::gamma, receiver_cells and atomic_feedback | Explicit spectral or receiver-moment payload; a bolometric history is insufficient |
| Matter/radiation exchange back into geometry | BASS X3.3 and full stress/source contracts | A new admitted stress/source adapter with both sides of every exchange leg |

The existing historical REC JSON schema rec.primordial.rei_boundary.v1 is not a generic production exchange schema. It is explicitly bound to ORIGINAL_HYREC_2012_STAGE_SEQUENCE_FLRW_Q0, z=20, one scenario identity, source/target inventories and disabled activation. Preserve that schema and its receipts. Define any broader capability separately.

## 2. Three integration levels with different scientific meanings

1. **History consumption.** BASS supplies a prescribed geometry; REC and REI provide provenance-bound electron/thermal histories. BASS consumes the corresponding opacity and thermal quantities. Each standalone matter solver retains ownership of its dynamics.
2. **Radiation feedback.** Spectral/angular radiation from a declared owner enters the actual photoionization, excitation and heating receivers. This requires more information than a scalar electron table or bolometric brightness. The recipient computes rates once, using its protected atomic primitives.
3. **Dynamical feedback.** Matter and radiation stress/exchange are included in a self-consistent geometry iteration or coupled evolution. Every reservoir and exchange leg must be represented; a prescribed bath does not become a closed Einstein source by being named in a manifest.

The first level is a useful concrete integration deliverable. It neither implies the second nor the third. Development nodes should state which level they implement and which physical consumer is exercised.

## 3. Inventory, state normalization and dimensions

Let n_H denote the proper number density of hydrogen nuclei in the matter rest frame. Define

\[
x_{\rm HII}=n_{\rm HII}/n_H,\quad
x_{\rm HeII}=n_{\rm HeII}/n_{\rm He},\quad
x_{\rm HeIII}=n_{\rm HeIII}/n_{\rm He},\quad
f_{\rm He}=n_{\rm He}/n_H.
\]

Then, for atomic H/He without additional charged species,

\[
x_e=n_e/n_H
=x_{\rm HII}+f_{\rm He}(x_{\rm HeII}+2x_{\rm HeIII}).
\tag{1}
\]

Hydrogen and helium simplex constraints are separate: 0≤x_HII≤1, x_HeII≥0, x_HeIII≥0 and x_HeII+x_HeIII≤1. Electron fraction can exceed one when helium is ionized. A generic 0≤x_e≤1 validator would reject physically valid H/He states.

For a proper volume V with \(\dot V=\theta_m V\), volumetric reaction-event rates \(R_r\) have units m⁻³ s⁻¹. The species equation is

\[
\dot n_i+\theta_m n_i=\sum_r\nu_{ir}R_r+Q_i.
\tag{2}
\]

If hydrogen nuclei are conserved, \(\dot n_H+\theta_m n_H=0\), and \(x_i=n_i/n_H\), the quotient rule gives

\[
\dot x_i={1\over n_H}\left(\sum_r\nu_{ir}R_r+Q_i\right).
\tag{3}
\]

Thus dilution is absent from the normalized abundance equation because it has already cancelled. It must not be added again to per-H photon or species stocks. If the reference inventory has a source, its quotient-rule term must instead be retained.

Element and charge conservation of the reaction network require left null vectors:

\[
b_{\rm H}^{T}\nu=0,\qquad
b_{\rm He}^{T}\nu=0,\qquad q^{T}\nu=0.
\tag{4}
\]

The accompanying exact finite witness uses the species order HI,HII,HeI,HeII,HeIII,electron and the three ionization columns. This verifies those finite identities; it is not a proof that an arbitrary numerical time integrator preserves nonnegativity.

REC's inspected internal units are SI/eV/s/K. REI transport uses cm⁻³, s and c in cm s⁻¹; its radiation stock uses photon/H and eV/H. Its atomic provider also exposes cgs rate and cooling units. At the interface:

\[
1\ {\rm cm}^{-3}=10^6\ {\rm m}^{-3},\qquad
1\ {\rm eV}=1.602176634\times10^{-19}\ {\rm J}
          =1.602176634\times10^{-12}\ {\rm erg}.
\]

Units belong to each quantity, not just a file-level label. A rate coefficient in cm³ s⁻¹ is not an event rate in s⁻¹ or an energy source in eV H⁻¹ s⁻¹.

### Composition is physical input

The historical REC comparison schema distinguishes source \(f_{\rm He}=0.08188416223421702\) and REI-target \(f_{\rm He}=0.08130135170951498\). They must not be relabelled as equal. The independent C2G lane instead deliberately shares the REI AX01 H/4He inventory. Preserve the route distinction.

For a nonrelativistic ideal atomic H/He gas, with excitation and binding energy handled separately,

\[
{u_{\rm th}\over n_H}
={3\over2} k_B T_m(1+f_{\rm He}+x_e).
\tag{5}
\]

Hence a composition remapping can change thermal energy per H even when T_m and x_e happen to match. A boundary conversion must state which physical quantities it preserves.

Writing \(\dot n_{\rm tot}+\theta_m n_{\rm tot}=S_{\rm particles}\) and
\(\dot u_{\rm th}+\theta_m(u_{\rm th}+p)=Q_{\rm heat}\), with
\(p=n_{\rm tot}k_BT_m\), yields

\[
\dot T_m={2Q_{\rm heat}\over3k_Bn_{\rm tot}}
-{2\over3}\theta_mT_m
-{T_mS_{\rm particles}\over n_{\rm tot}}.
\tag{6}
\]

The last term records the changing particle count. It cannot be inferred from a thermal-energy source alone. Different constitutive models require their own heat capacity and internal-energy terms.

## 4. Clock, frame and geometry cannot be inferred from the symbol eta

The REI investigator identified the existing BASS-ionization bridge coordinate as
\[
\eta_{\rm ef}=\ln[(1+z_{\rm emit})/(1+z)]=\ln(a/a_{\rm emit}),
\]
not conformal time. For a monotone expanding mean-scale chart,
\[
{d\eta_{\rm ef}\over dt}=H,\qquad
{d\eta_{\rm conf}\over dt}={1\over a},\qquad
x_{\rm streaming}=c|k|\int{dt\over a}.
\tag{7}
\]

A table carrying eta must declare the coordinate kind, origin and units. The conversion \(d/d\eta_{\rm ef}=H^{-1}d/dt\) requires \(H\ne0\). A turnaround needs a regular proper-time chart; it is not repaired by extrapolating the e-fold coordinate.

Density, photon energy, temperature and atomic rates must identify their matter frame. In a tilted extension, two factors must be distinguished. For a homogeneous scalar abundance with matter four-velocity u and lapse-one normal time t,
\[
{dx\over d\tau_m}=\gamma\,{dx\over dt}
\]
when spatial derivative terms vanish. For photon collisions along a normal-frame direction e,
\[
{-p\cdot u\over -p\cdot n}
=\gamma(1-\boldsymbol\beta\cdot\mathbf e).
\tag{8}
\]

The latter factor includes relative photon flux; it is not a universal scalar reaction-clock factor. A future tilted adapter must derive both from its chosen state variables. The presently inspected REI lane is non-tilted LRS Bianchi I, so this is an explicit extension obligation.

For an untilted proper electron density,
\[
{d\tau_{\rm accum}\over dt}=c\sigma_Tn_e,\qquad
{d\tau_{\rm accum}\over d\eta_{\rm ef}}={c\sigma_Tn_e\over H}.
\tag{9}
\]

An optical depth integrated backward from a fixed observation time has the opposite derivative sign. Bind the interval orientation and endpoint. A low-redshift tail absent from the declared donor interval must remain absent or come from an explicitly supplied physical donor; a conditional continuation is a different capability.

## 5. Radiation receivers and a decisive closure counterexample

Let \(u_{\nu\Omega}\) be radiation energy density per frequency and solid angle in the atomic rest frame, and let \(\sigma_i(\nu)\) be a photoionization cross section. The per-target ionization rate is
\[
\Gamma_i=\int_{\nu_i}^{\infty}\!\!d\nu\,d\Omega\,
{c\,\sigma_i(\nu)u_{\nu\Omega}\over h\nu},
\qquad h=2\pi\hbar.
\tag{10}
\]

The primary excess-energy heating rate per physical volume, before secondary-electron partitioning, is
\[
\mathcal H_i=n_i\int_{\nu_i}^{\infty}\!\!d\nu\,d\Omega\,
c\,\sigma_i(\nu)u_{\nu\Omega}
{h\nu-I_i\over h\nu}.
\tag{11}
\]

The units are s⁻¹ and energy volume⁻¹ time⁻¹ respectively. Secondary ionization/excitation/heating requires energy- and state-dependent partitioning or explicit secondary transport. A source photon injection rate is not already the recipient Gamma or heating rate.

Even photon number N and energy U together do not determine these receivers. Consider positive discrete photon stocks per H, a threshold I, and the explicitly manufactured kernel \(\sigma(E)=\sigma_0(I/E)^3\) for \(E\ge I\):

| Spectrum | Photon/H | Energy/H | \(\Gamma/(c n_H\sigma_0)\) | \(\mathcal H/(n_i c n_H\sigma_0 I)\) |
|---|---:|---:|---:|---:|
| A: one photon at 2I | 1 | 2I | 1/8 | 1/8 |
| B: half a photon at I and half at 3I | 1 | 2I | 14/27 | 1/27 |

The exact rational computation is in BOUNDED_SYMBOLIC_WITNESSES.json. It establishes a finite non-uniqueness example for those two moments. It does not replace a production atomic cross-section table or provide an error bound for an arbitrary reconstruction.

This matters directly for REI: receiver_cells::Stock carries N and the first invariant-q moment Q; physical energy is Q times the geometric redshift factor D. The code correctly labels this as a closure. The next research node should control the actual receiver moments, threshold crossings and detector errors under refinement. Positivity and matching N,U are useful constraints, not sufficient accuracy criteria.

The REI Model currently computes E=qD and \(\dot D/D=-H-s(3\mu_{\rm phys}^2-1)\) on its admitted geometry. Thresholds are therefore moving locations in q. Interpolation/remapping must retain threshold ownership, boundary photon/energy fluxes and gravitational redshift work.

## 6. Exchange ownership, Case A and duplicate balanced pairs

At covariant level, the source ownership rule is
\[
\nabla_aT_A^{ab}=Q_A^b,\qquad \sum_AQ_A^b=0
\tag{12}
\]
for the represented closed set of reservoirs. In a finite cell event, include photon, thermal, chemical/binding and any retained nonthermal energy:
\[
\Delta E_\gamma+\Delta E_{\rm th}+\Delta E_{\rm chem}
+\Delta E_{\rm other}=0,
\tag{13}
\]
after keeping separately the geometric work and boundary flux.

REI atomic_feedback.rs explicitly treats Milne ground emission as a disjoint part of the Case-A recombination ledger, not an additional recombination event. Preserve that ownership. A future source adapter must not add the full Case-A event and then add its ground event again.

A zero total energy residual alone cannot detect adding the same balanced pair twice: both copies still sum to zero. Each physical leg needs a process identity, emitting owner, receiving owner, interval and counted amount. Compare the number of events and the recipient state change as well as the sum.

Positivity requires nonnegative populations/stocks and admissible moment reconstructions. A conservative stoichiometric RHS or a positive source projection does not prove positivity of the whole stiff coupled solver. Avoid unrecorded clipping; carry the actual scheme's invariant-domain or step/refinement evidence.

## 7. Initial slices, hidden radiation and retarded memory

For a finite linear retained/hidden split
\[
\dot x=A(t)x+B(t)y+f(t),\qquad
\dot y=C(t)x+D(t)y+g(t),
\]
let U_D(t,s) be the fundamental solution of the hidden block. Then
\[
\dot x=A(t)x+f(t)+B(t)U_D(t,t_0)y_0
+\int_{t_0}^{t}B(t)U_D(t,s)\,[C(s)x(s)+g(s)]\,ds.
\tag{14}
\]

This is an exact finite identity under the ordinary continuity/existence assumptions. It separates hidden initial preparation from retarded response. Replacing it by a local rate needs a stated approximation and test; RKTE does not make a QSS or Markov closure exact.

Two states with the same x but distinct y can have distinct \(\dot x\). Thus a general restart or epoch handoff cannot be certified from x_e,T_m alone when the unresolved radiation or excited-state preparation matters. The existing C2G initial-only boundary is a deliberate narrower construction: H-only QSS HMLA+T_m, neutral helium and zero ionizing stock under the AX01 onset assumption. Preserve it as such. A general boundary needs either the necessary hidden state/history or evidence that the desired receivers are insensitive to it over the declared range.

## 8. Physical feedback inside an acyclic development graph

A development DAG records prerequisites for building, verifying and admitting capabilities. A physical feedback loop records equations or iteration at run time. They are distinct graphs.

A practical acyclic sequence is:

1. Bind exact source authorities and preserve current owner/runtime contracts.
2. Specify the typed geometry, initial-boundary and history exchange.
3. In parallel, implement the BASS exporter/consumer, REC provider and REI provider on isolated source trees.
4. Verify each against the same manufactured fixture and its own admitted baseline.
5. Join the routes in an epoch-handoff and opacity/thermal integration task.
6. Add spectral receiver/energy exchange only when the corresponding provider capability exists.
7. Implement the self-consistent background iteration as one integration node, consuming the earlier provider capabilities.
8. Run coupled product gates and only then propose dependency-pin adoption.

Inside step 7, iteration k exports a background \(B^{(k)}\), obtains provenance-bound matter/radiation outputs, evaluates the coupled update \(B^{(k+1)}=\Phi(B^{(k)})\), and records residuals under the existing SCI19/related criteria. Iteration indices and source hashes make the feedback explicit without adding backward edges to the development DAG. A finite observed residual decrease is not a general convergence theorem. A contraction claim needs its own derivative/norm bound.

Stop a run with a typed nonconvergence or resource status when its declared budget is exhausted. Do not reinterpret that as mathematical impossibility and do not silently loosen a protected tolerance.

## 9. Required payload and acceptance obligations

Use capability-specific payloads, rather than requiring every small boundary to contain an entire radiation field.

| Capability | Essential payload | Minimum scientific check |
|---|---|---|
| Geometry history | a, declared time chart/origin, H, frame/shear/curvature data needed by the actual consumer; domain and interpolation identity | Same physical event and proper-time interval across both implementations |
| Initial boundary | species with denominators, fHe/inventory, proper density, T or thermal energy convention, declared initial photon/hidden state and source identity | Simplex/charge relation, composition consistency, no use of later donor history |
| Ionization history | coordinate, x_e/H, T_m, n_H or inventory, frame, interval/endpoint ownership and source provenance | Opacity integral and thermal readout against the actual provider; explicit boundary jump |
| Spectral receiver | frequency/energy and angular measure, observer frame, energy units, photon normalization, thresholds and reconstruction definition | Gamma/heating/source moments and threshold fluxes under refinement |
| Stress/exchange | declared reservoirs and distinct process legs, physical moments and work/boundary terms | Individual leg agreement, conservation residual, deliberately duplicated-leg rejection |
| Restart/memory | visible state and required hidden state/history, or a scoped insensitive-receiver proof | Two preparations with the same visible state discriminated when they should differ |

Existing scientific tolerance values must be referenced, not overwritten by a new orchestration default. New obligations that lack an admitted numerical value remain explicit planning decisions and cannot admit a product merely because a schema validates.

## 10. Primary literature and retrieval quality

1. Ali-Haïmoud and Hirata, “HyRec: A fast and highly accurate primordial hydrogen and helium recombination code,” Phys. Rev. D 83, 043513 (2011), arXiv:1011.3758v2. The original text explicitly couples radiative transfer, level populations and free-electron evolution, and defines x_e=n_e/n_H. Source: https://arxiv.org/html/1011.3758v2 .
2. Chluba and Thomas, “Towards a complete treatment of the cosmological recombination problem,” MNRAS 412, 748 (2011). The primary paper discusses effective multilevel atoms, nonthermal corrections and Raman photon-number bookkeeping. Source: https://academic.oup.com/mnras/article/412/2/748/1076891 .
3. Furlanetto and Johnson Stoever, “Secondary ionization and heating by fast electrons,” MNRAS (2010), DOI 10.1111/j.1365-2966.2010.16401.x. The primary abstract and method explicitly include collisional H/He ionization and energy/state-dependent deposition fractions. Source: https://academic.oup.com/mnras/article-lookup/doi/10.1111/j.1365-2966.2010.16401.x .

Exa, Parallel and SciSpace retrieval records are preserved in LITERATURE_RETRIEVAL.json. SciSpace's generated TL;DR for the 2010 entry incorrectly says collisional ionization was not considered, contradicting its own abstract and the primary text. That TL;DR was not adopted. A repository mirror's 2022 metadata was not used as the original publication date. Wolfram context retrieval returned no result before cancellation and supplies no verification claim; the exact symbolic witnesses were executed locally with SymPy 1.14.0.

## 11. Bounded audit verdict

**Primary verdict: correct only after the stated capability, clock, normalization and ownership restrictions.** The safe design is a BASS-coordinated development DAG with independent REC and REI physics ownership and explicit integration nodes. The finite quotient, thermal and stoichiometric identities are derived and exactly checked. The spectral counterexample refutes only the claim that N,U alone uniquely fix arbitrary ionization/heating receivers. General closure error bounds, tilted matter/radiation coupling, stress feedback and solver positivity remain individual implementation/proof obligations.

Review provenance: this is a bounded subagent review of the cited source files and an original common-interface design, not an independent reexecution of either native solver. Current changes are local theory/evidence drafts only; the parent owns repository edits, graph integration and publication.
