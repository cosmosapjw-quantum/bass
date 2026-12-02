
## R1 · select the original resonance node and spatial spin endpoint

Original DAG: R118-C2F-SOURCE-STATE-CALIBRATED-LIVE-RESONANCE-EVOLUTION-01. Base: 9277efff34ac80ac0f5a51dd651a6c8fef248dc6, upstream axial and C4BD histories. Calculate three additional, disjoint REC parent cells at calibrated state0 and compare high/embedded quadrature on both owner meshes. Independently extend the BASS spin-s receiver (s=±2) beyond quadrupole source and retain its initial boundary. Pure theory: finite anisotropic Planck redshift and generated fourth multipole at second order. Anisotropic C_l, general temporal gauge and full node admission remain conditional.

## R2 · map source authorities and geometric conventions

Source authority: research/r118c4bd_two_lane_20261202/parents/central_compiler.py keeps the original REC KHW conditional amplitude, positive event graph and state0 donor T=3028.00076875172 K, nHI=218893401.08459672 m^-3. Parent selectors exclude all earlier 24. Background: Fleury, Pitrou & Uzan, Phys Rev D91 043511 (arXiv:1410.8473), conserved spatial covector along a BI geodesic and transported Sachs screen. Pereira, Pitrou & Uzan (0707.0736) show generic finite-BI perturbations mix SVT. No scalar-only FLRW closure follows. Existing perturb/mode.rs orders J spins [0,+2,-2]; los.rs::mean_sky fixes observer antipode and helicity exchange. Reuse that convention for the full retained source including the transported initial screen.

## R3 · separate the angular boundary law from its finite projection

Given a homogeneous metric (-,+,+,+), collision optical rate per u=ln a, and a transported screen, line-of-sight variation of constants applies to each helicity along its own ray. The spin-frame transformation and finite observer redshift are kinematic. Harmonic truncation, time interpolation, finite source quadrature and observer sky quadrature each leave a separate numerical defect. Residual homogeneous spatial-gauge tests do not prove temporal gauge cancellation. The measured source graph increment only determines one parent contribution.

## R4 · choose full harmonic ray sampling with exact oscillatory moments

Retain all modes carried by input J, contract on the propagated direction. Transport the dyad phase by exp(±2iχ). Compare to the Cartesian rank-two source map at L=2 and to a freely propagated L=4 polarized boundary at k=0. An alternative projection discards L>2 at source; that method returns zero for a pure L=4 boundary with zero source, even though observed polarization survives. For the parent quadrature select one remaining cell per core, wing, same-cell topology using the native signed-transfer-weight gross norm, then compute actual embedded differences.

## R5 · derive screen endpoint and finite-amplitude redshift coefficients

Let Z_s=(s_tr·eθ+i s_tr·eφ)^2 with s_tr the transported real screen axis, E1,E2 the spherical tangent basis. The canonical negative-spin incoming component multiplies Z_s to form observer Q+iU; conjugate phase acts on opposite helicity. A complex Fourier mode requires retaining both helicities independently. For normalized amplitude A(u) and phase φ(u)=k·x, the step integral with affine A,φ equals h exp(iφ0)[A0 F0+(A1−A0)F1], Fj=∫₀¹t^j exp(iδφ t)dt. A boundary term W0 exp(iφ0) Z_s J_init survives when optical depth is finite. For Bianchi I e=Δβx=Δβy, Δβz=−2e and today's direction μ, conserved p_i gives g=Tobs/(Tem aem/aobs)=[(1−μ²)e^(2e)+μ²e^(−4e)]^(−1/2). Expanding with Legendre normalization yields g=1+2eP2+e²[−4/5−(2/7)P2+(108/35)P4]+O(e³). Bolometric brightness requires g⁴; projecting temperature directly onto the code's brightness gives a factor-four linear error.

## R6 · audit parity and finite geometry checks

At e=0 the pure redshift has g=1, at μ=0 g=e^(−e), at μ=1 g=e^(2e); the respective e² coefficients are 1/2 and 2. The polarized boundary is zero for an isotropic unpolarized distribution but vital for polarized input. A π rotation multiplies either spin-2 field by 1. Under χ→χ+π/2 a screen component reverses sign. Photon directions at the observer are antipodal to the sky pixel; reusing the same helicity without exchange violates the mean_sky convention. Use an independently written tensor or projector check, and a collision-free constant-phase null; sign convention must survive a nonzero transport angle.

## R7 · measure redshift moments with independent angular quadrature

See redshift_check.py and REDSHIFT.json. Centered amplitudes ±2e−4 distinguish the odd slope and even remainder on 128 Gauss directions. The exact photon-number identity ⟨g³⟩=det(D)^−1/2=1 follows by radial integration of exp(−pᵀDp); D=diag(e²ᵉ,e²ᵉ,e⁻⁴ᵉ). Quadrature tests it up to |e|=.2. The second-order term in g⁴ has coefficients (8/5,40/7,864/35).

## R8 · classify what the boundary and node checks can establish

The determinant identity and finite-amplitude coefficients are derived and quadrature-checked. Primary-source evidence covers anisotropic null redshift and transport. Original parent and polarized receiver require C-stage measurements. Fixed source mesh yields only a paired local increment, and an unresolved general temporal gauge forbids an anisotropic C_l admission. Independent cross-lane comparator will bind finite-BI transport and hierarchy to common IC and same observer.

## R9 · bind the spin and source computational contract

Complex harmonic storage contains independent s=0,+2,−2 slots with (L+1)^2 coefficients each. Nonzero initial polarization enters separately from scatter and metric. Observe at the endpoint used by the native grid, normalize to 1/(4J_bg), project to T,E,B with E=−(a+ + a−)/2, B=i(a+−a−)/2. Full ray spin phase uses transported s, never just observer angle. Retain high harmonics at every input sample and linear phase moments F0,F1. Parent integral must retain nonnegative graph, same frequency pair charts and independent high/low deltas at mesh8 and16. Signed contraction is separate from absolute variation. See archived RKTE source-to-receiver and VigilODE residual-test design in active NEXT/REPORT, and historical htt_base e7bf71200d0250f2607e3473c10016853089b024 spin/orientation reference.

## R10 · freeze derived targets and executable numerical tests

Baseline is verified Git ancestor 9277efff34ac; theory result and test live in this directory. Next coding sequence runs the untouched unit baseline, maps mode→ray and parent selectors, implements raw polarized characteristic receiver, compiles actual new original-source cells, then verifies nonzero spin endpoints, independent low-band Cartesian convention, angular/time convergence and any observed residual. Keep parent donor index and source hash with results. Compare on common limits and keep free finite-amplitude response.
