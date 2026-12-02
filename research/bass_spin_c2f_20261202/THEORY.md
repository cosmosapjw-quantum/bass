
## R1 · select the original resonance node and spatial spin endpoint

Original DAG: R118-C2F-SOURCE-STATE-CALIBRATED-LIVE-RESONANCE-EVOLUTION-01. Base: 9277efff34ac80ac0f5a51dd651a6c8fef248dc6, upstream axial and C4BD histories. Calculate three additional, disjoint REC parent cells at calibrated state0 and compare high/embedded quadrature on both owner meshes. Independently extend the BASS spin-s receiver (s=±2) beyond quadrupole source and retain its initial boundary. Pure theory: finite anisotropic Planck redshift and generated fourth multipole at second order. Anisotropic C_l, general temporal gauge and full node admission remain conditional.

## R2 · map source authorities and geometric conventions

Source authority: research/r118c4bd_two_lane_20261202/parents/central_compiler.py keeps the original REC KHW conditional amplitude, positive event graph and state0 donor T=3028.00076875172 K, nHI=218893401.08459672 m^-3. Parent selectors exclude all earlier 24. Background: Fleury, Pitrou & Uzan, Phys Rev D91 043511 (arXiv:1410.8473), conserved spatial covector along a BI geodesic and transported Sachs screen. Pereira, Pitrou & Uzan (0707.0736) show generic finite-BI perturbations mix SVT. No scalar-only FLRW closure follows. Existing perturb/mode.rs orders J spins [0,+2,-2]; los.rs::mean_sky fixes observer antipode and helicity exchange. Reuse that convention for the full retained source including the transported initial screen.

## R3 · separate the angular boundary law from its finite projection

Given a homogeneous metric (-,+,+,+), collision optical rate per u=ln a, and a transported screen, line-of-sight variation of constants applies to each helicity along its own ray. The spin-frame transformation and finite observer redshift are kinematic. Harmonic truncation, time interpolation, finite source quadrature and observer sky quadrature each leave a separate numerical defect. Residual homogeneous spatial-gauge tests do not prove temporal gauge cancellation. The measured source graph increment only determines one parent contribution.

## R4 · choose full harmonic ray sampling with exact oscillatory moments

Retain all modes carried by input J, contract on the propagated direction. Transport the dyad phase by exp(±2iχ). Compare to the Cartesian rank-two source map at L=2 and to a freely propagated L=4 polarized boundary at k=0. An alternative projection discards L>2 at source; that method returns zero for a pure L=4 boundary with zero source, even though observed polarization survives. For the parent quadrature select one remaining cell per core, wing, same-cell topology using the native signed-transfer-weight gross norm, then compute actual embedded differences.
