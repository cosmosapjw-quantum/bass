# R165 decision log

Numbering continues R164 (D14-D20).

- D21 (user, 2026-12-02 23:06 KST): renaming the Dropbox PDFs of Volumes IX and X allowed;
  done (record in README_KO).
- D22 (research): the scalar harmonic of every Bianchi type is the twisted matrix coefficient
  (Volume XI (2.1)); k^2 becomes the block operator H_pi. Code must carry the modular shift
  a_a in every frame operator (VN23-VN25).
- D23 (research): the photon hierarchy in a block is written in a fixed basis of H_pi (x)
  PSTF_l (Volume XI (2.2)); the FLRW factorization by l is used only when Proposition 4.2 gives
  pure ranks (FLRW, or ranks 1 and 2).
- D24 (research): VIII covariances and heat sums use Volume XI (7.6) with c1 c2 c3/4 pi^2 for both
  series; task B1.4 of Volume VIII is closed (Volume VIII Addendum A).
- D25 (research): block traces are bounded by Gauss and Gauss-Radau rules and by the interlacing
  bracket; Berezin-Lieb (Volume X Prop. 7.4) is kept as a check, not for numerics.
- D26 (research): VI_h bandwidth uses the local strip of the turning point under the window
  (normal M); non-normal M with D < 0 stays open and must fail closed in code.
- D27 (research): Volumes VIII and X receive addenda only; no existing equation changed.

Gate (tentative, author self-review with checks H1-H9): promote K1, K2, K3, L1, L2 (closed and
anisotropic IX), Y1, P1 (formula), P2, P3, C1, C2, S1; hold L2 (open-FLRW higher ranks, R*),
Y2, P1 (Duflo-Moore identification, R*), S2; reject K1-alt, P3-alt1, P3-alt2; open S3, VIII 3D
bandwidth, ray-map remainder, class B gluing. An independent review was not run; it is proposed
as Q8 of the roadmap if the user asks for subagents.

Self-review notes (adversarial pass by the author)
- Novelty: Proposition 3.1 restates Volume VIII Prop. 1.2 and Remark 1.4 pointwise; Volume XI
  says so. Propositions 3.2 and 3.3 are standard Riemannian identities; the new content is their
  block form, the twist test and the class B checks.
- Over-claim check: the abstract no longer says that the scripts check every claim; imported
  results keep R*.
- Sum rules test short-time content only; P3 rests on the derivation plus three coefficients
  with two free constants (A2 independent). A wrong density shape at large nu would show in A0;
  a wrong onset of the discrete series would show across b = 1/2 in H5(a).
- Spatial geodesic spheres are not light cones off the isotropic members; Section 6 says so.
