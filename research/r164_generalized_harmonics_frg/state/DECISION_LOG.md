# R164 decision log

Numbering continues R163 (D1-D13).

- D14 (user, 2026-12-02 20:40 KST): the Full Boltzmann contract drops its fixed multipole range.
  Contract v1.2 section 15; JSON `targets.l_max` null with `targets.multipole_policy`; keys
  IND-HQ and IND-GOAL (TBD); rows ADP1-ADP4; R162 docs, plan and spec updated with
  "superseded" markers rather than rewrites.
- D15 (research): the photon sector is written in the generalized harmonics of RKTE Ch. 4
  (Volume X Part I). The STF form of Volume IX stays the production form; raw moments are the
  verification twin for code generation.
- D16 (research): sign of the screen term fixed by the rotation-generator test: weight-s
  polarization obeys V.D - i s omega_s (C2 T5(ii)).
- D17 (research): covariances are not hard-banded; banded assembly uses a Schur taper matched
  to the measured decay, and reconstructions of positive quantities use Fejer-type or
  Abel-Poisson filters with recorded multipliers.
- D18 (research): class B observables are computed through K_obs. Window-to-window field
  comparisons use the fixed-lapse twin (restriction-compatible tower); CMC is used inside one
  window.
- D19 (research): IX high-l route: multipole operators T^(j)_LM, single-rank projection, 6j
  banded covariance for the radial ray map; Berezin-Lieb brackets for the SCI18 block traces.
- D20 (research): Volume IX Section 11 statement on VIII corrected in Addendum B (compact
  quotients inside the VIII group exist); causal windows remain the default domain for weakly
  curved VIII models.

Gate (tentative, author self-review with checks C1-C7): promote G1, G2, G3, P1, B2 (V and VII_h
with n2 = n3), IX1, IX2, IX3, V1; hold A1, B1, IX4, V2; open VI_h strip, VIII 3D check, VIII
Plancherel constants, class B gluing. An independent review was not run; it is proposed as the
first step of R165 if the user asks for subagents.
