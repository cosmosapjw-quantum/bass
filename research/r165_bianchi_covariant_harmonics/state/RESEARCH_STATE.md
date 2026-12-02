# R165 research state (version R165-v1, 2026-12-03)

Round: R165, branch `research/r165-bianchi-covariant-harmonics-20261202`, base `f420f8fd`
(R164). Continues R164 (`research/r164_generalized_harmonics_frg/state/`), whose state files
stay authoritative for the R164 items not listed here.

## Request (2026-12-02 23:06 KST, verbatim)

"1. 바꾸는것 허용. 2. covariantly generalized harmonics를 이용하여 구면대칭에서 적용되던 기존
spherical harmonics를 각 bianchi group마다 알맞는 형태로 변형 및 일반화해줘. 3. D^2 Q(k,x)=-k^2
Q(k,x) 꼴의 harmonics equation을 이를 통해 일반화하고 앞선 FRG/RKTE와 연동하여 남은 것들(plancherel
상수 등)을 해결하는 연구 루프를 시행해줘."

Item 1 allowed renaming the two Dropbox PDFs of Volumes IX and X (done; record in README_KO).

## Done in this round

1. Dossier Volume XI (`theory/volume_XI.tex`, 14 pp.). Part I: generalized harmonic equation on
   every Bianchi group (twisted matrix coefficients, H_pi >= |a|^2), tensor harmonics with Ricci
   and trace-free Ricci terms, comoving-harmonic criterion, skew block streaming, Lanczos kappa_l,
   catalogue of all types, sky projection on geodesic spheres. Part II: Plancherel normalization
   of semidirect families (p-picture and orbit form), IX and VIII; certified block traces (Gauss
   and Gauss-Radau, interlacing); VI_h strip for normal M.
2. Checks H1-H9 (`theory/checks/`), all PASS, 123 s in total.
3. Volume VIII Addendum A (task B1.4 closed: constant c1 c2 c3/4 pi^2 for both series) and
   Volume X Addendum A (pointers to Volume XI for the three items answered). No existing
   equation changed.

## Active assumptions

- The representation-theoretic densities of VIII (Pukanszky 1964) and the hyperbolic Landau
  density of states (Comtet 1987) are used as R*: recalled, DOIs recorded, not read in full in
  R165. Their constants and shapes are tested by heat-kernel sum rules (H5), which test only
  the short-time (local) content.
- Heat-kernel coefficients a1 = R/6, a2 = |Ric|^2/60 + R^2/120 of homogeneous 3-metrics (R*,
  Gilkey); the 2D magnetic coefficients likewise.
- Gauss-Radau error formulas and the Markov-Krein extremal property (R*, Golub-Meurant,
  Krein-Nudelman).
- Spatial geodesic spheres stand for the past light cone only on isotropic members; the
  anisotropic ray-map remainder (Volume X, VN20) is not treated.

## Open items and blockers

- VI_h strip for non-normal M with a negative cross term D < 0 (O).
- Opposite-sign VI_h: the nearest zero stays below pi/(2 max) only numerically (I).
- VIII three-dimensional windowed bandwidth check (O, carried from R164).
- Exact-symbol Paley-Wiener step, Volume X Prop. 6.2(ii) (I).
- Open-FLRW Lanczos identities at rank >= 3 used as R* (not checked in H3).
- Anisotropic sky content scalings are numerical (I).
- Independent review of R165 not run (no subagents without a user request); author
  self-review with checks only (DECISION_LOG D21-D27).

## Next minimal actions

See `../ROADMAP.md` (R166 proposals Q1-Q8). Upload of Volume XI to Dropbox waits for the
user's confirmation of the mutation plan in the R165 report.
