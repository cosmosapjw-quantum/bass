# BASS current state — 5 December 2026

Current source base: R166 `4d27a99516a4efb2f348742b874cd50907856e00`.
Current integration branch: `research/bass-rkte-bhif-upgrade-20261205`.
Current contract: FBC **1.3.1**, status **HANDOFF_DRAFT_NOT_IMPLEMENTED**.

Start with `PLAN-NEXT.md`. Current changes and executed checks are reported in
`research/rkte_bhif_upgrade_20261205/IMPLEMENTATION_REPORT.md`.
The former 87th-snapshot STATE is preserved as
`research/rkte_bhif_upgrade_20261205/SOURCE_STATE_87.md`; its counts and next steps
remain historical records.

## What exists and what the revision changes

The R166 source includes the R161 IMEX background/mode work, the cumulative
spin-C2F code, the R162–R166 dossier and the 69-task H/Q completion plan.
The current bounded upgrade connects the final RKTE–BHIF research edition to
those sources, corrects specific mathematical and planning defects, and adds
executable regressions for the chosen local kinetic/LOS contracts.

The code remains a finite discretization. “Approximation-free” in the FBC means
the declared prohibition on physics/regime approximation switching; it does not
mean zero angular, radial, time or representation error.

| Item | Current meaning |
|---|---|
| Native local angular basis | fixed orthonormal S²; preserve its specialized generator |
| Spatial exact bases and moving operators | existing B0.1/B1.x tasks, with explicit global/domain/Gram contracts |
| Polarization | native convention retained; same-screen RKTE adapter is distinct from the arrival antipode |
| LOS tail | resolved high-band fraction; separately scoped flat analytic control |
| E6 | spatial finite controls exist; general temporal obligation remains |
| Full nonlinear/tilted/cosmological products | admitted only by their exact contract rows and actual passing evidence |
| VigilODE | inherited provisional pin and fixed-method routes; no dependency upgrade by this revision |
| Dossier | corrected VIII–XII; new XIII; I–VII preserved as historical PDF sources |

The spin-C2F census (state0 27/459, other three states 24/459) is retained as that
program's historical count, not used as an FBC product completion percentage.
No new source-family admission follows from editing the dossier.

## Scope of current verification

Consult the implementation report for exact source identities, commands, passing,
failing and ignored/skipped checks. The current tests verify selected finite
systems and interfaces. They do not re-prove every theorem or rerun every historical
campaign. Product coverage and numeric tolerances remain unchanged.
