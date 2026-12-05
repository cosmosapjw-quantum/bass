# Authority correction after exact-commit recovery

The initial 1092dd41 inventory is a verified historical snapshot, **not the final baseline**. A recovered 2026-12-03 research plan named exact BASS R166 commit `4d27a99516a4efb2f348742b874cd50907856e00`. GitHub compare and a subsequent live fetch verified that it is 31 commits ahead of 1092dd41, zero behind, with 1092dd41 as the merge base.

Canonical working baseline for this upgrade:

- Repository: `cosmosapjw-quantum/bass`.
- Source branch: `research/r166-bianchi-los-fbc-handoff-20261203`.
- Source SHA: `4d27a99516a4efb2f348742b874cd50907856e00`.
- Isolated worktree: `/home/cosmosapjw/worktrees/bass-rkte-bhif-upgrade-20261205`.
- Working branch: `research/bass-rkte-bhif-upgrade-20261205`.
- The existing user worktrees were preserved. The new worktree was fast-forwarded from 1092dd41 before production changes; new regression tests remained untracked during the baseline run.

The R166 cumulative tree adds the version 1.3 full Boltzmann contract, 69-task completion plan, and Volumes VIII–XII with verification scripts. It changes the IMEX/background/mode implementation. The owned `kinetic/{lie_hierarchy,spin_sht,mod}.rs` files are byte-identical to the initial snapshot. `perturb/los.rs` changed only test fixtures for added background collision/IMEX settings and formatting; its production receiver semantics remain unchanged. Source blob for the R166 LOS file is `c48abf4460ad9c66d8e6cc94e1facceb78af024f`.

This correction supersedes any statement in the initial inventory that called 1092dd41 the latest cumulative development state. It does not invalidate the initial SHA-specific inspection or the negative-carrier defect reproduced on that snapshot.
