# REI source audit for the 5 December 2026 co-development revision

## Authority and preservation

The final documentary and source-tree baseline is `0fbf72b0accc513b4863496e03662475c4302678` on `origin/research/igm-lya-rt-publication-20261202`. Parent `24110a1bd1d50ea480453bef012ee9eb1e80725b` is one commit behind. The extra commit changes only `research/igm_lya_reionization_20261202/SHA256SUMS`, `upgrade/paper/contact_sample.tex` and its PDF; the scientific source files fetched at the parent are unchanged in the final baseline. The publication's native solver pin is `50fa4aeeb506692ce072573abf54fd3b28141fc1`.

The actual repository is `/home/cosmosapjw/Dropbox/bianchi/rei_bianchi`; `/home/cosmosapjw/rei_bianchi` was not present. The existing integrated worktree `/home/cosmosapjw/worktrees/rei-rust-integrated-20261202` was on `1232ce90ee4e30faef24a7e35c62f6957bae5bb5`, with four untracked legacy AXBI fixture directories. This agent did not mutate either checkout, fetch refs, create a remote worktree, commit or push. The controller owns those actions. The source-owned local intake is under `rei/intake/`.

The sibling branch at `d97dbbbe788f576b3cce7a66ff2638dad73523d6` and the publication parent share native ancestor `50fa4ae...`. Their distinct payloads are under the research dataset, not competing new native Rust implementations. The later publication source provides the appropriate reproducible package; the sibling lineage is preserved as provenance rather than indiscriminately merged.

The current live main-checkout `AGENTS.md` is an **untracked operating policy**, not a file at the pinned commit. Its full text is saved in `intake/AGENTS.md`. The source manifest identifies that distinction and records its exported SHA-256. It requires proportional scientific integrity, explicit byte-versus-semantic identity, actual execution after bounded review, single-user research assumptions and preservation of dirty originals.

## Files and semantics actually inspected

`REI_SOURCE_MANIFEST.json` contains 23 records, with Git blob SHA, local SHA-256, byte size and source commit for the fetched files, plus the separately classified live AGENTS policy. Fetched text was checked against its Git blob identity. This was a targeted source/contract investigation of the active development path, not an assertion that all historical repository files were read.

The intake includes the actual runtime ownership document, root README/PROJECT_STATE, original AX evidence view, active DAG progress, latest publication research status and replay READMEs, native integrated and receiver reports, threshold patch, `transport.rs`, `receiver_cells.rs`, `atomic_feedback.rs`, `igm_state.rs`, `bass_ionization.rs`, and final contact-sheet TeX. Read-only remote inspection additionally covered crate manifests/module exports, source/rate provider declarations, current driver fields and example paths.

Three important exact file identities at `0fbf72b...` are:

| File | Git blob SHA-1 | SHA-256 |
|---|---|---|
| `rust/rei_microphysics/src/bass_ionization.rs` | `a0cbb91b4468696b327a78d0831ec9311f01650e` | `dcbb332ac28f2304970da9e54ba2a68fe0f0cdc00c05b0fb7e6e3d2c5ce40e9e` |
| `rust/rei_microphysics/src/igm_state.rs` | `437365fbe329a10afe292f9dd7eebf549fef804c` | `1651b00a517d67aaa71b38d3c69af6413570adfc38b591a3ed25284f039e0ae0` |
| `research/igm_lya_reionization_20261202/upgrade/paper/contact_sample.tex` | `4ab4663b2056bfe81d80b321e17aef3c4e88e522` | `ced3c0aa6b106bd6887e81235833d32283f1460b362840b00f61310eb94ce714` |

## Findings that change the development order

1. **Publication evidence and native default differ.** Mode 8 threshold remapping, `vig-imex`, thermal instrumentation and HII Gaunt feedback are supplied as explicit patch/inc/replay paths. Their presence in the latest branch is not a native default switch. REI.R1 reproduces and adopts those paths without a REC or BASS prerequisite.
2. **Actual history API already exists.** `bass_ionization::{merge,merge_with_physical_tail,Continuation,MergeReport}` and `IgmGasState` supply the existing seam. The shared schema wraps these APIs instead of inventing a replacement. `eta` is e-fold time, `xe` is per H, helium fractions are per He, thermal state is erg/H, and high-z mismatch is reported without smoothing.
3. **REC is a boundary producer.** `DriverConfig` accepts explicit initial fractions and an identity; `run_owned.py` validates the donor and the independent REI integrator does not consume later donor samples. REC.R2 is the intended adapter dependency. The actual donor's physical scope remains required; independent H-only/neutral-He, Saha and supplied HyRec providers are distinct.
4. **Native spectral/chemical owners remain REI.** Existing modules include the legacy helium/charge-transfer/free-free responsibilities. No stand-alone `bass_cr`, `bass_he` or `WU088_HH` repository is needed. Ground continuum reassigns Case-A escape; adding a second recombination or a second FF energy source would double count.
5. **Current numerical evidence is later than stale root pointers.** The Dec-3 publication resolves its tested active threshold/time/source comparisons, while the earlier native AX11 METHOD retains its then-unresolved spectral misses. Neither the latest package nor this plan changes the original 10 accepted of 17 count. The warm-IC/shear interaction lies below floors, so its relative convergence is unmeasurable.
6. **A full coupled adjoint is not present.** Existing reverse transport is a frozen gas/geometry receiver. R6 must include the live gas, source/opacity, memory and any moving-event derivative; it is not a prerequisite for all forward or history tasks.

## Minimal executable baseline recommendation

The independent crate `rust/rei_microphysics/Cargo.toml` declares `[workspace]`, library `src/lib.rs`, and publicly exports `bass_ionization`. The existing narrow command is:

```sh
cargo test --manifest-path rust/rei_microphysics/Cargo.toml --lib bass_ionization::tests
```

Its four test functions cover conditional continuation, owner stitching, helium mismatch and the zero-tail endpoint. This recommendation was checked against the exact module and manifest. This agent did not execute the Rust tests; the controller may execute it as the small three-repository scheduler demonstration. It does not reproduce AX11 physics. The separately provided publication smoke is 256 cells by 4096 steps and belongs to the native patch task.

## Delivered scope

The standalone English TeX dossier, Korean seven-node plan, machine-readable nodes, current-pointer snippets and compilation/structural records are local authored deliverables. No new cosmological trajectory, no new physical acceptance, no atomic-rate replacement and no remote mutation was performed by this agent. Source-derived equations are labelled derived; cited old numerical comparisons remain prior finite evidence. The controller performs final cross-repository graph validation and publication.
