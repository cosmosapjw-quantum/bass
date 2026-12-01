# Reproduce

Commit/branch stage identity: STAGE_RECEIPTS_THROUGH_C9.tsv plus C10 receipt in local backup index.
```sh
cargo test --offline --locked --release --manifest-path rust/bass_integrated/Cargo.toml --test research
cargo check --offline --locked --release --manifest-path rust/bass_integrated/Cargo.toml --examples
```
C7_NUMERIC.json, C8_NUMERIC.json and C9_AUDIT.json summarize actual raw evidence. Original acceptance and next obligation: ORIGINAL_DAG_DELTA.json. Python analysis/native graph commands use the original source-bound workstation worktrees and recorded data. Restore the branch/worktree at its recorded path to reproduce these commands; donor paths and raw locators are explicit, no claim of all-Python-native self-contained replay in the compact Git checkout.

Run parents/plan.py against original bass-r109-native-20261124 checkout, parents/run.py against original REC, then rebase.py. Use graph_live.py old/new canonical/finite20; --long-prep uses verified .034 REC raw backup. The independent Rust exp_probe and geometry examples run without Python. exp_verify.py and refine_analysis.py audit recorded outputs.
