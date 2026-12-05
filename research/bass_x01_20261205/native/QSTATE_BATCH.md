# Native finite Q-state batch

All 28 published Bianchi I Mode A cases evolve using the original, full native RHS and prescribed ARS222/ARK324 controls. A Rayon indexed iterator runs independent trajectories within each opacity group. At most ten terminal states remain live between groups. The chosen route and diagnostics for a single trajectory are independent of how its sibling cases are scheduled. The worker budget defaults to at most four and honors a positive explicit RAYON_NUM_THREADS.

One and four workers each produced byte-identical TSV (SHA-256 cf9ea39aa170bf41648dc71aebefd7d63e4d8cf626abec397a665b053ae5087a) on three executions and matched the original serial example. Times in worker_times.tsv are wall, user and system seconds plus maximum RSS in KiB from /usr/bin/time, excluding compilation. Median one-worker wall time 5.01 s and four-worker 1.55 s give a 3.23× ratio on the recorded 12-core workstation. The original serial executable measured 4.64 s in its single pre-run. The new single-worker batch paid scheduling overhead in these consecutive warm runs. The RSS readings are per process. They exclude build and shared file-cache costs. Other workloads were running, so these observations apply only to the recorded machine and fixtures.

From a BASS worktree with Rust 1.94.1 and the locked dependencies cached, run the following. Pass each TSV to cmp against research/bass_x01_20261205/native/results.tsv. The coarse failure and fixed-vs-selected goal and state gates remain assertions inside the Rust executable.

```bash
export RUSTUP_TOOLCHAIN=1.94.1
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$PWD/_rustcore/target}"
cargo build --offline --release --locked --manifest-path _rustcore/Cargo.toml --example x01_native_poly
for n in 1 4; do
  RAYON_NUM_THREADS="$n" /usr/bin/time -f '%e %U %S %M %x' "$CARGO_TARGET_DIR/release/examples/x01_native_poly" > "/tmp/qstate-workers-$n.tsv"
  cmp "/tmp/qstate-workers-$n.tsv" research/bass_x01_20261205/native/results.tsv
done
```
