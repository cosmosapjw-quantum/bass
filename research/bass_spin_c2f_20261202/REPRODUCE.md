# Reproduce the BASS cycle

Base `9277efff34ac80ac0f5a51dd651a6c8fef248dc6`. Run from the repository root; R1–R10 and C1–C10 are successive Git commits. Units follow the existing project, with u=ln(a/a_ini), initial H0=c=1 for native geometry, physical k in Mpc^-1, temperatures in K and neutral densities in m^-3 for the REC compiler.

```bash
D=research/bass_spin_c2f_20261202
P=research/r118c4bd_two_lane_20261202/parents
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export CARGO_TARGET_DIR=$(mktemp -d)
O=$(mktemp -d)
python3 "$D/redshift_check.py"
cargo test --offline --locked --release --manifest-path _rustcore/Cargo.toml --lib
cargo test --offline --locked --release --manifest-path _rustcore/Cargo.toml --test modeb_frequency_frame
cargo build --offline --locked --release --manifest-path _rustcore/Cargo.toml --example spin_endpoint
"$CARGO_TARGET_DIR/release/examples/spin_endpoint" controls .04 4 6 0 0
"$CARGO_TARGET_DIR/release/examples/spin_endpoint" mode .0025 10 12 .06 .02
"$CARGO_TARGET_DIR/release/examples/spin_endpoint" gauge .0025 10 12 .06 .02
python3 "$D/parent_select.py" > "$O/pool.json"
python3 "$P/central_compiler.py" --rec "$REC_SOURCE" --out "$O/reference" --workers 3 --temperature 3028.00076875172 --neutral 218893401.08459672 --lane breakpoint --pool "$O/pool.json" --order 7 --angular-mul 1 --levels 8 16
python3 "$D/parent_graph.py" "$O/graphs"
cargo build --offline --locked --release --features rec-owner --manifest-path rust/bass_integrated/Cargo.toml --example rec_graph_history
for variant in old new; do
  for shells in 0 20; do
    "$CARGO_TARGET_DIR/release/examples/rec_graph_history" "$O/graphs/${variant}8.bin" 8 "$shells" >"$O/REC_${variant}_$shells.csv"
  done
done
python3 "$D/analyze.py" >"$O/metrics.json"
```

Set REC_SOURCE to the source identified in PROVENANCE.json. The full binary input graphs are regenerated from the checked-in embedded source quadrature and the previous native graph. parent_graph.py defaults to the committed reference, for a freshly compiled reference use `--reference "$O/reference/REFERENCE.npz"`. Compare the NPZ arrays numerically, since container headers may depend on serialization. SPIN_RUNS.json, REFINE_RUNS.json and TIME_RUNS.json list every native spin argument vector. Spin trial wall times include shared-machine activity. Each observed endpoint is the actual stored-grid time selected by LineOfSight; the endpoint moves slightly under step changes, so the convergence figures refer to **within-run** LOS/local defects. Physical mode uses a controlled prescribed constant x_e, not a complete source-generated cosmic ionization history.

Earlier BASS local snapshots can be restored by running recover_prior.py in the local cycle backup with the snapshot basename and an empty destination path. All 56 and 377 old regular files, including modes and bytes, were checked against restored copies. The incremental cycle Git bundle requires the preserved base commit.
