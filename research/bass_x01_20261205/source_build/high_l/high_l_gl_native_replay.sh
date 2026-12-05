#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 1 ]]; then echo "usage: bash high_l_gl_native_replay.sh /path/to/BASS" >&2; exit 2; fi
repo=$(cd "$1" && pwd -P)
src=$(cd "$(dirname "$0")" && pwd -P)
commit=e95b6bea7d5debe16087a0b3cbdbb139edfee6a7
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cd "$work"
mkdir -p _rustcore/src/thermo probe/src/{kinetic,thermo}
file=_rustcore/src/thermo/fd.rs
git -C "$repo" show "$commit:$file" > "$file"
cp "$file" probe/src/thermo/before.rs
git apply "$src/high_l_gl_factor.patch"
cp "$file" probe/src/thermo/fixed.rs
for f in quad pstf pstf_gen; do git -C "$repo" show "$commit:_rustcore/src/kinetic/$f.rs" > "probe/src/kinetic/$f.rs"; done
cp "$src/high_l_gl_native.rs" probe/src/main.rs
cp "$src/high_l_gl_geometry.txt" probe/geometry.txt
cp "$src/high_l_gl_Cargo.lock" probe/Cargo.lock
cat > probe/Cargo.toml <<'TOML'
[package]
name = "root-weight-oracle"
edition = "2021"
version = "0.0.1"
[dependencies]
rayon = "=1.12.0"
[features]
fixed = []
TOML
export RUSTUP_TOOLCHAIN=1.94.1
cd probe
for f in before fixed; do
    rustc --edition 2021 --test -O "src/thermo/$f.rs" -o fd-tests
    ./fd-tests >&2
done
for f in before fixed; do
    opts=()
    if [[ $f == fixed ]]; then opts=(--features fixed); fi
    cargo build --offline --locked --quiet --release "${opts[@]}"
    echo "$f"
    RAYON_NUM_THREADS=1 ./target/release/root-weight-oracle > one
    RAYON_NUM_THREADS=4 ./target/release/root-weight-oracle > four
    cmp one four
    cat four
done
