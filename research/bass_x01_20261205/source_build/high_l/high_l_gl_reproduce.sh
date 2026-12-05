#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 2 ]]; then echo "usage: bash high_l_gl_reproduce.sh /path/to/BASS /path/to/baseline_venv/bin/python" >&2; exit 2; fi
repo=$(cd "$1" && pwd -P)
py=$2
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
cp "$src/high_l_gl_kernel.rs" probe/src/main.rs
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
export PYTHONDONTWRITEBYTECODE=1 PYTHONWARNINGS=ignore OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=2
export PYTHONPATH="$repo"
export RUSTUP_TOOLCHAIN=1.94.1
cd probe
rustc --edition 2021 --test -O src/thermo/fixed.rs -o fd-tests
./fd-tests >&2
"$py" - <<'PY' > geometry.txt
import numpy as np
from bianchi.matter.tilted_integrate import Background
b=Background()
for t in (0.,float.fromhex('0x1.9999999999999p-3')):
 print(' '.join(format(v,'.17e') for v in np.r_[b.a(t),b.v(t)]))
PY
cargo run --offline --quiet --release < geometry.txt > old.data
cargo run --offline --quiet --release --features fixed < geometry.txt > new.data
"$py" "$src/high_l_gl_compare.py" .
