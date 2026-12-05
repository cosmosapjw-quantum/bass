#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 1 ]]; then
    echo "usage: bash replay.sh /path/to/exact/VigilODE/worktree" >&2
    exit 2
fi
src=$(cd -- "$(dirname -- "$0")" && pwd -P)
donor=$(cd -- "$1" && pwd -P)
sha=2b479928d24ef4cff9a3bb325191af7ab9140618
test "$(git -C "$donor" rev-parse HEAD)" = "$sha"
git -C "$donor" diff --quiet HEAD -- Cargo.toml Cargo.lock crates
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
mkdir -p "$work/oracle/src"
ln -s "$donor" "$work/vigilode"
cp -- "$src/Cargo.lock" "$src/Cargo.toml" "$work/oracle"
cp -- "$src/src/main.rs" "$work/oracle/src"
cd -- "$work/oracle"
cargo run --offline --locked --quiet
