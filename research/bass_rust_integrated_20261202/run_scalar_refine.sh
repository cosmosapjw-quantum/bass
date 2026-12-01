#!/bin/bash
set -u
cd "$HOME/worktrees/bass-rust-integrated-20261202"
Q=research/bass_rust_integrated_20261202/scalar
EX=$HOME/bass_integrated_20261202_target/release/examples/scalar
for k in 0.005 0.015 0.035 0.07 0.14 0.2; do
 for params in '32 0 0 2e-10 0 1' '32 0 0 2e-12 0 1' '64 0 0 2e-10 0 1' '32 1 0.03 2e-10 0 1' '32 2 0.08 2e-10 1 1' '32 2 0.03 2e-10 1 1'; do
  read -r l o s e d i <<< "$params"
  p="$Q/k$k"_L"$l"_O"$o"_S"$s"_E"$e"_D"$d"_I"$i"
  ( "$EX" "$k" "$l" "$o" "$s" "$e" "$d" "$i" > "$p.csv" 2> "$p.log"; echo "$?" > "$p.exit" ) &
 done
 wait
done
