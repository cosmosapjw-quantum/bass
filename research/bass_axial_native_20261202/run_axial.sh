#!/bin/bash
set -u
cd "$HOME/worktrees/bass-axial-native-20261202"
Q=research/bass_axial_native_20261202
X="$HOME/bass_axial_target_20261202/release/examples/axial"
run(){ tag=$1;shift; "$X" "$@" > "$Q/axial/$tag.csv" 2> "$Q/axial/$tag.log"; echo $? > "$Q/axial/$tag.exit"; }
for s in 0 0.18 -0.18 0.3; do
 for k in 0 0.3 3 30;do
  for n in 512 1024;do (run "s$s"_k"$k"_N"$n"_RK run "$s" "$k" 64 "$n" 0)& done
 done
 wait
done
for s in 0.18 -0.18;do
 for k in 3 30;do
  for n in 128 256 512 1024;do (run "s$s"_k"$k"_N"$n"_PH run "$s" "$k" 64 "$n" 1)& done
  for n in 32 96;do (run "s$s"_k"$k"_G"$n"_N1024 run "$s" "$k" "$n" 1024 0)& done
 done
 wait
done
for k in 3 30 100;do
 for t in 1e-5 1e-7;do
  for m in 0 1;do (run "adaptive_k$k"_tol"$t"_m"$m" adaptive 0.18 "$k" 64 "$t" "$m")&done
 done
 wait
done
for s in 0 0.18 -0.18 0.3;do
 for e in 0.001 0.0001 0.00001;do "$X" separate 48 1024 "$s" "$e" > "$Q/axial/separate_$s"_"$e.json";done
 for k in 0.3 3 30 300;do "$X" gauge 32 512 "$s" "$k" > "$Q/axial/gauge_$s"_"$k.json";done
done
echo "AXIAL_LANES $(find "$Q/axial" -name '*.exit' | wc -l)"
