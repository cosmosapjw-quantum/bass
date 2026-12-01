#!/bin/bash
# Small-anisotropy smoke runs (tiny grids): every family path executes end to end.
BIN=/home/claude/bass/_rustcore/target/release/examples/perturbed_sky
ION=/home/claude/work/r160/camb_xe_tb.txt
COMMON="--ionization $ION --lmax 4 --remainder-lmax 4 --ray-lmax 8 --bg-lmax 12 --z-ini 1e5 --k-min 1e-5 --k-lin 1e-3 --k-max 0.003 --n-log 10 --dk 5e-4 --n-mu 4 --n-phi 8 --band 2 --flrw-k-max 0.01 --flrw-dk 1e-4 --flrw-n-log 40 --n-s 1.0"
for amp in 1e-3 2e-3; do
  $BIN --out smoke_I_$amp --family I --shear "$(python3 -c "a=$amp; print(2*a, -a, -a, 0, 0, 0)")" $COMMON > smoke_I_$amp.log 2>&1
done
$BIN --out smoke_VIIh --family VIIh:0.25 --scale 3e-6 --shear "0 1e-3 -1e-3 0 0 0" $COMMON > smoke_VIIh.log 2>&1
$BIN --out smoke_IX --family IX --scale 3e-6 --shear "1e-3 -2e-4 -8e-4 0 0 0" $COMMON > smoke_IX.log 2>&1
$BIN --out smoke_I_boost --family I --shear "2e-3 -1e-3 -1e-3 0 0 0" --boost "0 0 1.23e-3" $COMMON > smoke_I_boost.log 2>&1
$BIN --out smoke_VIIh_badshear --family VIIh:0.25 --scale 3e-6 --shear "1e-3 0 -1e-3 0 0 0" $COMMON > smoke_VIIh_badshear.log 2>&1
echo done > SMOKE_DONE
