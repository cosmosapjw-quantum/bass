#!/bin/bash
# R160 demonstration runs (cloud budget): l_out = 6, hemisphere 4 x 16, 60 radial nodes.
set -e
BIN=/home/claude/bass/_rustcore/target/release/examples/perturbed_sky
ION=/home/claude/work/r160/camb_xe_tb.txt
COMMON="--ionization $ION --lmax 6 --remainder-lmax 4 --ray-lmax 8 --bg-lmax 16 --z-ini 1e5 --k-min 1e-5 --k-lin 1e-3 --k-max 0.008 --n-log 24 --dk 2e-4 --n-mu 8 --n-phi 16 --band 2 --flrw-k-max 0.03 --flrw-dk 5e-5 --flrw-n-log 60 --n-s 1.0"
$BIN --out v9_flrw_3d --family FLRW --control none $COMMON > v9.log 2>&1
$BIN --out bianchi_I --family I --shear "0.6 -0.3 -0.3 0 0 0" $COMMON > bI.log 2>&1
$BIN --out bianchi_VIIh --family VIIh:0.25 --scale 3e-5 --shear "0 0.3 -0.3 0 0 0" $COMMON > bVIIh.log 2>&1
$BIN --out bianchi_IX --family IX --scale 3e-5 --shear "0.4 -0.1 -0.3 0 0 0" $COMMON > bIX.log 2>&1
echo done > ALL_DONE
