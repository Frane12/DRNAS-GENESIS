#!/usr/bin/env bash
# Run in a checkout with the adjacent VORTEX-DECAY07 directory.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python block09.py
for run in '36 144 30 .000375 .025' '48 192 48 .000375 .025' '36 144 30 .000375 .0125' '36 144 30 .0015 .025' '36 144 30 .00075 .025'; do
    set -- $run
    python physical09.py "$@" 9
done
python audit09.py
