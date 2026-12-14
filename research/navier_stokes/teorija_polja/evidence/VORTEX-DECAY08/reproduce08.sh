#!/usr/bin/env bash
# Run in a checkout with the adjacent VORTEX-DECAY07 directory.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python balance08.py
for run in '24 108 18 .001 .025' '36 144 30 .001 .025' '48 192 48 .001 .025' '36 144 30 .001 .0125' '18 144 6 0 .025'; do
    set -- $run
    python records08.py "$@" 12
done
python audit08.py
