#!/usr/bin/env bash
# Run in VORTEX-DECAY03 within project tree, with Python 3, NumPy 2, SciPy, Matplotlib.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 128 160 192 256
do
    t=1.1
    if [[ $n == 128 ]]; then t=1.2; fi
    if [[ $n == 256 ]]; then t=0.8; fi
    python ../VORTEX-DECAY02/lattice02.py "$n" .005 "$t"
    step=1
    if (( n >= 192 )); then step=2; fi
    python volume03.py "$n" "$step"
    if (( n >= 192 )); then
        python layers03.py "$n"
        python dense03.py "$n" 256 .26 .4 .5 .6 .64 .68 .72 .8
    fi
done
python dense03.py 256 384 .26 .4 .5 .6 .64 .68 .72 .8
for a in 0 .06 .24 .48
do
    python contrast03.py 128 "$a" .01
    python contrast03.py 160 "$a" .005
done
for a in .24 .48
do
    python contrast03.py 192 "$a" .005
done
python review03v.py
python figure03v.py
python checks03.py
