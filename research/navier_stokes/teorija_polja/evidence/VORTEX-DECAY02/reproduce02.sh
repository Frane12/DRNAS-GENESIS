#!/usr/bin/env bash
# Run from this directory in the project tree with NumPy 2, SciPy and Matplotlib.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python example02.py
python lattice02.py 96 0.01 2
python lattice02.py 128 0.01 2
python lattice02.py 128 0.005 1.2
python lattice02.py 160 0.01 1.2
python lattice02.py 160 0.005 1.1
python lattice02.py 192 0.005 1.1
python lattice02.py 256 0.005 0.8
python paths02.py lat-128-0.01
for n in 128 160 192 256
do
    python curvature02.py "lat-$n-0.005"
    python paths02.py "lat-$n-0.005"
done
# Rebuild the 96 original reference file if absent. The 128 file is stored in VORTEX-DECAY01.
if [[ ! -f core-original-96-200.json && ! -f ../VORTEX-DECAY01/core-original-96-200.json ]]
then
    python ../VORTEX-DECAY01/core04.py original 96 200
fi
python review02.py
python bursts02.py
for n in 128 160
do
    python volume02.py "lat-$n-0.005" 512
done
python compare02.py
python figure02.py 256
python refine02.py 128
python refine02.py 160
