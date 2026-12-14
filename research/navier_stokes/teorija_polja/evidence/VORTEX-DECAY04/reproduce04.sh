#!/usr/bin/env bash
# Run with bash from this repository. Needs NumPy >= 2.0, SciPy, matplotlib, g++ and several GB of temporary space.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for run in '128 1.2' '192 1.1' '256 0.8'; do
  set -- $run
  python ../VORTEX-DECAY02/lattice02.py "$1" .005 "$2"
done
g++ -std=c++17 -O3 -fPIC -shared interp04.cpp -o interp04.so
python material04.py 128 80 8 192
python material04.py 192 96 10 256
python material04.py 256 128 10 256
python refine04.py
python work04.py 192 96 10
python work04.py 256 128 10
python audit04.py
python figure04.py
