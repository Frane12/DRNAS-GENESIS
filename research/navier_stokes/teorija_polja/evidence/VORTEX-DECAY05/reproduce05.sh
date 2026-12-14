#!/usr/bin/env bash
# NumPy >=2, SciPy, matplotlib. Several GB of working space. Run via bash.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for run in '128 1.2 1 2' '192 1.1 1 2' '256 0.8 2 4'; do
  set -- $run
  python ../VORTEX-DECAY02/lattice02.py "$1" .005 "$2"
  python signed05.py "$1" 1
  python moving05.py "$1" "$3" 0.9
  python align05.py "$1" "$4" 0.9
done
python edge05.py
python dense05.py 384
python dense05.py 512
python audit05.py
python series05.py
python figure05.py
