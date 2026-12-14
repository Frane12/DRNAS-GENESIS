#!/usr/bin/env bash
# Run with bash. Requires Python >=3.11, NumPy >=2.0, SciPy, SymPy, matplotlib.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python gauss06.py
for base in '192 1.1' '256 0.8';do
  set -- $base
  n=$1
  python ../VORTEX-DECAY02/lattice02.py "$n" .005 "$2"
  python ../VORTEX-DECAY05/signed05.py "$n" 1
  for run in '90 1' '100 1' '115 1' '100 -1'; do
    set -- $run
    python restart06.py "$n" "$1" "$2" 1
    if [[ "$n" == 192 ]]; then
      python restart06.py "$n" "$1" "$2" 2
    fi
  done
  python balance06.py "$n" 192
done
python balance06.py 256 256
python audit06.py
python figure06.py
