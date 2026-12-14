#!/usr/bin/env bash
# From the repository checkout, run bash reproduce07.sh inside this directory.
# Optional --reuse-old reuses previously generated NS03 inputs in this directory.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if [[ "${1:-}" != --reuse-old ]]; then
    for run in '192 1.1' '256 0.8'; do
        set -- $run
        python ../VORTEX-DECAY02/lattice02.py "$1" .005 "$2"
        python ../VORTEX-DECAY05/signed05.py "$1" 1
    done
fi
for run in '36 96 18 0.01 0.025' '48 120 24 0.01 0.025' '60 144 36 0.01 0.025' '48 120 24 0.01 0.0125' '36 144 6 0 0.025' '48 120 24 0.1 0.025' '60 144 36 0.1 0.025' '72 144 72 0.1 0.025' '84 150 90 0.1 0.025'; do
    set -- $run
    python flow07.py "$@" 9
done
for run in '48 120 24' '60 144 36'; do
    set -- $run
    for tag in no1 no6; do
        python flow07.py "$@" .01 .025 9 "$tag"
    done
done
python flow07.py 48 120 24 .01 .025 9 strain
for run in '48 120 24 .025' '48 120 24 .0125' '60 144 36 .025'; do
    set -- $run
    python flux07.py "$@"
done
python flux07.py
python shear07.py
python profile07.py
python audit07.py
python figure07.py
