#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for run in '24 .006 48 .03' '32 .003 48 .015' '32 .003 72 .015' '32 .0015 72 .015' '42 .003 72 .015' '42 .003 96 .015' '42 .003 72 .015 -1' '42 .003 96 .015 -1'
do
    set -- $run
    python atom10.py "$@"
done
python audit10.py
python cross10.py 32 72 .0015
python cross10.py 42 72 .003
python cross10.py 42 96 .0015
python report10.py
python high10.py
