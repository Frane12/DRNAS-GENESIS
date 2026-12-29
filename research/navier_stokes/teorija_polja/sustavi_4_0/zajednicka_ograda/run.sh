#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p out
export FFT_WORKERS=2 OPENBLAS_NUM_THREADS=1
python work/test.py shear 32 .02 4 .004
python work/test.py shear 32 .01 4 .004
python work/test.py shear 48 .02 4 .004
python work/test.py shear 48 .01 4 .004
python work/test.py shear 64 .02 4 .004
python work/test.py shear 32 .05 24 .025
python work/test.py witness 32 .01 1.5 .0625
python work/test.py witness 48 .005 1.5 .0625
python work/test.py witness 32 .05 24 .0625
python work/test.py witness 32 .025 24 .0625
python work/test.py witness 48 .05 24 .0625
python work/test.py mix 32 .005 .4 .004
python work/test.py lateTG 48 .03 3.84 .002
python work/test.py lateTG 64 .015 3.84 .002
python work/audit.py
