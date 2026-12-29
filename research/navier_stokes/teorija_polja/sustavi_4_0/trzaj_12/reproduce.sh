#!/bin/sh
# Usage: sh reproduce.sh /absolute/path/to/empty/workdir /path/to/64x3.zip
set -eu
src=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
mkdir -p "$1"
work=$(CDPATH= cd -- "$1" && pwd)
if [ -n "$(ls -A "$work")" ]; then echo "Use an empty working directory" >&2; exit 1;fi
cp "$2" "$work/original.zip"
export OMP_NUM_THREADS=3 OMP_WAIT_POLICY=PASSIVE OPENBLAS_NUM_THREADS=1
cd "$work"
python3 -B "$src/prepare.py" .
sh "$src/build.sh" replay heat jet refine material
mkdir main half
./replay 5579 1 main
./replay 456 2 half
export OMP_NUM_THREADS=1
./jet native 5579
./jet main 5579
./jet half 456
./material main
./material half

./heat main 71
./heat half 71
python3 -B "$src/focus.py" .
python3 -B "$src/tangent.py" .
python3 -B "$src/tail_tangent.py" .
python3 -B "$src/ledger.py" .
python3 -B "$src/material.py" .
python3 -B "$src/publish.py" .
python3 -B "$src/verify.py"
python3 -B "$src/figure.py"
