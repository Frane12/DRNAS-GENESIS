#!/usr/bin/env bash
# Regenerate in a fresh directory, preserving original data and failed tests.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$(dirname "$0")"
work=$(mktemp -d)
echo "Replay directory $work"
python build_replay.py "$work"
"$work/audit" 96 1 "$work/seed.bin" > "$work/seed_96_1.csv"
for n in 96 128 160; do
    for sub in 1 2; do
        echo "N=$n sub=$sub"
        "$work/audit" "$n" "$sub" - > "$work/tg_${n}_${sub}.csv"
    done
done
python - "$work" <<'PY'
import numpy as np
from pathlib import Path
import sys
for file in sorted(Path('data').glob('*.csv')):
    a = np.genfromtxt(file, delimiter=',',skip_header=1)
    b = np.genfromtxt(Path(sys.argv[1])/file.name, delimiter=',',skip_header=1)
    print(file.name, 'max absolute change', np.nanmax(abs(a-b)))
PY
python core_check.py
python audit.py
