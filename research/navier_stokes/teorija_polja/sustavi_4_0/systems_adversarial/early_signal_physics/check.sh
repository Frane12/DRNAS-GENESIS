#!/usr/bin/env bash
# Audit stored data only. No calling a solver, stepping or interpolating.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
for mod in histories zones fields geometry tangents compare windows causes stress stress_feedback audit figure view; do
    python "$mod.py"
done
