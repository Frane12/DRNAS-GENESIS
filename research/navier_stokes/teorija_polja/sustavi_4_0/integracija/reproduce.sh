#!/usr/bin/env bash
# From the integrated checkout. Keep regenerated fields outside the repository.
set -euo pipefail
cd "$(dirname "$0")"
base=$PWD
root=$(git rev-parse --show-toplevel)
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
scratch=${WORK:-$(mktemp -d "$root/../sys40-XXXXXXXX")}
mkdir -p "$scratch"
scratch=$(realpath "$scratch")
printf 'WORK=%s\n' "$scratch"
if [[ ${1:-check} == check ]]; then
    work=$(mktemp -d "$scratch/input-XXXXXXXX")
    unzip -q ../DRNAS_Provjere_sustava.zip -d "$work"
    (cd "$work"
     python3 DRNAS_fazni_test.py
     python3 fft_test.py
     python3 pohrana.py) >"$work/current.txt"
    diff -u "$work/rezultati.txt" "$work/current.txt"
    python3 check_saved.py
    python3 replay.py --check
    python3 certify.py --check
elif [[ $1 == fields ]]; then
    release=https://github.com/Frane12/DRNAS-GENESIS/releases/download/drnas-accepted-first-doubling-52281715495
    for lane in N320-primary N320-half N352-spatial; do
        if [[ ! -f $scratch/$lane.zip ]]; then
            curl -fsSL --retry 2 -o "$scratch/$lane.part" "$release/refined-first-doubling-$lane.zip"
            mv "$scratch/$lane.part" "$scratch/$lane.zip"
        fi
    done
    python3 transition.py "$scratch"
    python3 sections.py "$scratch"
    python3 compare_audit.py "$scratch"
    python3 donors.py "$scratch"
    python3 verify.py
elif [[ $1 == trajectories ]]; then
    python3 search.py
    python3 exact.py >results/exact.json
    python3 evolve.py --lock
    python3 evolve.py
    python3 convergence.py
    python3 mix.py
    python3 verify.py
elif [[ $1 == pressure ]]; then
    src=$(python3 -c 'from common import CUT;print(CUT/"jerk/return_3d")')
    (cd "$src"; sha256sum -c SHA256SUMS)
    work=$(mktemp -d "$scratch/pressure-XXXXXXXX")
    cd "$work"
    python3 "$src/run.py" pilot 24 120 12 .04 12.8 .08
    python3 "$src/run.py" half 24 120 12 .02 12.8 .04
    python3 "$src/run.py" spatial 32 192 16 .02 12.8 .04
    python3 "$src/controls.py"
    python3 "$src/pressure_check.py"
    python3 "$src/run.py" spatial2 32 192 16 .01 12.8 .04
    python3 "$src/run.py" finer 48 216 24 .01 12.8 .04
    python3 "$base/returns.py" --evolution
    python3 "$base/refine_return.py"
    python3 "$base/returns.py"
elif [[ $1 == campaign ]]; then
    cd "$root"
    python3 drnas.py --ns-research full --seconds 1200 --out "$scratch/campaign"
else
    echo 'check | fields | trajectories | pressure | campaign' >&2
    exit 2
fi
