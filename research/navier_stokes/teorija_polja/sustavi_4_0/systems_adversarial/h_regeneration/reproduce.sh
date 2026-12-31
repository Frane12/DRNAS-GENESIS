#!/usr/bin/env bash
# Full reproduction in a scratch directory. The checked-in records are never overwritten.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
if [[ ${1:-check} == check ]]; then
    python check.py
    exit 0
fi
[[ "$1" == full ]] || { echo 'Usage: bash reproduce.sh [check|full]' >&2; exit 2; }
work=$(mktemp -d)
echo "Reproduction folder $work"
cp *.py *.cpp nu.json quadrature_fail.json "$work"
cd "$work"
mkdir data fields
scratch=$work/fields
g++ -std=c++17 -O3 -march=native mac.cpp -l:libfftw3.so.3 -o "$scratch/mac"
wait_jobs () {
    local status=0
    for pid in "$@"; do wait "$pid" || status=1; done
    return "$status"
}
batch () {
    local file=$1
    shift
    local ids=()
    for i in "$@"; do
        python "$file" "$scratch" "$i" &
        ids+=("$!")
    done
    wait_jobs "${ids[@]}"
}
ids=()
for spec in '96 .0125 base' '96 .00625 half' '64 .0125 base'; do
    read -r n dt tag <<<"$spec"
    "$scratch/mac" "$n" .004 "$dt" 9 4 ref 0 - > "data/ref_${n}_$tag.csv" &
    ids+=("$!")
done
wait_jobs "${ids[@]}"
python cases.py "$scratch"
batch more.py 0 1 2 3
batch runs.py 0 1 2
batch runs.py 3 4 5
python search.py
python search.py .85
python invariant.py
batch spectral.py 0 1 2
batch spectral.py 3 4 5 6
batch fresh.py 3 4 5 6
python order.py "$scratch" .025
python order.py "$scratch" .0125
batch spectral.py 7 9
# Keep the raw failed dt=.025 trials and their stderr. Roundoff changes the onset.
for i in 8 10; do
    if ! python spectral.py "$scratch" "$i" 2>"deep_$i.log"; then
        grep -q 'isfinite(out)' "deep_$i.log" || exit 1
        echo "Deep $i overflow retained"
    fi
done
batch spectral.py 11 12 13
batch spectral.py 14 15
python blocks.py
python check.py --write
python figure.py
echo "Recomputed files in $work"
