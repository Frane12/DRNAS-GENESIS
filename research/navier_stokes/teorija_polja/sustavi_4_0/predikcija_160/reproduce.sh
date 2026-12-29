#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export WORK=${WORK:-$(mktemp -d)}
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p "$WORK"
echo "WORK=$WORK"
download() {
    if [ ! -f "$WORK/$1" ]; then
        curl -fLsS --retry 2 -o "$WORK/$1.part" "$2"
        mv "$WORK/$1.part" "$WORK/$1"
    fi
}
case "${1:-check}" in
  check) python3 check.py ;;
  phase)
    python3 quartets.py
    python3 certificate.py ;;
  fields)
    download mix.zip "$(python3 -c 'from flow import ASSET;print(ASSET["url"])')"
    python3 flow.py
    python3 reconstruct.py
    python3 feedback.py 573,44,180,0 574,44,180,0 1,52,216,0 375,52,216,0 1980,52,216,0 573,52,264,1 574,52,264,1
    python3 mac.py ;;
  predictor)
    for job in "52 2 160" "64 2 196" "80 2 250" "80 4 250" "96 4 300" "112 1 338" "120 1 364" "112 2 338"; do
        python3 continuation.py $job
    done
    python3 continuation.py
    python3 defect.py 64 196 264
    python3 defect.py 80 250 324
    python3 certificate.py ;;
  validate)
    g++ -std=c++17 -fPIC -shared -fopenmp -O3 -march=native -ffp-contract=off -fno-fast-math transform.cpp -o "$WORK/dft.so"
    python3 validate.py
    python3 enclosure.py ;;
  passage)
    url=https://github.com/Frane12/DRNAS-GENESIS/releases/download/drnas-accepted-first-doubling-52281715495
    for lane in N320-primary N320-half N352-spatial; do
        download "$lane.zip" "$url/refined-first-doubling-$lane.zip"
    done
    python3 passage.py
    python3 donors.py ;;
  all)
    for job in phase fields predictor validate passage check; do ./reproduce.sh "$job"; done ;;
  *) echo "check | phase | fields | predictor | validate | passage | all" >&2; exit 2 ;;
esac
