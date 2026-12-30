#!/usr/bin/env bash
# Full reference runs take several minutes. --check reuses existing FP64 trajectories.
set -euo pipefail
mkdir -p "${1:?pass scratch directory}"
work=$(cd "$1" && pwd)
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
verify() { printf '%s  %s\n' "$1" "$2" | sha256sum -c -; }
download() {
    if [[ ! -f "$work/$1" ]]; then
        curl -fLsS "$2" -o "$work/$1.partial"
        verify "$3" "$work/$1.partial"
        mv "$work/$1.partial" "$work/$1"
    fi
    verify "$3" "$work/$1"
}
download ecj.jar https://repo.maven.apache.org/maven2/org/eclipse/jdt/ecj/3.38.0/ecj-3.38.0.jar \
    97c566b120009c203a2fc8b291f4a9adbc171cf1ccb70f06f6b4e1828c00ce8e
download base.zip https://github.com/Frane12/DRNAS-GENESIS/releases/download/zadotsona/DRNAS-1798571103928-64x3-1798571120199.zip \
    ac2dc60510f8eca34eb1a2806e9d4040d508f79759e14af1354add263b28d273
if [[ ! -f "$work/half.zip" ]]; then
    python3 ../../../../../mobile_archives/DRNAS-1798567840679-64x3-1798567886865/restore.py "$work/half.zip"
fi
verify 2ee753f1512e7bfc9fef5f715b98cc0abad7e8d3246e027875c8c456c68f73a0 "$work/half.zip"
if [[ ${2:-} != --check ]]; then
    for x in base half; do
        python3 replay.py "$work/$x.zip" "$work/results/$x"
    done
    for phase in 7 8; do
        file=../samples/mac_32_2_0_$phase.zip
        python3 replay.py "$file" "$work/results/phase$phase"
        for k in 2 4; do
            python3 replay.py "$file" "$work/results/phase${phase}_$k" --divide "$k"
        done
    done
    python3 campaign.py
fi
python3 audit.py "$work"
python3 bounds_check.py "$work"
python3 examples.py "$work"
