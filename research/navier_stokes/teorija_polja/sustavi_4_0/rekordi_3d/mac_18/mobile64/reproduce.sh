#!/usr/bin/env bash
# Run from this directory. The optional second argument is a folder of CPU full ZIPs.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
here=$(cd "$(dirname "$0")" && pwd)
name=DRNAS-1798567840679-64x3-1798567886865
archive="$here/../../../../../mobile_archives/$name"
dest=${1:-"$here/run"}
mkdir -p "$dest"
zip="$dest/$name.zip"
python3 "$archive/restore.py" "$zip"
python3 "$here/../verify_transit.py" "$zip" > "$dest/verify_transit.json"
python3 "$here/../local_bound.py" "$zip" > "$dest/local_bound.json"
python3 "$here/measure.py" "$zip" > "$dest/measure.json"
python3 "$here/forecast.py" "$zip" > "$dest/forecast.json"
files=("$zip")
if [[ -n "${2:-}" ]];then
    for id in 32_1 64_1 64_2 96_1;do
        cpu="$2/mac_${id}_0_6.zip"
        files+=("$cpu")
        if [[ "$id" != 32_1 ]]; then
            python3 "$here/../compare_transit.py" "$zip" "$cpu" > "$dest/compare_$id.json"
        fi
    done
    python3 "$here/measure.py" "$zip" "$2/mac_64_2_0_6.zip" > "$dest/match.json"
    python3 "$here/forecast.py" "$2/mac_64_2_0_6.zip" > "$dest/forecast_cpu.json"
fi
python3 "$here/memory.py" "${files[@]}" > "$dest/memory.json"
python3 "$here/replay.py" "$zip" "$dest"
python3 "$here/check.py" "$dest"
python3 "$here/figure.py" "$zip" "$dest"

