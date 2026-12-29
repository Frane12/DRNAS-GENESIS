#!/usr/bin/env bash
# Full reanalysis of the two mobile archives. Optional CPU control directory in $2.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
here=$(cd "$(dirname "$0")" && pwd)
base=$here/..
mobile=$base/mobile64
dest=${1:-"$here/run"}
mkdir -p "$dest"
name=DRNAS-1798571103928-64x3-1798571120199.zip
other=DRNAS-1798567840679-64x3-1798567886865
zip=$dest/$name
old=$dest/$other.zip
digest=ac2dc60510f8eca34eb1a2806e9d4040d508f79759e14af1354add263b28d273
if [[ ! -f "$zip" ]]; then
    tmp=$(mktemp "$dest/.archive.XXXXXX")
    trap 'rm -f -- "$tmp"' EXIT
    curl -fsSL --retry 2 -o "$tmp" "https://github.com/Frane12/DRNAS-GENESIS/releases/download/zadotsona/$name"
    echo "$digest  $tmp" | sha256sum --check
    mv "$tmp" "$zip"
fi
echo "$digest  $zip" | sha256sum --check
python3 "$here/../../../../../mobile_archives/$other/restore.py" "$old"
forecast_longer() {
    PYTHONPATH="$mobile" python3 -c 'from forecast import forecast_events
import sys,json
print(json.dumps(forecast_events(sys.argv[1],0.02),indent=2,allow_nan=False))' "$1"
}
python3 "$here/donors.py" "$old" > "$dest/half_donors.json" &
half_pid=$!
python3 "$here/donors.py" "$zip" > "$dest/donors.json" &
full_pid=$!
python3 "$mobile/replay.py" "$zip" "$dest" &
replay_pid=$!
python3 "$base/verify_transit.py" "$zip" > "$dest/verify_transit.json"
python3 "$base/local_bound.py" "$zip" > "$dest/local_bound.json"
python3 "$mobile/measure.py" "$zip" > "$dest/measure.json"
python3 "$mobile/memory.py" "$zip" "$old" > "$dest/memory.json"
python3 "$base/compare_transit.py" "$zip" "$old" > "$dest/mobile_steps.json"
python3 "$mobile/forecast.py" "$zip" > "$dest/forecast_original.json"
forecast_longer "$zip" > "$dest/forecast_02.json"
forecast_longer "$old" > "$dest/half_forecast_02.json"
python3 "$here/align.py" "$zip" "$old" "$dest" > "$dest/align.json"
python3 "$here/transfer.py" "$zip" "$dest/forecast_02.json" > "$dest/transfer.json" &
work_pid=$!
python3 "$here/transfer.py" "$old" "$dest/half_forecast_02.json" > "$dest/half_transfer.json" &
half_work_pid=$!
wait "$full_pid"
wait "$half_pid"
wait "$replay_pid"
wait "$work_pid"
wait "$half_work_pid"
python3 "$here/floor.py" "$zip" "$old" "$dest" > "$dest/floor.json"
python3 "$here/sign_test.py" > "$dest/sign_test.json"
args=()
if [[ -n "${2:-}" ]];then
    cpu=$2/mac_64_1_0_6.zip
    fine=$2/mac_96_1_0_6.zip
    python3 "$base/compare_transit.py" "$zip" "$cpu" > "$dest/compare_cpu.json"
    python3 "$mobile/measure.py" "$zip" "$cpu" > "$dest/match.json"
    forecast_longer "$fine" > "$dest/cpu96_forecast.json"
    python3 "$here/grid.py" "$zip" "$fine" "$dest" > "$dest/grid.json"
    args+=(--cpu)
fi
python3 "$here/check.py" "$dest" "${args[@]}"
python3 "$here/figure.py" "$dest"
