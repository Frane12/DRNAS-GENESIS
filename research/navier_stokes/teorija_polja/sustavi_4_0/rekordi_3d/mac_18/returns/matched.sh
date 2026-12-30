#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
w=$(realpath "$1")
p="$w/DRNAS_Codex_globalni_mehanizam_po_klasama"
(cd "$p" && sha256sum --quiet -c SHA256SUMS.txt)
r="$w/returns"
g++ -O3 -std=c++17 -I"$p/audit_drnas_work" matched.cpp -l:libfftw3.so.3 -o "$r/matched"
pids=()
for spec in '64 1 .0125' '96 1 .0125' '96 2 .00625' '128 1 .0125';do
    read -r n d dt <<< "$spec"
    "$r/matched" "$n" "$dt" "$r/m${n}_$d.bin" > "$r/m${n}_$d.csv" &
    pids+=("$!")
done
for pid in "${pids[@]}";do wait "$pid";done
