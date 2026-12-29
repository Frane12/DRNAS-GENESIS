#!/usr/bin/env bash
# Default is a quick check. Use "all" for the larger grids.
set -euo pipefail
cd "$(dirname "$0")"
case "${1:-quick}" in quick|all) ;; *) echo "Use quick or all" >&2; exit 2;; esac
out=$(mktemp -d)
echo "Output $out"
if [ -r jni/pocketfft_hdronly.h ]; then
  cp jni/pocketfft_hdronly.h "$out"/
else
  curl -fsSL "https://raw.githubusercontent.com/mreineck/pocketfft/2b80f5e8f323e5c5f5aa8f4f579265d9c364728d/pocketfft_hdronly.h" -o "$out/pocketfft_hdronly.h"
fi
(cd "$out"; echo "c24d4e4ad1bc3a4b58fe658b90f3675588d5cb73787fb728e439fa1135c1fe5d  pocketfft_hdronly.h" | sha256sum -c -)
g++ -std=c++17 -O3 -pthread -I"$out" tests/run.cpp -o "$out/run"
trial(){
  dir=$out/$1
  mkdir "$dir"
  "$out/run" "$dir" "$2" "$3" "$4" "$5" "$6"
  (cd "$dir"; sha256sum * > ../index; mv ../index SHA256SUMS; zip -q -1 "$dir.zip" *)
  python3 audit.py "$dir.zip" > "$dir.zip.audit.json"
}
trial control_2 32 2 0.0062155922571479304 2 .12
trial control_3 32 3 0.0062155922571479304 2 .12
trial control_5 32 5 .004 2 .12
trial shear_32_1 32 0 .004 1 4
if [ "${1:-quick}" = all ]; then
  for n in 48 64; do
    for d in 1 2; do trial shear_${n}_$d "$n" 0 .004 "$d" 4; done
  done
  trial shear_96_1 96 0 .004 1 4
fi
python3 compare.py "$out" "${1:-quick}"
echo "Verified $out"
