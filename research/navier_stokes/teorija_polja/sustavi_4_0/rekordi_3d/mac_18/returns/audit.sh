#!/usr/bin/env bash
# Linux, Python 3.11+, NumPy 2, SciPy, pandas, SymPy, matplotlib, g++, FFTW3.
set -euo pipefail
mkdir -p "${1:?pass an external scratch directory}"
w=$(realpath "$1")
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
r="$w/returns"
mkdir -p "$r/base" "$r/half" data
get(){
    if [[ ! -f "$w/$1" ]]; then curl -fLsS "$2" -o "$w/$1"; fi
    echo "$3  $w/$1" | sha256sum -c -
}
src=https://github.com/Frane12/DRNAS-GENESIS/releases/download
get base.zip "$src/zadotsona/DRNAS-1798571103928-64x3-1798571120199.zip" ac2dc60510f8eca34eb1a2806e9d4040d508f79759e14af1354add263b28d273
get mehanizam.zip "$src/zadt/DRNAS_Codex_globalni_mehanizam_po_klasama.zip" 13f24dd63c50bc1ad28cab053490f9a479b7235c9cfd3bfea428776c428bd7da
get full96.zip "$src/zadotsona/DRNAS-1798654265967-96x3-1798654315241.zip" 016041913ac6183536484d943d64e68501174004ad27b2c6fc72817dd4d15385
if [[ ! -f "$w/half.zip" ]];then
    python3 ../../../../../mobile_archives/DRNAS-1798567840679-64x3-1798567886865/restore.py "$w/half.zip"
fi
echo "2ee753f1512e7bfc9fef5f715b98cc0abad7e8d3246e027875c8c456c68f73a0  $w/half.zip" | sha256sum -c -
unzip -oq "$w/mehanizam.zip" -d "$w"
pkg="$w/DRNAS_Codex_globalni_mehanizam_po_klasama"
(cd "$pkg" && sha256sum --quiet -c SHA256SUMS.txt)
if [[ ${2:-} != --check ]];then
    get returns/pocketfft_hdronly.h https://raw.githubusercontent.com/mreineck/pocketfft/2b80f5e8f323e5c5f5aa8f4f579265d9c364728d/pocketfft_hdronly.h c24d4e4ad1bc3a4b58fe658b90f3675588d5cb73787fb728e439fa1135c1fe5d
    for tag in base half full96;do python3 ../verify_transit.py "$w/$tag.zip" > "$r/$tag-transit.json";done
    for tag in base half;do python3 ../mobile64/replay.py "$w/$tag.zip" "$r/$tag";done
    for x in compare initial_exact audit diagnostics;do
        python3 "$pkg/audit_drnas_work/$x.py" > "$r/$x.log"
    done
    g++ -O3 "$pkg/audit_drnas_work/replay.cpp" -l:libfftw3.so.3 -o "$r/mac"
    "$r/mac" 96 .0125 5.2 > "$r/new96.csv"
    g++ -std=c++17 -O3 -pthread -I"$r" series.cpp -o "$r/series"
    python3 run_panel.py "$r"
    python3 pressure.py "$r" --overwrite
    python3 refine.py "$r"
    bash matched.sh "$w"
fi
python3 reference.py "$w"
python3 exact.py
python3 summarize.py "$r"
python3 check_matched.py "$w"
python3 figure.py
python3 verify.py
