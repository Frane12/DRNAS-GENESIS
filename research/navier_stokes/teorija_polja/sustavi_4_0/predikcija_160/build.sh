#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 -B figures.py
build_dir=$(mktemp -d .latex-XXXXXX)
trap 'rm -rf -- "$build_dir"' EXIT
for pass in 1 2; do
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory="$build_dir" predikcija.tex >"$build_dir/build.txt" || { tail -30 "$build_dir/build.txt"; exit 1; }
done
if grep -E 'Overfull|^!|undefined references' "$build_dir/predikcija.log"; then exit 1; fi
cp "$build_dir/predikcija.pdf" predikcija.pdf
