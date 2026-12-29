#!/bin/sh
set -eu
src=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
for file in "$@"
do
    g++ -std=c++17 -O3 -march=native -ffp-contract=fast -fopenmp "$src/$file.cpp" -o "$file" -l:libfftw3_omp.so.3 -l:libfftw3.so.3
done
