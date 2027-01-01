#!/bin/sh
set -eu
g++ -O3 -std=c++17 -fopenmp -fsanitize=signed-integer-overflow -fno-sanitize-recover=all gram.cpp -o "${1:-gram}"
