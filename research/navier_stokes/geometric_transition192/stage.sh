#!/usr/bin/env bash
set -euo pipefail
tb="${1:-../transition_bridge}"
geo="${2:-../geometric_transition_control}"
test "$(git hash-object "$tb/adaptive.py")" = 4b94411495dc70bd12fd18aa4a446bf8712f3286
test "$(git hash-object "$geo/adaptive128.patch")" = 953694ffbd643fa32e5beb8f3f43f515c9e5539c
mkdir -p staged
cp "$tb"/{adaptive.py,lifecycle.py,fourier.py} staged/
cp "$geo/geometric_gate.py" staged/
cp stream_b.py run192.py preflight.py test_stream.py staged/
patch --batch --fuzz=0 staged/adaptive.py < "$geo/adaptive128.patch"
