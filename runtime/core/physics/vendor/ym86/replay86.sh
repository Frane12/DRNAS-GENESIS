#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c inputs86.sha256
python vacuum86.py
python gap_shift86.py
python make_catalog86.py
python cert84.py
sha256sum -c results86.sha256
