#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
sha256sum -c inputs85.sha256
python vacuum85.py
python make_catalog85.py
python cert84.py
sha256sum -c results85.sha256
