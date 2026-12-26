#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
while ! test -f segment2/N96_dt5e-05.json; do sleep 3; done
python - <<'PY'
import json,shutil
from pathlib import Path
p=Path('segment2/N96_dt5e-05.npz');j=json.loads(p.with_suffix('.json').read_text())
if j['reason']!='target': raise SystemExit('N96 already stopped at tail gate; do not extend')
for dt,label in [(0.0002,'primary'),(0.0001,'half')]:
 q=Path('anchors')/f'N96_t024_{label}.npz';shutil.copyfile(p,q);m=dict(j,dt=dt,source='Exact byte copy of N96 segment2 accepted checkpoint, adaptive max dt changed for controlled paired continuation');q.with_suffix('.json').write_text(json.dumps(m,indent=2))
PY
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python evolve_adaptive.py --n 96 --dt .0002 --T .060 --out segment3 --resume anchors/N96_t024_primary.npz > n96seg3.log 2>&1 & p=$!
python evolve_adaptive.py --n 96 --dt .0001 --T .060 --out segment3 --resume anchors/N96_t024_half.npz > n96half3.log 2>&1 & q=$!
wait $p; wait $q
