#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
while ! test -f raw_segment4/N128_dt0.00015.json; do sleep 8; done
python - <<'PY'
import json,shutil
from pathlib import Path
j=json.loads(Path('raw_segment4/N128_dt0.00015.json').read_text()); assert j['accepted']>.0384 and j['reason'] in ('target','stage2 tail','stage3 tail','stage4 tail','endpoint tail')
p=Path('anchors/N128_from_N96_half_t0384.npz');q=Path('anchors/N128_from_N96_half_t0384_dtHalf.npz');shutil.copyfile(p,q);m=json.loads(p.with_suffix('.json').read_text());m.update(dt=.000075,source='Exact byte copy of N128 padded N96 half t=.0384 anchor; max step halved');q.with_suffix('.json').write_text(json.dumps(m,indent=2))
PY
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python evolve_raw.py --n 128 --dt .000075 --T .065 --out raw_segment4 --resume anchors/N128_from_N96_half_t0384_dtHalf.npz > n128rawhalf.log 2>&1
