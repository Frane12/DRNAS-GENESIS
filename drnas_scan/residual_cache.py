"""Rebuild or verify the outward degree-by-degree bounds at 1/7."""
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from picard import build, residual
from curl import audit
from slabs import make

HERE = Path(__file__).resolve().parent
DIGEST = 'e02ac0c20af0fa8fa6acd2d431e0f39ab65b06e15fc7882d98a5b31ec4590eb8'
N, T = 24, 20

def read_bounds():
    raw = (HERE / 'residual_7.txt').read_bytes()
    if hashlib.sha256(raw).hexdigest() != DIGEST:
        raise ValueError('Residual table does not match the verified version')
    rows = [list(map(int, line.split())) for line in raw.splitlines()]
    assert len(rows) == N*T and all(len(r) == 5 and min(r) > 0 for r in rows)
    return rows

def rebuild():
    v = build()
    data = dict(v)
    for d in range(6,11):
        data[d] = residual(v,d)
        print('degree',d,'terms',2*len(data[d]),flush=True)
    audit(data)
    with TemporaryDirectory() as work:
        path = Path(work) / 'full.jsonl'
        make(data,N,T,path)
        with path.open() as f:
            next(f)
            rows = [json.loads(line)[1] for line in f]
        assert [[r[str(d)] for d in range(6,11)] for r in rows] == read_bounds()
    print('PASS: all 2400 residual bounds matched exactly')

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    rebuild()
