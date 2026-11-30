"""Numerical regression only; this cannot issue an NHC proof certificate."""
import hashlib
import json
from pathlib import Path
import numpy as np
from rotation import run

root = Path(__file__).resolve().parent
expected = {
    'rotation.py': 'b96a076aebc2f496be59dea7d794340e0925065d2174eb30eda4eb991ac3fac9',
    'operator_model.py': '406166a6861452655ac4b66f3a1bfa0b907a11d0816751ded8adeaa72d15cc8b',
}
for name, sha in expected.items():
    assert hashlib.sha256((root/name).read_bytes()).hexdigest() == sha, name
rows = []
for case in ('witness', 'minuswitness'):
    for shell in (6, 9):
        a, b = [run(case, shell, dt) for dt in (.025, .0125)]
        for r in (a, b):
            assert np.isfinite([r['g0'], r['g1'], r['residual'], r['amplitude'], *r['terms']]).all()
            assert abs(r['residual']) < 6e-5
            assert r['terms'][1] >= 0
        assert abs(b['residual']) < .35*abs(a['residual'])
        assert abs(a['g1']-b['g1']) < 1e-6
        assert abs(a['amplitude']-b['amplitude']) < 1e-6
        rows.extend([a, b])
print(json.dumps({'status':'NUMERICAL_RESEARCH_ONLY','physical_validation':False,
                  'verified_claims':[], 'rows':rows}, indent=2))
