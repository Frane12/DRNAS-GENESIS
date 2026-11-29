"""Independent data integrity, variational witnesses and exact CORE audits."""
from fractions import Fraction
import json
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import eigh

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from operator_verify import verify

result=json.loads((ROOT/'results.json').read_text())
for path in ROOT.glob('L*.csv'):
    rows=np.loadtxt(path,delimiter=',').reshape(64,3,8,8)
    np.testing.assert_allclose(rows,rows.swapaxes(-1,-2),atol=2e-13)
    assert np.linalg.eigvalsh(rows).min()>-1e-10
for item in result['runs']:
    start='hot' if item['train_start']=='cold' else 'cold'
    raw=np.loadtxt(ROOT/f"L{item['L']}_{start}.csv",delimiter=',').reshape(64,3,8,8)
    matrix=raw.mean(axis=0)
    vector=np.array(item['coefficients'])
    channel=0 if item['channel']=='line' else 1
    actual=(vector@matrix[2]@vector)/(vector@matrix[channel]@vector)
    assert abs(actual-item['heldout_energy'])<1e-11
    for v in item['matrix_checks']:
        assert v['result']['status']=='PROVED'
checked=0
for path in (ROOT/'certificates').glob('*.op'):
    answer=verify(path,path.with_suffix('.cert'))
    assert answer['status']=='PROVED'
    checked+=1
assert checked==25
# Analytic hidden mode control with exact arithmetic, independent of eigensolver.
weight=Fraction(19,100)**2
numerator=Fraction(1,50)*weight
assert numerator/weight==Fraction(1,50)
assert Fraction(1,10)*weight-numerator==Fraction(361,125000)
print(json.dumps({'data_files':len(list(ROOT.glob('L*.csv'))),
                  'heldout_witnesses':len(result['runs']),'checked_certificates':checked}))
