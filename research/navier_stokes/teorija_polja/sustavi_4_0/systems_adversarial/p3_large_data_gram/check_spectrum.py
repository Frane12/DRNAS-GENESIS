"""Regression tests for the spectral action and a rank-changing model."""
import json
from pathlib import Path
import numpy as np
from spectrum import LEVELS, measure

# Independent example: diagonal synthesis, exactly zero column at t=0.
# Nonzero eigenvalue at the cutoff must be counted, nullspace must be ignored.
rows = []
for t in (0., .5, 1.):
    s = np.array([1., t*1e-4, 0.])
    rows.append(({'F': 1.}, np.diag(s), np.array([2., 3., 5.])))
model = measure(rows, 1., None)['results']['1e-12']
np.testing.assert_allclose(model['local'], (4+9*5/6)/38)
np.testing.assert_allclose(model['tail'][2], 9*5/6/38)
np.testing.assert_allclose(model['tail'][3], 0.)
for e, observed in zip(LEVELS, model['loss']):
    exact = 4*e/(1+e)+9*(4*e/(2.5e-9+e)+e/(1e-8+e))/6
    np.testing.assert_allclose(observed, exact/38)

base = Path(__file__).parent
data = json.loads((base/'spectrum.json').read_text())
ref = json.loads((base/'windows.json').read_text())
assert len(data['runs']) == len(ref) == 3
np.testing.assert_allclose(data['levels'], LEVELS, atol=0)
for run, old in zip(data['runs'], ref):
    assert run['grid'] == old['grid']
    np.testing.assert_allclose(run['total'], old['action'], rtol=1e-11)
    a, b = [run['results'][tol] for tol in ('1e-10','1e-12')]
    for key in ('local','tail','loss'):
        np.testing.assert_allclose(a[key], b[key], atol=1e-6)
    p, d = (np.array(a[k]) for k in ('tail','loss'))
    assert 0 < a['local'] <= 1
    for v in (p, d):
        assert np.all(np.diff(v) <= 0) and 0 <= v[-1] <= v[0] <= a['local']
    assert np.all(p <= 2*d+1e-13)
    assert np.all(d <= (p+a['local'])/2+1e-13)
    print(run['grid'], a['local'], p, d)
print('OK')
