"""Regression tests. Run without -O. These do not certify the PDE limit."""
import json
from pathlib import Path
import numpy as np


def check_tables():
    data = json.loads(Path(__file__).with_name('uniform_results.json').read_text())
    assert [(d['K'], d['intervals']) for d in data] == [(8, 8), (12, 16), (16, 32)]
    for d in data:
        rows = d['rows']
        assert [r['tau_terminal'] for r in rows] == [7, 9, 13, 17]
        for r in rows:
            assert 0 < r['x'] < 1 and r['max_adjoint_error'] < 1.e-8
            assert 0 <= r['max_direct_cos'] < 1.55e-6
            assert .994 < r['min_central_cos'] <= 1.+1.e-12
            assert .01752 < r['mass'] < .01754
            np.testing.assert_allclose(r['product'], -r['mass']*np.log(r['x']), rtol=1e-12)
        rate = -np.diff(np.log([r['x'] for r in rows]))/np.diff([r['tau_terminal'] for r in rows])
        # Only the large-terminal slope is predicted, up to a decaying correction.
        assert np.all(np.diff(np.abs(rate-8)) < 0)
        np.testing.assert_allclose(rate[-1], 8, atol=1e-5)
    err = max(abs(a['product']-b['product']) for a, b in zip(data[-1]['rows'], data[-2]['rows']))
    assert err < 2.e-6
    print('Maximum product change between last grids:', err)


def check_geometry():
    # Build nine probes with the exact sum constraint in a larger space.
    rng = np.random.default_rng(591)
    count = 0
    for scale in (1.e-1, 1.e-3, 1.e-6, 1.e-9):
        for _ in range(120):
            b, d = rng.normal(size=(2, 15))
            b /= np.linalg.norm(b)
            d /= np.linalg.norm(d)
            err = scale*rng.normal(size=(15, 9))/8
            err[:, 1] = -err[:, 0]
            err[:, 2] = scale*(b+.05*rng.normal(size=15))
            S = err.copy()
            S[:, 1] += d
            eta = np.linalg.norm(err, 2)
            rho = 2*eta**2
            u, s, _ = np.linalg.svd(S, full_matrices=False)
            assert s[0]**2 >= .5 and s[1] <= eta+1.e-13
            assert s[-1] > 0
            cH = abs(b@S[:, 2])/np.linalg.norm(S[:, 2])
            cD = abs(b@d)
            lower = max(0., cH**2-(cD+np.sqrt(rho))**2)
            low = s*s <= rho*s[0]**2
            value = np.linalg.norm(u[:, low].T@b)**2
            assert value+1.e-12 >= lower
            count += int(lower > .5)
    assert count > 300
    print('Nontrivial lower bounds over 0.5:', count, '/ 480')


def check_rank_loss():
    # g=diag(1,delta^2), B=(1,beta). Vanishing direction at delta=0.
    # Compare one zero-defect model and one nonzero-defect model.
    for delta in 10.**(-np.arange(1, 10)):
        S = np.diag([1., delta])
        for beta in (delta, 1.):
            j = S.T@np.array([1., beta])
            g = S.T@S
            loss = j[1]**2/g[1, 1]
            np.testing.assert_allclose(loss, beta**2, atol=0)
            opt = -np.log(g[1, 1])*loss
            if beta == 1.:
                np.testing.assert_allclose(opt, -2*np.log(delta))
            else:
                assert opt < 1/np.e


if __name__ == '__main__':
    check_tables()
    check_geometry()
    check_rank_loss()
    print('OK')
