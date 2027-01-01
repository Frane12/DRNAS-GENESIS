"""Signed changes in principal moments of an existing DRNAS 3D trajectory."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent / 'engine'))
from common import read, require, sha
from fluid3d import POLICY, nhc


def split_axis(z, p, q):
    """For nonzero mass m=2Z use P=m*mu, Q=m*(mu**2+variance)."""
    mass = 2*np.asarray(z, dtype=float)
    p, q = np.asarray(p, dtype=float), np.asarray(q, dtype=float)
    require(mass.shape == p.shape == q.shape and mass.ndim == 1 and len(p) > 1, 'moments')
    require(np.isfinite([mass,p,q]).all() and min(mass) >= 0 and min(q) >= 0, 'invalid moment')
    require(np.all(p*p <= mass*q+1e-10*np.maximum(1.,p*p)), 'moment inequality')
    if min(mass) <= 1e-12*max(1., max(mass)):
        return dict(status='INSUFFICIENT_MASS')
    mu, second = p/mass, q/mass
    variance = second - mu**2
    require(np.all(variance >= -1e-9*np.maximum(1., second)), 'negative variance')

    def avg(a):
        return (a[:-1]+a[1:])*.5

    def ledger(value, **parts):
        actual = np.diff(value)
        nhc.equal(sum(parts.values()), actual, 'signed moment change')
        return dict(delta=float(value[-1]-value[0]),
                    terms={k:float(v.sum()) for k,v in parts.items()},
                    max_step_residual=float(abs(actual-sum(parts.values())).max()))

    return dict(status='SAMPLED_ONLY', mu=[float(mu[0]), float(mu[-1])],
                P=ledger(p, weight=avg(mu)*np.diff(mass), mean=avg(mass)*np.diff(mu)),
                Q=ledger(q, weight=avg(second)*np.diff(mass),
                         mean_square=avg(mass)*np.diff(mu**2), variance=avg(mass)*np.diff(variance)))


def analyse(path, start=None, end=None, stride=1):
    receipt = read(path)
    require(receipt['joint_policy'] == POLICY and stride >= 1, 'schema or stride')
    rows = receipt['rows']
    t = np.array([r['t'] for r in rows])
    require(np.isfinite(t).all() and np.all(np.diff(t)>0), 'time sequence')
    def index(time):
        hits = np.flatnonzero(abs(t-time) <= 1e-10)
        require(len(hits) == 1, 'window endpoint must be one observed time')
        return int(hits[0])
    i = 0 if start is None else index(start)
    j = len(rows)-1 if end is None else index(end)
    require(i < j and (j-i)%stride == 0, 'window or stride')
    data = [r['joint'] for r in rows[i:j+1:stride]]
    moments = []
    for key in ('Z','P','Q'):
        x = np.asarray([d['principal'][key] for d in data])
        require(x.shape == (len(data),3), 'three directions')
        nhc.equal(x.sum(axis=1), [d[key] for d in data], key)
        moments.append(x.T)
    return dict(scope='DERIVED_FROM_SAMPLES', proof=False, receipt_sha256=sha(path),
                start=float(t[i]), end=float(t[j]), stride=stride, intervals=len(data)-1,
                max_pooled_fraction=max(d['principal']['pooled_fraction'] for d in data),
                axes=[split_axis(*triple) for triple in zip(*moments)])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('receipt', type=Path)
    parser.add_argument('--start', type=float)
    parser.add_argument('--end', type=float)
    parser.add_argument('--stride', type=int, default=1)
    args = parser.parse_args()
    print(json.dumps(analyse(args.receipt, args.start, args.end, args.stride), indent=2, allow_nan=False))
