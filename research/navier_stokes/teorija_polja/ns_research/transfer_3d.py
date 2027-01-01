"""Reproduce the two-family test with frozen coefficients and three matched grids."""
import argparse
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent / 'engine'))
from common import read, require, save, sha
import capture_run
import physics_first
from fluid3d import genesis, nemesis, nhc

CASES = ('mixed', 'tg', 'random', 'beltrami', 'shear')


def measure(root, case, replay):
    spec = dict(case=case, n=24, steps=40, T=.4, nu='1/50', amplitude=1)
    specs = {'base': spec, 'base_time': dict(spec, steps=80), 'base_space': dict(spec, n=32)}
    reports, records, hashes = {}, {}, {}
    for key, expected in specs.items():
        path = root/key
        print(case, key, flush=True)
        if not replay:
            capture_run.compute(path, expected)
        require(read(path/'spec.json') == expected, 'different transfer experiment')
        reports[key] = capture_run.analyse(path, replay=True)
        records[key] = read(path/'physics_first.json')
        hashes[key] = sha(path/'physics_first.json')
    aligned = {'base': records['base']['rows']}
    for axis in ('time', 'space'):
        key = 'base_'+axis
        aligned[key] = nemesis.align(records['base'], records[key], spec, specs[key],
                                    physics_first.initial_match, axis)
        require(aligned[key] is not None, 'incompatible control')
    return specs, reports, records, aligned, hashes


def increments(rows, split):
    """Signed changes on the common time grid. Ties are not counted as wins."""
    def delta(k):
        a = np.array([r['joint']['principal'][k] for r in rows[split:]])
        return np.diff(a, axis=0)
    p = delta('P')
    total = np.diff([r['P'] for r in rows[split:]])
    nhc.equal(p.sum(axis=1), total, 'production increments')
    winners = np.isclose(p, p.max(axis=1, keepdims=True), atol=1e-10, rtol=1e-8)
    unique = winners.sum(axis=1) == 1
    return dict(E0=rows[0]['E'], Z0=rows[0]['Z'], start=rows[split]['t'], end=rows[-1]['t'],
                intervals=len(p), delta_P=p.sum(axis=0).tolist(), delta_Q=delta('Q').sum(axis=0).tolist(),
                delta_D=rows[-1]['D']-rows[split]['D'],
                largest_signed_increment=winners[unique].sum(axis=0).tolist(),
                ties=int((~unique).sum()))


def experiment(root, source, target, replay):
    require(source in CASES and target in CASES and source != target, 'distinct initial families required')
    if not replay:
        root.mkdir(parents=True, exist_ok=False)
    specs, reports, records, a, h1 = measure(root/'source', source, replay)
    frozen = nemesis.challenge(specs, reports, records.__getitem__, physics_first.initial_match)['groups'][0]
    split = int((len(a['base'])-1)*.6)
    # Select on source only, before reading any target.
    _, controls, other, b, h2 = measure(root/'target', target, replay)
    warnings = {k:r['warning']+r['fluid3d']['warnings'] for k,r in controls.items()}
    for key in b:
        require(not physics_first.initial_match(records[key]['initial_modes'], other[key]['initial_modes']),
                'identical initial fields')
        nhc.equal([r['t'] for r in a[key]], [r['t'] for r in b[key]], 'transfer times')
    tests = []
    for c in frozen['candidates']:
        require(c['split'] == split, 'different training interval')
        checks = {}
        for key, rows in b.items():
            if c['x'] in ('circulation', 'metric_pressure', 'material_turn') and not np.allclose(
                    rows[0]['joint']['material']['x'], a['base'][0]['joint']['material']['x'],
                    atol=1e-8, rtol=0):
                checks[key] = dict(status='DIFFERENT_INITIAL_PARTICLE')
            elif warnings[key]:
                checks[key] = dict(status='UNRESOLVED', warnings=warnings[key])
            else:
                checks[key] = nemesis.evaluate(c, genesis.channels(rows), [r['t'] for r in rows])
        tests.append(dict(frozen=c, target=checks))
    result = dict(scope='SAMPLED_ONLY', proof=False, causal=False, source=source, target=target,
                  source_warnings=frozen['warnings'], target_warnings=warnings, tests=tests,
                  source_sha256=h1, target_sha256=h2,
                  increments={case:{k:increments(rows, split) for k,rows in data.items()}
                              for case,data in ((source,a),(target,b))})
    path = root/'transfer.json'
    if replay:
        nhc.replay(result, read(path))
    else:
        save(path, result)
    print('REPLAY OK' if replay else 'SAMPLED_ONLY', path)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--source', choices=CASES, default='mixed')
    parser.add_argument('--target', choices=CASES, default='tg')
    parser.add_argument('--replay', action='store_true')
    args = parser.parse_args()
    experiment(args.out, args.source, args.target, args.replay)
