"""Summarize sampled record integrals and compare the two packet trajectories."""
import csv
import json
import math
from pathlib import Path
import sys


def rows(path):
    with path.open() as stream:
        return [{k: float(v) for k, v in record.items()} for record in csv.DictReader(stream)]


def radial(trace):
    z0 = trace[0]['Z']
    highest = z0
    history = []
    peak = 0.
    cubic_error = 0.
    for r in trace:
        z = r['Z']
        highest = max(z, highest)
        active = z == highest and r['W'] > .02*r['Q']
        L = 1 + max(0., math.log(z/z0))
        positive = max(0., r['HHH']-.02*r['Q'])
        history.append((r['t'], positive/(z*L) if active else 0.))
        if active:
            peak = max(peak, r['high_indicator'])
        cubic_error = max(cubic_error, abs(sum(r[k] for k in ('LLL','LLH','LHH','HHH'))-r['W']) /
                          max(1., abs(r['W']), .02*r['Q']))
    integral = sum((b[0]-a[0])*(a[1]+b[1])/2 for a,b in zip(history,history[1:]))
    return dict(last_time=trace[-1]['t'], quadrature_positive_high=integral,
                record_potential=math.log1p(math.log(highest/z0)),max_sampled_volume_indicator=peak,
                max_relative_triad_identity_error=cubic_error)


def growth(r):
    return (r['W']-.02*r['Q'])/(.5*r['b_ref']*r['Z'])


def packet(trace):
    return [{'t': r['t'], 'G': growth(r), 'Qtail': r['qtail']} for r in trace]


if __name__ == '__main__':
    root, dest = map(Path, sys.argv[1:])
    data = {n: radial(rows(root/n/'trace.csv')) for n in ('high48','high96')}
    data.update({n: packet(rows(root/n/'trace.csv')) for n in ('packet64','packet96','packet128','twin64','twin96')})
    dest.write_text(json.dumps(data, indent=2)+'\n')
