"""Finite-volume accounting in |k|, on one unforced Galerkin trajectory."""
import math
from common import require

# These are the CAPTURE10 sample warning thresholds. The quadrature target
# is a diagnostic tolerance, not an error bound on the continuum equations.
TAIL_LIMIT = .05
ADV_LIMIT = .5
VISC_LIMIT = 2.
BALANCE_LIMIT = 1e-3
FIELDS = ('E', 'Z', 'Pi', 'PiZ', 'D', 'DZ')


def shells(row, nu, cuts):
    """Turn nested upper tails into a partition, including the low modes."""
    # The nonlinear energy input sums to zero. The nonlinear enstrophy
    # input sums to stretching P, not zero. D in a history row is DZ.
    outer = dict(E=row['E'], Z=row['Z'], Pi=0., PiZ=row['P'],
                 D=2*nu*row['Z'], DZ=row['D'])
    for k in cuts:
        inner = row['bands'][str(k)]
        yield {f: outer[f] - inner[f] for f in FIELDS}
        outer = inner
    yield {f: outer[f] for f in FIELDS}


def balance(rows, nu):
    """Trapezoid residual at every prefix, normalized by global initial storage."""
    require(len(rows) >= 2 and nu > 0, 'missing shell history')
    first = rows[0]
    cuts = sorted(map(int, first['bands']))
    require(cuts and first['E'] > 0 and first['Z'] > 0, 'invalid shell normalization')
    entries = [dict(lower=lo, upper=hi) for lo, hi in zip([0]+cuts, cuts+[None])]
    initial = list(shells(first, nu, cuts))
    previous = initial
    last_t = first['t']
    worst = dict(error=-1.)
    for row in rows[1:]:
        dt = row['t'] - last_t
        require(dt > 0 and row['bands'].keys() == first['bands'].keys(), 'shell grid mismatch')
        current = list(shells(row, nu, cuts))
        for entry, start, left, right in zip(entries, initial, previous, current):
            for store, source, loss in (('E','Pi','D'), ('Z','PiZ','DZ')):
                record = entry.setdefault(store, dict(input=0., dissipation=0., max_error=0.))
                record['input'] += dt * (left[source] + right[source]) / 2
                record['dissipation'] += dt * (left[loss] + right[loss]) / 2
                record['change'] = right[store] - start[store]
                delta = (record['change'] - record['input'] + record['dissipation']) / first[store]
                require(math.isfinite(delta), 'nonfinite shell balance')
                record['max_error'] = max(record['max_error'], abs(delta))
                if abs(delta) > worst['error']:
                    worst = dict(error=abs(delta), quantity=store, t=row['t'],
                                 lower=entry['lower'], upper=entry['upper'])
        previous, last_t = current, row['t']
    return dict(scope='SAMPLED_ONLY', shells=entries, worst=worst,
                target=BALANCE_LIMIT, max_adv=max(r['cfl_adv'] for r in rows),
                max_visc=max(r['cfl_visc'] for r in rows))
