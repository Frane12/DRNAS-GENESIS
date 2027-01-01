"""Finite search for one-step enstrophy acceleration laws on a single trajectory."""
from itertools import combinations
import numpy as np

SCHEMA = 'DRNAS_NS_DISCOVERY_1'
TARGET = 'delta(P-D) / (dt * (2Z_left)^2)'
LIMIT = .25
EPS = 1e-10


def features(joint):
    """Dimensionless observables available before taking a step. No time derivatives."""
    w = (2 * joint['Z'])**.5
    axes = joint['principal']
    return dict(stretch=joint['P']/w**3, middle_P=axes['P'][1]/w**3,
                overlap=joint['overlap']/w**3, response=joint['Q']/w**4,
                compression=axes['Q'][0]/w**4, middle_Y=axes['middle_Y']/w**4,
                pressure=(joint['total_work']-joint['work'][2])/w**5,
                mixed=joint['work'][2]/w**5,
                helicity=joint['helicity']/(w*(2*joint['E'])**.5))


def response(rows):
    dt = np.diff([r['t'] for r in rows])
    z = np.array([r['Z'] for r in rows[:-1]])
    if np.any(dt <= 0) or not np.all(np.isfinite(dt)):
        raise ValueError('invalid discovery time grid')
    y = np.diff([r['P']-r['D'] for r in rows]) / (dt*(2*z)**2)
    if not np.all(np.isfinite(y)):
        raise ValueError('invalid discovery response')
    return y


def intervals(rows):
    x = [features(r['joint']) for r in rows[:-1]]
    return {k: np.array([r[k] for r in x]) for k in x[0]}, response(rows)


def expressions(names):
    for a in names:
        yield [[a]]
    for a, b in combinations(names, 2):
        yield [[a, b]]
        yield [[a], [b]]


def columns(terms, x):
    return np.stack([np.prod([x[k] for k in term], axis=0) for term in terms], axis=-1)


def fit(matrix, y):
    """Unscale coefficients for a portable formula, rejecting near-dependent fits."""
    mean, scale = matrix.mean(axis=0), matrix.std(axis=0)
    if np.any(scale < EPS) or not np.isfinite(matrix).all():
        return None
    weights, _, rank, _ = np.linalg.lstsq((matrix-mean)/scale, y-y.mean(), rcond=1e-5)
    if rank != len(scale):
        return None
    weights /= scale
    return dict(weights=weights.tolist(), intercept=float(y.mean()-mean@weights))


def predict(model, x):
    return columns(model['terms'], x) @ model['weights'] + model['intercept']


def synthesize(x, y):
    """Select two competitors by forward validation wholly inside the supplied prefix."""
    n = len(y)
    if n < 12 or np.std(y) < EPS or not np.isfinite(y).all():
        return None
    cuts = (n//2, 3*n//4, n)
    ref = np.linalg.norm(y[cuts[0]:])
    if ref < EPS:
        return None
    best, tested = {}, 0
    for terms in expressions(x):
        matrix = columns(terms, x)
        errors = []
        for start, end in zip(cuts, cuts[1:]):
            fit0 = fit(matrix[:start], y[:start])
            if fit0 is None:
                break
            errors.extend(matrix[start:end] @ fit0['weights'] + fit0['intercept'] - y[start:end])
        else:
            model = fit(matrix, y)
            if model is None:
                continue
            tested += 1
            family = 'single' if sum(map(len, terms)) == 1 else 'combined'
            score = float(np.linalg.norm(errors)/ref)
            if family not in best or score < best[family]['validation_l2']:
                best[family] = dict(terms=terms, validation_l2=score, **model)
    if len(best) != 2:
        return None
    return dict(models=best, searched=tested, split=n, validation_cuts=list(cuts),
                train_rms=float(np.linalg.norm(y)/np.sqrt(n)))


def train(rows):
    split = 3*(len(rows)-1)//5
    if split < 12 or len(rows)-1-split < 6:
        return None
    return synthesize(*intervals(rows[:split+1]))


def disagreement(frozen, point):
    """Use only t=0, with a noise floor so two near-zero predictions do not win."""
    a, b = [float(predict(frozen['models'][key], point)) for key in ('single','combined')]
    return dict(single=a, combined=b, opposite_sign=bool(a*b < 0 and min(abs(a),abs(b)) > EPS),
                score=abs(a-b)/(frozen['train_rms'] + abs(a) + abs(b)))


def evaluate(frozen, rows):
    """Frozen one-step forecasts, always on the physical time grid of the base."""
    if len(rows) < 7:
        return dict(status='INSUFFICIENT', intervals=max(0, len(rows)-1))
    x, y = intervals(rows)
    norm = np.linalg.norm(y)
    if norm < EPS:
        return dict(status='NO_SIGNAL', intervals=len(y))
    # Instantaneous RHS is a diagnostic reference, never a regression feature.
    rhs = np.array([r['Z']*(r['Htau']+4*r['H']**2)/2 for r in rows[:-1]])
    checks = {}
    for family, model in frozen['models'].items():
        pred = predict(model, x)
        error = float(np.linalg.norm(pred-y)/norm)
        misses = np.flatnonzero((y*pred < 0) & (abs(y) > EPS) & (abs(pred) > EPS))
        witness = None
        if len(misses):
            i = int(misses[0])
            witness = dict(start=rows[i]['t'], end=rows[i+1]['t'],
                           observed=float(y[i]), predicted=float(pred[i]))
        checks[family] = dict(relative_l2=error, first_opposite_sign=witness,
                              first_prediction=float(pred[0]),
                              status='CONTRADICTED' if witness or error > LIMIT else 'WITHIN_TOLERANCE')
    return dict(status='EVALUATED', intervals=len(y), first_observed=float(y[0]),
                rhs_relative_l2=float(np.linalg.norm(rhs-y)/norm), models=checks)


def verdict(checks, warnings):
    """Require clean, independent temporal and spatial controls for either outcome."""
    result = {}
    for family in ('single', 'combined'):
        status = 'UNRESOLVED'
        if (set(checks) == {'base','time','space'} and set(warnings) == set(checks)
                and not any(warnings.values())
                and all(c['status']=='EVALUATED' for c in checks.values())):
            states = {c['models'][family]['status'] for c in checks.values()}
            if states == {'WITHIN_TOLERANCE'}:
                status = 'REPLICATED_NUMERICAL_PATTERN'
            elif states == {'CONTRADICTED'}:
                status = 'CONTRADICTED_ON_ALL_GRIDS'
        result[family] = status
    return result
