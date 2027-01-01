"""One-step enstrophy forecasts. The Galerkin RHS has fixed coefficient one."""
from itertools import combinations
import numpy as np

SCHEMA = 'DRNAS_NS_DISCOVERY_2'
TARGET = 'delta(P-D) / (dt * (2Z_left)^2)'
BASELINE = 'Z * (Htau + 4*H^2) / 2'
RESIDUAL = '(target - baseline) / (dt * sqrt(2Z_left))'
LIMIT = .25
EPS = np.finfo(float).eps**.75


def features(joint):
    """Dimensionless observables available before taking a step."""
    w = (2 * joint['Z'])**.5
    axes = joint['principal']
    result = dict(stretch=joint['P']/w**3, middle_P=axes['P'][1]/w**3,
                overlap=joint['overlap']/w**3, response=joint['Q']/w**4,
                compression=axes['Q'][0]/w**4, middle_Y=axes['middle_Y']/w**4,
                pressure=(joint['total_work']-joint['work'][2])/w**5,
                mixed=joint['work'][2]/w**5,
                helicity=joint['helicity']/(w*(2*joint['E'])**.5))

    if 'acceleration' in joint:
        c = joint['acceleration']
        result.update(shape=axes['shape_deficit']/w**3, alignment=axes['alignment_deficit']/w**3,
                      iso=c['pressure_iso']/w**4, dev=c['pressure_dev']/w**4,
                      nu_D=c['nu_D']/w**3, transport=2*c['nu']*np.sum(c['transport'])/w**4,
                      projection=c['projection']/w**4)
        for key in ('material','peak'):
            point = joint[key]
            result[key] = float(np.dot(point['omega'],point['F']))/w**3
        for i in range(3):
            result[f'P{i}'] = axes['P'][i]/w**3
            result[f'work{i}'] = sum(axes['work'][i])/w**5
        for i,j in combinations(range(4),2):
            result[f'cross{i}{j}'] = 2*joint['gram'][i][j]/w**6
    return result


def _grid(rows):
    dt = np.diff([r['t'] for r in rows])
    z = np.array([r['Z'] for r in rows[:-1]])
    if np.any(dt <= 0) or not np.isfinite(dt).all() or np.any(z <= 0) or not np.isfinite(z).all():
        raise ValueError('invalid discovery time grid or enstrophy')
    return dt, z


def response(rows):
    dt, z = _grid(rows)
    y = np.diff([r['P']-r['D'] for r in rows]) / (dt*(2*z)**2)
    if not np.all(np.isfinite(y)):
        raise ValueError('invalid discovery response')
    return y


def baseline(r):
    # Preserve the direct RHS on new data. The H identity also reads prior samples.
    if 'R0' in r:
        return r['R0']
    return r['Z']*(r['Htau']+4*r['H']**2)/2


def inputs(rows):
    """Only times and left states. No right-hand P, D or RHS is consumed."""
    dt, z = _grid(rows)
    rhs = np.array([baseline(r) for r in rows[:-1]])
    if not np.isfinite(rhs).all():
        raise ValueError('invalid instantaneous response')
    samples = [features(r['joint']) for r in rows[:-1]]
    x = {k:np.array([r[k] for r in samples]) for k in samples[0]}
    # Difference the dimensional acceleration before normalizing at the current node.
    # A new trajectory has no earlier observation, so its first slope is zero.
    acceleration = rhs*(2*z)**2
    x['slope'] = np.r_[0., np.diff(acceleration)/dt[:-1]/(2*z[1:])**2.5]
    return x, rhs, dt*np.sqrt(2*z)


def expressions(names):
    for a in names:
        yield [[a]]
    for a, b in combinations(names, 2):
        yield [[a, b]]
        yield [[a], [b]]


def columns(terms, x):
    return np.stack([np.prod([x[k] for k in term], axis=0) for term in terms], axis=-1)


def fit(matrix, y, through_origin=False):
    """Unscale coefficients for a portable formula, rejecting near-dependent fits."""
    if not np.isfinite(matrix).all():
        return None
    if through_origin:
        v = matrix[:,0]
        if np.linalg.norm(v) < EPS:
            return None
        return dict(weights=[float(v@y/(v@v))], intercept=0.)
    mean, scale = matrix.mean(axis=0), matrix.std(axis=0)
    if np.any(scale < EPS):
        return None
    weights, _, rank, _ = np.linalg.lstsq((matrix-mean)/scale, y-y.mean(), rcond=1e-5)
    if rank != len(scale):
        return None
    weights /= scale
    return dict(weights=weights.tolist(), intercept=float(y.mean()-mean@weights))


def predict(model, x):
    """Estimate the dimensionless correction rate, never the full response."""
    return columns(model['terms'], x) @ model['weights'] + model['intercept']


def synthesize(x, y, scale=None):
    """Fit correction rates. Validate in response units against the zero correction."""
    n = len(y)
    if n < 12 or not np.isfinite(y).all() or np.std(y) < EPS:
        return None
    if scale is None:
        scale = np.ones(n)
    cuts = (n//2, 3*n//4, n)
    ref = np.linalg.norm((scale*y)[cuts[0]:])
    if ref < EPS:
        return None
    best, tested = {}, 0
    names = [name for name in x if name != 'slope']
    menu = list(expressions(names))
    if 'slope' in x:
        menu.append([['slope']])
    for terms in menu:
        slope = terms == [['slope']]
        matrix = columns(terms, x)
        errors, wins = [], []
        for start, end in zip(cuts, cuts[1:]):
            fit0 = fit(matrix[:start], y[:start], slope)
            if fit0 is None:
                break
            pred = matrix[start:end] @ fit0['weights'] + fit0['intercept']
            error = scale[start:end]*(pred-y[start:end])
            errors.extend(error)
            wins.append(bool(np.linalg.norm(error) < np.linalg.norm(scale[start:end]*y[start:end])))
        else:
            model = fit(matrix, y, slope)
            if model is None:
                continue
            tested += 1
            family = 'single' if sum(map(len, terms)) == 1 else 'combined'
            if slope:
                family = 'slope'
            score = float(np.linalg.norm(errors)/ref)
            if family not in best or score < best[family]['validation_l2']:
                best[family] = dict(terms=terms, validation_l2=score,
                                    beats_physics_on_both_folds=all(wins), **model)
    if not best:
        return None
    eligible = [k for k,m in best.items() if m['beats_physics_on_both_folds']]
    selected = min(eligible, key=lambda k:best[k]['validation_l2'], default='physics')
    return dict(models=best, candidate=selected, searched=tested, split=n, validation_cuts=list(cuts),
                train_rms=float(np.linalg.norm(y)/np.sqrt(n)))


def train(rows):
    split = 3*(len(rows)-1)//5
    if split < 12 or len(rows)-1-split < 6:
        return None
    prefix = rows[:split+1]
    x, rhs, scale = inputs(prefix)
    rate = (response(prefix)-rhs)/scale
    result = synthesize(x, rate, scale)
    # A zero residual or a degenerate design still admits the physical forecast.
    return result or dict(models={}, candidate='physics', searched=0, split=split, train_rms=0., validation_cuts=[])


def disagreement(frozen, point, rhs, scale):
    """Rank the two proposed corrections without the common physical baseline."""
    a, b = [float(predict(frozen['models'][key], point)) for key in ('single','combined')]
    p, q = rhs+scale*a, rhs+scale*b
    return dict(physics=rhs, single=p, combined=q,
                score=abs(a-b)/(frozen['train_rms'] + abs(a) + abs(b)))


def forecast(frozen, rows):
    """The candidate is fixed before transfer. No test outcome enters this function."""
    x, rhs, scale = inputs(rows)
    predictions = {'physics':rhs}
    for family, model in frozen['models'].items():
        predictions[family] = rhs + scale*predict(model, x)
    if not all(np.isfinite(p).all() for p in predictions.values()):
        raise ValueError('nonfinite corrected forecast')
    predictions['forecast'] = predictions[frozen['candidate']]
    return predictions


def uncertainty(curves):
    """Empirical refinement spread plus roundoff, not a continuum enclosure."""
    values = np.asarray(curves)
    return np.ptp(values,axis=0)+64*np.finfo(float).eps*np.maximum(1.,np.max(abs(values),axis=0))


def signs(values, margin):
    return np.where(abs(values)<=margin,0,np.sign(values)).astype(int)


def sign_targets(rows):
    """Zero denotes undecided. Exact zero is reserved for rational audits."""
    targets = {}
    for key in ('growth','acceleration'):
        data = np.array([[r['P']-r['D'] if key=='growth' else
                          (2*r['Z'])**2*baseline(r) for r in seq]
                         for seq in rows.values()])
        band = uncertainty(data)
        values = signs(data,band)
        common = np.where(np.all(values==values[0],axis=0),values[0],0)
        targets[key] = dict(signs=common.tolist(), margin=band.tolist(),undecided=int((common==0).sum()))
    return targets


def next_signs(frozen, aligned):
    """Distinguish end growth from end acceleration. Y measures a step average."""
    observed = sign_targets(aligned)
    result = {}
    for family in ('physics','forecast'):
        growth, acceleration = [], []
        for rows in aligned.values():
            dt,z = _grid(rows)
            predictions = forecast(frozen,rows)
            mean = predictions[family]*(2*z)**2
            initial = np.array([r['P']-r['D'] for r in rows[:-1]])
            growth.append(initial+dt*mean)
            # Linear-in-time acceleration is an explicit additional approximation.
            acceleration.append(2*mean-predictions['physics']*(2*z)**2)
        result[family] = {}
        for key,data in [('growth',growth),('acceleration',acceleration)]:
            margin = uncertainty(data)
            votes = signs(np.array(data),margin)
            votes = np.where(np.all(votes==votes[0],axis=0),votes[0],0)
            truth = np.array(observed[key]['signs'][1:])
            result[family][key] = dict(predicted=votes.tolist(),margin=margin.tolist(),
                                       opposite=int(np.sum(votes*truth<0)),
                                       undecided=int(np.sum(votes*truth==0)))
    return result


def evaluate(frozen, rows, margin=None):
    """Score the baseline, the frozen alternatives and the prefix-selected candidate separately."""
    if len(rows) < 7:
        return dict(status='INSUFFICIENT', intervals=max(0, len(rows)-1))
    y = response(rows)
    norm = np.linalg.norm(y)
    if norm < EPS:
        return dict(status='NO_SIGNAL', intervals=len(y))
    predictions = forecast(frozen, rows)
    if margin is None:
        margin = uncertainty([y])
    checks = {}
    for family, pred in predictions.items():
        error = float(np.linalg.norm(pred-y)/norm)
        misses = np.flatnonzero(signs(y,margin)*signs(pred,margin) < 0)
        witness = None
        if len(misses):
            i = int(misses[0])
            witness = dict(start=rows[i]['t'], end=rows[i+1]['t'],
                           observed=float(y[i]), predicted=float(pred[i]))
        checks[family] = dict(relative_l2=error, first_opposite_sign=witness,
                              first_prediction=float(pred[0]),
                              status='CONTRADICTED' if witness or error > LIMIT else 'WITHIN_TOLERANCE')
    baseline = checks['physics']['relative_l2']
    return dict(status='EVALUATED', intervals=len(y), first_observed=float(y[0]),
                rhs_relative_l2=baseline, models=checks, selected=frozen['candidate'],
                gain_over_physics=baseline-checks['forecast']['relative_l2'])


def verdict(checks, warnings):
    """A small absolute error alone cannot establish improvement on physics."""
    result = {}
    for family in checks['base'].get('models', {}):
        status = 'UNRESOLVED'
        if any('TAIL' in flag for flags in warnings.values() for flag in flags):
            result[family] = 'REFINE'
            continue
        if (set(checks) == {'base','time','space'} and set(warnings) == set(checks)
                and not any(warnings.values())
                and all(c['status']=='EVALUATED' for c in checks.values())):
            states = {c['models'][family]['status'] for c in checks.values()}
            if states == {'WITHIN_TOLERANCE'}:
                status = 'REPLICATED_NUMERICAL_PATTERN'
                if family != 'physics' and not all(c['models'][family]['relative_l2'] <
                                                   c['rhs_relative_l2'] for c in checks.values()):
                    status = 'NO_CONSISTENT_GAIN'
            elif states == {'CONTRADICTED'}:
                status = 'CONTRADICTED_ON_ALL_GRIDS'
        result[family] = status
    return result
