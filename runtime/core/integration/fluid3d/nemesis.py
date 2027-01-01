"""NEMESIS. Try to break frozen GENESIS relations on later times and refinements."""
import numpy as np
from . import POLICY
from .genesis import channels, propose


def evaluate(c, data, times):
    split, lag = c['split'], c['lag']
    # Both differences belong to the held-out suffix, even for lagged tests.
    u = np.diff(data[c['x']])[split:len(times)-1-lag]
    v = np.diff(data[c['y']])[split+lag:]
    if len(u) < 2 or not (np.isfinite(u).all() and np.isfinite(v).all()):
        return dict(status='INSUFFICIENT')
    pred = c['slope']*u+c['intercept']
    ref = np.linalg.norm(v)
    if ref < 1e-10:
        return dict(status='NO_SIGNAL')
    err = float(np.linalg.norm(pred-v)/ref)
    bad = np.flatnonzero((pred*v < 0) & (abs(pred) > 1e-10) & (abs(v) > 1e-10))
    witness = None
    if len(bad):
        j = int(bad[0])
        witness = dict(t=times[split+lag+j+1], observed=float(v[j]), predicted=float(pred[j]))
    return dict(status='CONTRADICTED' if witness or err > .25 else 'WITHIN_TOLERANCE',
                n=len(u), relative_l2=err, first_opposite_sign=witness)


def align(a, b, sa, sb, match, axis):
    identity = lambda s:{k:v for k,v in s.items() if k not in ('n','steps','snapshots')}
    if identity(sa) != identity(sb) or not match(a['initial_modes'], b['initial_modes']):
        return None
    if axis == 'time' and not (sa['n'] == sb['n'] and sb['steps'] > sa['steps']):
        return None
    if axis == 'space' and not (sa['n'] < sb['n'] and sb['steps'] == sa['steps']):
        return None
    stride, rem = divmod(sb['steps'], sa['steps'])
    if rem or not stride:
        return None
    rows = b['rows'][::stride]
    if len(rows) != len(a['rows']) or any(abs(x['t']-y['t']) > 1e-10 for x,y in zip(a['rows'],rows)):
        return None
    return rows


def challenge(todo, reports, load, match):
    groups = []
    for name in sorted(todo):
        if name.endswith(('_time','_space')) or name in ('half_dt','fine'):
            continue
        base = load(name)
        times = [r['t'] for r in base['rows']]
        raw = channels(base['rows'])
        hypotheses, tested = propose(raw)
        controls = {}
        # fine and half_dt use the same dt. Downsample both onto coarse times.
        tm, sp = ('half_dt','fine') if name=='coarse' else (name+'_time',name+'_space')
        if tm in todo:
            b = load(tm)
            aligned = align(base,b,todo[name],todo[tm],match,'time')
            if aligned:
                controls[tm] = channels(aligned)
        if sp in todo:
            ref = tm if name=='coarse' else name
            if ref in todo:
                rows = align(load(ref),load(sp),todo[ref],todo[sp],match,'space')
                if rows and (ref==name or tm in controls):
                    controls[sp] = channels(rows[::todo[ref]['steps']//todo[name]['steps']])
        warnings = {k:reports[k]['warning']+reports[k]['fluid3d']['warnings']
                    for k in [name,*controls]}
        material = base['rows'][0]['joint']['material']['x']
        for c in hypotheses:
            checks = {k:evaluate(c,x,times) for k,x in {name:raw,**controls}.items()}
            if c['x'] in ('material_turn','metric_pressure','circulation'):
                for k in controls:
                    x = load(k)['rows'][0]['joint']['material']['x']
                    if not np.allclose(x, material, atol=1e-8, rtol=0):
                        checks[k] = dict(status='DIFFERENT_INITIAL_PARTICLE')
            states = {v['status'] for v in checks.values()}
            state = 'UNRESOLVED'
            if 'CONTRADICTED' in states:
                state = 'CONTRADICTED_ON_SAMPLE'
            elif (states=={'WITHIN_TOLERANCE'} and len(controls)==2 and not any(warnings.values())
                  and c['split']-c['lag'] >= 8 and all(v['n'] >= 6 for v in checks.values())):
                state = 'REPLICATED_NUMERICAL_PATTERN'
            c.update(checks=checks, status=state)
        groups.append(dict(trajectory=name, searched=tested, controls=list(controls),
                           warnings=warnings,
                           candidates=hypotheses))
    return dict(policy=POLICY, basis='first differences, lag in base steps, frozen train prefix',
                holdout_relative_l2_limit=.25, min_train=8, min_holdout=6, causal=False, groups=groups,
                trajectories=len(todo), nodes=sum(r['fluid3d']['nodes'] for r in reports.values()))
