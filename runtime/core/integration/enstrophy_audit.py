"""Independent arithmetic replay; does not validate NS continuum enclosures."""
from fractions import Fraction
import hashlib
import json


def require(condition):
    if not condition:
        raise ValueError('ledger mismatch')


def canonical(value):
    return json.dumps(value,sort_keys=True,separators=(',',':'),ensure_ascii=False,
                      default=str,allow_nan=False)


def audit(task, cases):
    """Re-read original windows without importing the producer's arithmetic.

    Acceptance covers only the listed ledger fields. In particular it says
    nothing about the producer's threshold candidates or physical premises.
    """
    try:
        require(type(task) is dict and set(task)=={'cases'})
        require(type(task['cases']) is list and 2<=len(task['cases'])<=32)
        require(len({c['id'] for c in task['cases']})==len(task['cases']))
        require({c['split'] for c in task['cases']}=={'train','holdout'})
        require(sum(len(c['windows']) for c in task['cases'])<=256)
        require(set(cases) == {c['id'] for c in task['cases']})
        for case in task['cases']:
            require(set(case)=={'id','split','windows'} and 1<=len(case['windows'])<=64)
            out = cases[case['id']]
            require(out['split'] == case['split'])
            require(len(out['windows']) == len(case['windows']))
            total_lo = total_hi = positive = maximum = Fraction(0)
            last = None
            for win, row in zip(case['windows'], out['windows']):
                t0, t1 = map(Fraction, win['t'])
                zl, zh = map(Fraction, win['Z'])
                pl, ph = map(Fraction, win['P'])
                dl, dh = map(Fraction, win['D'])
                require(0 <= t0 < t1 and (last is None or t0 == last))
                require(0 < zl <= zh and pl <= ph and 0 <= dl <= dh)
                last = t1
                lo, hi = pl-dh, ph-dl
                # Piecewise formula, independent of producer corner enumeration.
                a = (lo/zl if lo < 0 else lo/zh)*(t1-t0)
                b = (hi/zh if hi < 0 else hi/zl)*(t1-t0)
                inc = max(Fraction(0), hi)*(t1-t0)/zl
                total_lo += a
                total_hi += b
                positive += inc
                maximum = max(maximum, total_hi)
                label = 'GROWTH' if lo > 0 else 'DECAY' if hi < 0 else 'UNRESOLVED'
                chi = None if dl == 0 else [min(p/d for p in (pl,ph) for d in (dl,dh)),
                                            max(p/d for p in (pl,ph) for d in (dl,dh))]
                require(canonical(row) == canonical(dict(t=(t0,t1), P_minus_D=(lo,hi), chi=chi,
                                   label=label, A_upper_increment=inc,
                                   signed_log_increment=[a,b], signed_log_prefix=[total_lo,total_hi])))
            require(Fraction(out['A_upper']) == positive)
            require(list(map(Fraction,out['signed_log_ratio'])) == [total_lo,total_hi])
            require(Fraction(out['prefix_log_upper_max']) == maximum <= positive)
            require(list(map(Fraction,out['time'])) == [Fraction(case['windows'][0]['t'][0]), last])
        accepted = True
    except (KeyError, TypeError, ValueError, ZeroDivisionError):
        accepted = False
    return {'accepted': accepted, 'scope': 'exact conditional enstrophy ledger arithmetic only',
            'input_sha256': hashlib.sha256(canonical(task).encode()).hexdigest(),
            'continuum_enclosures_verified': False, 'nhc_registered': False}
