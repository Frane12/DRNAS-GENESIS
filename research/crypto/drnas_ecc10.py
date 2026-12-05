"""ECC10: bounded autonomous synthesis of general polynomial identities.
Independent exact grid certificates; no external inputs or target-specific search.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
import json

ATOMS = ('x', 'y', 'z', -1, 0, 1)
OPS = ('+', '-', '*')
ZERO = (0, 0, 0)


@lru_cache(None)
def normal(e):
    if type(e) is int:
        return ((ZERO, e),) if e else ()
    if isinstance(e, str):
        return ((tuple(int(v == e) for v in 'xyz'), 1),)
    op, a, b = e
    A, B = dict(normal(a)), dict(normal(b))
    out = Counter()
    if op == '*':
        for i, v in A.items():
            for j, w in B.items():
                out[tuple(x+y for x,y in zip(i,j))] += v*w
    else:
        out.update(A)
        for i,v in B.items():
            out[i] += v if op == '+' else -v
    return tuple(sorted((i,v) for i,v in out.items() if v))


def size(e):
    return 1 if not isinstance(e, tuple) else 1+size(e[1])+size(e[2])


def degree(e):
    # Separate syntactic degree bounds, independent of coefficient expansion.
    if type(e) is int and e in (-1,0,1): return ZERO
    if type(e) is str and e in 'xyz' and len(e)==1:
        return tuple(int(v==e) for v in 'xyz')
    if not isinstance(e,tuple) or len(e)!=3 or e[0] not in OPS:
        raise ValueError('invalid expression')
    a,b=degree(e[1]),degree(e[2])
    return tuple(x+y if e[0]=='*' else max(x,y) for x,y in zip(a,b))


def value(e, point):
    if type(e) is int: return e
    if type(e) is str: return point['xyz'.index(e)]
    op,a,b=e; x,y=value(a,point),value(b,point)
    return x+y if op=='+' else x-y if op=='-' else x*y


def bounds(a,b):
    return tuple(max(x,y) for x,y in zip(degree(a),degree(b)))


def verify(a,b,certificate):
    try:
        d=bounds(a,b)
        if max(d)>8 or size(a)>63 or size(b)>63: return False
        kind=certificate['kind']
        if kind=='IDENTITY':
            if tuple(certificate['degrees'])!=d: return False
            return all(value(a,p)==value(b,p) for p in product(*(range(k+1) for k in d)))
        if kind=='COUNTEREXAMPLE':
            p=certificate['point']
            return len(p)==3 and all(type(k) is int and abs(k)<=8 for k in p) and value(a,p)!=value(b,p)
    except (ValueError,TypeError,KeyError,IndexError,RecursionError):
        return False
    return False


def certify(a,b):
    # A separate checker uses the grid lemma over Q, not normal().
    if normal(a)==normal(b):
        cert={'kind':'IDENTITY','degrees':bounds(a,b)}
    else:
        point=next((p for p in product(*(range(k+1) for k in bounds(a,b))) if value(a,p)!=value(b,p)),None)
        if point is None: return {'kind':'UNKNOWN'}
        cert={'kind':'COUNTEREXAMPLE','point':point}
    return cert if verify(a,b,cert) else {'kind':'UNKNOWN'}


def run():
    reps={normal(e):e for e in ATOMS}; seen=set(ATOMS)
    proofs=[]; counterexamples=[]; stages=[]; all_equal=0; unknown=0
    beam=list(ATOMS)
    for stage in range(3):
        old=len(reps); generated=0; identities=0
        for op,a,b in product(OPS,beam,beam):
            e=(op,a,b)
            if e in seen or size(e)>31 or max(degree(e))>4: continue
            seen.add(e); generated+=1
            key=normal(e)
            if key in reps:
                identities+=1; all_equal+=1
                if size(e)>size(reps[key]) and len(proofs)<150:
                    cert=certify(e,reps[key]); unknown+=cert['kind']=='UNKNOWN'
                    proofs.append({'left':e,'right':reps[key],'certificate':cert})
            else:
                reps[key]=e
        # Autonomous breadth allocation: prefer representatives with distinct
        # degree / monomial-count profiles, then fill by expression complexity.
        ordered=sorted(reps.values(),key=lambda e:(size(e),repr(e)))
        profiles=set(); chosen=[]
        for e in ordered:
            profile=(degree(e),len(normal(e)))
            if profile not in profiles:
                profiles.add(profile); chosen.append(e)
        beam=list(dict.fromkeys(chosen+ordered))[:(18+6*stage)]
        stages.append({'stage':stage+1,'generated':generated,'new_polynomials':len(reps)-old,'equal_normal_forms':identities,'next_beam':len(beam)})
    ordered=sorted(reps.values(),key=lambda e:(size(e),repr(e)))
    for a,b in zip(ordered[::2],ordered[1::2]):
        if len(counterexamples)>=100: break
        cert=certify(a,b); unknown+=cert['kind']=='UNKNOWN'
        counterexamples.append({'left':a,'right':b,'certificate':cert})
    a=('*',('+','x','y'),'z'); b=('+',('*','x','z'),('*','y','z'))
    c=certify(a,b)
    checks={'all_identity_certificates':bool(proofs) and all(r['certificate']['kind']=='IDENTITY' and verify(r['left'],r['right'],r['certificate']) for r in proofs),
            'all_counterexamples':bool(counterexamples) and all(r['certificate']['kind']=='COUNTEREXAMPLE' and verify(r['left'],r['right'],r['certificate']) for r in counterexamples),
            'distributivity':c['kind']=='IDENTITY' and verify(a,b,c),
            'false_identity_rejected':not verify('x','y',{'kind':'IDENTITY','degrees':(1,1,0)}),
            'understated_degree_rejected':not verify(a,b,{'kind':'IDENTITY','degrees':ZERO}),
            'false_witness_rejected':not verify('x','y',{'kind':'COUNTEREXAMPLE','point':(0,0,0)}),
            'unknown_method_rejected':not verify(a,b,{'kind':'ASSUME'}),
            'invalid_expression_rejected':not verify(('eval','x','y'),b,c),
            'no_unresolved_selected_certificates':unknown==0}
    return {'module':'GENESIS-ECC10','status':'PASS' if all(checks.values()) else 'FAIL','checks':checks,'stages':stages,
            'generated_expressions':len(seen)-len(ATOMS),'distinct_polynomials':len(reps),'equal_normal_forms':all_equal,
            'certified_identities':sum(r['certificate']['kind']=='IDENTITY' for r in proofs),
            'certified_counterexamples':sum(r['certificate']['kind']=='COUNTEREXAMPLE' for r in counterexamples),
            'proofs':proofs,'counterexamples':counterexamples,
            'scope':'Integer polynomial identities in three variables. Finite grid is a proof via the degree bound and univariate root bound applied successively, not statistical sampling. Only selected certificates independently replayed. Bounded grammar and beam; no arbitrary code, target-specific attack, or CORE integration.'}


if __name__=='__main__':
    r=run(); print(json.dumps(r,indent=2,sort_keys=True)); raise SystemExit(0 if r['status']=='PASS' else 1)
