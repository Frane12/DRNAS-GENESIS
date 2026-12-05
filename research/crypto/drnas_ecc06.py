"""GENESIS-ECC06: bounded hypothesis generation and public parameter validation.
No external key, signature, wallet, address, or network inputs. Standard library.
Toy mathematical statements are never promoted to cryptographic conclusions.
"""
from collections import Counter
from itertools import combinations
from math import gcd, isqrt
import json
from drnas_ecc05 import P, N, GX, GY, audit

FEATURES = ('quadratic_class', 'cubic_class', 'is_cube', 'parity_b', 'sixth_class')
TARGETS = ('point_count', 'abs_trace', 'count_mod2', 'count_mod3', 'count_prime')


def prime_small(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def count_reference(p, b):
    squares = Counter(y*y % p for y in range(p))
    return 1 + sum(squares[(x*x*x+b) % p] for x in range(p))


def count_character(p, b):
    total = p+1
    for x in range(p):
        c = pow((x*x*x+b) % p, (p-1)//2, p)
        total += -1 if c == p-1 else c
    return total


def dataset(lo, hi):
    records = []
    for p in range(lo, hi+1):
        if p < 5 or not prime_small(p):
            continue
        for b in range(1, p):
            count = count_reference(p, b)
            if count != count_character(p, b):
                raise ArithmeticError('independent counting disagreement')
            cub = pow(b, (p-1)//gcd(3,p-1), p)
            records.append(dict(p=p,b=b,quadratic_class=pow(b,(p-1)//2,p),
                                cubic_class=cub,is_cube=cub==1,parity_b=b%2,
                                sixth_class=pow(b,(p-1)//gcd(6,p-1),p),
                                point_count=count,abs_trace=abs(p+1-count),
                                count_mod2=count%2,count_mod3=count%3,
                                count_prime=prime_small(count)))
    return records


def candidate_set():
    for width in range(3):
        for features in combinations(FEATURES,width):
            for target in TARGETS:
                yield features, target


def evaluate(features, target, records):
    groups, witness = {}, None
    pairs = 0
    for r in records:
        k = (r['p'],)+tuple(r[f] for f in features)
        if k not in groups:
            groups[k] = (r, 1)
            continue
        prev, count = groups[k]
        pairs += count
        groups[k] = (prev, count+1)
        if witness is None and prev[target] != r[target]:
            witness = {'p':r['p'],'b1':prev['b'],'b2':r['b'],
                       'value1':prev[target],'value2':r[target]}
    return {'status':'REFUTED' if witness else 'FINITE_ONLY' if pairs else 'VACUOUS',
            'same_feature_pairs':pairs,'witness':witness}


def mr_fixed(n):
    # Corroboration only: a finite list of MR bases is not a 256-bit primality proof.
    d, s = n-1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a,d,n)
        if x in (1,n-1):
            continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1:
                break
        else:
            return False
    return True


def fixed_public_audit():
    # Only the standard public generator and the published group order are used.
    base = audit()['checks']
    G = (GX,GY)
    def add(A,B):
        if A is None: return B
        if B is None: return A
        x,y = A; u,v = B
        if x == u and (y+v)%P == 0: return None
        if x == u: m = 3*x*x*pow(2*y,-1,P)%P
        else: m = (v-y)*pow(u-x,-1,P)%P
        z = (m*m-x-u)%P
        return z,(m*(x-z)-y)%P
    R = None
    for bit in bin(N)[2:]:
        R = add(R,R)
        if bit == '1': R = add(R,G)
    checks = dict(base, p_probable_prime_12_bases=mr_fixed(P),
                  n_probable_prime_12_bases=mr_fixed(N),
                  published_n_times_G_is_identity=R is None,
                  hasse_unique_positive_multiple=2*N > P+1+isqrt(4*P),
                  corrupted_generator_rejected=((GY+1)**2-GX**3-7)%P != 0)
    return {'checks':checks,'scope':'Fixed public secp256k1 parameters; exact arithmetic checks. Primality screening is not a proof.',
            'conditional_order_statement':'If p and n are prime, nonidentity G, nG=O, and Hasse uniqueness imply #E(F_p)=n.',
            'security_conclusion':'UNKNOWN: parameter validation does not establish ECDLP hardness.'}


def run():
    train, holdout = dataset(5,61), dataset(257,401)
    results = []
    for features,target in candidate_set():
        t = evaluate(features,target,train)
        h = evaluate(features,target,holdout) if t['status']=='FINITE_ONLY' else None
        results.append({'features':features,'target':target,'train':t,'holdout':h})
    # Every proposed statement is finite-scope; NHC recognizes a known theorem separately.
    survivor = [r for r in results if r['holdout'] and r['holdout']['status']=='FINITE_ONLY']
    counts = Counter('TRAIN_REFUTED' if r['train']['status']=='REFUTED' else
                     'HOLDOUT_REFUTED' if r['holdout'] and r['holdout']['status']=='REFUTED' else
                     'FINITE_ONLY' if r in survivor else 'VACUOUS' for r in results)
    # Recompute witnesses from records whose point counts were independently checked.
    witnesses_ok = True
    for r in results:
        for phase in ('train','holdout'):
            ev = r[phase]
            if ev and ev['witness']:
                w=ev['witness']; ds=train if phase=='train' else holdout
                a,b=(next(x for x in ds if x['p']==w['p'] and x['b']==w[key]) for key in ('b1','b2'))
                witnesses_ok &= all(a[f]==b[f] for f in r['features']) and a[r['target']]!=b[r['target']]
    public = fixed_public_audit()
    known = next(r for r in results if r['features']==('sixth_class',) and r['target']=='point_count')
    checks = {'disjoint_field_sets':not ({r['p'] for r in train}&{r['p'] for r in holdout}),
              'nontrivial_candidates_refuted':counts['TRAIN_REFUTED']+counts['HOLDOUT_REFUTED']>0,
              'all_counterexamples_rechecked':witnesses_ok,
              'known_isomorphism_theorem_consistent':known['holdout']['status']=='FINITE_ONLY',
              'public_parameter_checks':all(public['checks'].values())}
    return {'module':'GENESIS-ECC06','status':'PASS' if all(checks.values()) else 'FAIL',
            'checks':checks,'train_curves':len(train),'holdout_curves':len(holdout),
            'candidate_count':len(results),'outcomes':dict(counts),'hypotheses':results,
            'known_theorem':'If b2/b1=u^6, (x,y)->(u^2*x,u^3*y) is an isomorphism, preserving point count.',
            'public_audit':public,'scope':'Predetermined disjoint toy fields, no key recovery, no security claims from toy results. Standalone research controller, not integrated CORE.'}


if __name__ == '__main__':
    report=run()
    print(json.dumps(report,indent=2,sort_keys=True))
    raise SystemExit(0 if report['status']=='PASS' else 1)
