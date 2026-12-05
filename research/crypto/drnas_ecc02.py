"""DRNAS ECC02: exhaustive toy-curve geometry and fixed public invariants.
No external key inputs, private scalar recovery, or discrete logarithm search.
Standard library only. Run: python3 drnas_ecc02.py
"""
import json
from math import gcd, isqrt

P = 2**256 - 2**32 - 977
N = int('FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141', 16)


def prime(p):
    return p >= 2 and all(p % k for k in range(2, isqrt(p)+1))


def character(x, p):
    r = pow(x % p, (p-1)//2, p)
    return -1 if r == p-1 else r


def points(p, b):
    return [None] + [(x, y) for x in range(p) for y in range(p)
                     if (y*y-x**3-b) % p == 0]


def add(A, B, p):
    if A is None:
        return B
    if B is None:
        return A
    x, y = A
    u, v = B
    if x == u and (y+v) % p == 0:
        return None
    if x == u:
        m = 3*x*x*pow(2*y, -1, p) % p
    else:
        m = (v-y)*pow(u-x, -1, p) % p
    z = (m*m-x-u) % p
    return z, (m*(x-z)-y) % p


def group_audit(pts, p):
    index = {A:i for i,A in enumerate(pts)}
    size = len(pts)
    table = [[index[add(A, B, p)] for B in pts] for A in pts]
    identity = all(table[0][i] == table[i][0] == i for i in range(size))
    inverse = all(0 in row for row in table)
    commutative = all(table[i][j] == table[j][i] for i in range(size) for j in range(size))
    associative = all(table[table[i][j]][k] == table[i][table[j][k]]
                      for i in range(size) for j in range(size) for k in range(size))
    return identity and inverse and commutative and associative, size**3


def main():
    fields = [p for p in range(5, 128) if prime(p)]
    checks = dict.fromkeys(('character_count', 'hasse', 'class2_count', 'class1_mod3',
                           'parity', 'twist_sum', 'scale_isomorphism', 'group_laws'), True)
    totals = {'curves': 0, 'class2_curves': 0, 'class1_curves': 0,
              'group_audits': 0, 'associativity_triples': 0}
    samples = []
    counterexample = None
    for p in fields:
        counts = {b: len(points(p,b)) for b in range(1,p)}
        d = next(k for k in range(2,p) if character(k,p) == -1)
        for b, count in counts.items():
            totals['curves'] += 1
            checks['character_count'] &= count == p+1+sum(character(x**3+b,p) for x in range(p))
            checks['hasse'] &= (p+1-count)**2 <= 4*p
            if p % 3 == 2:
                totals['class2_curves'] += 1
                checks['class2_count'] &= count == p+1
            else:
                totals['class1_curves'] += 1
                checks['class1_mod3'] &= count % 3 == (0 if character(b,p)==1 else 1)
            roots = sum((x**3+b)%p == 0 for x in range(p))
            checks['parity'] &= count % 2 == (1+roots) % 2
            checks['twist_sum'] &= count+counts[d**3*b%p] == 2*(p+1)
            checks['scale_isomorphism'] &= all(count == counts[u**6*b%p] for u in range(1,p))
            if p <= 19:
                ok, triples = group_audit(points(p,b),p)
                checks['group_laws'] &= ok
                totals['group_audits'] += 1
                totals['associativity_triples'] += triples
        if 7 % p:
            samples.append({'p':p, 'count_b7':counts[7%p], 'reference':p+1})
        if counterexample is None:
            different = next(((b,c) for b,c in counts.items() if c != p+1),None)
            if different:
                b,c = different
                other = next(k for k,v in counts.items() if v != c)
                counterexample = {'p':p,'b1':b,'count1':c,'b2':other,'count2':counts[other], 'j1':0,'j2':0}
    public = {'curve':'secp256k1', 'p_mod_3':P%3, 'published_order_mod_3':N%3,
              'j':0, 'nonsingular':(-16*27*49)%P != 0,
              'hasse_consistency':(P+1-N)**2 <= 4*P,
              'scope':'Only fixed published parameters; group order is not independently computed.'}
    checks['public_consistency'] = public['nonsingular'] and public['hasse_consistency']
    checks['universal_count_counterexample_found'] = counterexample is not None
    return {'module':'DRNAS-ECC02','status':'PASS' if all(checks.values()) else 'FAIL',
            'checks':checks,'totals':totals,'fields':fields,'samples':samples,
            'nemesis_counterexample':counterexample,'public_parameters':public,
            'scope':'All nonsingular y^2=x^3+b over prime fields 5..127; full group audit for p<=19. No cryptographic hardness inference, key recovery or CORE integration.'}


if __name__ == '__main__':
    result=main()
    print(json.dumps(result, indent=2, sort_keys=True))
    raise SystemExit(0 if result['status']=='PASS' else 1)
