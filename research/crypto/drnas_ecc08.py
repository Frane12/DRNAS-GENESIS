"""ECC08: exact primality and order verification for fixed public SEC2 parameters.
Candidate factors from https://safecurves.cr.yp.to/primeproofs.html.
No external key or signature inputs. Standard library only.
"""
from copy import deepcopy
from math import gcd, isqrt
import json
from drnas_ecc05 import P, N, GX, GY
from drnas_ecc06 import fixed_public_audit

# Empty tuple = bounded trial division. Other entries are (prime, exponent, witness).
CERT = {
    53: (), 29: (), 7: (),
    107590001: ((53,1,2),(29,1,2),(7,1,2)),
    20113: (), 1206781: ((20113,1,2),), 7240687: ((1206781,1,2),), 96557: (),
    255515944373312847190720520512484175977: ((107590001,1,2),(7240687,1,2),(96557,1,2)),
    205115282021455665897114700593932402728804164701536103180137503955397371: ((255515944373312847190720520512484175977,1,2),),
    P: ((205115282021455665897114700593932402728804164701536103180137503955397371,1,2),),
    1871: (), 1627771: ((1871,1,2),), 297159362677: ((1627771,1,2),),
    28181: (), 545358713: ((28181,1,2),),
    29047611873442575647497758179: ((297159362677,1,2),(545358713,1,2)),
    341948486974166000522343609283189: ((29047611873442575647497758179,1,2),),
    9349: (), 44706919: ((9349,1,2),), 113: (), 19: (),
    120233: ((113,1,2),(19,1,2)),
    174723607534414371449: ((44706919,1,2),(120233,1,2)),
    N: ((341948486974166000522343609283189,1,2),(174723607534414371449,1,2)),
}


def verify(root, cert, proven=None):
    """Pocklington: F divides m-1, F^2>m, and witnesses for all distinct primes of F."""
    if proven is None: proven = set()
    if root in proven: return True
    if type(root) is not int or root < 2 or root not in cert: return False
    rows = cert[root]
    if not rows:
        ok = root <= 100000 and all(root%d for d in range(2,isqrt(root)+1))
        if ok: proven.add(root)
        return ok
    F, seen = 1, set()
    for q,e,a in rows:
        if not (type(q) is type(e) is type(a) is int and 2 <= q < root and 1 <= e <= root.bit_length() and 1 < a < root and q not in seen): return False
        seen.add(q)
        if not verify(q,cert,proven): return False
        F *= q**e
        if (root-1)%F: return False
        if pow(a,root-1,root)!=1 or gcd(pow(a,(root-1)//q,root)-1,root)!=1: return False
    if F*F <= root: return False
    proven.add(root)
    return True


def run():
    proven = set()
    p_ok, n_ok = verify(P,CERT,proven), verify(N,CERT,proven)
    # The group audit uses only the fixed standard generator and order.
    a = fixed_public_audit()['checks']
    radius = isqrt(4*P)
    lower, upper = P+1-radius, P+1+radius
    order_ok = (p_ok and n_ok and a['nonsingular'] and a['generator_on_curve']
                and a['published_n_times_G_is_identity'] and lower > 0
                and lower <= N <= upper and 2*N > upper)
    wrong_witness = deepcopy(CERT)
    q,e,_ = wrong_witness[P][0]
    wrong_witness[P] = ((q,e,1),)
    missing = deepcopy(CERT); del missing[q]
    short = deepcopy(CERT); short[N] = short[N][:1]
    duplicate = deepcopy(CERT); duplicate[N] += duplicate[N][:1]
    checks = {'p_proven_prime':p_ok,'n_proven_prime':n_ok,
              'all_certificate_nodes_verified':proven==set(CERT),
              'generator_on_curve':a['generator_on_curve'], 'nonsingular':a['nonsingular'],
              'nG_identity':a['published_n_times_G_is_identity'],
              'exact_group_order':order_ok,
              'bad_witness_rejected':not verify(P,wrong_witness),
              'missing_node_rejected':not verify(P,missing),
              'insufficient_F_rejected':not verify(N,short),
              'duplicate_factor_rejected':not verify(N,duplicate),
              'composite_leaf_rejected':not verify(91,{91:()})}
    return {'module':'DRNAS-ECC08','status':'PASS' if all(checks.values()) else 'FAIL',
            'checks':checks,'certificate_nodes':len(CERT),'verified_nodes':len(proven),
            'pocklington_nodes':sum(bool(x) for x in CERT.values()),
            'witness_count':sum(len(x) for x in CERT.values()),
            'hasse_lower':str(lower),'hasse_upper':str(upper),
            'group_order':str(N) if order_ok else None,'cofactor':1 if order_ok else None,
            'certificate':{str(k):[[str(q),e,a] for q,e,a in rows] for k,rows in CERT.items()},
            'scope':'Exact arithmetic proof of primality and order using Pocklington, Lagrange and Hasse. Not a proof of ECDLP hardness.'}


if __name__ == '__main__':
    report=run()
    print(json.dumps(report,indent=2,sort_keys=True))
    raise SystemExit(0 if report['status']=='PASS' else 1)
