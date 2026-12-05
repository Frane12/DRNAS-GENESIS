"""ECC03: bounded j=0 geometry, twist classes and CM trace certificates.
No external inputs or cryptographic key operations. Python standard library.
"""
from collections import Counter
from math import gcd, isqrt
import json

LIMIT = 251


def prime(p):
    return p >= 2 and all(p % k for k in range(2, isqrt(p) + 1))


def norm_witness(p, t):
    d = 4*p - t*t
    if d < 0 or d % 3:
        return None
    v = isqrt(d // 3)
    return v if 3*v*v == d and (t-v) % 2 == 0 else None


def cm_traces(t, v):
    return sorted([t, -t, (t+3*v)//2, -(t+3*v)//2,
                   (t-3*v)//2, -(t-3*v)//2])


def count_reference(p, b):
    # Independently count solutions with multiplicities of squared y.
    squares = Counter(y*y % p for y in range(p))
    return 1 + sum(squares[(x**3+b) % p] for x in range(p))


def count_character(p, b):
    residues = {y*y % p for y in range(1, p)}
    values = [(x**3+b) % p for x in range(p)]
    return p + 1 + sum(0 if z == 0 else 1 if z in residues else -1 for z in values)


def main():
    checks = dict.fromkeys(('class_sizes', 'reference_agreement', 'inert_trace_zero',
                           'split_cm_norm', 'six_trace_orbit', 'twist_sum',
                           'hasse', 'invalid_certificate_rejected'), True)
    totals = Counter(fields=0, curves=0, classes=0, split_fields=0,
                     inert_fields=0, split_curves=0, inert_curves=0)
    samples = []
    for p in range(5, LIMIT + 1):
        if not prime(p):
            continue
        totals['fields'] += 1
        g = gcd(6, p-1)
        classes = {}
        for b in range(1, p):
            c = pow(b, (p-1)//g, p)
            classes.setdefault(c, []).append(b)
        totals['curves'] += p-1
        totals['classes'] += len(classes)
        checks['class_sizes'] &= len(classes) == g and all(len(bs) == (p-1)//g for bs in classes.values())
        traces = []
        for bs in classes.values():
            count = count_character(p, bs[0])
            t = p+1-count
            traces.append(t)
            checks['reference_agreement'] &= all(count_reference(p,b) == count for b in bs)
            checks['hasse'] &= t*t <= 4*p
            if p % 3 == 1:
                checks['split_cm_norm'] &= norm_witness(p,t) is not None
        if p % 3 == 1:
            totals['split_fields'] += 1
            totals['split_curves'] += p-1
            t = traces[0]
            v = norm_witness(p,t)
            checks['six_trace_orbit'] &= v is not None and sorted(traces) == cm_traces(t,v)
        else:
            totals['inert_fields'] += 1
            totals['inert_curves'] += p-1
            checks['inert_trace_zero'] &= all(t == 0 for t in traces)
        checks['twist_sum'] &= sum(traces) == 0
        if p in (7, 13, 19, 31, 97, 127, 241, 251):
            samples.append({'p':p, 'classes':g, 'traces':sorted(traces),
                            'orders':sorted(p+1-t for t in traces)})
    # NEMESIS: Hasse alone does not guarantee a CM trace for j=0.
    p, t = 31, 0
    counterexample = {'p':p, 'trace':t, 'hasse':t*t <= 4*p,
                      'cm_witness':norm_witness(p,t)}
    checks['invalid_certificate_rejected'] = counterexample['hasse'] and counterexample['cm_witness'] is None
    return {'module':'DRNAS-ECC03', 'status':'PASS' if all(checks.values()) else 'FAIL',
            'checks':checks, 'totals':dict(totals), 'samples':samples,
            'nemesis':counterexample,
            'scope':'Exhaustive b != 0, prime fields 5..251. CM norm and twist-class identities; no cryptographic key recovery, no proof of hardness.'}


if __name__ == '__main__':
    report = main()
    print(json.dumps(report, indent=2, sort_keys=True))
    raise SystemExit(0 if report['status'] == 'PASS' else 1)
