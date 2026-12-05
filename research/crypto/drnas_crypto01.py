"""DRNAS-CRYPTO 0.1: bounded mathematical lab, Python 3.9+.
Toy factorization and finite-field geometry; fixed public SEC2 constants only.
No external key, wallet, signature, address, or network input.
"""
from collections import Counter
from math import isqrt, prod
import json

MAX_TOY = (1 << 32) - 1
P = 2**256 - 2**32 - 977
N = int('FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141', 16)
GX = int('79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798', 16)
GY = int('483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8', 16)

def prime_toy(n):
    return type(n) is int and 2 <= n <= MAX_TOY and all(n % d for d in range(2, isqrt(n)+1))

def factor_toy(n):
    if type(n) is not int or not 2 <= n <= MAX_TOY:
        raise ValueError('Only positive educational integers of at most 32 bits')
    r, f, d = n, [], 2
    while d*d <= r:
        while r % d == 0:
            f.append(d)
            r //= d
        d += 1
    if r > 1:
        f.append(r)
    return f

def verify_factor(n, f):
    return type(n) is int and 2 <= n <= MAX_TOY and bool(f) and all(prime_toy(v) for v in f) and prod(f) == n

def toy_curve(p, a=0, b=7):
    if type(p) is not int or not 5 <= p <= 127 or not prime_toy(p):
        raise ValueError('Toy prime field required: 5..127')
    if (4*a**3 + 27*b*b) % p == 0:
        raise ValueError('Singular curve')
    pts = {(x, y) for x in range(p) for y in range(p) if (y*y-x**3-a*x-b) % p == 0}
    count = len(pts) + 1
    t = p + 1 - count
    occupancy = Counter(x for x, y in pts)
    return {'p': p, 'points_including_infinity': count, 'trace': t,
            'hasse_ok': t*t <= 4*p,
            'reflection_ok': all((x, -y % p) in pts for x, y in pts),
            'x_multiplicity_histogram': dict(sorted(Counter(occupancy.get(x, 0) for x in range(p)).items()))}

def public_curve_report():
    # SEC2 published n and cofactor h=1 are inputs, not an independently counted group order.
    delta = -16*27*7**2 % P
    t = P + 1 - N
    return {'curve': 'secp256k1', 'scope': 'fixed SEC2 public domain parameters',
            'field_bits': P.bit_length(), 'published_order_bits': N.bit_length(),
            'published_cofactor': 1, 'discriminant_nonzero': delta != 0,
            'generator_on_curve': (GY*GY-GX**3-7) % P == 0,
            'modified_point_rejected': ((GY+1)**2-GX**3-7) % P != 0,
            'j_invariant': 0, 'hasse_consistent_with_published_order': t*t <= 4*P,
            'trace_using_published_order': str(t)}

def rejects(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return True
    return False

def run():
    cases = [2, 36, 91, 8051, 65521*65519, 65521**2, 4294967291, MAX_TOY]
    factors = [{'n': n, 'factors': factor_toy(n)} for n in cases]
    for r in factors:
        r['certificate_ok'] = verify_factor(r['n'], r['factors'])
    toy = [toy_curve(p) for p in (5, 11, 17, 19, 31, 43, 61, 97, 127)]
    public = public_curve_report()
    checks = {'all_factor_certificates': all(r['certificate_ok'] for r in factors),
              'wrong_product_rejected': not verify_factor(91, [7, 11]),
              'composite_factor_rejected': not verify_factor(91, [91]),
              'large_input_rejected': rejects(factor_toy, 1 << 32),
              'singular_curve_rejected': rejects(toy_curve, 7),
              'all_toy_hasse': all(r['hasse_ok'] for r in toy),
              'all_toy_reflections': all(r['reflection_ok'] for r in toy),
              'public_domain_checks': all(public[k] for k in ('discriminant_nonzero', 'generator_on_curve', 'modified_point_rejected', 'hasse_consistent_with_published_order'))}
    return {'module': 'DRNAS-CRYPTO-01', 'status': 'PASS' if all(checks.values()) else 'FAIL',
            'checks': checks, 'factorization': factors, 'toy_curves': toy, 'public_curve': public,
            'limitations': 'No RSA-2048 factorization, discrete logarithm search, cryptographic key recovery, proof of hardness, or CORE integration.'}

if __name__ == '__main__':
    report = run()
    print(json.dumps(report, indent=2, sort_keys=True))
    raise SystemExit(0 if report['status'] == 'PASS' else 1)
