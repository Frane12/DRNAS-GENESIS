"""ECC04: exact endomorphism identities on fixed small quadratic fields.
Mathematics-only lab: no external keys, parameters, or discrete-log search.
"""
import json
from collections import Counter


class Field:
    def __init__(self, p):
        if p not in (5, 7, 11, 13, 17, 19):
            raise ValueError('fixed educational fields only')
        self.p = p
        self.d = next(i for i in range(2, p) if pow(i, (p-1)//2, p) == p-1)

    def add(self, a, b):
        p = self.p
        return (a%p+b%p)%p + p*((a//p+b//p)%p)

    def neg(self, a):
        p = self.p
        return (-a%p) + p*((-(a//p))%p)

    def sub(self, a, b):
        return self.add(a, self.neg(b))

    def mul(self, a, b):
        p = self.p
        x, y = a%p, a//p
        u, v = b%p, b//p
        return (x*u+self.d*y*v)%p + p*((x*v+y*u)%p)

    def inv(self, a):
        p = self.p
        x, y = a%p, a//p
        z = pow((x*x-self.d*y*y)%p, -1, p)
        return x*z%p + p*((-y*z)%p)

    def power(self, a, n):
        r = 1
        while n:
            if n & 1:
                r = self.mul(r, a)
            a = self.mul(a, a)
            n >>= 1
        return r


class Curve:
    def __init__(self, p, b):
        self.f = Field(p)
        self.p, self.b = p, b
        self.zeta = next(z for z in range(2, p*p) if self.f.power(z, 3) == 1)

    def points(self):
        f, p = self.f, self.p
        squares = {}
        for y in range(p*p):
            squares.setdefault(f.mul(y, y), []).append(y)
        return [None] + [(x, y) for x in range(p*p)
                         for y in squares.get(f.add(f.power(x, 3), self.b), [])]

    def neg(self, A):
        return None if A is None else (A[0], self.f.neg(A[1]))

    def add(self, A, B):
        if A is None:
            return B
        if B is None:
            return A
        f = self.f
        x, y = A
        u, v = B
        if x == u:
            if f.add(y, v) == 0:
                return None
            m = f.mul(f.mul(3, f.mul(x, x)), f.inv(f.mul(2, y)))
        else:
            m = f.mul(f.sub(v, y), f.inv(f.sub(u, x)))
        z = f.sub(f.sub(f.mul(m, m), x), u)
        return z, f.sub(f.mul(m, f.sub(x, z)), y)

    def scale(self, k, A):
        if k < 0:
            return self.scale(-k, self.neg(A))
        R = None
        while k:
            if k & 1:
                R = self.add(R, A)
            A = self.add(A, A)
            k >>= 1
        return R

    def rho(self, A):
        return None if A is None else (self.f.mul(self.zeta, A[0]), A[1])

    def pi(self, A):
        return None if A is None else tuple(self.f.power(x, self.p) for x in A)


def run():
    checks = dict.fromkeys(('field_inverse', 'rho_order3', 'rho_polynomial',
                           'frobenius_polynomial', 'frobenius_fixed_points',
                           'extension_count', 'operator_relation', 'homomorphism',
                           'wrong_trace_rejected', 'wrong_commutation_rejected'), True)
    totals = Counter()
    records, nemesis = [], []
    for p in (5, 7, 11, 13, 17, 19):
        f = Field(p)
        checks['field_inverse'] &= all(f.mul(x, f.inv(x)) == 1 for x in range(1, p*p))
        for b in (1, 2, 3):
            E = Curve(p, b)
            pts = E.points()
            count1 = 1 + sum((y*y-x**3-b)%p == 0 for x in range(p) for y in range(p))
            t = p+1-count1
            totals['curves'] += 1
            totals['points'] += len(pts)
            checks['extension_count'] &= len(pts) == (p+1)**2-t*t
            checks['frobenius_fixed_points'] &= sum(E.pi(A)==A for A in pts) == count1
            wrong_trace, wrong_commutation = None, None
            anchors = pts[:4]
            for A in pts:
                B, C = E.rho(A), E.pi(A)
                B2, C2 = E.rho(B), E.pi(C)
                checks['rho_order3'] &= E.rho(B2) == A
                checks['rho_polynomial'] &= E.add(E.add(A,B),B2) is None
                R = E.add(C2, E.scale(p,A))
                checks['frobenius_polynomial'] &= E.add(R,E.scale(-t,C)) is None
                checks['operator_relation'] &= E.pi(B) == (E.rho(C) if p%3==1 else E.rho(E.rho(C)))
                if A is not None and wrong_trace is None and E.add(R,E.scale(-t-1,C)) is not None:
                    wrong_trace = A
                if p%3==2 and wrong_commutation is None and E.pi(B) != E.rho(C):
                    wrong_commutation = A
                for Q in anchors:
                    S = E.add(A,Q)
                    checks['homomorphism'] &= E.rho(S)==E.add(B,E.rho(Q)) and E.pi(S)==E.add(C,E.pi(Q))
                    totals['homomorphism_pairs'] += 1
            checks['wrong_trace_rejected'] &= wrong_trace is not None
            if p%3==2:
                checks['wrong_commutation_rejected'] &= wrong_commutation is not None
                nemesis.append({'p':p,'b':b,'false_relation':'pi rho = rho pi','witness':wrong_commutation})
            records.append({'p':p,'b':b,'count_base':count1,'count_extension':len(pts),'trace':t,
                            'operator_relation':'commute' if p%3==1 else 'conjugate'})
    return {'module':'DRNAS-ECC04','status':'PASS' if all(checks.values()) else 'FAIL',
            'checks':checks,'totals':dict(totals),'curves':records,'nemesis':nemesis,
            'scope':'All points on 18 fixed curves over F_p^2, p <= 19; homomorphisms tested against 4 anchors. No real cryptographic inputs or hardness claims.'}


if __name__ == '__main__':
    report = run()
    print(json.dumps(report, indent=2, sort_keys=True))
    raise SystemExit(0 if report['status']=='PASS' else 1)
