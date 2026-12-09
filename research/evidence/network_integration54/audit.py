"""Research-only exact algebra checks; no PDE trajectory or native CORE certificate."""
from fractions import Fraction as F
from random import Random
import json


def audit():
    rng = Random(54)
    checked = 0
    for _ in range(300):
        r = list(range(1, 10))
        u = [rng.randrange(-5, 6) for _ in r]
        v = [rng.randrange(-5, 6) for _ in r]
        uu = sum(x*x for x in u)
        if not uu:
            continue
        uv = sum(x*y for x, y in zip(u, v))
        n = [uu*y - uv*x for x, y in zip(u, v)]
        assert sum(x*y for x, y in zip(u, n)) == 0
        z = F(sum(k*k*x*x for k, x in zip(r, u)), 2)
        q = sum(k**4*x*x for k, x in zip(r, u))
        p = sum(k*k*x*y for k, x, y in zip(r, u, n))
        j_all = sum(F(y*y, k) for k, y in zip(r, n))
        for cut in range(1, 10):
            lo = sum(k**4*x*x for k, x in zip(r, u) if k <= cut)
            mh = sum(k**5*x*x for k, x in zip(r, u) if k > cut)
            jh = sum(F(y*y, k) for k, y in zip(r, n) if k > cut)
            assert p*p <= 2*(lo*cut*j_all + mh*jh)
            for nu in (F(1, 50), F(2, 25), F(1)):
                flux = p - nu*q
                assert F(p*p, q)/z == 4*nu*flux/z + (p-2*nu*q)**2/(q*z)
            checked += 1
    return {"scope": "finite exact algebra only", "cut_checks": checked,
            "cost_identity_checks": 3*checked, "native_core": "NOT_RUN",
            "global_R3": "UNKNOWN"}


if __name__ == "__main__":
    print(json.dumps(audit(), sort_keys=True))
