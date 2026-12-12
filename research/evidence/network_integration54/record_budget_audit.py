"""Exact reference controls for NETWORK-INTEGRATION54, not a CORE or PDE run."""
from fractions import Fraction as F
from random import Random
import json


def audit():
    rng = Random(5401)
    checks = 0
    for _ in range(1000):
        x = [F(rng.randint(-20, 20), rng.randint(1, 10)) for _ in range(8)]
        y = [F(rng.randint(-20, 20), rng.randint(1, 10)) for _ in range(8)]
        a, b = sum(t*t for t in x), sum(t*t for t in y)
        c = sum(s*t for s, t in zip(x, y))
        assert a*b >= c*c
        total = sum((s+t)**2 for s, t in zip(x, y))
        assert total == a+b+2*c
        # Exact squared form of Minkowski; no square-root rounding.
        if total > a+b:
            assert (total-a-b)**2 <= 4*a*b
        checks += 1
    rows = []
    # Disjoint annuli: fixed E and Z, moments scale as lambda^j.
    for lam in (4, 8, 16, 32, 64, 128, 256, 1024):
        mass = F(1, lam*lam-1)
        assert 1-mass+mass == 1
        assert 1-mass+mass*lam**2 == 2
        assert 1-mass+mass*lam**4 == lam**2+2
        ratio = mass*lam**5/(lam**2+2)
        assert ratio >= F(lam, 2)
        rows.append([lam, float(ratio)])
    # In log-energy coordinate x=1+log(A0/A), the antiderivative
    # of x^-p is -x^(1-p)/(p-1); verify rational endpoint telescoping.
    budget_checks = 0
    for p in (2, 3, 4, 5):
        total = F(0)
        for x in range(1, 101):
            piece = (F(1, x**(p-1))-F(1, (x+1)**(p-1)))/(p-1)
            assert piece > 0
            total += piece
            assert total+F(1, (p-1)*(x+1)**(p-1)) == F(1, p-1)
            budget_checks += 1
    return {"minkowski_exact_controls": checks, "moment_controls": rows,
            "budget_telescoping_checks": budget_checks,
            "scope": "reference algebra only; no new NS trajectory", "global_R3": "UNKNOWN"}


if __name__ == "__main__":
    print(json.dumps(audit(), sort_keys=True))
