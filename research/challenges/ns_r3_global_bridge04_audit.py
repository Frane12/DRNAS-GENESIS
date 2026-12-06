"""Exact finite checks of the concentration and switching estimates."""
from fractions import Fraction as F
from itertools import combinations, product
import json
import sympy as sp


def largest_mass(values, volume):
    return max(sum(values[i] for i in subset)
               for subset in combinations(range(len(values)), volume))


def audit_concentration():
    count = 0
    detects_omitted_volume = False
    for values in product(range(4), repeat=5):
        high_count = sum(x > 0 for x in values)
        for volume in range(1, 6):
            mass = largest_mass(values, volume)
            height = F(mass, volume)
            excess = sum(max(x - height, 0) for x in values)
            assert excess <= mass
            assert sum(values) <= mass + height * high_count
            detects_omitted_volume |= sum(values) > mass
            count += 1
    assert detects_omitted_volume
    return count


def audit_switching():
    count = 0
    for d1, d2, b1, b2 in product(range(5), repeat=4):
        assert min(d1+b1, d2+b2) <= max(d1, d2) + min(b1, b2)
        count += 1
    # On windows of length 2^-j, each separate bad budget pays one unit
    # infinitely often, while the joint minimum is zero at every time.
    budgets = [F(0), F(0)]
    for j in range(1, 65):
        values = [2**j, 0] if j % 2 else [0, 2**j]
        assert min(values) == 0
        for i in range(2):
            budgets[i] += F(values[i], 2**j)
    assert budgets == [32, 32]
    return count


def audit_local_datum():
    x = sp.Matrix(sp.symbols("x y z", real=True))
    a, omega = sp.symbols("a omega", positive=True)
    u = sp.Matrix([-(a*x[0]+omega*x[1])/2, (omega*x[0]-a*x[1])/2, a*x[2]])

    def curl(v):
        return sp.Matrix([sp.diff(v[(j+2)%3], x[(j+1)%3])
                          - sp.diff(v[(j+1)%3], x[(j+2)%3]) for j in range(3)])

    assert sp.simplify(curl(u.cross(x)/3)-u) == sp.zeros(3, 1)
    assert sp.trace(u.jacobian(x)) == 0
    assert curl(u) == sp.Matrix([0, 0, omega])
    strain = (u.jacobian(x) + u.jacobian(x).T)/2
    assert strain[2, 2] == a

if __name__ == "__main__":
    audit_local_datum()
    print(json.dumps(dict(concentration_cases=audit_concentration(),
                          switching_cases=audit_switching(),
                          local_affine_identities=4, scalar_alternating_windows=64,
                          status="PASS_EXACT_ALGEBRA_ONLY",
                          universal_regularity="UNKNOWN")))
