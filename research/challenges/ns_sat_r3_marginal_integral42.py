#!/usr/bin/env python3
"""Conditional exact integral refinement for the MARGINAL41 heat envelope.

For x=|xi_1| the inherited marginal density is <=4 on [1,2], of mass 1.
The saturated interval [1,5/4] bounds decreasing heat integrands. The
normalized double integral of 2/(x*x+y*y) on this interval bounds the
integrated comparison coefficient divided by the original K. This kernel
is separately convex: d_xx=4*(3*x*x-y*y)/(x*x+y*y)**3, with numerator
factor >=23/16 (and symmetrically in y). Tensor composite trapezoid is
therefore an upper bound; tensor midpoint is a lower bound. This is NOT a
pointwise trapezoidal bound on the time-dependent heat integrand.
No changed PDE, no new native decision, no NHC or universal claim.
"""
from fractions import Fraction as Q
import json
import unittest

SIZES = (1, 2, 4, 8, 16)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def upper(n):
    require(type(n) is int and n in SIZES, "partition")
    x = [1 + Q(i, 4*n) for i in range(n+1)]
    w = [Q(1, 2)] + [Q(1)]*(n-1) + [Q(1, 2)]
    return sum((2*wi*wj/(a*a+b*b)
                for a, wi in zip(x,w) for b, wj in zip(x,w)), Q(0))/n**2


def independent_upper(n):
    require(type(n) is int and n in SIZES, "partition")
    # Sum the four corners separately for each rectangle using integer nodes.
    return sum((Q(8, (4*n+i+p)**2+(4*n+j+q)**2)
                for i in range(n) for j in range(n)
                for p in (0,1) for q in (0,1)), Q(0))


def lower(n):
    require(type(n) is int and n in SIZES, "partition")
    return sum((Q(128, (8*n+2*i+1)**2+(8*n+2*j+1)**2)
                for i in range(n) for j in range(n)), Q(0))


def old_left(n):
    require(type(n) is int and n in SIZES, "partition")
    return sum((Q(32, (4*n+i)**2+(4*n+j)**2)
                for i in range(n) for j in range(n)), Q(0))


def refine(K, K1, n=8):
    """Preserve the audited old admission Q; only improve int k(t) <= K2.

    Call only after MARGINAL41 row replay. The old K1 must agree exactly
    with its N=8 left-endpoint envelope. The local pointwise bound 2*nu*K
    stays unchanged. A future radius recomputation requires its own audit.
    """
    require(isinstance(K,Q) and isinstance(K1,Q) and K>0, "rational clock")
    require(K1 == K*old_left(8), "old clock provenance")
    c=upper(n)
    require(c==independent_upper(n) and 0<lower(n)<c<old_left(8), "quadrature")
    require(Q(3)-Q(5,4)**2==Q(23,16)>0, "convexity reserve")
    return K*c


class Controls(unittest.TestCase):
    def test_exact_replay(self):
        for n in SIZES:
            self.assertEqual(upper(n),independent_upper(n))
            self.assertLess(lower(n),upper(n))
            self.assertLess(upper(n),old_left(n))
    def test_refinement_monotonicity(self):
        for a,b in zip(SIZES,SIZES[1:]):
            self.assertLess(upper(b),upper(a))
            self.assertGreater(lower(b),lower(a))
        self.assertLess(upper(1),old_left(8))
    def test_clock_provenance(self):
        for K in (Q(1,100),Q(1),Q(20),Q(10**10)):
            self.assertEqual(refine(K,K*old_left(8)),K*upper(8))
        for a,b in ((Q(0),Q(0)),(Q(1),Q(1)),(Q(1),Q(0))):
            with self.assertRaises(ValueError):
                refine(a,b)
        for n in (0,3,True,32):
            with self.assertRaises(ValueError):
                upper(n)
    def test_occupation_envelope(self):
        # Synthetic exact arithmetic only, not an actual trajectory/worker.
        K=Q(5); K1=K*old_left(8); K2=refine(K,K1)
        for eps in (Q(1,100),Q(1,10)):
            for q in (Q(1,5),Q(1,4)):
                for fn in (Q(0),Q(1,10)):
                    d=Q(1,2)
                    self.assertLess((eps+q*K2+fn)/d,(eps+q*K1+fn)/d)


if __name__ == "__main__":
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(Controls)
    result=unittest.TextTestRunner(verbosity=2).run(suite)
    if not result.wasSuccessful():
        raise SystemExit(1)
    c=upper(8); old=old_left(8)
    print(json.dumps({"scope":"R3_SINGLE_PACKET_INTEGRAL_ARITHMETIC_ONLY",
        "old_factor":str(old),"new_factor":str(c),"lower_factor":str(lower(8)),
        "relative_reduction":str(1-c/old),"test_groups":result.testsRun,
        "native_decision":"NOT_RUN","analytic_review":"PENDING",
        "registered_nhc_certificate":False,"universal_regularity":"UNKNOWN"},sort_keys=True))
