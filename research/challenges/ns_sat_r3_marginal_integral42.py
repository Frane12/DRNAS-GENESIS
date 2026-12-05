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



def occupation_refine(nu,b,a,eps,q,K,K1,fn,mass):
    """Refine occupation only after original strict admission; no new SAT solve.

    X <= q < b is already certified. Independently reapply Young with
    a' > 0 and d'=nu-q-a' > 0, not the conservative nu-b-a.
    J/a'=K*a/a', refined integrated coefficient K2*a/a'.
    The complete residual Fn is retained. Optimize over a finite rational
    catalog by arithmetic, not a native decision or global optimality.
    """
    require(all(isinstance(x,Q) for x in (nu,b,a,eps,q,K,K1,fn,mass)),
            "rational occupation inputs")
    d0=nu-b-a
    require(nu>0 and b>0 and a>0 and d0>0 and 0<=eps<=q<b and
            K>0 and fn>=0 and mass>0,"strict original premises")
    K2=refine(K,K1)
    c0=(eps+q*K1+fn)/d0
    c2=(eps+q*K2+fn)/d0
    def windows(d,t,c):
        opts=[]
        # Either global or localized envelope, without resetting the error.
        for base,slope,label in (
            (2*c,6*mass,"total"),
            (2*q/d,6*mass+4*nu*(q*K*a/t+fn)/d,"local")):
            if base<1:
                h=(1-base)/(2*slope)
                beta=base+slope*h
                require(h>0 and beta<1,"strict window")
                opts.append((h,beta,label,t))
        return opts
    original=windows(d0,a,c0)
    options=windows(d0,a,c2)
    choices=[]
    for t in sorted({a}|{(nu-q)*Q(i,16) for i in range(1,16)}):
        d=nu-q-t
        require(d>0 and t>0,"positive revised reserve")
        c=(eps+q*K2*a/t+fn)/d
        choices.append((c,t))
        options.extend(windows(d,t,c))
    best_c,best_a=min(choices)
    require(best_c<=c2<=c0,"monotone occupation cap")
    old=max(original,default=None)
    new=max(options,default=None)
    require(old is None or (new is not None and new[0]>=old[0]),"lost window")
    return dict(C_original=str(c0),C_integral=str(c2),C_refined=str(best_c),
                young_for_C=str(best_a),old_h=str(old[0]) if old else None,
                h=str(new[0]) if new else None,beta_upper=str(new[1]) if new else None,
                window_method=new[2] if new else None,
                young_for_h=str(new[3]) if new else None,
                window_status="ARITHMETIC_WINDOW" if new else "UNKNOWN_EXPLICIT_WINDOW",
                native_decision="NOT_RUN",analytic_review="PENDING",
                registered_nhc_certificate=False,universal_regularity="UNKNOWN")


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


    def test_revised_young_reserve(self):
        K=Q(5); K1=K*old_left(8)
        args=(Q(1),Q(1,4),Q(1,2),Q(1,100),Q(1,8),K,K1,Q(1,10),Q(1))
        r=occupation_refine(*args)
        self.assertLess(Q(r["C_refined"]),Q(r["C_integral"]))
        self.assertLess(Q(r["C_integral"]),Q(r["C_original"]))
        self.assertLess(Q(r["beta_upper"]),1)
        self.assertGreater(Q(r["h"]),0)
        self.assertEqual(r["native_decision"],"NOT_RUN")
        for idx,v in ((4,Q(1,4)),(2,Q(3,4)),(6,K),(7,Q(-1)),(8,Q(0))):
            bad=list(args);bad[idx]=v
            with self.assertRaises(ValueError):
                occupation_refine(*bad)
    def test_revised_window_unknown(self):
        K=Q(2); K1=K*old_left(8)
        r=occupation_refine(Q(1),Q(3,4),Q(1,8),Q(1,2),Q(2,3),
                            K,K1,Q(1),Q(1))
        self.assertEqual(r["window_status"],"UNKNOWN_EXPLICIT_WINDOW")
        self.assertIsNone(r["h"])
        self.assertEqual(r["universal_regularity"],"UNKNOWN")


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
