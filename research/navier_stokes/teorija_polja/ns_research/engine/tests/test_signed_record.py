import unittest
import sympy as s
from fractions import Fraction as Q

class SignedRecord(unittest.TestCase):
    def test_signed_identity(self):
        t=s.symbols('t', real=True)
        z=s.Function('Z')(t)
        h=s.diff(z,t)/(2*z**2)
        self.assertEqual(s.simplify(s.diff(h,t)+4*h*h*z-s.diff(z,t,2)/(2*z*z)),0)

    def test_shear_counterexample(self):
        t=s.symbols('t', nonnegative=True)
        z0,c=s.symbols('z0 c', positive=True)
        z=z0*s.exp(-2*c*t)
        h=s.diff(z,t)/(2*z*z)
        b=c*(1/z-2/z0)
        self.assertEqual(s.simplify(s.diff(b,t)-s.diff(z,t,2)/(2*z*z)),0)
        self.assertEqual(s.simplify(b.subs(t,0)-h.subs(t,0)),0)
        self.assertEqual(s.simplify(b.subs(t,s.log(4)/(2*c))),2*c/z0)

    def test_record_budget_rational(self):
        for ds in ([Q(1,2**i) for i in range(1,30)],
                   [Q(1,i*i) for i in range(1,30)],
                   [Q(i) for i in range(1,30)]):
            b=[sum(1/d for d in ds[:i]) for i in range(1,len(ds)+1)]
            self.assertLessEqual(sum(Q(i)/v for i,v in enumerate(b,1)),2*sum(ds))

if __name__=='__main__':
    unittest.main()
