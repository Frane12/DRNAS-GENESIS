import math
import unittest
from research.astro.atlas import incoming_b,axes,dot,norm,MU

class AtlasTest(unittest.TestCase):
    def test_hyperbola(self):
        rp=40000.;u=5.84;vp=math.sqrt(u*u+2*MU/rp)
        s,b=incoming_b([rp,0,0],[0,vp,0])
        self.assertAlmostEqual(norm(s),1)
        self.assertAlmostEqual(dot(s,b),0,places=9)
        self.assertAlmostEqual(norm(b),rp*vp/u,places=7)
        t,r=axes(s)
        self.assertAlmostEqual(dot(t,r),0,places=12)
        self.assertAlmostEqual(math.hypot(dot(b,t),dot(b,r)),norm(b),places=7)
    def test_bound(self):
        self.assertIsNone(incoming_b([40000,0,0],[0,1,0]))
