import unittest
from research.astro.tide import tidal
class TideTest(unittest.TestCase):
    def test_inverse_cube(self):
        a,g,q,s=tidal(4e7)
        b,_,_,_=tidal(8e7)
        self.assertAlmostEqual(a/b,8)
        self.assertAlmostEqual(a/g,q)
        self.assertTrue(0<q<1)
