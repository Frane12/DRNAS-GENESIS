import unittest
import numpy as np
from research.astro.chaos import metrics
class ChaosTest(unittest.TestCase):
    def test_identity_and_shear(self):
        a=np.eye(6);b=a.copy();b[0,3]=10
        s,small,det=metrics(np.stack((a,b)))
        self.assertAlmostEqual(s[0],1)
        self.assertAlmostEqual(s[1],(10+np.sqrt(104))/2)
        self.assertAlmostEqual(s[1]*small[1],1)
        np.testing.assert_allclose(det,[1,1])
