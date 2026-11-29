import unittest
import numpy as np
from .identify import project,metrics,select_days
class TestIdentify(unittest.TestCase):
    def test_nuisance_removal(self):
        x=np.eye(10);x[:,7]+=x[:,0]*3
        f,rank=project(x)
        self.assertEqual(rank,7)
        self.assertTrue(np.allclose(f.T@f,np.eye(3)))
    def test_singular_mode(self):
        rng=np.random.default_rng(4);j=rng.normal(size=(12,6,10));j[:,:,9]=j[:,:,8]
        r=metrics(j,j,list(range(12)),False)
        self.assertLess(r["radial_singular_values"][-1],1e-10)
        self.assertEqual(len(set(select_days(j,list(range(12)),5,False))),5)
