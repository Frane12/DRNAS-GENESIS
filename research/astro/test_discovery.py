import unittest
from research.astro.discovery import synthesize,example
class DiscoveryTest(unittest.TestCase):
    def test_recover_inverse_square(self):
        r=synthesize(example(),60)
        self.assertEqual(r["dimension"],[1,0,-2])
        self.assertTrue(r["holdout_gate"],r)
        self.assertEqual(r["claims"],[])
        self.assertFalse(r["physical_validation"])
    def test_no_overlap(self):
        p=example();p["holdout"]=p["train"]
        with self.assertRaises(ValueError):synthesize(p)
    def test_bad_dimension(self):
        p=example();p["variables"]["mu"]=[3,0,2.5]
        with self.assertRaises(ValueError):synthesize(p)
