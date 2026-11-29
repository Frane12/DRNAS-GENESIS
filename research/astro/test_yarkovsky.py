import unittest
from research.astro.yarkovsky import acceleration,A2
class YarkovskyTest(unittest.TestCase):
    def test_scaling(self):
        self.assertEqual(acceleration(0,1),0)
        self.assertAlmostEqual(acceleration(A2,1)/acceleration(A2,2),4)
        self.assertEqual(acceleration(-A2,1),-acceleration(A2,1))
