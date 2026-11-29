import unittest
from research.astro.relativity import analytic_precession
class RelativityTest(unittest.TestCase):
    def test_mercury_analytic(self):
        self.assertTrue(42.9<analytic_precession()<43.1)
        self.assertGreater(analytic_precession(e=.3),analytic_precession(e=0))
