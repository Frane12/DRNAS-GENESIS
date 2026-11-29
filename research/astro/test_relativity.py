import unittest
from research.astro.relativity import analytic_precession,mercury_gate

class RelativityTest(unittest.TestCase):
    def test_mercury_analytic(self):
        self.assertTrue(42.9<analytic_precession()<43.1)
        self.assertGreater(analytic_precession(e=.3),analytic_precession(e=0))
    def test_century_and_fail_closed(self):
        self.assertEqual(36525*86400,3155760000)
        theory=analytic_precession()
        good={"newton_arcsec_century":0.,"difference_arcsec_century":theory}
        bad={"newton_arcsec_century":0.,"difference_arcsec_century":-15.515698}
        self.assertTrue(mercury_gate([good,good,good],good,theory))
        self.assertFalse(mercury_gate([bad,bad,bad],good,theory))
        self.assertFalse(mercury_gate([good,good,good],bad,theory))
