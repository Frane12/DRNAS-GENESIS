"""QM-01 parameter regression and deterministic replay."""
import unittest
import numpy as np
from qm01_double_slit import simulate


class QM01Tests(unittest.TestCase):
    def test_valid_parameters(self):
        cases = [{}, {'voltage': 50}, {'voltage': 1000}, {'width': 9e-7},
                 {'separation': 2e-6, 'width': 4e-7, 'distance': 2},
                 {'seed': 7, 'n': 200}]
        for parameters in cases:
            with self.subTest(parameters=parameters):
                r, _, _, _ = simulate(**parameters)
                self.assertTrue(r['all_local_checks_pass'])
                self.assertEqual(r['verdict'], 'RESEARCH_ONLY')
                self.assertFalse(r['physical_validation'])

    def test_invalid_parameters(self):
        for parameters in [{'width': 2e-6}, {'distance': 0.001}, {'voltage': 0},
                           {'distance': float('inf')}, {'n': 1},
                           {'separation': 1e-10, 'width': 5e-11}]:
            with self.subTest(parameters=parameters), self.assertRaises(ValueError):
                simulate(**parameters)

    def test_reproducibility(self):
        self.assertTrue(np.array_equal(simulate()[3], simulate()[3]))


if __name__ == '__main__':
    unittest.main()
