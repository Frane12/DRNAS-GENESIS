"""Small signed-component and matched-family controls, without producing a campaign."""
from pathlib import Path
import tempfile
import unittest

from transfer_3d import experiment, increments
from moments_3d import split_axis


class TransferTests(unittest.TestCase):
    def row(self, t, p):
        return dict(t=t, P=sum(p), D=t/10, E=.5, Z=1.,
                    joint={'principal': dict(P=p, Q=[0., 0., 0.])})

    def test_signed_changes_and_ties(self):
        rows = [self.row(0, [-2., 0., 1.]), self.row(1, [-1., 0., 1.]),
                self.row(2, [-.5, .2, .2]), self.row(3, [-.5, .2, .2+1e-12])]
        result = increments(rows, 1)
        self.assertEqual(result['intervals'], 2)
        self.assertEqual(result['largest_signed_increment'], [1, 0, 0])
        self.assertEqual(result['ties'], 1)
        self.assertAlmostEqual(result['delta_P'][2], -.8)
        self.assertAlmostEqual(result['delta_D'], .2)
        rows[2]['P'] += .125
        with self.assertRaises(ValueError):
            increments(rows, 1)

    def test_weight_mean_variance(self):
        # One unit of weight at -1 evolves to two units at -2 with variance 1.
        x = split_axis([.5, 1.], [-1., -4.], [1., 10.])
        self.assertEqual(x['P']['terms'], dict(weight=-1.5, mean=-1.5))
        self.assertEqual(x['Q']['terms'], dict(weight=3., mean_square=4.5, variance=1.5))
        self.assertEqual(split_axis([0., 1.], [0., 1.], [0., 1.])['status'], 'INSUFFICIENT_MASS')
        with self.assertRaises(ValueError):
            split_axis([1., 1.], [2., 1.], [1., 1.])

    def test_distinct_inputs_and_output_isolation(self):
        with tempfile.TemporaryDirectory() as name:
            path = Path(name)
            with self.assertRaises(ValueError):
                experiment(path, 'mixed', 'mixed', False)
            with self.assertRaises(FileExistsError):
                experiment(path, 'mixed', 'tg', False)
            self.assertEqual(list(path.iterdir()), [])


if __name__ == '__main__':
    unittest.main()
