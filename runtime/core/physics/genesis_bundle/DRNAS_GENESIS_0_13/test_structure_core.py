import unittest
from physics_structure import discover, balances, verify, weighted


def row(a, b, sense='<='):
    return dict(a=a, b=b, sense=sense)


class Tests(unittest.TestCase):
    def test_energy(self):
        r = [row({'input': 1}, 10), row({'output': -1}, -12), row({'output': 1, 'input': -1}, 0)]
        x = discover(r)
        self.assertEqual(x['status'], 'INCONSISTENT')
        self.assertTrue(verify(r, x['certificate']))
        self.assertEqual(weighted(r, x['certificate']['weights']), ({}, '-2/3'))
        r[1]['b'] = -8
        self.assertFalse(verify(r, x['certificate']))
        self.assertEqual(discover(r)['status'], 'UNKNOWN')

    def test_mass_balance(self):
        r = [row({'dM1': 1, 'q12': 1}, 0, '='), row({'dM2': 1, 'q12': -1, 'q23': 1}, 0, '='), row({'dM3': 1, 'q23': -1}, 0, '=')]
        cert = balances(r)[0]
        self.assertEqual(cert['a'], {'dM1': '1', 'dM2': '1', 'dM3': '1'})
        self.assertTrue(verify(r, cert))
        cert['a']['dM1'] = '2'
        self.assertFalse(verify(r, cert))

    def test_weighted_force(self):
        r = [row({'T1': 1}, 4), row({'T2': 1}, 4), row({'T1': 2, 'T2': 3}, 21, '=')]
        x = discover(r)
        self.assertEqual(x['status'], 'INCONSISTENT')
        self.assertTrue(verify(r, x['certificate']))

    def test_blocks(self):
        r = [row({'x': 1}, 2), row({'y': 1}, 1), row({'y': -1}, -2)]
        x = discover(r)
        self.assertEqual(x['blocks'], [[0], [1, 2]])
        self.assertTrue(verify(r, x['certificate']))

    def test_fraction_and_tampering(self):
        r = [row({'x': '1/3'}, '1/6'), row({'x': -1}, '-3/4')]
        x = discover(r)
        self.assertTrue(verify(r, x['certificate']))
        x['certificate']['weights'][0] = '-1'
        self.assertFalse(verify(r, x['certificate']))

    def test_consistent(self):
        self.assertEqual(discover([row({'x': 1}, 0), row({'x': -1}, 0)])['status'], 'UNKNOWN')

    def test_constant(self):
        r = [row({}, -1)]
        self.assertTrue(verify(r, discover(r)['certificate']))


if __name__ == '__main__':
    unittest.main(verbosity=2)
