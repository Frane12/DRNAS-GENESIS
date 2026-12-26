import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np
from modal_output import ModalOutput, digest


class ModalOutputTests(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.path = Path(self.tmp.name)/'modal'
        self.n = 12
        f = abs(np.rint(np.fft.fftfreq(self.n, 1/self.n))) < self.n/3
        self.mask = f[:, None, None] & f[None, :, None] & f[None, None, :]
        rng = np.random.default_rng(17)
        self.a = (rng.normal(size=(3,12,12,12)) + 1j*rng.normal(size=(3,12,12,12)))*self.mask

    def writer(self, max_mib=1):
        return ModalOutput(self.path, 12, 4, .01, 1, 3, max_mib, {'test':True})

    def test_roundtrip(self):
        w = self.writer()
        for i in range(5):
            w.observe(i, i*.01, self.a*(i+1), self.mask)
        w.finish()
        m = json.loads((self.path/'manifest.json').read_text())
        self.assertEqual([x['step'] for x in m['states']], [1,2,3])
        idx = np.load(self.path/'indices.npy', allow_pickle=False)
        self.assertEqual(digest(self.path/'indices.npy'), m['indices_sha256'])
        for x in m['states']:
            file = self.path/x['file']
            self.assertEqual(digest(file), x['sha256'])
            a = np.zeros((3,12**3), dtype=np.complex128)
            a[:,idx] = np.load(file, allow_pickle=False)
            np.testing.assert_array_equal(a.reshape(self.a.shape), self.a*(x['step']+1))

    def test_gap(self):
        w = self.writer()
        w.observe(1,.01,self.a,self.mask)
        with self.assertRaises(ValueError):
            w.observe(3,.03,self.a,self.mask)
        with self.assertRaises(ValueError):
            w.finish()
        self.assertFalse((self.path/'manifest.json').exists())

    def test_budget(self):
        with self.assertRaises(ValueError):
            self.writer(.001)

    def test_wrong_time(self):
        with self.assertRaises(ValueError):
            self.writer().observe(1,.02,self.a,self.mask)

    def test_nonzero_omitted_mode(self):
        a = self.a.copy()
        a[:,~self.mask] = 1
        with self.assertRaises(ValueError):
            self.writer().observe(1,.01,a,self.mask)

    def test_wrong_mask(self):
        mask = self.mask.copy()
        mask[0,0,0] = False
        a = self.a.copy()
        a[:,0,0,0] = 0
        with self.assertRaises(ValueError):
            self.writer().observe(1,.01,a,mask)


if __name__ == '__main__':
    unittest.main()
