"""Run directly from ns_research. No campaign, network or proof-memory access."""
import csv
import json
import math
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent/'engine'))
import capture_run
import rn_core
import active_g_audit


class TestRN(unittest.TestCase):
    def row(self, t, z):
        # Synthetic exact sample closure; not a solution of NS.
        r = dict(t=t, Z=z, P=0., D=0., Pdot=z**1.5, E=1., rn_rhs=1.,rn_defect=0.)
        for c in (0,*rn_core.CUTS):
            prefix = f'rn{c}_'
            for key in (*rn_core.PARTS,*rn_core.EXTRA,'storage','motion'):
                r[prefix+key] = 0.
            for k in ('volume','z_share','positive','signed','variance','omega_form',
                      'storage_rate','material'):
                r[prefix+k] = 1.-c/100
        return r

    def test_multi_and_touch(self):
        rows = [self.row(0.,1.),self.row(3.,8.),self.row(4.,2.),self.row(5.,8.)]
        s = rn_core.audit(rows, [False]*4,.01)
        self.assertEqual(len(s['records']),3)
        for i,r in enumerate(s['records'],1):
            self.assertAlmostEqual(r['R'], i)
            self.assertAlmostEqual(r['regions']['70']['core']['signed'], .3)
            self.assertAlmostEqual(r['regions']['70']['core']['prefix_signed'], .3*i)
            self.assertIn('TIME_WARNING',r['flags'])
        self.assertEqual(s['partial_next']['target'],16.)
        self.assertAlmostEqual(s['partial_next']['increment'],2.)
        self.assertIs(s['proof_memory'],False)

    def test_no_record_and_legacy(self):
        a,b = self.row(0.,1.), self.row(.25,.5)
        self.assertEqual(rn_core.audit([a,b],[False,False],.01)['records'],[])
        self.assertIsNone(rn_core.replay(None,[{'t':0.},{'t':1.}],.1))

    def test_bad_rows(self):
        for k,v in [('rn50_positive',-2.),('rn_rhs',7.),('rn0_z_share',.6),
                    ('rn70_material',np.nan),('rn90_volume',.99),('t',0.)]:
            a,b = self.row(0.,1.),self.row(.1,2.)
            b[k]=v
            with self.assertRaises(ValueError):
                rn_core.audit([a,b],[False,False],.01)

    def test_transport(self):
        n = 12
        xyz = np.meshgrid(*[np.arange(n)*2*np.pi/n]*3,indexing='ij')
        k = np.array(np.meshgrid(*[np.fft.fftfreq(n,1/n)]*3,indexing='ij'))
        b = np.sin(xyz[0])
        u = np.zeros_like(k)
        u[0] = 1.
        np.testing.assert_allclose(rn_core.flux_divergence(u,b,k),np.cos(xyz[0]),atol=1e-12)

    def test_integrated(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'control'
            spec = dict(case='tg',n=12,nu='0.015',T=0.05,steps=4)
            r=capture_run.compute(path,spec)
            self.assertEqual(capture_run.analyse(path),r)
            info=json.loads((path/'rn_core.json').read_text())
            self.assertEqual(info, r['rn_core'])
            self.assertEqual(info,active_g_audit.one(path)[0]['rn_core'])
            self.assertLess(r['independent_fft_error'],1e-10)
            with (path/'history.csv').open() as f:
                rows=list(csv.DictReader(f))
            self.assertLess(abs(float(rows[0]['rn_defect'])),1e-11)
            self.assertAlmostEqual(float(rows[0]['rn0_signed']),float(rows[0]['rn0_omega_form']),places=10)
            stream=path/'scale_stream.jsonl'
            stream.write_text('')
            with self.assertRaises(ValueError):
                capture_run.analyse(path)


if __name__ == '__main__':
    unittest.main()
