import copy
from fractions import Fraction
import tempfile
import unittest
from pathlib import Path
import numpy as np
from common import read
import capture_run
import physics_first as p

class PhysicsFirst(unittest.TestCase):
    def test_actual_trajectory_and_replay(self):
        spec=dict(case='tg',n=12,nu='1/10',steps=2,T=.02)
        with tempfile.TemporaryDirectory() as d:
            folder=Path(d)/'run'
            result=capture_run.compute(folder,spec)
            self.assertEqual(result['physics_first']['status'],'SAME_FIELD_CHECKED')
            self.assertEqual(capture_run.analyse(folder,replay=True),result)
            raw=read(folder/'physics_first.json')
            self.assertEqual(raw['physical_observations']['K_YOYO_signed_residual'],'NOT_EVALUATED')
            # Reject same-field samples with an independently invented pressure term.
            import csv
            with (folder/'history.csv').open() as stream: row={k:float(v) for k,v in next(csv.DictReader(stream)).items()}
            k,q,mask=p.grid(spec['n']); a=p.initial(spec,k,q,mask)
            bad=copy.deepcopy(row);bad['U_pressure']+=1
            with self.assertRaises(ValueError):p.sample(a,k,q,mask,float(Fraction(spec['nu'])),bad)
            # Reject fabricated forward-trajectory timestamps or changed viscosity.
            shifted=copy.deepcopy(row);shifted['t']=-.001
            with self.assertRaises(ValueError):p.Audit(spec).add(a,k,q,mask,.1,shifted)
            with self.assertRaises(ValueError):p.Audit(spec).add(a,k,q,mask,.2,row)
            # Reject non-solenoidal velocity and unrelated fields.
            bad_a=a.copy();bad_a[0,1,0,0]+=1
            with self.assertRaises(ValueError):p.sample(bad_a,k,q,mask,float(Fraction(spec['nu'])),row)
            # Missing refinement never earns dynamic status.
            result2=p.candidates(folder,{'stress_0':spec},{}, {},[],{'families':[]})
            self.assertFalse(result2['dynamic'])
            self.assertFalse(result2['singularity']['proof'])
    def test_forcing_forbidden(self):
        with self.assertRaises(ValueError):
            p.Audit(dict(case='tg',n=12,nu='1/10',steps=2,T=.02,forcing='external'))
    def test_matching_physical_initial_field(self):
        spec=dict(case='tg',n=12,nu='1/10',steps=2,T=.02)
        fine=dict(spec,n=16)
        k,q,m=p.grid(12);a=p.modes(p.initial(spec,k,q,m),k)
        k,q,m=p.grid(16);b=p.modes(p.initial(fine,k,q,m),k)
        self.assertTrue(p.initial_match(a,b))
        b[0][3]+=.01
        self.assertFalse(p.initial_match(a,b))
if __name__=='__main__':unittest.main()
