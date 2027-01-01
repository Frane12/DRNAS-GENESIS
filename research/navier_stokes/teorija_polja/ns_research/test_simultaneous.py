"""Regression controls for the single-state ledger and its evidence boundaries."""
from copy import deepcopy
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import simultaneous_run as runner
import simultaneous_audit as review
import numpy as np
from fluid3d.simultaneous import check,genesis,rational,jojo,lane
from fluid3d.simultaneous.experiments import (CONTROL,BLIND,candidates,setup,
                                            advance,forecast,screen)
from fluid3d.simultaneous.flow import Stage,markers0,step,norm
from fluid3d.simultaneous.local import detail
from fluid3d.simultaneous.store import sha


SPEC = dict(family='polarized',epsilon=.27,ratio=2,phase=1.2,nu=.02,spin=-1)


class Ledger(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        g,a = setup(SPEC,(13,)*3)
        s,markers,_,_ = step(Stage(g,a,SPEC['nu']),markers0(g),.02)
        cls.s = s
        cls.frame = detail(s,markers)
        cls.frame['checks'].update(rotation=check.rotation(s),advective=check.independent(s))
        cls.d = {k:np.array([v]) for k,v in s.summary(.02,markers[1],markers[2],markers[0]).items()}

    def test_signed_tensor_pressure_and_partitions(self):
        d = self.frame
        errors = check.details(self.d,d,0,SPEC['nu'])
        self.assertLess(max(errors.values()),1e-10)
        self.assertGreater(d['projection_rms'],1e-5)
        self.assertGreater(norm(self.s.rates[1]),1e-4)
        self.assertLess(norm(jojo.TRACE(self.s.rates[1])),1e-12)
        self.assertGreater(norm(self.s.rates[1]*(1-np.eye(3))),1e-4)
        self.assertGreater(norm(d['Z'][:,:,0]*(1-np.eye(7))),1e-6)
        self.assertGreater(norm(d['T']*(1-np.eye(3))),1e-7)
        self.assertGreater(norm(d['E'][:,:,6]),1e-12)
        self.assertGreater(d['jerk_rms'],.001)
        self.assertGreater(norm(d['points']['x'][:,0]-d['points']['x'][:,-1]),1.)

    def test_no_omissions_or_double_charging(self):
        for kind in ('pressure','zone','triad','cross','projection','transport','viscous'):
            d = deepcopy(self.frame)
            if kind=='pressure':
                d['E'][:,:,4] = 0
            elif kind=='zone':
                d['Z'][14] = 0
            elif kind=='triad':
                d['triads'][1,0,1,0,2] += .01
            elif kind=='cross':
                d['M']['viscous_cross'][:,2,1] += .02
            elif kind=='projection':
                d['Z'][:,:,6] = 0
            elif kind=='transport':
                d['T'][0,1] += 1
            else:
                d['E'][:,:,5] *= 2
            errors = check.details(self.d,d,0,SPEC['nu'])
            self.assertGreater(max(errors.values()),1e-12,kind)
            with self.assertRaises(ValueError,msg=kind):
                review.tight_local(d,self.d,0,SPEC['nu'])
        d = deepcopy(self.frame)
        del d['checks']['rotation']
        with self.assertRaises(ValueError):
            check.details(self.d,d,0,SPEC['nu'])

    def test_derivatives_and_grid_rotation(self):
        s = self.s
        self.assertLess(check.rotation(s),1e-11)
        h = 2.e-5
        a,b = (advance(s,sign*h) for sign in (-1,1))
        d3 = (b.derivatives[1]-a.derivatives[1])/(2*h)
        self.assertAlmostEqual(d3,self.frame['Z3'],places=6)
        g,a = setup(CONTROL,(12,48,12))
        self.assertLess(check.rotation(Stage(g,a,CONTROL['nu'])),1e-10)

    def test_real_return(self):
        g,a = setup(CONTROL,(10,48,10))
        s = Stage(g,a,CONTROL['nu'])
        high,energy,tensors = [],[],[]
        for _ in range(126):
            tensors.append(s.masses[1,2:].sum(0))
            high.append(np.trace(tensors[-1]))
            energy.append(np.trace(s.masses[0].sum(0)))
            s = advance(s,.04)
        events = list(jojo.cycles(np.array(high),high[0]))
        first = events[0]
        self.assertFalse(first['completed_peak'])
        self.assertGreater(first['fraction'],1.)
        self.assertEqual(first['recross'],117)
        self.assertLess(energy[117],energy[0])
        self.assertLess(high[first['trough']],.001)
        self.assertGreater(high[117],high[0])
        self.assertLess(np.linalg.eigvalsh(tensors[117]-tensors[0])[0],0.)
        self.assertGreater(np.linalg.eigvalsh(tensors[118]-tensors[0])[0],0.)

    def test_direction_and_peak_semantics(self):
        z = np.array([4.,1.,2.,.5,2.1,2.05])
        first,second = jojo.cycles(z,4.)
        self.assertTrue(first['completed_peak'])
        self.assertIsNone(first['recross'])
        self.assertIsNotNone(second['recross'])
        self.assertIsNone(second['record'])
        self.assertFalse(jojo.certain([1.,2.,.1]))
        self.assertEqual(list(jojo.cycles(np.array([1.,2.,3.,5.]),1.)),[])

    def test_checkpoint_and_tamper(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            original = lane.step
            count = 0
            def pause(*args):
                nonlocal count
                count += 1
                if count==23:
                    raise TimeoutError
                return original(*args)
            with patch.object(lane,'step',pause),self.assertRaises(TimeoutError):
                lane.run(p,SPEC,'time','test')
            first = sha(lane.block_path(p,0))
            self.assertEqual(lane.run(p,SPEC,'time','test'),'resumed')
            self.assertEqual(sha(lane.block_path(p,0)),first)
            with patch.object(lane,'step',side_effect=AssertionError):
                self.assertEqual(lane.run(p,SPEC,'time','test'),'cached')
            d = lane.collect(p)
            g,_ = setup(SPEC,(16,)*3)
            self.assertEqual(check.trajectory(d,g,.02,.01)['flags'],[])
            d['tail'][0] = .02
            self.assertIn('SPECTRAL_TAIL',check.trajectory(d,g,.02,.01)['flags'])
            lane.block_path(p,0).write_bytes(b'changed')
            with self.assertRaisesRegex(ValueError,'hash mismatch'):
                lane.run(p,SPEC,'time','test')


class Evidence(unittest.TestCase):
    def test_exact_budget_and_infinite_series(self):
        cert = genesis.certificate(runner.BASE_HASH,runner.PROOF_HASH)
        def verify(c):
            return rational.verify(c,runner.BASE_HASH,runner.PROOF_HASH)
        self.assertEqual(verify(cert)['conditional'],97)
        for key,val in [('energy_coefficient_squared','7/9'),('ball_constant_squared','1/9'),
                        ('global_regularity','PASS'),('reserved_D3','1/4'),
                        ('assumptions',cert['assumptions'][:-1]),('conditions',cert['conditions'][:-1])]:
            with self.assertRaises(ValueError):
                verify(dict(cert,**{key:val}))
        cert['conditions'][0]['status']='PASS'
        with self.assertRaises(ValueError):
            verify(cert)

    def test_fresh_families_and_adversaries(self):
        menu = list(candidates(0))
        self.assertTrue(set(f['family'] for f in BLIND).isdisjoint(x['family'] for x in menu))
        self.assertNotEqual(menu,list(candidates(1)))
        trials = [dict(tail=t,scores={'recross':i},spec=m) for i,(m,t) in
                  enumerate(zip(menu,[.001,.002,.2]))]
        self.assertEqual(runner.choose(trials,'recross'),menu[1])
        self.assertNotEqual(screen(menu[4])['helicity'],screen(menu[5])['helicity'])

    def test_free_trajectory_and_fallback(self):
        free = forecast(BLIND[1])
        self.assertEqual(free['predictions']['R0'][:2],free['predictions']['slope'][:2])
        self.assertNotEqual(free['predictions']['R0'][-1],free['predictions']['slope'][-1])
        data = {s['family']:dict(receipt=dict(spec=s,ledger='test'),status='PASS',
                     flags=[],witnesses={},forecast=dict(beats_baseline=True)) for s in BLIND}
        def verdict():
            return runner.register(data,None,dict(index=0))
        self.assertEqual(verdict()['active_model'],'slope')
        data['cells']['forecast']['beats_baseline'] = False
        self.assertEqual(verdict()['active_model'],'R0')
        data['cells'].update(witnesses={'recross':{}},status='REFINE')
        self.assertEqual(verdict()['mechanisms']['recross']['status'],'REFINE')
        data['cells']['status']='PASS'
        self.assertEqual(verdict()['mechanisms']['recross']['status'],'REFUTED')
        self.assertEqual(verdict()['next_link'],'refeed')
        self.assertEqual(verdict()['regularity_all_data'],'OPEN')
        self.assertFalse(verdict()['proof_memory'])


if __name__=='__main__':
    unittest.main()
