"""Finite controls, independent reconstructions and negative evidence."""
import copy
import tempfile
import unittest
from pathlib import Path
import numpy as np
from common import read, save
import capture_run
import physics_first as p
from fluid3d import core, genesis, nemesis, nhc


class Fluid3D(unittest.TestCase):
    def test_signed_tensor_and_material_path(self):
        spec = dict(case='mixed', n=12, steps=9, T=.09, nu="1/20")
        with tempfile.TemporaryDirectory() as root:
            path = Path(root)/'path'
            result = capture_run.compute(path, spec)
            self.assertEqual(result, capture_run.analyse(path, replay=True))
            d = read(path/'physics_first.json')
            self.assertEqual(d['joint_policy']['verified_claims'], [])
            self.assertEqual(d['three_time']['status'], 'FIXED_WINDOW_ONLY')
            self.assertFalse(d['three_time']['doubling_certified'])
            self.assertLess(abs(d['three_time']['residual']), .001)
            first, last = (d['rows'][i]['joint'] for i in (0,-1))
            self.assertEqual(first['material']['x'], first['peak']['x'])
            self.assertNotEqual(last['material']['x'], last['peak']['x'])
            self.assertEqual(np.shape(last['principal']['work']), (3,4))
            self.assertGreater(last['projection_rms'], 1e-6)
            self.assertGreater(abs(last['projection_work']), 1e-6)
            self.assertGreater(abs(last['response_norm2']-np.trace(last['gram'])), 1e-6)
            self.assertLess(abs(result['fluid3d']['Q_quadrature_residual']), .001)
            # Compensating changes preserve the global sum but violate the replay.
            for field in ('axes','position','pressure','metric','terminal','omitted'):
                bad = copy.deepcopy(d)
                j = bad['rows'][1]['joint']
                if field=='axes':
                    j['principal']['work'][0][1] += .1
                    j['principal']['work'][1][1] -= .1
                elif field=='position':
                    j['material']['x'][0] += .01
                elif field=='pressure':
                    j['peak']['H'][1][2] += .02
                elif field=='metric':
                    j['geometry']['W'][1][0] += .2
                elif field=='terminal':
                    bad['three_time']['matrix'][0][1] += .3
                else:
                    del bad['rows'][1]['joint']
                save(path/'physics_first.json', bad)
                with self.assertRaises((ValueError, KeyError)):
                    capture_run.analyse(path, replay=True)

    def test_cluster_and_rotation(self):
        w = np.array([1.,2.,3.])[:,None,None,None]
        S = np.diag([-2.,1.,1.])[:,:,None,None,None]
        v = np.array([2.,-3.,1.])[:,None,None,None]
        rot = np.array([[0,1.,0],[0,0,1.],[1.,0,0]])
        expected, _ = core.axes(S, w, [v]*4, None)
        self.assertEqual(expected['pooled_fraction'], 1.)
        self.assertEqual(expected['Z'], [.5,3.25,3.25])
        actual, _ = core.axes((rot@S[:,:,0,0,0]@rot.T)[:,:,None,None,None],
                              core.mv(rot,w), [core.mv(rot,v)]*4, None)
        nhc.replay(expected, actual)
        collapsed, _ = core.axes(S*0,w,[v]*4,None)
        self.assertEqual(collapsed['Q'], [0.]*3)
        self.assertEqual(collapsed['Z'], [7./3]*3)

    def test_field_pressure_versus_stress_and_solenoidal_perturbation(self):
        k, q, m = p.grid(12)
        a = p.initial(dict(case='random',seed=42,n=12), k,q,m)
        f = core.Field(12)
        row = f.observe(a,k,.02,None)
        # Reconstruct pressure from the full stress, independent of tr(A^2).
        u = core.real(f.pad(a))
        stress = core.hat(u[:,None]*u)
        ph = -np.sum(f.k[:,None]*f.k*stress,axis=(0,1))/np.maximum(f.q,1)
        H = core.real(-f.k[:,None]*f.k*ph)
        idx = tuple(np.rint(np.array(row['peak']['x'])*f.n/(2*np.pi)).astype(int))
        np.testing.assert_allclose(H[(slice(None),slice(None))+idx], row['peak']['H'], atol=1e-10)
        # Independently differentiate Q/2 with the Galerkin velocity RHS.
        da = p.rhs(a,k,q,m,.02)
        def qhalf(v):
            A = core.real(1j*f.pad(v)[:,None]*f.k)
            F = core.mv(A,core.curl(A))
            return .5*np.mean(core.dot(F,F))
        h = 1e-6
        self.assertAlmostEqual((qhalf(a+h*da)-qhalf(a-h*da))/(2*h),row['Qdot_half'],places=6)

    def test_no_leakage_or_false_confirmation(self):
        x = np.arange(21,dtype=float)**2
        data = {k:x.copy() for k in genesis.PREDICTORS+genesis.TARGETS}
        candidates, tested = genesis.propose(data)
        self.assertGreater(tested,3)
        c = candidates[0]
        d = copy.deepcopy(data)
        d[c['y']][c['split']+1:] *= -1
        self.assertEqual(candidates, genesis.propose(d)[0])
        outcome = nemesis.evaluate(c,d,list(range(21)))
        self.assertEqual(outcome['status'], 'CONTRADICTED')
        self.assertIsNotNone(outcome['first_opposite_sign'])
        spec = dict(n=12,steps=20,nu='1/10')
        r = {'rows':[dict(t=t) for t in range(21)],'initial_modes':[]}
        self.assertIsNone(nemesis.align(r,r,spec,dict(spec,n=16),p.initial_match,'space'))
        self.assertIsNone(nemesis.align(r,r,spec,dict(spec,steps=40,nu='1/20'),lambda *_:True,'time'))
        self.assertEqual(genesis.propose({k:np.ones(21) for k in data}),([],0))

    def test_refinements_are_required_and_short_screens_do_not_pass(self):
        def control(n, steps):
            return dict(n=n, steps=steps, T=1., nu='1/10')
        def trajectory(spec):
            rows = []
            for t in np.linspace(0,1,spec['steps']+1):
                f = float(t**2)
                rows.append(dict(t=float(t), P=f, D=0., turning=f,
                    joint=dict(material=dict(x=[0.,0.,0.],turning=f),gram=np.eye(4).tolist(),
                        principal=dict(Q=[f,0.,0.],P=[0.,f,0.],middle_Y=f),
                        overlap=f,helicity=f,Qdot_half=f,work=[f,0.,0.,0.],total_work=f,
                        geometry=dict(C_pressure=np.diag([f,0.,0.]).tolist(),W=np.zeros((3,3)).tolist()))))
            return dict(initial_modes=[[1,0,0,1.,0.,0.,0.,0.,0.]],rows=rows)
        for steps in (6,20):
            spec=dict(coarse=control(12,steps),half_dt=control(12,2*steps),fine=control(16,2*steps))
            results={k:dict(warning=[],fluid3d=dict(nodes=v['steps']+1,warnings=[]))
                     for k,v in spec.items()}
            def judge():
                panel=nemesis.challenge(spec,results,lambda k:trajectory(spec[k]),p.initial_match)
                return {c['status'] for c in panel['groups'][0]['candidates']}
            self.assertEqual(judge(),{'UNRESOLVED' if steps==6 else 'REPLICATED_NUMERICAL_PATTERN'})
            results['fine']['warning'].append('TAIL_WARNING')
            self.assertEqual(judge(),{'UNRESOLVED'})
