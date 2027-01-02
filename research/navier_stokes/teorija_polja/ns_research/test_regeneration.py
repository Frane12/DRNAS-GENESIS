"""Regression controls for sign ordering, pressure and temporal adversaries."""
import json,gzip,sys,tempfile,unittest
from pathlib import Path
import numpy as np
from regeneration_work import gram,partition
from regeneration_audit import exact_window,validate_node,validate_lag
NS=Path(__file__).resolve().parent
ARCHIVE=NS/'replays/0.46.0'
sys.path.insert(0,str(NS.parents[3]/'runtime/core/integration/fluid3d/regeneration'))
from flow import prepare,solve
from sample import library,observe,parcels
from balance import state
from genesis import envelope,positive
from nemesis import energy_gate,crossings

class Regeneration(unittest.TestCase):
    def test_exact_lag(self):
        # Monotone, alternating, repeated and negative signed slopes.
        rng=np.random.default_rng(42)
        for q in [[0.,1.],[4.,4.,4.],[1.,2.,1.,2.,1.],*rng.random((30,12)).tolist()]:
            d=[dict(t=i,Q=x,E=float(len(q)-i),R=[1.,-1.,2.,-2.,0.,0.]) for i,x in enumerate(q)]
            rows=[dict(E=r['E'],derived=r) for r in d]
            v=envelope(d)
            validate_lag(rows,v)
            j,b=exact_window(rows)
            self.assertTrue(all(x>=j for x in b))
        self.assertAlmostEqual(positive(-1,3),9/8)
        self.assertAlmostEqual(positive(-2,0),0.)

    def test_cancellation(self):
        d=[dict(t=t,Q=.125,E=3.-t,R=[500.,10.,-510.,0.,0.,0.]) for t in (0.,1.,2.)]
        v=envelope(d)
        self.assertAlmostEqual(v['point'],v['J'])
        self.assertGreater(v['split'],1000)
        self.assertGreater(v['horizons'][0]['opposition'],0)
        d[1]['E']=3.
        with self.assertRaises(ValueError):envelope(d)

    def test_log_clock_interactions(self):
        rows=[dict(t=t,Q=.125,E=3.-t,R=[500.,10.,-510.,0.,0.,0.]) for t in (0.,1.,2.)]
        g=gram(rows,.25)
        self.assertAlmostEqual(g['interaction'],-2*g['pressure'])
        self.assertAlmostEqual(g['with_time_error'],0)
        self.assertAlmostEqual(g['upper'],.25)
        with self.assertRaises(ValueError):gram(rows,.01)
        rows=[n['derived'] for n in json.loads(gzip.decompress(
                (ARCHIVE/'N96x2.json.gz').read_bytes()))['book']['nodes']]
        x=partition(rows)
        self.assertLess(x['zones']['B_positive_at_040'],0)
        self.assertGreater(x['zones']['B_nonpositive_at_040'],x['zones']['B'])
        for delta in [.5,.25,.0625]:
            g=gram(rows,delta)
            self.assertLess(g['interaction'],0)
            self.assertGreaterEqual(g['upper'],g['J_prefix'])

    def test_pressure_shape(self):
        s=np.array([[-2.,-1.],[1.,0.],[1.,1.],[0.,.5],[0.,0.],[0.,-.1]])
        zero=np.zeros_like(s)
        a=parcels(s,np.zeros((3,2)),np.eye(6,1)@np.ones((1,2)),zero,zero)
        b=parcels(s,np.zeros((3,2)),np.eye(6,1)@np.ones((1,2))+
                  np.array([3,3,3,0,0,0])[:,None],zero,zero)
        np.testing.assert_allclose(a,b,atol=1e-12)
        # Cyclic permutation of all axes, including xy,yz,zx.
        ix=[1,2,0,5,3,4]
        p=np.eye(6,1)@np.ones((1,2))
        c=parcels(s[ix],np.zeros((3,2)),p[ix],zero,zero)
        np.testing.assert_allclose(a,c,atol=1e-12)

    def test_zero_skew(self):
        row=json.loads(gzip.decompress((ARCHIVE/'N96x1.json.gz').read_bytes()))['book']['nodes'][0]
        for x in [0.,-1.]:
            row['moments'][0][2]=x
            d=state(row,row['local'])
            self.assertEqual(d['Q'],0.)
            np.testing.assert_equal(d['R'],0.)

    def test_pressure_sign_change(self):
        d=np.zeros((3,6,3,1))
        d[:,0,1,0]=1
        d[:,0,2,0]=[-.2,.3,-.4]
        d[:,3,2,0]=[-.4,.5,.5]
        runs=[dict(t=.4+k*.03,local_sha=k) for k in range(3)]
        r=crossings(runs,d,{'labels':np.array([1])})
        self.assertEqual(r['up']['undecided'],1)
        self.assertEqual(r['down']['both_positive'],1)

    def test_faulty_step(self):
        self.assertEqual(energy_gate([[.635,.005,.498894,.500434,.00007561]])['status'],'FAIL')
        self.assertEqual(energy_gate([[0.,.005,.5,.499,.002]])['status'],'REFINE')
        with self.assertRaises(ValueError):energy_gate([[.2,.002,.5,.499,0.]])

    def test_receiver_controls(self):
        from regeneration_report import publish
        with tempfile.TemporaryDirectory() as name:
            out=Path(name)
            publish(ARCHIVE,out)
            results=json.loads((out/'work.json').read_text())['lanes']
        probes=[p for r in results.values() for p in r['rotation'].values()]
        self.assertEqual(len(probes),29)
        for p in probes:
            self.assertTrue(p['rotation_reverses_partial'])
            for k in ('change','physical','projected','cut'):
                self.assertAlmostEqual(p['B'][k],p['old'][k]+p['other'][k])
                self.assertAlmostEqual(p['other'][k],p['up'][k]+p['stays'][k])
        # Do not turn this into a universal sign for the intrinsic shape.
        self.assertLess(results['N160x2']['rotation']['400']['other']['shape'][1],0)
        self.assertGreater(results['N96x2']['rotation']['dense']['other']['shape'][1],0)

    def test_tampering(self):
        row=json.loads(gzip.decompress((ARCHIVE/'N96x1.json.gz').read_bytes()))['book']['nodes'][0]
        validate_node(row)
        row['moments'][3][2]+=1
        with self.assertRaises(ValueError):validate_node(row)

    def test_native_shared_state(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            prepare(root)
            solve(root,16,1)
            path=sorted((root/'N16x1').glob('state*.bin'))[1]
            lib=library(root)
            a,material=observe(lib,path,0)
            b,_=observe(lib,path,0,32,12)
            self.assertEqual(a['field_sha'],b['field_sha'])
            self.assertEqual(material.shape,(6,3,7168))
            np.testing.assert_allclose(a['moments'][:,[0,2,3]],b['moments'][:,[0,2,3]],atol=1e-8)
            self.assertLess(abs(a['moments'][3,3]),1.e-10)

if __name__=='__main__':unittest.main()
