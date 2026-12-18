from fractions import Fraction as Q
import copy
import itertools
from pathlib import Path
import tempfile
import unittest
from common import read,nhc
import check_arc
import bridge
import exact
import finite
import theory
import plan
import autoflag
import capture_run

class Tests(unittest.TestCase):
    def test_exact_jet(self):
        for d in [Q(1),Q(1,2),Q(1,4),Q(1,8)]:
            c=exact.coefficients(d)
            for nu in [Q(1,10),Q(0),Q(3,10)]:
                r=exact.evaluate(c,nu)
                self.assertEqual((r['Y'],r['Ydot']),exact.independent(d,nu))
        c=exact.coefficients(Q(1))
        self.assertEqual(c['Z'],1)
        self.assertEqual(c['E'],Q(7,8))
        r=exact.evaluate(c,Q(1,10))
        self.assertEqual(r['Y'],0)
        self.assertEqual(r['Ydot'],Q(303,400))
        self.assertEqual(r['Htau'],Q(303,800))

    def test_recovery(self):
        c=exact.coefficients(Q(0),4,Q(1,32))
        self.assertEqual(c['Z'],Q(3,4)+Q(1,256))
        self.assertEqual(c['P'],Q(1,4))
        self.assertEqual(c['X'],Q(17,8))
        self.assertEqual(c['A'],Q(5,16))
        self.assertEqual(c['B'],Q(-5,2))
        self.assertEqual(c['C'],10)

    def test_attack_replay(self):
        a=theory.run(dict(shapes=['1'],barriers=[4]))
        theory.audit(a)
        t=a['families'][0]['barriers'][0]
        self.assertEqual(t['candidate']['status'],'CERTIFIED_COUNTEREXAMPLE')
        fake=copy.deepcopy(t['candidate'])
        fake['proof']['point']=['2']
        self.assertEqual(nhc.assess('reasoning',t['task'],[fake])['status'],'UNKNOWN')

    def test_constant_and_padded_BDD(self):
        for count in (1,2,3,4):
            masks=list(itertools.product([False,True],repeat=count))
            for a,b in itertools.product(masks,repeat=2):
                info=finite.semantics(*finite.encode(a,b),a,b)
                self.assertEqual(info['indices'],[i for i in range(count) if a[i] and b[i]])

    def test_solver_and_tamper(self):
        with tempfile.TemporaryDirectory() as f:
            p=Path(f)
            for name,b,expected in [('ok',[True,False],'SAT'),('bad',[False,True],'UNSAT')]:
                args=(p,name,[True,False],b,'test')
                self.assertEqual(finite.query(*args)['core']['status'],expected)
                finite.query(*args,replay=True)
                (p/(name+'.cnf')).write_text('p cnf 0 0\n')
                with self.assertRaises(ValueError): finite.query(*args,replay=True)

    def test_analytic_scope(self):
        small,large=read('configs/quick.json')['bridge']
        cert=bridge.certificate(small)
        self.assertEqual(check_arc.verify(cert),'RESIDUAL_ENTRY')
        self.assertEqual(check_arc.verify(bridge.certificate(large)),'UNKNOWN')
        self.assertEqual(check_arc.verify(bridge.certificate(dict(small,amp='1/100'))),'SMALL_DATA')
        fake=copy.deepcopy(cert)
        fake['bounds']['error']='0'
        with self.assertRaises(ValueError): check_arc.verify(fake)
        cert['polynomial'][1][0][3]='1/1000'
        with self.assertRaises(ValueError): check_arc.verify(cert)

    def test_bernstein_and_time_weight(self):
        spec=dict(amp='9/256',nu='1/10',d='1',h='3',order=3,weighted=True)
        cert=bridge.certificate(spec)
        self.assertGreater(Q(cert['bounds']['rho']),1)
        self.assertEqual(check_arc.verify(cert),'RESIDUAL_ENTRY')
        cert['spec']['weighted']=False
        with self.assertRaises(ValueError): check_arc.verify(cert)

    def test_record_budget(self):
        for ds in ([Q(1,2**i) for i in range(1,40)],
                   [Q(1,i*i) for i in range(1,40)], [Q(i) for i in range(1,40)]):
            self.assertLessEqual(sum(Q(i)/sum(1/d for d in ds[:i])
                                  for i in range(1,len(ds)+1)),2*sum(ds))

    def test_autoflag(self):
        with tempfile.TemporaryDirectory() as f: autoflag.selftest(f)

    def test_replay_small_flow(self):
        with tempfile.TemporaryDirectory() as f:
            p=Path(f)/'test'
            r=capture_run.compute(p,dict(n=12,nu='1/10',T=.03,case='jet',steps=3))
            self.assertEqual(r,capture_run.analyse(p))
            self.assertLess(r['independent_fft_error'],1.e-10)
            self.assertGreater(r['Z_end'],r['Z0'])
            self.assertEqual(r['records'],[])

    def test_bad_config(self):
        cfg=read('configs/quick.json')
        plan.valid(cfg)
        for setting in (dict(steps=-1),dict(grid=[13,16]),dict(shapes=['0']),dict(extra=1)):
            with self.assertRaises(ValueError): plan.valid(dict(cfg,**setting))
