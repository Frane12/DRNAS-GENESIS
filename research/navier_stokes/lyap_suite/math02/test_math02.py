import unittest, copy, random, json
from fractions import Fraction as Q
from math02 import *
V=lambda x:['v',x]; C=lambda x:['q',str(x)]; P=lambda x,k:['^',V(x),k]; M=lambda *x:['*',*x]; A=lambda *x:['+',*x]
def task(names,field,d=4): return {'vars':names,'field':field,'degree':d}
def oscillator(k,damp=0,cubic=0): return task(['x','v'],[V('v'),A(M(C(-k),V('x')),M(C(-damp),V('v')),M(C(-cubic),P('x',3)))])
class Test(unittest.TestCase):
    def test_discovery(self):
        for k,c in [(2,4),(3,2),(7,5),(1,0),(11,3)]:
            with self.subTest(k=k,c=c):
                t=oscillator(k,0,c); r=discover(t); self.assertTrue(r['invariants']); self.assertTrue(all(verify(t,v) for v in r['invariants']))
    def test_dissipation(self):
        for k,c,d in [(2,4,3),(3,2,1),(7,5,2),(1,0,1),(11,3,5)]:
            with self.subTest(k=k,c=c,d=d):
                t=oscillator(k,d,c); r=discover(t); self.assertTrue(r['lyapunov']); self.assertTrue(all(verify(t,v) for v in r['lyapunov']))
    def test_triads(self):
        rng=random.Random(837)
        for i in range(12):
            a,b=rng.randint(1,6),rng.randint(1,6); c=-a-b
            t=task(['x','y','z'],[M(C(a),V('y'),V('z')),M(C(b),V('x'),V('z')),M(C(c),V('x'),V('y'))],2)
            r=discover(t); self.assertTrue(r['invariants']); self.assertTrue(all(verify(t,v) for v in r['invariants']))
    def test_damped_triads(self):
        for a,b in [(1,2),(3,4),(5,2),(2,1),(1,1),(4,7)]:
            c=-a-b; names=['x','y','z']; f=[A(M(C(a),V('y'),V('z')),M(C(-1),V('x'))),A(M(C(b),V('x'),V('z')),M(C(-2),V('y'))),A(M(C(c),V('x'),V('y')),M(C(-3),V('z')))]
            t=task(names,f,2);r=discover(t);self.assertTrue(any(x['claim']=='STRICT_LYAPUNOV' for x in r['lyapunov']))
    def test_unstable(self):
        for k in range(1,5):
            t=task(['x','y'],[M(C(k),V('x')),M(C(-1),V('y'))],4);r=discover(t); self.assertFalse(r['lyapunov'])
    def test_tamper(self):
        t=oscillator(2,3,4);cert=discover(t)['lyapunov'][0]
        for key,value in [('task_sha256','0'*64),('expr',P('x',2)),('lie',[]),('claim','STRICT_LYAPUNOV')]:
            bad=copy.deepcopy(cert);bad[key]=value;self.assertFalse(verify(t,bad))
        bad=copy.deepcopy(cert); bad['expr']=P('x',2);bad['lie']=sparse(exact_lie(compile_exact(bad['expr'],t['vars']),parse(t)[1]));self.assertFalse(verify(t,bad))
    def test_grammar(self):
        for ast in [['eval','x'],['q','1/0'],['v','z'],['^',V('x'),-1],['^',V('x'),True],['*',P('x',4),V('x')],['q',True]]:
            with self.subTest(ast=ast),self.assertRaises(ValueError):compile_exact(ast,['x','v'])
    def test_exact_derivative(self):
        p=compile_exact(A(M(C('1/2'),P('x',2)),P('v',4)),['x','v']);self.assertEqual(derivative(p,0),{(1,0):Q(1)})
if __name__=='__main__': unittest.main(verbosity=2)
