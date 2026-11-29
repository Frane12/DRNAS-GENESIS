import unittest
from fractions import Fraction as Q
from .math03 import polynomial, translate, run
from .audit import sparse
import sympy as S

v=lambda x:['v',x]
c=lambda x:['q',str(x)]
p=lambda x,k:['^',x,k]
a=lambda *x:['+',*x]
m=lambda *x:['*',*x]
class Test(unittest.TestCase):
    def test_substitution_and_calculus(self):
        x,y=S.symbols('x y')
        for i in range(-5,6):
            for j in range(-5,6):
                expr=a(p(v('x'),3),m(c(i),v('x'),v('y')),c(j))
                sub=['sub',expr,{'x':a(v('x'),m(c(j),v('y'))),'y':a(v('y'),c(i))}]
                deriv=['D','x',sub]
                expected=S.diff((x**3+i*x*y+j).subs({x:x+j*y,y:y+i},simultaneous=True),x)
                self.assertEqual(polynomial(deriv,['x','y']),{k:Q(str(w)) for k,w in S.Poly(expected,x,y).terms() if w})
                self.assertEqual(polynomial(['D','x',['I','x',expr]],['x','y']),polynomial(expr,['x','y']))
    def test_simultaneous(self):
        self.assertEqual(polynomial(['sub',a(v('x'),m(c(2),v('y'))),{'x':v('y'),'y':v('x')}],['x','y']),{(1,0):Q(2),(0,1):Q(1)})
    def test_invariant(self):
        t={'op':'invariant','vars':['x','v'],'field':[v('v'),m(c(-2),v('x'))],'degree':2,'candidate':a(m(c(2),p(v('x'),2)),p(v('v'),2))}
        r=translate(t)['task']; self.assertEqual(r['engine'],'invariant'); self.assertEqual(r['task']['candidate'],[['1',[0,2]],['2',[2,0]]])
        del t['candidate']; self.assertNotIn('candidate',translate(t)['task']['task'])
    def test_matrix(self):
        self.assertEqual(translate({'op':'matrix_pd','matrix':[['3/2','1/2'],['1/2',2]]})['task']['source_text'],'p op pd 2\n3/2 1/2\n1/2 2\n')
        self.assertEqual(translate({'op':'matrix_psd','matrix':[[1,2],[2,1]]})['task']['kind'],'core')
    def test_rejections(self):
        for expr in [['eval','x'],['I','x',p(v('x'),4)],['D','z',v('x')],['sub',v('x'),{'z':v('x')}],['q','1/0'],['^',v('x'),True]]:
            with self.subTest(expr=expr),self.assertRaises(ValueError): polynomial(expr,['x','y'])
        for t in [{'op':'matrix_pd','matrix':[[1,2],[3,1]]},{'op':'matrix_pd','matrix':[[True]]},{'op':'invariant','vars':['x','y'],'field':[p(v('x'),4),v('y')],'degree':4}]:
            with self.assertRaises(ValueError):translate(t)
    def test_no_claim_injection(self):
        class Stub:
            @staticmethod
            def handle(proposal,out,memory,seconds): return {'verdict':'UNKNOWN','claims':[]}
        r=run({'op':'matrix_pd','matrix':[[1]]},Stub,'.');self.assertEqual(r['verdict'],'UNKNOWN');self.assertEqual(r['claims'],[])
if __name__=='__main__':unittest.main()
