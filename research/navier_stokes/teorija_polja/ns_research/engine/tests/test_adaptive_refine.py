import unittest
from plan import refine

class AdaptiveRefinement(unittest.TestCase):
    def setUp(self):
        self.spec=dict(case='tg',n=24,steps=40,T=.8,nu='1/100')
        self.todo={'stress_0':self.spec}
    def report(self,warning=(),tail=0.,error=0.):
        return dict(warning=list(warning),max_tail=tail,B_identity_error=error,Z_max_factor=3.)
    def test_space(self):
        r=refine(self.todo,{'stress_0':self.report(['SCALE_WARNING'])})
        self.assertEqual(r,{'stress_0_space':dict(self.spec,n=32)})
    def test_time(self):
        r=refine(self.todo,{'stress_0':self.report(['QUADRATURE_WARNING'])})
        self.assertEqual(r,{'stress_0_time':dict(self.spec,steps=80)})
    def test_both_and_dedup(self):
        reports={'stress_0':self.report(['SCALE_WARNING','QUADRATURE_WARNING'])}
        a=refine(self.todo,reports)
        self.assertEqual(len(a),1)
        self.todo.update(a)
        b=refine(self.todo,reports)
        self.assertEqual(len(b),1)
        self.assertNotEqual(a,b)
        self.todo.update(b)
        self.assertEqual(refine(self.todo,reports),{})
    def test_existing_identical_spec(self):
        self.todo['other']=dict(self.spec,n=32)
        self.assertEqual(refine(self.todo,{'stress_0':self.report(['SCALE_WARNING'])}),{})
    def test_limits(self):
        self.todo['stress_0']=dict(self.spec,n=96,steps=10000)
        self.assertEqual(refine(self.todo,{'stress_0':self.report(['SCALE_WARNING','QUADRATURE_WARNING'])}),{})

if __name__=='__main__':
    unittest.main()
