import unittest
from plan import refine, feedback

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

    def test_feedback_no_gain_switch(self):
        self.todo['stress_0_space']=dict(self.spec,n=32)
        reports={'stress_0':self.report(['SCALE_WARNING','QUADRATURE_WARNING'],.2,.01),
                 'stress_0_space':self.report(['SCALE_WARNING'],.21,.01)}
        result=feedback(self.todo,reports)
        self.assertEqual(result['attempts'][0]['outcome'],'NO_GAIN')
        self.assertEqual(result['next_task'],{'stress_0_time':dict(self.spec,steps=80)})
    def test_feedback_improvement(self):
        self.todo['stress_0_space']=dict(self.spec,n=32)
        reports={'stress_0':self.report(['SCALE_WARNING'],.2),
                 'stress_0_space':self.report([], .05)}
        self.assertEqual(feedback(self.todo,reports)['attempts'][0]['outcome'],'IMPROVED')

if __name__=='__main__':
    unittest.main()
