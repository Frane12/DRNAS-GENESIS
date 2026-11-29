import copy, json, unittest
from fractions import Fraction as Q
from pathlib import Path
from lyap06 import *

class Audit(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.r=run()
    def test_panel(self):
        r=self.r
        self.assertEqual((r['training_fields'],r['adversarial_fields'],r['holdout_fields']),(100,164,160))
        self.assertEqual(r['holdout_status'],'NOT_REFUTED_FINITE_PANEL')
        self.assertEqual(r['candidate'],encode(0,1,Q(1,4)))
    def test_no_promotion(self):
        self.assertEqual(self.r['claims'],[]); self.assertEqual(self.r['memory_write'],'NOT_STORED'); self.assertEqual(self.r['global_regularity'],'UNKNOWN')
    def test_witnesses(self):
        for row in self.r['rounds'][:-1]:
            w=row['witness']; self.assertTrue(verify(w))
            for field,value in [('metrics',['0']*4),('nu','0'),('candidate',encode(0,1,16)),('modes',[[[1,0,0],'sin',[1,0,0]]])]:
                bad=copy.deepcopy(w); bad['body'][field]=value
                self.assertFalse(verify(bad)); bad['sha256']=digest(bad['body']); self.assertFalse(verify(bad))
    def test_grammar(self):
        for bad in ({},dict(encode(0,1,0),eval='code'),encode(0,0,0),encode(0,1,-1),encode(0,1,17),dict(encode(0,1,0),log_E='1/0'),dict(encode(0,1,0),log_E=True)):
            with self.assertRaises(ValueError): candidate(bad)
    def test_exact_sign(self):
        for a,b,e,s in [(1,-2,4,0),(1,-2,5,1),(1,-2,3,-1),(-1,2,5,-1),(0,0,1,0)]:
            self.assertEqual(root_sign(Q(a),Q(b),Q(e)),s)
    def test_independent_scaling(self):
        m=family(2,1,3,-2,1); r=metrics(m,Q(1)); self.assertEqual(r,family_metrics(2,1,3,-2,1,Q(1)))
        self.assertEqual(metrics(family(2,1,3,-2,2),Q(1)),family_metrics(2,1,3,-2,2,Q(1)))
    def test_solenoidal_rejection(self):
        with self.assertRaises(ValueError): metrics([[[1,0,0],'sin',[1,0,0]]],Q(1))
    def test_seed_repeat(self): self.assertEqual(run(),self.r)
if __name__=='__main__': unittest.main(verbosity=2)
