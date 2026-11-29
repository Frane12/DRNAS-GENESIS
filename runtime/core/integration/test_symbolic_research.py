import tempfile
import unittest
from integration.symbolic_research import Engine,example,run
class SymbolicTest(unittest.TestCase):
    def test_calculus(self):
        e=Engine({"x":[1,0,0],"y":[1,0,0],"z":[1,0,0]})
        x=["var","x"];y=["var","y"];z=["var","z"]
        f=["add",["pow",x,2],["pow",y,2]]
        g,d=e.parse(["grad",f,["x","y","z"]])
        self.assertEqual(str(g),"Matrix([[2*x], [2*y], [0]])")
        self.assertEqual(d[0],1)
        h,_=e.parse(["hessian",f,["x","y"]])
        self.assertEqual(str(h),"Matrix([[2, 0], [0, 2]])")
        v=["vector",x,y,z]
        q,_=e.parse(["divergence",v,["x","y","z"]]);self.assertEqual(q,3)
        q,_=e.parse(["integral",x,"x"]);self.assertEqual(str(q),"x**2/2")
        q,_=e.parse(["outer",v,v]);self.assertEqual(q.shape,(3,3))
        with self.assertRaises(ValueError):e.parse(["add",x,["const",1]])
        with self.assertRaises(ValueError):e.parse(["log",x])
        with self.assertRaises(ValueError):e.parse(["eval","1+1"])
    def test_invariant(self):
        with tempfile.TemporaryDirectory() as out:
            r=run(example(),out,30)
            self.assertTrue(any(x["expression"]=="x**2 + y**2" for x in r["invariant_candidates"]),r["invariant_candidates"])
            self.assertTrue(r["counterexamples"])
            self.assertEqual(r["claims"],[])
            self.assertEqual(r["memory"]["write"],"NOT_STORED")
