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
    def test_discovery01(self):
        import copy
        import json
        from pathlib import Path
        example_path=Path(__file__).resolve().parents[2]/"developer_kit/examples/mathphy_discovery01.json"
        task=json.loads(example_path.read_text())["task"]["problem"]["task"]
        with tempfile.TemporaryDirectory() as out:
            r=run(task,out,30)
            self.assertTrue(r["search_complete_within_basis"])
            self.assertEqual(r["cdcl_calls"],0)
            self.assertEqual(r["claims"],[])
            self.assertEqual(r["memory"]["write"],"NOT_STORED")
            self.assertEqual(len(r["invariant_candidates"]),1)
            candidate=r["invariant_candidates"][0]
            self.assertEqual(candidate["status"],"EXACT_SPARSE_REPLAY")
            self.assertEqual({tuple(t["powers"]):t["coefficient"] for t in candidate["terms"]},{(0,2):"1",(2,0):"3",(4,0):"1"})
            damped=copy.deepcopy(task)
            damped["field"][1]=["sub",damped["field"][1],["mul",["var","w"],["var","v"]]]
            self.assertEqual(run(damped,out,30)["invariant_candidates"],[])
            invalid=copy.deepcopy(task)
            invalid["field"][0]=["var","v"]
            with self.assertRaises(ValueError):run(invalid,out,30)
