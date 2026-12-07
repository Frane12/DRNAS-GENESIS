import unittest
from fractions import Fraction as Q
from integration.critical_bound import run, candidates, DIMS

def window(t, p, d, g):
    return {"t":t,"Z":[1,2],"P":p,"D":d,
            "features":{"Gamma":[g,g],"nu":[1,1]}}
def fixture():
    return {"cases":[
        {"id":"train","split":"train","windows":[window([0,1],[0,1],[2,3],1),window([1,2],[4,5],[2,3],3)]},
        {"id":"test","split":"holdout","windows":[window([0,1],[0,1],[2,3],"3/2"),window([1,2],[4,5],[2,3],"5/2")]}]}

class CriticalTest(unittest.TestCase):
    def test_exact_time_and_ratio(self):
        r=run(fixture())
        self.assertEqual(r["cases"]["train"]["A_upper"],3)
        self.assertEqual(r["cases"]["train"]["windows"][1]["chi"],[Q(4,3),Q(5,2)])
        self.assertEqual(r["global_regularity"],"OPEN")
        self.assertEqual(r["status"],"UNKNOWN")
    def test_threshold(self):
        c=run(fixture())["candidates"][0]
        self.assertEqual(c["test_threshold"],2)
        self.assertEqual(c["status"],"FINITE_HOLDOUT_SUPPORTED")
    def test_nemesis(self):
        f=fixture()
        f["cases"][1]["windows"][1]["features"]["Gamma"]=[1,1]
        self.assertEqual(run(f)["candidates"][0]["status"],"REFUTED_ON_SUPPLIED_WINDOWS")
    def test_overlap(self):
        f=fixture()
        f["cases"][1]["windows"][1]["features"]["Gamma"]=[1,3]
        self.assertEqual(run(f)["candidates"][0]["status"],"INSUFFICIENT_HOLDOUT")
    def test_signed_production(self):
        f=fixture()
        f["cases"][0]["windows"][0]["P"]=[-3,-1]
        self.assertEqual(run(f)["cases"]["train"]["windows"][0]["chi"],[Q(-3,2),Q(-1,3)])
    def test_zero_dissipation(self):
        f=fixture()
        f["cases"][0]["windows"][0]["D"]=[0,3]
        self.assertIsNone(run(f)["cases"]["train"]["windows"][0]["chi"])
    def test_gap_and_zero_z(self):
        for k,v in (("t",[2,3]),("Z",[0,2])):
            f=fixture()
            f["cases"][0]["windows"][1][k]=v
            with self.assertRaises(ValueError):
                run(f)
    def test_dimensions(self):
        for e in candidates(list(DIMS)):
            self.assertTrue(all(sum(DIMS[n][i]*k for n,k in e.items())==0 for i in range(2)))
    def test_train_only(self):
        f=fixture()
        before=run(f)["candidates"][0]["test_threshold"]
        f["cases"][1]["windows"][1]["features"]["Gamma"]=[10,20]
        self.assertEqual(run(f)["candidates"][0]["test_threshold"],before)

class ClockBudgetTest(unittest.TestCase):
    def test_screenshot(self):
        f={"clock_threshold":"4/3","clock_cases":[
            {"id":"three","partial":["775/2000","777/2000"],"extra":["1/3","1/3"]},
            {"id":"two","partial":["2001/2000","2003/2000"],"extra":["1/3","1/3"]}]}
        r=run(f)
        self.assertEqual(r["cases"]["three"]["verdict"],"BELOW")
        self.assertEqual(r["cases"]["two"]["verdict"],"AT_OR_ABOVE")
        self.assertEqual(r["cases"]["two"]["reserve"],[Q(1991,6000),Q(1997,6000)])
        self.assertEqual(r["status"],"UNKNOWN")
    def test_strict_boundary(self):
        r=run({"clock_threshold":"4/3","clock_cases":[{"id":"eq","partial":[1,1],"extra":["1/3","1/3"]}]})
        self.assertEqual(r["cases"]["eq"]["verdict"],"AT_OR_ABOVE")
    def test_uncertain(self):
        r=run({"clock_threshold":"4/3","clock_cases":[{"id":"uncertain","partial":[1,1],"extra":["1/4","1/2"]}]})
        self.assertEqual(r["cases"]["uncertain"]["verdict"],"UNRESOLVED")
