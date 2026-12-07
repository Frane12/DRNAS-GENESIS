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

class LogTimeAverageTest(unittest.TestCase):
    def make(self, tail="REPEATING_UPPER_ENVELOPE", high="49/16", low="9/16", beta="9/10"):
        return {"log_time_cases":[{"id":"pulse","z0_upper":1,"beta":beta,
            "tail_assumption":tail,"windows":[{"s":[0,1],"c":[high,high]},
                                              {"s":[1,3],"c":[low,low]}]}]}
    def test_pulse(self):
        r=run(self.make())
        c=r["cases"]["pulse"]
        self.assertEqual(c["c_average"],[Q(67,48),Q(67,48)])
        self.assertEqual(c["c_max_upper"],Q(49,16))
        self.assertEqual(c["certain_above_2_fraction"],Q(1,3))
        self.assertEqual(c["verdict"],"CONDITIONAL_CONTINUATION")
        self.assertFalse(c["tail_envelope_verified"])
        self.assertEqual(r["status"],"UNKNOWN")
    def test_finite_trace(self):
        self.assertEqual(run(self.make("NONE"))["cases"]["pulse"]["verdict"],"FINITE_TRACE_ONLY")
    def test_equality(self):
        self.assertEqual(run(self.make(high=2,low=2))["cases"]["pulse"]["verdict"],"NOT_ESTABLISHED")
    def test_beta_not_sufficient(self):
        self.assertEqual(run(self.make(beta="1/2"))["cases"]["pulse"]["verdict"],"NOT_ESTABLISHED")
    def test_gap(self):
        r=self.make()
        r["log_time_cases"][0]["windows"][1]["s"]=[2,3]
        with self.assertRaises(ValueError):
            run(r)
    def test_negative(self):
        with self.assertRaises(ValueError):
            run(self.make(low=-1))
    def test_exact_grid(self):
        # 101*101 exact controls of the quadratic Jensen implication.
        for i in range(101):
            for j in range(101):
                z=Q(i,100)
                b=Q(j+1,102)
                self.assertEqual(z*z+z < b*b+b,z<b)
