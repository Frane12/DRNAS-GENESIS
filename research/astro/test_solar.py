import math
import tempfile
import unittest
from research.astro.solar import BODIES,run

class SolarTest(unittest.TestCase):
    def test_synthetic(self):
        # Deliberately synthetic separated circular orbits, not observed ephemerides.
        radii=[0,0.387,0.723,1,1,1.524,5.203,9.537,19.19,30.07,39.48,1.15]
        states=[]
        au=149597870.7;mu=BODIES[0][2]
        for i,r in enumerate(radii):
            if i==0:states.append([0.]*6);continue
            a=i*0.71;R=r*au;v=math.sqrt(mu/R)
            states.append([R*math.cos(a),R*math.sin(a),0,-v*math.sin(a),v*math.cos(a),0])
        states[4]=states[3].copy();states[4][0]+=384400;states[4][4]+=math.sqrt((BODIES[3][2]+BODIES[4][2])/384400)
        with tempfile.TemporaryDirectory() as tmp:
            r=run({"days":5,"states":states},tmp,60)
            self.assertEqual(r["verdict"],"RESEARCH_ONLY")
            self.assertFalse(r["physical_validation"])
            self.assertEqual(r["claims"],[])
            self.assertTrue(r["diagnostics"]["numerical_gate"],r["diagnostics"])
    def test_reject(self):
        with tempfile.TemporaryDirectory() as tmp:
            for t in ({"days":True},{"days":0},{"states":[]},{"unknown":1}):
                with self.assertRaises(ValueError):run(t,tmp,60)
