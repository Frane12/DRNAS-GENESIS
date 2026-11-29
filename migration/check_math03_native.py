"""End-to-end gate; requires complete installed runtime and CORE binary."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
class MathBridge(unittest.TestCase):
    def call(self, task, expected, claim=None):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"task.json"; path.write_text(json.dumps(task))
            p=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--math",str(path),"--out",str(Path(d)/"runs"),"--seconds","45"],capture_output=True,text=True,timeout=60)
            self.assertEqual(p.returncode,0,p.stdout+p.stderr)
            r=json.loads(p.stdout); self.assertEqual(r["verdict"],expected,r)
            self.assertEqual(r["drnas_math"]["version"],"0.3")
            self.assertFalse(r["physical_validation"])
            self.assertTrue(any(c["claim"]==claim for c in r["claims"]) if claim else bool(r["claims"]),r)
    def test_native_positive(self):
        self.call({"op":"matrix_pd","matrix":[[2,1],[1,2]]},"VERIFIED_CLAIMS")
    def test_native_counterexample(self):
        self.call({"op":"matrix_psd","matrix":[[1,2],[2,1]]},"VERIFIED_COUNTEREXAMPLE","COUNTEREXAMPLE")
    def test_invariant(self):
        t={"op":"invariant","vars":["x","v"],"field":[["v","v"],["*",["q","-2"],["v","x"]]],"degree":2}
        self.call(t,"VERIFIED_CLAIMS","INVARIANT_CERTIFIED")
    def test_refuted_invariant(self):
        t={"op":"invariant","vars":["x","v"],"field":[["v","v"],["*",["q","-2"],["v","x"]]],"degree":2,"candidate":["^",["v","x"],2]}
        self.call(t,"VERIFIED_COUNTEREXAMPLE","INVARIANT_REFUTED")
if __name__=="__main__":unittest.main(verbosity=2)
