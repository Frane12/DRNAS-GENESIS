import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
class LyapSuiteTests(unittest.TestCase):
    def test_all(self):
        with tempfile.TemporaryDirectory() as out:
            p = subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--lyap","all","--out",out,"--seconds","60"],capture_output=True,text=True,timeout=70)
            self.assertEqual(p.returncode,0,p.stdout+p.stderr)
            r = json.loads(p.stdout)
            self.assertEqual(r["verdict"],"RESEARCH_ONLY")
            self.assertEqual(r["claims"],[])
            self.assertEqual(r["memory"]["write"],"NOT_STORED")
            self.assertEqual(r["global_regularity"],"UNKNOWN")
            self.assertEqual([x["module"] for x in r["results"]],["LYAP01","LYAP02","LYAP03","LYAP04","LYAP05","LYAP06"])
            self.assertTrue(all(x["status"]=="CHECKS_PASSED" for x in r["results"]))
            self.assertEqual(len(list(Path(out).glob("*/result.json"))),1)
if __name__ == "__main__":
    unittest.main()
