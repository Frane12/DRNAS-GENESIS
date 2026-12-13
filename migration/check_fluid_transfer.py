"""Integration and non-admission checks for the public DRNAS fluid commands."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research.navier_stokes.teorija_polja.transfer import runner


class TransferTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)

    def cli(self, *args, status=0):
        proc = subprocess.run([sys.executable, "-B", str(ROOT / "drnas.py"),
                               "--out", str(self.out), "--seconds", "180", *map(str, args)],
                              cwd=self.out, capture_output=True, text=True, timeout=200,
                              env={**os.environ, "PYTHONOPTIMIZE": "1"})
        self.assertEqual(proc.returncode, status, (proc.stderr, proc.stdout[-800:]))
        if status == 2:
            return
        result = json.loads(proc.stdout)
        self.assertEqual(result["claims"], [])
        self.assertFalse(result["proof_memory"])
        self.assertEqual(result["regularity_R3"], "UNKNOWN")
        self.assertEqual(result["verdict"], "RESEARCH_ONLY" if not status else "NOT_RUN")
        if "directory" in result:
            folder = Path(result["directory"])
            self.assertEqual(folder.parent, self.out)
            self.assertEqual(json.loads((folder/"result.json").read_text(encoding="utf-8")), result)
        return result

    def test_archives(self):
        result = self.cli("--fluid-transfer", "all")
        self.assertEqual([x["module"] for x in result["results"]], list(runner.MODULES))
        for row in result["results"]:
            self.assertEqual(row["status"], "CHECKS_PASSED")
            self.assertTrue((Path(result["directory"]) / row["log"]).is_file())

    def test_density(self):
        r = self.cli("--fluid-forecast", runner.HERE / "density.json")
        data = r["results"][0]["forecast"]
        self.assertEqual(data["observable"], "Pi4")
        self.assertAlmostEqual(data["by_time_order"]["5"], .34222041827933175, places=12)

    def test_shear_crossing(self):
        r = self.cli("--fluid-forecast", runner.HERE / "shear.json")
        data = json.loads((Path(r["directory"])/"forecast.json").read_text())
        self.assertFalse(data["certified_sign"])
        self.assertEqual(len(data["series"]), 513)
        self.assertEqual(data["summary"], r["results"][0]["forecast"])
        q = data["summary"]
        self.assertTrue(q["order4_6_disagree_positive"])
        self.assertAlmostEqual(q["moments"]["M"], -1.0, places=12)
        self.assertAlmostEqual(q["by_epsilon_order"]["6"], 3.24816479e-7, delta=2e-10)
        self.assertLess(q["by_epsilon_order"]["4"], 0)

    def test_fail_closed(self):
        self.cli("--fluid-transfer", "missing", status=1)
        self.cli("--fluid-transfer", "turn", "--memory", "db", status=2)
        self.cli("--fluid-transfer", "turn", "--lyap", "all", status=2)
        self.cli("--fluid-transfer", "all", "--seconds", "nan", status=1)
        short = self.cli("--fluid-transfer", "all", "--seconds", "0.000001", status=1)
        self.assertEqual(short["job_state"], "TIMED_OUT")
        path = self.out / "bad.json"
        for text in ['{}', '{"family":"density","time":0.1,"epsilon":1,"C":1}',
                     '{"family":"density","C":0,"C":1,"epsilon":1,"time":0}',
                     '{"family":"shear","mode":true,"sigma":1,"epsilon":0.05,"angle_deg":0}',
                     '{"family":"shear","mode":1,"sigma":1,"epsilon":NaN,"angle_deg":0}',
                     '{"family":"shear","mode":2,"sigma":1,"epsilon":0.05,"angle_deg":0}']:
            path.write_text(text)
            self.cli("--fluid-forecast", path, status=1)

    def test_tamper(self):
        manifest = (runner.DATA / "manifest.json").read_bytes()
        (self.out / "manifest.json").write_bytes(manifest)
        name = json.loads(manifest)["modules"]["shear"]["archive"]["file"]
        (self.out / name).write_bytes(b"not the verified archive")
        with patch.object(runner, "DATA", self.out), patch.object(runner.subprocess, "run") as process:
            for damaged in (False, True):
                if damaged:
                    (self.out / "manifest.json").write_bytes(manifest + b" ")
                result = runner.run("shear", None, self.out, 10)
                self.assertEqual(result["verdict"], "NOT_RUN")
                self.assertIn("SHA-256 mismatch", result["error"])
                process.assert_not_called()


if __name__ == "__main__":
    unittest.main()
