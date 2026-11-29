#!/usr/bin/env python3
"""Cross-check LYAP02's exact initial-time identities against the CORE route.

Regression only: does not publish or store mathematical claims.
"""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "research/navier_stokes/lyap02/lyap02_ns_test.py"

class Lyap02Tests(unittest.TestCase):
    def test_original_symbolic_checks(self):
        subprocess.run([sys.executable, str(SOURCE)], check=True, timeout=30)

    def test_three_coordinate_dependent_pair(self):
        # For A=16, k=1, viscosity=1: E=256, ||curl u||_2^2=640.
        # CORE reports full enstrophy rate, whereas LYAP02 uses half.
        for sign, rate in [(-1, "256"), (1, "-3840")]:
            with self.subTest(sign=sign), TemporaryDirectory() as directory:
                proposal = {
                    "schema_version": "1.0", "action": "execute",
                    "user_message": "LYAP02 initial-time regression",
                    "summary": "Exact diagnostic cross-check only",
                    "assumptions": ["Smooth, unforced, incompressible, mean-zero 2pi-periodic field."],
                    "task": {"kind": "navier_stokes", "viscosity": 1, "max_order": 0,
                        "modes": [
                            {"k": [0, 1, 0], "wave": "sin", "amplitude": [16, 0, 0]},
                            {"k": [1, 0, 0], "wave": "sin", "amplitude": [0, 0, 16]},
                            {"k": [1, 1, 0], "wave": "sin", "amplitude": [0, 0, sign*16]},
                            {"k": [0, 0, 1], "wave": "sin", "amplitude": [0, 16, 0]},
                        ]},
                }
                result = subprocess.run(
                    [sys.executable, str(ROOT / "drnas.py"), "--out", directory,
                     "--seconds", "45", "--", json.dumps(proposal)],
                    capture_output=True, text=True, timeout=55,
                )
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                output = json.loads(result.stdout)
                d = output["navier_stokes"]["diagnostics"]
                self.assertEqual((d["energy"], d["enstrophy"], d["enstrophy_rate"]), ("256", "640", rate))
                self.assertEqual(output["verdict"], "UNKNOWN")
                self.assertEqual(output["claims"], [])

if __name__ == "__main__":
    unittest.main()
