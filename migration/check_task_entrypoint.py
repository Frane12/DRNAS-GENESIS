#!/usr/bin/env python3
"""Exercise the public command and its evidence handling using a fresh run directory."""

import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


ROOT = Path(__file__).resolve().parents[1]
RUNTIME = ROOT / "runtime"


class TaskEntrypointTests(unittest.TestCase):
    def execute(self, *args, exit_code=0):
        with TemporaryDirectory() as directory:
            result = subprocess.run(
                [sys.executable, str(ROOT / "drnas.py"), "--seconds", "45", "--out", directory, *args],
                cwd=directory, capture_output=True, text=True, timeout=60,
            )
            self.assertEqual(result.returncode, exit_code, result.stdout + result.stderr)
            data = json.loads(result.stdout)
            return data

    def task(self, task):
        return json.dumps({
            "schema_version": "1.0", "action": "execute", "user_message": "Provjeri ovaj model.",
            "summary": "Provjera modela.", "assumptions": [], "task": task,
        })

    def test_matrix_counterexample(self):
        result = self.execute("--", "Provjeri je li matrica [[1,2],[2,1]] pozitivno semidefinitna.")
        self.assertEqual(result["verdict"], "VERIFIED_COUNTEREXAMPLE")
        self.assertEqual(result["claims"][0]["claim"], "COUNTEREXAMPLE")
        self.assertEqual(result["nemesis"]["state"], "VERIFIED_COUNTEREXAMPLE")
        self.assertIn("proof.json", {item["name"] for item in result["evidence"]})

    def test_genesis_certificate(self):
        result = self.execute("--file", str(RUNTIME / "developer_kit/examples/genesis_rg2.json"))
        self.assertEqual(result["verdict"], "VERIFIED_CLAIMS")
        self.assertEqual(result["claims"][0]["claim"], "RG2_COEFFICIENTS_CERTIFIED")
        self.assertFalse(result["physical_validation"])

    def test_nemesis_witness(self):
        result = self.execute(self.task({"kind": "genesis", "engine": "structure", "task": {
            "mode": "contradiction", "rows": [
                {"a": {"x": 1}, "b": "3/2", "sense": "="},
                {"a": {"x": 1}, "b": 2, "sense": "<="},
            ],
        }}))
        self.assertEqual(result["verdict"], "VERIFIED_COUNTEREXAMPLE")
        self.assertEqual(result["claims"][0]["claim"], "AFFINE_FEASIBLE_MODEL")
        self.assertEqual(result["claims"][0]["certificate"]["point"], {"x": "3/2"})

    def test_ym_research_scope(self):
        result = self.execute(self.task({"kind": "ym", "module": "ym139_gravitacijska_sprega"}))
        self.assertEqual(result["job_state"], "COMPLETED")
        self.assertEqual(result["verdict"], "RESEARCH_ONLY")
        self.assertEqual(result["claims"], [])

    def test_ambiguous_prompt_waits_for_input(self):
        result = self.execute("--", "Istraži ponašanje fluida.")
        self.assertEqual(result["job_state"], "AWAITING_INPUT")
        self.assertEqual(result["verdict"], "NOT_RUN")

    def test_invalid_matrix_is_rejected(self):
        result = self.execute("--", "Provjeri je li matrica [[1,2],[3,1]] pozitivno semidefinitna.", exit_code=1)
        self.assertEqual(result["job_state"], "REJECTED")


if __name__ == "__main__":
    unittest.main()
