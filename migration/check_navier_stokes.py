#!/usr/bin/env python3
"""End-to-end regression controls for the integrated NS route."""

from copy import deepcopy
import json
from pathlib import Path
import sqlite3
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "runtime/developer_kit/examples/navier_stokes.json"


def mode(k, amplitude, wave="sin"):
    return dict(k=k, amplitude=amplitude, wave=wave)


class NavierStokesTests(unittest.TestCase):
    def setUp(self):
        sandbox = TemporaryDirectory()
        self.addCleanup(sandbox.cleanup)
        self.root = Path(sandbox.name)
        self.proposal = json.loads(EXAMPLE.read_text())

    def execute(self, *, seconds=45, memory=False, exit_code=0):
        args = [sys.executable, str(ROOT / "drnas.py"), "--out", str(self.root / "runs"), "--seconds", str(seconds)]
        if memory:
            args += ["--memory", str(self.root / "proof.sqlite")]
        process = subprocess.run([*args, "--", json.dumps(self.proposal)], capture_output=True, text=True, timeout=55)
        self.assertEqual(process.returncode, exit_code, process.stdout + process.stderr)
        return json.loads(process.stdout)

    def family(self, j, order=2):
        task = self.proposal["task"]
        task["max_order"] = order
        for wave in task["modes"][1:]:
            wave["k"][2] = j

    def test_planar_with_passive_component(self):
        self.proposal["task"]["modes"] = [
            mode([0, 1, 0], [16, 0, 0]), mode([1, 0, 0], [0, 0, 16]), mode([1, 1, 0], [0, 0, -16]),
        ]
        output = self.execute()
        self.assertEqual(output["claims"][0]["claim"], "NS_PLANAR_REDUCTION_VERIFIED")
        self.assertEqual(output["claims"][0]["certificate"]["axis"], 2)
        self.assertEqual(output["navier_stokes"]["diagnostics"]["enstrophy_rate"], "512")

    def test_two_components_with_rational_viscosity(self):
        self.proposal["task"].update(viscosity="1/2", modes=[mode([0, 1, 0], [2, 0, 0]), mode([1, 0, 0], [0, 2, 0])])
        output = self.execute()
        self.assertEqual(output["verdict"], "VERIFIED_CLAIMS")
        self.assertEqual(output["navier_stokes"]["diagnostics"]["enstrophy_rate"], "-4")

    def test_second_correction_certifies_existing_unknown_case(self):
        self.family(16, 1)
        self.assertEqual(self.execute()["verdict"], "UNKNOWN")
        self.family(16, 2)
        output = self.execute()
        self.assertEqual(output["verdict"], "VERIFIED_CLAIMS")
        claim = output["claims"][0]
        self.assertEqual(claim["claim"], "NS_PERIODIC_REGULARITY_CERTIFIED")
        self.assertEqual(claim["verifier"], "navier_stokes")
        self.assertLessEqual(claim["certificate"]["ratio_upper_ppm"], 930_000)
        diagnostics = output["navier_stokes"]["diagnostics"]
        self.assertEqual((diagnostics["z_mean_energy_exchange"], diagnostics["z_fluctuation_energy_exchange"]), ("32", "-32"))

    def test_insufficient_bound_is_unknown(self):
        self.family(15)
        output = self.execute()
        self.assertEqual(output["verdict"], "UNKNOWN")
        self.assertEqual(output["reason"], "NO_SUFFICIENT_BOUND")
        self.assertFalse(output["claims"])

    def test_three_dimensional_beltrami_zero_residual(self):
        self.proposal["task"].update(viscosity="2/3", max_order=0, modes=[
            mode([0, 0, 1], [1, 0, 0]), mode([0, 1, 0], [1, 0, 0], "cos"),
            mode([1, 0, 0], [0, 1, 0]), mode([0, 0, 1], [0, 1, 0], "cos"),
            mode([0, 1, 0], [0, 0, 1]), mode([1, 0, 0], [0, 0, 1], "cos"),
        ])
        output = self.execute()
        self.assertEqual(output["claims"][0]["certificate"]["ratio_upper_ppm"], 0)
        self.assertEqual(output["navier_stokes"]["diagnostics"]["enstrophy_rate"], "-4")

    def test_memory_rechecks_and_rejects_forged_certificate(self):
        self.family(17)
        fresh = self.execute(memory=True)
        self.assertEqual(fresh["memory"]["write"], "VERIFIED")
        self.proposal["task"]["memory_only"] = True
        self.assertEqual(self.execute(memory=True)["memory"]["source"], "REPLAY")
        with sqlite3.connect(self.root / "proof.sqlite") as db:
            payload = json.loads(db.execute("SELECT payload FROM proofs WHERE engine='navier_stokes'").fetchone()[0])
            payload["certificates"][0]["ratio_upper_ppm"] = 0
            db.execute("UPDATE proofs SET payload=? WHERE engine='navier_stokes'", (json.dumps(payload).encode(),))
        rejected = self.execute(memory=True)
        self.assertEqual((rejected["reason"], rejected["verdict"], rejected["claims"]), ("MEMORY_INVALID", "UNKNOWN", []))

    def test_invalid_inputs_rejected(self):
        original = deepcopy(self.proposal)
        for fields in ({"viscosity": 0}, {"viscosity": 0.5}, {"max_order": True},
                       {"modes": [mode([1, 0, 0], [1, 0, 0])]},
                       {"modes": [mode([0, 0, 0], [0, 1, 0])]}):
            with self.subTest(fields=fields):
                self.proposal = deepcopy(original)
                self.proposal["task"].update(fields)
                self.assertEqual(self.execute(exit_code=1)["job_state"], "REJECTED")

    def test_timeout_does_not_publish(self):
        output = self.execute(seconds=0.001, exit_code=1)
        self.assertEqual((output["job_state"], output["verdict"], output["claims"]), ("TIMED_OUT", "UNKNOWN", []))


if __name__ == "__main__":
    unittest.main()
