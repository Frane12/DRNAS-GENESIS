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


class ContinuationTests(unittest.TestCase):
    def setUp(self):
        sandbox = TemporaryDirectory()
        self.addCleanup(sandbox.cleanup)
        self.root = Path(sandbox.name)
        self.proposal = json.loads(EXAMPLE.with_name("ns_lemma_transfer.json").read_text())

    def execute(self, seconds=90):
        proc = subprocess.run([sys.executable, str(ROOT / "drnas.py"), "--out", str(self.root),
                               "--seconds", str(seconds), "--", json.dumps(self.proposal)],
                              capture_output=True, text=True, timeout=seconds + 10)
        return json.loads(proc.stdout)

    def test_refine_resume_and_reaudit(self):
        import fcntl
        first = self.execute(seconds=.001)
        self.assertIn(first["job_state"], {"TIMED_OUT", "PENDING"})
        checkpoint = Path(first["ns_lemma"]["checkpoint"])
        with checkpoint.with_name("lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            self.assertEqual(self.execute()["ns_lemma"]["outcome"], "IN_PROGRESS")
        result = self.execute()
        self.assertEqual(result["verdict"], "IMPLICATION_PROVED")
        state = json.loads(checkpoint.read_text())
        self.assertTrue(any("added_premise" in step for step in state["steps"]))
        self.assertEqual(result["ns_lemma"]["continuum_R3"], "UNKNOWN")
        self.assertEqual(self.execute()["ns_lemma"]["iterations"], len(state["steps"]))
        state["candidate"]["weights"] = ["0"] * len(state["candidate"]["weights"])
        checkpoint.write_text(json.dumps(state))
        rebuilt = self.execute()
        self.assertEqual(rebuilt["verdict"], "IMPLICATION_PROVED")
        self.assertGreater(rebuilt["ns_lemma"]["iterations"], len(state["steps"]))

    def test_refinement_continues_from_intermediate_witness(self):
        import time
        proc = subprocess.Popen([sys.executable, str(ROOT / "drnas.py"), "--out", str(self.root),
                                 "--seconds", "90", "--", json.dumps(self.proposal)],
                                stdout=subprocess.DEVNULL, start_new_session=True)
        try:
            deadline = time.monotonic() + 30
            while time.monotonic() < deadline and proc.poll() is None:
                files = list(self.root.glob("ns_lemmas/*/checkpoint.json"))
                if files:
                    state = json.loads(files[0].read_text())
                    if state["steps"] and not state["candidate"]:
                        break
                time.sleep(.025)
            else:
                self.fail("No intermediate checkpoint")
        finally:
            proc.terminate()
            proc.wait(timeout=5)
        resumed = self.execute()
        self.assertEqual(resumed["verdict"], "IMPLICATION_PROVED")
        finished = json.loads(files[0].read_text())
        self.assertEqual(finished["steps"][:len(state["steps"])], state["steps"])
        self.assertEqual(len(finished["active"]), len(set(finished["active"])))

    def test_refeeding_model_satisfies_every_original_row(self):
        from fractions import Fraction
        task = self.proposal["task"]
        task["conclusion"]["a"] = {"q1": 1, "q3": 1, "a0": -1, "b0": -1}
        result = self.execute()
        self.assertEqual(result["verdict"], "IMPLICATION_REFUTED")
        point = result["ns_lemma"]["checked_claim"]["certificate"]["point"]
        def value(row):
            return sum(Fraction(c) * Fraction(point[k]) for k, c in row["a"].items())
        for row in task["premises"]:
            if row["sense"] == "=":
                self.assertEqual(value(row), 0)
            else:
                self.assertLessEqual(value(row), 0)
        self.assertGreater(value(task["conclusion"]), 0)
        self.assertEqual(result["claims"], [])

    def test_reject_nonhomogeneous_or_undefined_ratio(self):
        self.proposal["task"]["premises"][0]["b"] = 1
        self.assertEqual(self.execute()["job_state"], "REJECTED")
        self.proposal["task"]["premises"][0]["b"] = "0/0"
        self.assertEqual(self.execute()["job_state"], "REJECTED")

    def test_periodic_target_exhaustion_and_retry(self):
        problem = json.loads(EXAMPLE.read_text())["task"]
        problem.update(modes=[mode([1, 0, 0], [0, 1, 0])], max_order=0)
        task = {"kind": "autonomous", "continue_search": True, "problem": problem,
                "target_claim": "NS_PERIODIC_REGULARITY_CERTIFIED"}
        self.proposal["task"] = task
        unresolved = self.execute()
        self.assertEqual(unresolved["verdict"], "UNKNOWN")
        self.assertEqual(unresolved["autonomy"]["continuation"], "REGISTERED_METHODS_EXHAUSTED")
        self.assertEqual(self.execute()["autonomy"]["attempts"], [])
        task["target_claim"] = "NS_PLANAR_REDUCTION_VERIFIED"
        result = self.execute()
        self.assertEqual(result["autonomy"]["continuation"], "TARGET_VERIFIED")
        self.assertEqual(result["claims"][0]["claim"], task["target_claim"])

    def test_periodic_registered_methods_survive_deadline(self):
        self.proposal["task"] = {"kind": "autonomous", "continue_search": True, "problem": {
            "kind": "navier_stokes", "viscosity": 1, "modes": [mode([1, 0, 0], [0, 1, 0])]}}
        partial = self.execute(seconds=.001)
        pending = partial["autonomy"]["remaining_methods"]
        self.assertEqual(len(pending), 17)
        self.assertIn("adaptive_minimax_bootstrap", pending)
        complete = self.execute()
        self.assertEqual(complete["autonomy"]["continuation"], "TARGET_VERIFIED")


    def test_scoped_target_requires_a_match_in_both_autonomous_modes(self):
        problem = json.loads(EXAMPLE.read_text())["task"]
        problem.update(modes=[mode([1, 0, 0], [0, 1, 0])], max_order=0)
        self.proposal["task"] = {"kind": "autonomous", "problem": problem,
                                 "target_claim": "NS_PERIODIC_REGULARITY_CERTIFIED"}
        ordinary = self.execute()
        self.assertEqual((ordinary["verdict"], ordinary["claims"]), ("UNKNOWN", []))
        auxiliary = ordinary["autonomy"]["auxiliary_results"]
        self.assertEqual(auxiliary[0]["claims"][0]["claim"], "NS_PLANAR_REDUCTION_VERIFIED")
        self.assertIsNone(ordinary["autonomy"]["selected_attempt"])
        self.proposal["task"]["continue_search"] = True
        self.assertEqual(self.execute()["verdict"], "UNKNOWN")
        self.proposal["task"].update(continue_search=False, target_claim="NS_PLANAR_REDUCTION_VERIFIED")
        self.assertEqual(self.execute()["verdict"], "VERIFIED_CLAIMS")

    def test_campaign_resumes_on_new_runner_and_checks_restored_evidence(self):
        import shutil
        self.proposal = json.loads(EXAMPLE.with_name("ns_transfer_obligations.json").read_text())
        nodes = self.proposal["task"]["obligations"]
        nodes.append({"id": "unused", "after": {"ponovni_dotok": "IMPLICATION_PROVED"},
                      "question": "This alternative must remain inactive."})
        partial = self.execute(seconds=.01)
        self.assertEqual(partial["job_state"], "PENDING")
        first = self.execute()
        rows = first["campaign"]["obligations"]
        self.assertEqual([x["outcome"] for x in rows], [
            "IMPLICATION_PROVED", "IMPLICATION_REFUTED", "IMPLICATION_PROVED",
            "OPEN_ANALYTIC", "INAPPLICABLE"])
        self.assertEqual((first["job_state"], first["campaign"]["continuum_R3"], first["claims"]),
                         ("AWAITING_INPUT", "UNKNOWN", []))
        old = self.root
        self.root = old / "fresh"
        for family in ("ns_lemmas", "ns_obligations"):
            shutil.copytree(old / family, self.root / family)
        # Work directories and SQLite history are absent on the new machine.
        self.assertEqual(self.execute()["campaign"], first["campaign"])
        witness = self.root / "ns_lemmas" / rows[1]["task_sha256"] / "checkpoint.json"
        state = json.loads(witness.read_text())
        state["candidate"]["point"] = {name: "0" for name in state["candidate"]["point"]}
        witness.write_text(json.dumps(state))
        graph = next(self.root.glob("ns_obligations/*/checkpoint.json"))
        graph.write_text('{"status":"PROVED","continuum_R3":"PROVED"}')
        replay = self.execute()
        renewed = replay["campaign"]["obligations"]
        self.assertEqual(renewed[1]["outcome"], "IMPLICATION_REFUTED")
        self.assertGreater(renewed[1]["iterations"], rows[1]["iterations"])
        self.assertEqual(renewed[0], rows[0])
        self.assertEqual(replay["campaign"]["continuum_R3"], "UNKNOWN")

    def test_campaign_rejects_cycles_and_extra_premises(self):
        self.proposal = json.loads(EXAMPLE.with_name("ns_transfer_obligations.json").read_text())
        nodes = self.proposal["task"]["obligations"]
        nodes[0]["after"] = {nodes[0]["id"]: "IMPLICATION_PROVED"}
        self.assertEqual(self.execute()["job_state"], "REJECTED")
        nodes[0]["after"] = {}
        nodes[1]["premises"] = []
        self.assertEqual(self.execute()["job_state"], "REJECTED")


if __name__ == "__main__":
    unittest.main()
