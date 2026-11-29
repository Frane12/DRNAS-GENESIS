"""Regression tests for the native checker and normal DRNAS entry point."""
import copy
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

CORE = Path(__file__).resolve().parents[1]
REPO = CORE.parents[1]
BIN = CORE / "bin" / "drnas-mathphy"

OSCILLATOR = {
    "kind": "mathphy", "op": "discover_invariants", "variables": ["q", "p"], "max_degree": 4,
    "field": [[["1", [0, 1]]], [["-4", [1, 0]]]],
}
SHEAR = {
    "kind": "mathphy", "op": "periodic_shear", "viscosity": "1/10",
    "modes": [{"k": [0, 2, 0], "wave": "sin", "amplitude": ["3/2", "0", "0"]},
              {"k": [0, 0, -3], "wave": "cos", "amplitude": ["-1/7", "0", "0"]}],
}


def relation(operator, left, right=()):
    return {"kind": "mathphy", "op": "relation", "variables": ["x"],
            "relation": operator, "left": left, "right": list(right)}


class MathPhy(unittest.TestCase):
    def setUp(self):
        self.work = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.input = self.work / "input.json"
        self.certificate = self.work / "certificate.json"

    def run_json(self, *command, returncode=0):
        process = subprocess.run(command, capture_output=True, text=True, timeout=30)
        self.assertEqual(process.returncode, returncode, process.stdout + process.stderr)
        return json.loads(process.stdout)

    def solve(self, task, returncode=0):
        self.input.write_text(json.dumps(task))
        output = self.run_json(BIN, "solve", self.input, "5000", returncode=returncode)
        self.assertEqual(output["request_sha256"], hashlib.sha256(self.input.read_bytes()).hexdigest())
        return output

    def verify(self, certificate, returncode=0):
        self.certificate.write_text(json.dumps(certificate))
        return self.run_json(BIN, "verify", self.input, self.certificate, "5000", returncode=returncode)

    def bridge(self, task):
        self.input.write_text(json.dumps({"schema_version": "1.0", "action": "execute",
                                         "user_message": "MathPhy", "summary": "Test",
                                         "assumptions": [], "task": task}))
        return self.run_json(sys.executable, REPO / "drnas.py", "--file", self.input,
                             "--out", self.work / "runs", "--seconds", "20")

    def test_exact_identity_and_fraction_reduction(self):
        task = relation("eq", [["1/3", [8]], ["1/6", [8]], ["-0", [0]]], [["01/02", [8]]])
        output = self.solve(task)
        claim = output["verified_claims"][0]
        self.assertEqual(claim["left_minus_right"], [])
        self.assertEqual(claim["scope"]["quantifier"], "all_real_points")
        self.assertEqual(self.verify(output["certificate"])["verified_claims"], [claim])

    def test_proposal_has_no_claim_authority(self):
        task = relation("eq", [["1", [1]]], [["1", [1]]])
        self.input.write_text(json.dumps(task))
        result = self.run_json(BIN, "propose", self.input, "5000")
        self.assertEqual(result["status"], "CANDIDATE")
        self.assertEqual(result["verified_claims"], [])
        self.assertEqual(self.verify(result["certificate"])["status"], "PASS")

    def test_each_relation_and_strictness(self):
        positive = [["1", [0]], ["1/3", [2]]]
        negative = [["-1", [0]], ["-1/3", [2]]]
        for operator, terms in (("ge", positive), ("gt", positive), ("ne", positive),
                                ("le", negative), ("lt", negative), ("ne", negative)):
            with self.subTest(operator=operator, terms=terms):
                self.assertEqual(self.solve(relation(operator, terms))["status"], "PASS")
        strict = self.solve(relation("gt", [["1", [2]]]))
        self.assertEqual(strict["verified_claims"][0]["claim"], "POLYNOMIAL_RELATION_REFUTED")
        self.assertEqual(strict["verified_claims"][0]["point"], ["0"])

    def test_exact_counterexample_handles_cross_terms(self):
        task = {"kind": "mathphy", "op": "relation", "variables": ["x", "y", "z"],
                "relation": "eq", "left": [["1", [1, 2, 3]], ["-1", [1, 2, 1]]], "right": []}
        output = self.solve(task)
        claim = output["verified_claims"][0]
        self.assertNotEqual(claim["left_value"], claim["right_value"])
        self.assertEqual(self.verify(output["certificate"])["verified_claims"], [claim])
        certificate = dict(output["certificate"], point=["0", "0", "0"])
        self.assertEqual(self.verify(certificate, 3)["verified_claims"], [])

    def test_unknown_for_inconclusive_sign_search(self):
        task = relation("ge", [["1", [2]], ["2", [1]], ["1", [0]]])
        output = self.solve(task)
        self.assertEqual(output["reason"], "NO_SCOPED_PROOF")
        self.assertEqual(output["verified_claims"], [])
        self.assertEqual(len(output["attempts"]), 2)

    def test_nonconstant_law_discovered_and_replayed(self):
        output = self.solve(OSCILLATOR)
        expected = [[["1/4", [0, 2]], ["1", [2, 0]]]]
        self.assertEqual(output["verified_claims"][0]["laws"], expected)
        self.assertEqual([attempt["degree"] for attempt in output["attempts"]], [1, 2])
        self.assertEqual(self.verify(output["certificate"])["status"], "PASS")
        altered = copy.deepcopy(output["certificate"])
        altered["laws"][0][0][0] = "1/3"
        self.assertEqual(self.verify(altered, 3)["reason"], "CERTIFICATE_REJECTED")
        altered = dict(output["certificate"], request_sha256="0" * 64)
        self.assertEqual(self.verify(altered, 3)["reason"], "CERTIFICATE_REJECTED")

    def test_supplied_law_and_damped_counterexample(self):
        task = {key: value for key, value in OSCILLATOR.items() if key != "max_degree"}
        task.update(op="conservation", law=[["2", [2, 0]], ["1/2", [0, 2]]])
        self.assertEqual(self.solve(task)["verified_claims"][0]["claim"], "POLYNOMIAL_CONSERVATION_LAW")
        damped = copy.deepcopy(task)
        damped["field"][1].append(["-1", [0, 1]])
        output = self.solve(damped)
        self.assertEqual(output["verified_claims"][0]["lie_derivative_at_point"], "-1")
        self.assertEqual(output["verified_claims"][0]["scope"]["quantifier"], "exists_local_solution")

    def test_empty_search_does_not_claim_nonexistence(self):
        task = dict(OSCILLATOR, max_degree=1)
        self.assertEqual(self.solve(task)["verified_claims"], [])

    def test_periodic_shear_exact_rates_and_inapplicable_case(self):
        output = self.solve(SHEAR)
        claim = output["verified_claims"][0]
        self.assertEqual(claim["claim"], "EXACT_PERIODIC_SHEAR_SOLUTION")
        self.assertEqual([mode["decay_rate"] for mode in claim["modes"]], ["2/5", "9/10"])
        self.assertEqual(self.verify(output["certificate"])["status"], "PASS")
        crossed = copy.deepcopy(SHEAR)
        crossed["modes"][1]["amplitude"] = ["0", "1", "0"]
        self.assertEqual(self.solve(crossed)["verified_claims"], [])
        forged = dict(output["certificate"], request_sha256=hashlib.sha256(self.input.read_bytes()).hexdigest())
        self.assertEqual(self.verify(forged, 3)["reason"], "CERTIFICATE_REJECTED")

    def test_invalid_inputs(self):
        for task in (relation("eq", [[0.5, [2]]]), relation("eq", [["1/0", [2]]]),
                     relation("eq", [["1", [9]]]), dict(OSCILLATOR, variables=["q", "q"]),
                     dict(SHEAR, viscosity="-1")):
            with self.subTest(task=task):
                self.assertEqual(self.solve(task, 2)["verified_claims"], [])
        self.input.write_text('{"kind":"mathphy","kind":"mathphy"}')
        duplicate = self.run_json(BIN, "solve", self.input, "5000", returncode=2)
        self.assertIn("Duplicate JSON key", duplicate["diagnostic"])

    def test_bridge_receipt_and_replay(self):
        output = self.bridge(OSCILLATOR)
        self.assertEqual(output["verdict"], "VERIFIED_CLAIMS")
        claim = output["claims"][0]
        self.assertEqual(claim["verifier"], "drnas-mathphy/1")
        run_path = Path(output["local_work_directory"])
        certificate = run_path / "certificate.json"
        self.assertEqual(hashlib.sha256(certificate.read_bytes()).hexdigest(), claim["certificate_sha256"])
        self.assertEqual(self.run_json(BIN, "verify", run_path / "request.json", certificate, "5000")["status"], "PASS")
        self.assertEqual(self.bridge(relation("lt", []))["verdict"], "VERIFIED_COUNTEREXAMPLE")

    def test_adaptive_research_campaign(self):
        template = relation("ge", [["$parameter", [0]], ["1", [2]]])
        campaign = {"kind": "research_campaign", "objective": "Istraži znak x^2+a.",
                    "target_claim": "POLYNOMIAL_RELATION",
                    "sweep": {"template": template, "lower": "-1", "upper": "1", "samples": 5, "prefer": "lower"},
                    "controls": [{"id": "false", "problem": relation("ge", [["-2", [0]]]),
                                  "claim": "POLYNOMIAL_RELATION_REFUTED"}]}
        result = self.bridge(campaign)
        self.assertEqual(result["verdict"], "RESEARCH_RESULTS")
        report = result["campaign"]
        self.assertEqual(report["status"], "CONTROLLED_REPRODUCTION")

    def test_weyl_product_order_and_tamper(self):
        x=[["1",[1,0,0,0]]]
        p=[["1",[0,1,0,0]]]
        task={"kind":"mathphy","op":"weyl_product","left":x,"right":p}
        out=self.solve(task)
        expected={"real":[["1",[1,1,0,0]]],"imag":[["1/2",[0,0,1,0]]]}
        self.assertEqual(out["verified_claims"][0]["product"],expected)
        self.assertEqual(self.verify(out["certificate"])["status"],"PASS")
        bad=copy.deepcopy(out["certificate"]);bad["product"]["imag"][0][0]="-1/2"
        self.assertEqual(self.verify(bad,3)["reason"],"CERTIFICATE_REJECTED")
        reverse=self.solve(dict(task,left=p,right=x))
        self.assertEqual(reverse["verified_claims"][0]["product"]["imag"],[["-1/2",[0,0,1,0]]])

    def test_weyl_harmonic_and_quartic_powers(self):
        H=[["1/2",[2,0,0,0]],["1/2",[0,2,0,0]],["1/4",[4,0,0,1]]]
        task={"kind":"mathphy","op":"weyl_powers","hamiltonian":H,"max_order":6}
        out=self.solve(task)
        claim=out["verified_claims"][0]
        self.assertEqual(claim["checked_order"],6)
        powers=claim["powers"]
        h2={tuple(e):c for c,e in powers[1]}
        h3={tuple(e):c for c,e in powers[2]}
        self.assertEqual(h2[(0,0,2,0)],"-1/4")
        self.assertEqual(h2[(2,0,2,1)],"-3/4")
        self.assertEqual(h3[(0,0,4,1)],"9/32")
        self.assertEqual(self.verify(out["certificate"])["status"],"PASS")
        bad=copy.deepcopy(out["certificate"]);bad["powers"][2][0][0]="0"
        self.assertEqual(self.verify(bad,3)["reason"],"CERTIFICATE_REJECTED")
        self.assertEqual(self.bridge(task)["verdict"],"VERIFIED_CLAIMS")

    def test_weyl_nontrivial_product_and_bound(self):
        task={"kind":"mathphy","op":"weyl_product","left":[["1",[2,0,0,0]]],"right":[["1",[0,2,0,0]]]}
        out=self.solve(task)["verified_claims"][0]["product"]
        self.assertEqual(out["real"],[["-1/2",[0,0,2,0]],["1",[2,2,0,0]]])
        self.assertEqual(out["imag"],[["2",[1,1,1,0]]])
        too_high={"kind":"mathphy","op":"weyl_powers","hamiltonian":[],"max_order":13}
        self.assertEqual(self.solve(too_high,2)["verified_claims"],[])

    def test_weyl_centralizer_completeness_and_tamper(self):
        H=[["1/2",[2,0,0,0]],["1/2",[0,2,0,0]]]
        task={"kind":"mathphy","op":"weyl_centralizer","hamiltonian":H,"max_degree":4}
        out=self.solve(task)
        c=out["verified_claims"][0]
        self.assertEqual((c["monomial_count"],c["rank"],c["dimension"]),(55,48,7))
        self.assertEqual(self.verify(out["certificate"])["status"],"PASS")
        for action in ("missing","duplicate","rank","noncommuting"):
            bad=copy.deepcopy(out["certificate"])
            if action=="missing":bad["basis"].pop()
            elif action=="duplicate":bad["basis"][-1]=bad["basis"][0]
            elif action=="rank":bad["rank"]+=1
            else:bad["basis"][0]=[["1",[1,0,0,0]]]
            self.assertEqual(self.verify(bad,3)["reason"],"CERTIFICATE_REJECTED")
        self.assertEqual(self.bridge(task)["verdict"],"VERIFIED_CLAIMS")

    def test_weyl_centralizer_not_restricted_to_hamiltonian_powers(self):
        # X commutes with X^2, but it cannot be a polynomial in X^2.
        task={"kind":"mathphy","op":"weyl_centralizer",
              "hamiltonian":[["1",[2,0,0,0]]],"max_degree":1}
        claim=self.solve(task)["verified_claims"][0]
        self.assertEqual(claim["dimension"],1)
        self.assertEqual(claim["basis"],[[["1",[1,0,0,0]]]])

    def test_weyl_centralizer_empty_is_complete_scoped_result(self):
        task={"kind":"mathphy","op":"weyl_centralizer","max_degree":1,
              "hamiltonian":[["1",[0,2,0,0]],["1",[4,0,0,1]]]}
        c=self.solve(task)["verified_claims"][0]
        self.assertEqual((c["dimension"],c["rank"]),(0,2))
        self.assertEqual(c["basis"],[])


if __name__ == "__main__":
    unittest.main()
