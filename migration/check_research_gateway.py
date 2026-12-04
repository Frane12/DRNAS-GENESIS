#!/usr/bin/env python3
from copy import deepcopy
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import research_gateway as g

class TestGateway(unittest.TestCase):
    def setUp(self):
        self.req=json.loads((ROOT/"research/gateway_examples/navier_stokes.json").read_text())
    def test_axes(self):
        p=g.compile_request(self.req)
        self.assertEqual([len(x["jobs"]) for x in p],[1,4,1])
        self.assertEqual({x["bindings"]["amplitude"] for x in p[1]["jobs"]},{"1/8","1/4"})
    def test_rejects_unknown_native_field(self):
        self.req["phases"][0]["task"]["arbitrary_formula"]="something"
        with self.assertRaises(ValueError):g.compile_request(self.req)
    def test_unused_parameter(self):
        self.req["phases"][0]["axes"]={"unused":[1]}
        with self.assertRaises(ValueError):g.compile_request(self.req)
    def test_unregistered_claim_in_metadata(self):
        r={"job_state":"COMPLETED","verdict":"RESEARCH_ONLY","claims":[{"claim":"FAKE","scope":"x","verifier":"x"}]}
        self.assertEqual(g.direct_verified_claims(r),[])
    def test_real_native_control_and_feedback(self):
        self.req["phases"]=self.req["phases"][:1]
        self.req["context"]["hypotheses"].append("preserve this exact text")
        raw=json.dumps(self.req).encode()
        with tempfile.TemporaryDirectory() as tmp:
            binary=os.environ.get('DRNAS_NATIVE_FOURIER')
            runner=g.native_parity_runner(binary) if binary else g.native_run
            res=g.execute(self.req,raw,g.compile_request(self.req),Path(tmp),60,runner=runner)
            trial=res["phases"][0]["trials"][0]
            self.assertIn("NS_PLANAR_REDUCTION_VERIFIED",trial["verified_claim_ids"])
            packet=json.loads((Path(res["work"])/"researcher_feedback.json").read_text())
            self.assertEqual(packet["request"],self.req)
            if binary:self.assertEqual(packet["responses"][trial["id"]]["native_fourier_preflight"]["status"],"EXACT_PARITY")
    def test_open_gate(self):
        phase={"depends_on":["x"],"when":"if_open","claim":"TARGET"}
        previous={"x":{"state":"COMPLETED","trials":[{"job_state":"COMPLETED","verdict":"UNKNOWN","verified_claim_ids":[]}]}}
        self.assertIsNone(g.condition(phase,previous))
        previous["x"]["trials"][0]["job_state"]="TIMED_OUT"
        self.assertEqual(g.condition(phase,previous),"DEPENDENCY_EVIDENCE_INCOMPLETE")
if __name__=="__main__":unittest.main()
