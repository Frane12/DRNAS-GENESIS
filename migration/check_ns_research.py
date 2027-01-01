"""Public route regression and optional CI invariant checks."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research.navier_stokes.teorija_polja.ns_research import runner


class TestNS(unittest.TestCase):
    def call(self, *args, expected):
        with tempfile.TemporaryDirectory() as tmp:
            p = subprocess.run([sys.executable, ROOT / "drnas.py", "--out", tmp, *args],
                               cwd=tmp, text=True, capture_output=True, timeout=30)
            self.assertEqual(p.returncode, expected, p.stdout + p.stderr)
            return p.stdout

    def test_isolation(self):
        for opts in (["--ns-research", "quick", "--memory", "bad"],
                     ["--ns-research", "quick", "--fluid-transfer", "all"],
                     ["--ns-research", "quick", "--capabilities"],
                     ["--ns-prior", "x", "--capabilities"]):
            self.call(*opts, expected=2)

    def test_budget(self):
        for secs, state in [("0", "REJECTED"), ("nan", "REJECTED"), ("1e-8", "TIMED_OUT")]:
            result = json.loads(self.call("--ns-research", "quick", "--seconds", secs, expected=1))
            self.assertEqual(result["job_state"], state)
            self.assertEqual(result["claims"], [])
            self.assertNotIn("summary", result)
            self.assertIs(result["proof_memory"], False)

    def test_prior_is_provenance_only(self):
        with tempfile.TemporaryDirectory() as t:
            path = Path(t) / "memory.json"
            path.write_text('{"schema":"foreign"}')
            self.assertRaises(ValueError, runner.prior_metadata, path)
            path.write_text(json.dumps(dict(schema="DRNAS_NS_AUTONOMOUS_MEMORY25_V1",
                            operator_sha256="b"*64, history=[{"admitted": True}])))
            digest = runner.sha(path)
            lineage = runner.prior_metadata(path)
            self.assertEqual(lineage["sha256"], digest)
            self.assertEqual(lineage["verified_claims"], [])
            self.assertEqual(lineage["entries"], 1)
            self.assertEqual(runner.sha(path), digest)

    def test_wrong_checkpoint(self):
        with tempfile.TemporaryDirectory() as t:
            root = Path(t) / "ns-research"
            root.mkdir()
            fingerprint = runner.source_key()
            runner.write(root / "memory-physics-first.json", dict(run="../outside", engine_sha256=fingerprint,
                         config_sha256=runner.sha(runner.ENGINE / "configs/research.json")))
            # This guard is exercised after the shared build in integration CI.
            if not (runner.ENGINE / "vendor/core/bin/.source").exists():
                self.skipTest("Build required")
            state = runner.run("autonomous", Path(t), 5)
            self.assertEqual(state["job_state"], "FAILED")
            self.assertIn("Invalid research run ID", state["error"])

    def test_legacy_checkpoint_is_inert(self):
        with tempfile.TemporaryDirectory() as t:
            root = Path(t) / "ns-research"
            root.mkdir()
            legacy = root / "memory.json"
            runner.write(legacy, dict(run="../outside", engine_sha256=runner.source_key(),
                         config_sha256=runner.sha(runner.ENGINE / "configs/research.json")))
            original = legacy.read_bytes()
            # Stop at the actual NEW worker dispatch, without running a duplicate campaign.
            # The integration check_run separately exercises real NEW and REPLAY.
            if not (runner.ENGINE / "vendor/core/bin/.source").exists():
                self.skipTest("Build required")
            seen = []

            def stop_at_new(args, work, deadline):
                self.assertEqual(args[0], "run", args)
                self.assertEqual(Path(args[4]), work / "campaign")
                seen.append(work)
                raise TimeoutError

            with patch.object(runner, "launch", side_effect=stop_at_new):
                state = runner.run("autonomous", Path(t), 5)
            self.assertEqual(len(seen), 1)
            self.assertEqual(state["job_state"], "TIMED_OUT")
            self.assertEqual(state["operation"], "NEW")
            self.assertEqual(Path(state["campaign"]), seen[0] / "campaign")
            self.assertEqual(legacy.read_bytes(), original)
            self.assertFalse((root / "memory-physics-first.json").exists())


def check_discovery(s, campaign, base_count):
    d = s["discovery"]
    if (d["schema"] != "DRNAS_NS_DISCOVERY_2" or d["proof"] or d["causal"]
            or d["verified_claims"] or d["scope"] != "RESEARCH_ONLY"
            or d["stop"] != "CONTROLS_COMPLETE" or d["budget"] != 7 or not 6 <= d["used"] <= d["budget"]
            or d["frozen"]["split"] != 24 or d["frozen"]["searched"] < 2):
        raise ValueError("Incomplete discovery or invalid scope")
    names = {name for item in d["probes"] for name in item["trajectories"].values()}
    if d["deployed"] != "physics" or d["family_gate"] != "UNKNOWN" or "viscosity" not in d:
        raise ValueError("Invalid deployment or missing viscosity transfer")
    names.update(d["viscosity"]["trajectories"].values())
    if (s["trajectories"] != base_count + d["used"] or len(names) != d["used"]
            or names != {k for k in s["simultaneous"] if k.startswith("probe_")}):
        raise ValueError("Missing discovery trajectories")
    for test in (d["holdout"], d["probes"][-1], d["viscosity"]):
        if set(test["checks"]) != {"base", "time", "space"}:
            raise ValueError("Missing discovery controls")
    chosen = [i for i, option in enumerate(d["options"]) if option["eligible"]]
    if [probe["option"] for probe in d["probes"]] != chosen[:len(d["probes"])]:
        raise ValueError("Unexpected experiment order")
    plan = json.loads((campaign / "discovery_plan.json").read_bytes())
    if plan != {k:d[k] for k in ("frozen", "options")}:
        raise ValueError("Frozen experiment plan mismatch")


def check_run(directory):
    root = Path(directory)
    a, b = [json.loads((root / name).read_bytes()) for name in ("new.json", "replay.json")]
    if a["operation"] != "NEW" or b["operation"] != "REPLAY" or a["campaign"] != b["campaign"]:
        raise ValueError("Missing new execution or verified reuse")
    for result in (a, b):
        if (result["job_state"] != "COMPLETED" or result["verdict"] != "RESEARCH_ONLY"
                or result["proof_memory"] or result["claims"] or result["regularity_R3"] != "UNKNOWN"
                or result["regularity_all_data"] != "OPEN"):
            raise ValueError("research firewall")
    s = a["summary"]
    if s != b["summary"] or s["capture_samples"] != 81:
        raise ValueError("replay or coverage mismatch")
    check_discovery(s, Path(a["campaign"]), base_count=11)
    if set(s["shell_errors"]) != set(s["genesis_scale_error"]) or len(s["shell_errors"]) != s["trajectories"]:
        raise ValueError("Missing shell diagnostics")
    joint = s["fluid3d"]
    if (joint["policy"]["schema"] != "DRNAS_FLUID3D_1" or joint["policy"]["proof"]
            or joint["policy"]["verified_claims"] or joint["causal"]
            or set(s["simultaneous"]) != set(s["shell_errors"])
            or joint["nodes"] != sum(v["nodes"] for v in s["simultaneous"].values())
            or s["interference_control"] != "CERTIFIED_COUNTEREXAMPLE"
            or any(r["nhc_fluid3d"] != "REPLAYED_NUMERICAL_IDENTITIES_ONLY" for r in (a,b))):
        raise ValueError("Missing simultaneous 3D evidence or invalid scope")
    for item in s["simultaneous"].values():
        if (item["proof"] or len(item["signed_matrix"]) != 3
                or any(len(row) != 4 for row in item["signed_matrix"])
                or item["three_time"].get("doubling_certified") is not False):
            raise ValueError("Invalid 3D matrix or terminal test")
    controls = [step for step in s["iterations"] if step["scheduled"]]
    if [step["reason"] for step in controls] != ["max_tail", "SAT_CONTROL", "SAT_CONTROL"]:
        raise ValueError("Unexpected feedback priorities")
    attempts = {a["task"]: a for a in s["iterations"][-1]["attempts"]}
    if set(attempts) != {"stress_0_space", "stress_1_time", "stress_1_space"}:
        raise ValueError("Missing independent controls")
    if attempts["stress_0_space"]["state"] != "UNRESOLVED":
        raise ValueError("Unresolved Taylor–Green tail lost")
    if [v["status"] for v in s["arcs"]] != ["RESIDUAL_ENTRY","UNKNOWN","RESIDUAL_ENTRY","RESIDUAL_ENTRY"]:
        raise ValueError("arc controls")
    if not any(q["status"]=="UNSAT" and q["name"]=="lambda_ceiling" for q in s["finite"]):
        raise ValueError("negative control missing")
    print("NS_RESEARCH_RECEIPT", json.dumps(json.loads(Path(a["memory"]).read_text()), sort_keys=True))


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--check":
        check_run(sys.argv[2])
    else:
        unittest.main()
