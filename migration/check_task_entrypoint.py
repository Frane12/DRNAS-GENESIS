#!/usr/bin/env python3
"""Exercise the public command and its evidence handling using a fresh run directory."""

import json
import hashlib
from copy import deepcopy
from itertools import combinations
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


ROOT = Path(__file__).resolve().parents[1]
RUNTIME = ROOT / "runtime"


class TaskEntrypointTests(unittest.TestCase):
    def execute(self, *args, exit_code=0, seconds=45):
        with TemporaryDirectory() as directory:
            result = subprocess.run(
                [sys.executable, str(ROOT / "drnas.py"), "--seconds", str(seconds), "--out", directory, *args],
                cwd=directory, capture_output=True, text=True, timeout=seconds + 15,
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

    def assess(self, engine, task, certificate):
        genesis = RUNTIME / "core/physics/genesis_bundle/DRNAS_GENESIS_0_13"
        with TemporaryDirectory() as work:
            r = subprocess.run(
                [sys.executable, "-B", str(genesis / "nhc_verify.py")],
                input=json.dumps({"engine": engine, "task": task, "certificate": certificate}),
                cwd=work, capture_output=True, text=True, timeout=30, check=True,
            )
        return json.loads(r.stdout)["accepted"]

    def test_math_routes_and_modified_certificate(self):
        work = [
            ({"op": "inertia", "matrix": [[0, 1], [1, 0]]}, "matrix_inertia", "RATIONAL_MATRIX_INERTIA"),
            ({"op": "congruence", "matrix": [[2, 1], [1, 2]], "transforms": [[[1, 1], [0, 1]]]},
             "matrix_congruence", "INERTIA_PRESERVING_CONGRUENCE"),
            ({"op": "ode_stability", "n": 2, "field": [[["-1", [1, 0]]], [["-1", [0, 1]]]]},
             "ode_lyapunov", "GLOBAL_ASYMPTOTIC_STABILITY"),
        ]
        for task, engine, expected in work:
            with self.subTest(engine=engine):
                result = self.execute(self.task({"kind": "math", "task": task}))
                self.assertEqual(result["verdict"], "VERIFIED_CLAIMS")
                claim = result["claims"][0]
                self.assertEqual(claim["claim"], expected)
                proof = deepcopy(claim["certificate"])
                proof["invented_evidence"] = True
                self.assertFalse(self.assess(engine, {k: v for k, v in task.items() if k != "op"}, proof))
        self.assertEqual(
            self.execute(self.task({"kind": "math", "task": {"op": "congruence", "matrix": [[1, 0], [0, 1]],
                                                             "transforms": [[[1, 0], [0, 0]]]}}))["verdict"],
            "UNKNOWN",
        )

    def test_autonomous_ode_reroutes_to_nemesis(self):
        task = {"kind": "math", "task": {"op": "ode_stability", "n": 2,
                "field": [[["1", [1, 0]]], [["-1", [0, 1]]]]}}
        result = self.execute(self.task({"kind": "autonomous", "problem": task}))
        self.assertEqual(result["verdict"], "VERIFIED_COUNTEREXAMPLE")
        self.assertEqual(result["claims"][0]["claim"], "UNSTABLE")
        self.assertEqual(result["nemesis"]["state"], "VERIFIED_COUNTEREXAMPLE")
        self.assertEqual([a["strategy"] for a in result["autonomy"]["attempts"]], ["ode_lyapunov", "ar_dynamics"])
        self.assertEqual(result["autonomy"]["selected_attempt"], 1)

    def test_ar07_and_ar08_claim_scopes(self):
        for task, expected in [
            ({"kind": "invariants", "variables": ["x", "y"], "field": [[["-1", [0, 1]]], [["1", [1, 0]]]],
              "max_degree": 2}, "BOUNDED_POLYNOMIAL_BASIS_AND_VERIFIED_LAWS"),
            ({"kind": "reduction", "variables": ["x", "y"], "field": [[["-1", [1, 0]]], [["-2", [0, 1]]]],
              "initial": ["1", "0"], "max_degree": 2}, "EXACT_INVARIANT_GRAPH_REDUCTION"),
        ]:
            with self.subTest(kind=task["kind"]):
                result = self.execute(self.task({"kind": "genesis", "engine": "ar_dynamics", "task": task}))
                claim = result["claims"][0]
                self.assertEqual(claim["claim"], expected)
                self.assertIn("scope", claim["details"])

    def test_rup_hall_source_and_invalid_prefix(self):
        clauses = [[1, 2, 3], [4, 5, 6], [7, 8, 9], [10, 11, 12]]
        variable = 13
        for column in ([1, 4, 7, 10], [2, 5, 8, 11], [3, 6, 9, 12]):
            for a, b in combinations(column, 2):
                clauses.extend(([-a, variable], [-variable, -b]))
                variable += 1

        def dimacs(rows):
            return f"p cnf {variable} {len(rows)}\n" + "".join(" ".join(map(str, row)) + " 0\n" for row in rows)

        source = dimacs(clauses)
        task = {"kind": "core", "mode": "rup-hall", "source_text": source}
        result = self.execute(self.task(task))
        self.assertEqual(result["verdict"], "VERIFIED_CLAIMS")
        self.assertEqual(result["claims"][0]["claim"], "UNSAT")
        cert = deepcopy(result["claims"][0]["certificate"])
        evidence = json.loads(cert["evidence"])
        self.assertEqual(evidence["format"], "drnas-rup-subset-hall-v1")
        self.assertEqual(len(evidence["alo_groups"]), 4)
        self.assertEqual(len(evidence["resource_cliques"]), 3)
        sat_source = dimacs(clauses[:-1])
        inner = {"mode": "rup-hall", "source_text": sat_source}
        evidence["source_sha256"] = hashlib.sha256(sat_source.encode()).hexdigest()
        cert["task_sha256"] = hashlib.sha256(json.dumps(inner, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
        cert["evidence"] = json.dumps(evidence)
        self.assertFalse(self.assess("core_native", inner, cert))
        self.assertEqual(self.execute(self.task(dict(task, source_text=sat_source)))["verdict"], "UNKNOWN")

    def test_ns60_through_ns63_gated_public_routes(self):
        def mode(k, amplitude):
            return {"k": k, "wave": "sin", "amplitude": amplitude}

        for method, j in [("vector_abel", 16), ("time_ordered", 13), ("local_bootstrap", 11), ("shear_switch", 10)]:
            with self.subTest(method=method):
                task = {"kind": "navier_stokes", "method": method, "max_order": 3, "viscosity": 1,
                        "modes": [mode([1, 0, 0], [0, 2, 0]), mode([0, 0, j], [8, 0, 0]),
                                  mode([0, 1, j], [8, 0, 0]), mode([1, 0, j], [0, 8, 0])]}
                result = self.execute(self.task(task))
                self.assertEqual(result["verdict"], "VERIFIED_CLAIMS", result["reason"])
                self.assertEqual(result["claims"][0]["claim"], "NS_PERIODIC_REGULARITY_CERTIFIED")
                c = deepcopy(result["claims"][0]["certificate"])
                if method == "vector_abel":
                    c["ratio_upper_ppm"] = 0
                elif method == "time_ordered":
                    c["proof"]["ratio_upper_ppm"] = 0
                elif method == "local_bootstrap":
                    c["proof"]["schedule"][-1]["peak_ppm"] += 1
                else:
                    c["proof"]["jump"] = "0"
                self.assertFalse(self.assess("navier_stokes", task, c))

    def test_autonomous_preserves_open_cnf_and_rejects_nested_control(self):
        source = "p cnf 1 2\n1 0\n-1 0\n"
        task = {"kind": "autonomous", "problem": {"kind": "core", "source_text": source}}
        result = self.execute(self.task(task), seconds=0.000001, exit_code=1)
        self.assertEqual(result["job_state"], "TIMED_OUT")
        self.assertEqual(result["claims"], [])
        self.assertEqual(result["autonomy"]["open_structural_case"]["source_sha256"], hashlib.sha256(source.encode()).hexdigest())
        result = self.execute(self.task({"kind": "autonomous", "problem": task}), exit_code=1)
        self.assertEqual(result["job_state"], "REJECTED")

    def test_portfolio_keeps_item_evidence_and_research_status(self):
        result = self.execute("--file", str(RUNTIME / "developer_kit/examples/autonomous_portfolio.json"))
        self.assertEqual(result["verdict"], "BATCH_RESULTS")
        self.assertEqual(result["claims"], [])
        self.assertEqual(result["portfolio"]["pending"], [])
        per_item = {i["input_index"]: i["result"] for i in result["portfolio"]["results"]}
        self.assertEqual([per_item[i]["verdict"] for i in range(4)],
                         ["VERIFIED_CLAIMS", "VERIFIED_CLAIMS", "VERIFIED_CLAIMS", "RESEARCH_ONLY"])
        self.assertEqual(per_item[3]["memory"]["write"], "NOT_STORED")

    def test_ym40_control_replay(self):
        result = self.execute(self.task({"kind": "ym", "module": "ym40_variational_controls"}))
        self.assertEqual(result["job_state"], "COMPLETED")
        self.assertEqual(result["verdict"], "RESEARCH_ONLY")
        self.assertEqual(result["claims"], [])

    def test_math_memory_replays_audited_proof(self):
        with TemporaryDirectory() as directory:
            memory = str(Path(directory) / "proof.sqlite")
            task = {"kind": "math", "task": {"op": "inertia", "matrix": [[0, 1], [1, 0]]}}
            fresh = self.execute("--memory", memory, self.task(task))
            self.assertEqual(fresh["memory"]["write"], "VERIFIED")
            repeat = self.execute("--memory", memory, self.task(dict(task, memory_only=True)))
            self.assertEqual(repeat["memory"]["source"], "REPLAY")
            self.assertEqual(fresh["claims"], repeat["claims"])

    def test_polynomial_and_sos_certificates(self):
        cases = (
            ("ode_polynomial", {"field": [[["1", [0, 1]], ["-1", [2, 0]]],
              [["-3", [0, 1]], ["-2", [1, 0]], ["2", [1, 1]], ["3", [2, 0]], ["-6", [3, 0]]]]},
             "LYAPUNOV_STABLE", "phi"),
            ("ode_sos", {"vars": ["x", "y"], "field": [[["-1", [1, 0]]],
              [["-2", [0, 1]], ["1", [2, 0]]]]},
             "GLOBAL_ASYMPTOTIC_STABILITY", "eps_D"),
        )
        for engine, task, expected, field in cases:
            with self.subTest(engine=engine):
                result = self.execute(self.task({"kind": "math", "task": dict(task, op=engine)}))
                claim = result["claims"][0]
                self.assertEqual(claim["claim"], expected)
                self.assertTrue(self.assess(engine, task, claim["certificate"]))
                forged = dict(claim["certificate"], **{field: "0"})
                self.assertFalse(self.assess(engine, task, forged))

    def test_campaign_search_reproduction_and_control(self):
        example = RUNTIME / "developer_kit/examples/research_campaign.json"
        result = self.execute("--file", str(example))
        dossier = result["campaign"]
        self.assertEqual(result["verdict"], "RESEARCH_RESULTS")
        self.assertEqual(result["claims"], [])
        self.assertEqual(dossier["status"], "CONTROLLED_REPRODUCTION")
        selection = dossier["selection"]
        self.assertEqual(selection["discovery"]["parameter"], "-1/4")
        self.assertEqual(selection["discovery"]["input_sha256"], selection["reproduction"]["input_sha256"])
        self.assertEqual(dossier["next_experiment"]["parameter"], "-1/8")
        self.assertIn("UNSTABLE", dossier["controls"][0]["observed_claims"])
        self.assertIn("LYAPUNOV_STABLE", dossier["trials"][2]["observed_claims"])
        self.assertEqual(dossier["trials"][2]["status"], "OPEN")
        self.assertEqual(dossier["literature_review"], "PENDING")

    def test_campaign_rejects_spoofed_and_reused_controls(self):
        seed = {"kind": "math", "task": {"op": "inertia", "matrix": [[1]]}}
        task = {"kind": "research_campaign", "objective": "Check a matrix",
                "target_claim": "RATIONAL_MATRIX_INERTIA", "seeds": [{"id": "seed", "problem": seed}]}
        reused = dict(task, controls=[{"id": "copied", "problem": seed, "claim": "RATIONAL_MATRIX_INERTIA"}])
        self.assertEqual(self.execute(self.task(reused), exit_code=1)["job_state"], "REJECTED")
        self.assertEqual(self.execute(self.task(dict(task, status="DISCOVERY")), exit_code=1)["job_state"], "REJECTED")

    def test_assistant_uses_the_first_dossier_in_second_round(self):
        kit = RUNTIME / "developer_kit"
        with TemporaryDirectory() as directory:
            tmp = Path(directory)
            program = tmp / "planner.py"
            program.write_text(
                "import json,sys\n"
                "packet=json.load(sys.stdin)\n"
                "before=packet['previous_campaign']\n"
                "point=2 if before is None else before['selection']['problem']['task']['matrix'][0][0]+1\n"
                "problem={'kind':'math','task':{'op':'inertia','matrix':[[point]]}}\n"
                "task={'kind':'research_campaign','objective':packet['brief'],'target_claim':'RATIONAL_MATRIX_INERTIA',"
                "'seeds':[{'id':'matrix','problem':problem}]}\n"
                "print(json.dumps({'schema_version':'1.0','action':'execute','user_message':packet['brief'],"
                "'summary':'Probe','assumptions':[],'task':task}))\n"
            )
            result = subprocess.run([sys.executable, str(kit / "assistant.py"), "--program", str(program),
                                     "--brief", "Matrix scan", "--rounds", "2", "--seconds", "40", "--out", directory],
                                    cwd=directory, capture_output=True, text=True, timeout=50, check=True)
            rounds = json.loads(result.stdout)["rounds"]
            self.assertEqual(len(rounds), 2)
            self.assertEqual([r["dossier"]["status"] for r in rounds], ["REPRODUCED", "REPRODUCED"])
            self.assertEqual([r["dossier"]["selection"]["problem"]["task"]["matrix"] for r in rounds], [[[2]], [[3]]])



    def test_structural_discovery_blind_transfer_and_tamper(self):
        source = json.loads((ROOT / "research/challenges/DRNAS_DISCOVERY_BLIND_01.json").read_text())
        a,b = deepcopy(source["task"]["tasks"])
        for t in (a,b):
            t["task"]["budget"] = 20
            t["task"]["rounds"] = 1
        # Holdout: different coefficients, higher degree, expanded input only.
        def ast(terms):
            result = ["const", 0]
            for coeff, powers in terms:
                term = ["const", coeff]
                for name, p in zip(("x","y"),powers):
                    if p:
                        term = ["mul",term,["pow",["var",name],p]] if p <= 4 else ["mul",term,["mul",["pow",["var",name],4],["var",name]]]
                result = ["add",result,term]
            return ["mul",["var","w"],result]
        h = deepcopy(a)
        h["task"]["seeds"] = [["var","x"],["var","y"]]
        h["task"]["field"] = [
            ast([(2,(0,1)),(4,(3,0)),(-6,(2,0))]),
            ast([(-3,(1,0)),(-12,(2,1)),(12,(1,1)),(-24,(5,0)),(60,(4,0)),(-36,(3,0))])
        ]
        for task,expected in [(a,True),(b,False),(h,True)]:
            with self.subTest(field=task["task"]["field"]):
                result = self.execute(self.task(task),seconds=60)
                self.assertEqual(result["verdict"],"RESEARCH_ONLY")
                self.assertEqual(result["claims"],[])
                self.assertEqual(result["memory"]["write"],"NOT_STORED")
                child = result["symbolic_research"]["structural_discovery"]
                invariants = [c for c in child["verified_child_claims"] if c["claim"] == "POLYNOMIAL_FIRST_INTEGRAL"]
                self.assertEqual(bool(invariants),expected,child)
                for claim in invariants:
                    proof = deepcopy(claim["certificate"])
                    self.assertTrue(self.assess("discovery",child["normalized_task"],proof))
                    proof["polynomial"][0][0] = str(int(proof["polynomial"][0][0])+1) if "/" not in proof["polynomial"][0][0] else "0"
                    self.assertFalse(self.assess("discovery",child["normalized_task"],proof))
        unsupported = deepcopy(a)
        unsupported["task"]["field"][0] = ["div",unsupported["task"]["field"][0],["const",2]]
        result = self.execute(self.task(unsupported))
        self.assertEqual(result["symbolic_research"]["structural_discovery"]["status"],"NOT_APPLICABLE")
        self.assertEqual(result["claims"],[])



    def test_unified_symmetry_03(self):
        from fractions import Fraction
        source = ROOT / "research/challenges/DRNAS_UNIFIED_SYMMETRY_03.json"
        result = self.execute("--file", str(source), seconds=180)
        self.assertEqual(result["verdict"], "BATCH_RESULTS")
        self.assertEqual(result["portfolio"]["pending"], [])
        items = {i["input_index"]: i["result"] for i in result["portfolio"]["results"]}
        # Log actual outputs; expected expressions are never passed to the solver.
        print("DRNAS_UNIFIED_SYMMETRY_03 " + json.dumps({
            i: {"verdict": r["verdict"], "claims": r["claims"],
                "elapsed_s": r.get("elapsed_s"),
                "child": r.get("symbolic_research", {}).get("structural_discovery")}
            for i, r in items.items()
        }, ensure_ascii=False), flush=True)
        def first_integrals(claims):
            return [c for c in claims if c["claim"] == "POLYNOMIAL_FIRST_INTEGRAL"]
        def independent_at_point(claims):
            # Rank >= 2 is an evaluation metric, not an extra DRNAS solver.
            # Evaluate gradients exactly at one fixed rational point.
            p = (1, 2, 3)
            vectors = []
            for claim in claims:
                terms = claim["certificate"]["polynomial"]
                vectors.append([
                    sum((Fraction(coef)*e[k]*
                         __import__("math").prod(p[j]**(e[j]-(j==k)) for j in range(3))
                         for coef,e in terms if e[k]), Fraction(0))
                    for k in range(3)
                ])
            return any(a[j]*b[k] != a[k]*b[j]
                       for a,b in combinations(vectors,2)
                       for j,k in combinations(range(3),2))
        self.assertEqual(items[0]["verdict"], "VERIFIED_CLAIMS")
        self.assertTrue(independent_at_point(first_integrals(items[0]["claims"])))
        self.assertFalse(first_integrals(items[1]["claims"]))
        self.assertEqual(items[2]["verdict"], "RESEARCH_ONLY")
        self.assertEqual(items[2]["claims"], [])
        child = items[2]["symbolic_research"]["structural_discovery"]
        self.assertTrue(independent_at_point(first_integrals(child["verified_child_claims"])))
        self.assertIn("INVARIANT_CERTIFIED", [c["claim"] for c in items[3]["claims"]])
        self.assertIn("INVARIANT_REFUTED", [c["claim"] for c in items[4]["claims"]])
        for item in items.values():
            self.assertFalse(item["physical_validation"])


    def test_ns_global_01_campaign(self):
        from fractions import Fraction
        source = ROOT / "research/challenges/DRNAS_NS_GLOBAL_01.json"
        with TemporaryDirectory() as directory:
            p = subprocess.run(
                [sys.executable, str(ROOT / "drnas.py"), "--file", str(source),
                 "--seconds", "420", "--out", directory],
                cwd=directory, capture_output=True, text=True, timeout=450,
            )
            self.assertEqual(p.returncode, 0, p.stdout + p.stderr)
            result = json.loads(p.stdout)
            self.assertEqual(result["verdict"], "RESEARCH_RESULTS")
            self.assertEqual(result["claims"], [])
            self.assertFalse(result["physical_validation"])
            dossier = result["campaign"]
            work = Path(result["local_work_directory"])
            rows = []
            for entry in dossier["trials"] + dossier["controls"]:
                row = dict(entry)
                if "result" in row:
                    path = work / row["result"]
                    self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(),
                                     row["result_sha256"])
                    receipt = json.loads(path.read_text())
                    self.assertFalse(receipt.get("physical_validation", False))
                    row["attempts"] = []
                    for attempt in receipt.get("autonomy", {}).get("attempts", []):
                        child = path.parent / attempt["directory"] / "result.json"
                        if not child.is_file():
                            continue
                        data = json.loads(child.read_text())
                        report = data.get("navier_stokes", {})
                        detail = {k: attempt.get(k) for k in
                                  ("strategy", "status", "reason", "elapsed_s")}
                        detail["diagnostics"] = report.get("diagnostics")
                        detail["orders"] = report.get("orders")
                        detail["search_limited"] = report.get("search_limited")
                        detail["method_trace"] = report.get("attempts")
                        detail["certificates"] = data.get("verified_claims", [])
                        row["attempts"].append(detail)
                    if row["status"] == "TARGET_VERIFIED":
                        self.assertTrue(row["matches"])
                        self.assertEqual(receipt["status"], "PASS")
                    # No assertion that an open case is singular.
                rows.append(row)
            print("DRNAS_NS_GLOBAL_01 " + json.dumps({
                "status": dossier["status"], "scope": dossier["scope"],
                "trials_and_controls": rows, "selection": dossier["selection"],
                "next_experiment": dossier["next_experiment"],
                "untried_count": dossier["untried_count"],
            }, ensure_ascii=False), flush=True)
            fixed = next(row for row in rows if row["id"] == "fixed_3d_stress_nu1")
            self.assertIn(fixed["status"], ("TARGET_VERIFIED", "OPEN"))
            # Check the exact initial diagnostic, not a finite-time blow-up claim.
            diagnostic = next((a["diagnostics"] for a in fixed.get("attempts", [])
                               if a.get("diagnostics")), None)
            self.assertIsNotNone(diagnostic, fixed)
            self.assertGreater(Fraction(diagnostic["enstrophy_rate"]), 0)
            self.assertEqual(len(dossier["controls"]), 2)
            self.assertTrue(all(c["status"] == "TARGET_VERIFIED"
                                for c in dossier["controls"]), dossier["controls"])
            if dossier["selection"] is not None:
                self.assertEqual(dossier["selection"]["discovery"]["input_sha256"],
                                 dossier["selection"]["reproduction"]["input_sha256"])


    def test_ns_global_02_sector_balance(self):
        source = ROOT / "research/challenges/DRNAS_NS_GLOBAL_02.json"
        with TemporaryDirectory() as directory:
            proc = subprocess.run(
                [sys.executable, str(ROOT / "drnas.py"), "--file", str(source),
                 "--seconds", "540", "--out", directory],
                cwd=directory, capture_output=True, text=True, timeout=570)
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            result = json.loads(proc.stdout)
            self.assertEqual(result["verdict"], "BATCH_RESULTS")
            self.assertEqual(result["portfolio"]["pending"], [])
            work = Path(result["local_work_directory"])
            rows = []
            for entry in sorted(result["portfolio"]["results"], key=lambda x:x["input_index"]):
                i, public = entry["input_index"], entry["result"]
                path = work / f"item_{i:03}"
                receipt = json.loads((path / "result.json").read_text())
                self.assertFalse(public["physical_validation"])
                records = []
                for a in receipt.get("autonomy", {}).get("attempts", []):
                    child = path / a["directory"] / "result.json"
                    if child.is_file():
                        rr = json.loads(child.read_text())
                        records.append({"strategy":a["strategy"],"status":rr["status"],
                            "reason":rr.get("reason"),"elapsed_s":rr["elapsed_s"],
                            "diagnostics":rr.get("navier_stokes",{}).get("diagnostics")})
                report = receipt.get("navier_stokes",{})
                rows.append({"index":i,"verdict":public["verdict"],"reason":public.get("reason"),
                    "elapsed_s":public.get("elapsed_s"),"diagnostics":report.get("diagnostics"),
                    "orders":report.get("orders"),"attempts":records,
                    "claims":[{"claim":c["claim"],"scope":c["scope"],
                        "certificate_sha256":c["certificate_sha256"]} for c in public["claims"]]})
            print("DRNAS_NS_GLOBAL_02 " + json.dumps(rows, ensure_ascii=False), flush=True)
            fixed = [row["diagnostics"] for row in rows[:4] if row["diagnostics"]]
            self.assertTrue(fixed, rows)
            for diag in fixed:
                self.assertEqual(diag["enstrophy_rate"],"511")
                self.assertEqual(diag["initial_nonlinear_enstrophy_rate"],"2048")
                self.assertEqual(diag["initial_viscous_enstrophy_rate"],"-1537")
                z = diag["initial_sector_balance"]["z"]
                self.assertEqual(z["mean"]["rate"],"512")
                self.assertEqual(z["fluctuation"]["rate"],"-1")
                self.assertEqual(z["mean_from_fluctuation_rate"],"0")
                self.assertEqual(z["fluctuation_from_mean_rate"],"0")
            self.assertEqual(len(rows),6)
            # An absent sufficient bound is not evidence of singularity.
            for row in rows:
                self.assertIn(row["verdict"],("VERIFIED_CLAIMS","UNKNOWN"))


    def test_ns_global_03_continuation(self):
        from fractions import Fraction as Q
        from math import prod
        source = ROOT / "research/challenges/DRNAS_NS_GLOBAL_03.json"
        request = json.loads(source.read_text())
        tasks = request["task"]["tasks"]
        # Verify the finite-dimensional input translation using the shared
        # exact Fourier algebra. This is not an alternate PDE solver.
        sys.path.insert(0, str(RUNTIME / "core"))
        try:
            from integration import ns_fourier as ns
            four = [([0,1,0],[1,0,0]),([1,0,0],[0,0,1]),
                    ([1,1,0],[0,0,1]),([0,0,1],[1,0,0])]
            tri = [([1,1,0],[0,0,1]),([0,0,1],[1,0,0]),
                   ([1,1,1],[-1,2,-1])]
            def field_value(field, x):
                return [sum((Q(c)*prod(v**k for v,k in zip(x,e))
                             for c,e in row),Q(0)) for row in field]
            def fourier_value(basis, x, lam):
                modes = [{"k":k,"wave":"sin",
                          "amplitude":[str(a*v) for v in direction]}
                         for a,(k,direction) in zip(x,basis)]
                _,_,w = ns.parse({"kind":"navier_stokes","viscosity":1,
                                  "modes":modes})
                conv = ns.initial(ns.nonlinear(w,w))
                out = [
                    -2*ns.dot(direction,conv.get((tuple(k),1),ns.ZERO))
                    /Q(ns.dot(direction,direction))
                    -(ns.dot(k,k)+(lam if k[2] else 0))*a
                    for a,(k,direction) in zip(x,basis)]
                support = {tuple(k) for k,_ in basis}
                support |= {tuple(-a for a in k) for k in support}
                outside = sorted({k for (k,phase) in conv if k not in support})
                return out, outside
            for i, lam in enumerate(map(Q,["0","1","4","1/16","0"])):
                basis = four if i<2 else tri
                n = len(basis)
                model = tasks[i]["problem"]["task"]["field"]
                # Both expressions have degree <= 2 and zero constant.
                # +/- basis and pair points recover every coefficient.
                points = [[0]*n]
                for k in range(n):
                    points += [[s*int(j==k) for j in range(n)] for s in (-1,1)]
                for j,k in combinations(range(n),2):
                    points.append([int(l in (j,k)) for l in range(n)])
                for x in points:
                    actual,_ = fourier_value(basis,x,lam)
                    self.assertEqual(actual, field_value(model,x),(i,x))
            _,outside = fourier_value(four,[16,16,-16,1],Q(0))
            self.assertTrue(outside,"Do not mislabel finite projection as closed PDE")
        finally:
            sys.path.pop(0)
        with TemporaryDirectory() as directory:
            proc = subprocess.run(
                [sys.executable,str(ROOT/"drnas.py"),"--file",str(source),
                 "--seconds","300","--out",directory],
                cwd=directory,capture_output=True,text=True,timeout=330)
            self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
            result=json.loads(proc.stdout)
            self.assertEqual(result["verdict"],"BATCH_RESULTS")
            self.assertEqual(result["portfolio"]["pending"],[])
            rows=[]
            for entry in sorted(result["portfolio"]["results"],key=lambda r:r["input_index"]):
                i,r=entry["input_index"],entry["result"]
                self.assertFalse(r["physical_validation"])
                rows.append({"index":i,"verdict":r["verdict"],"reason":r.get("reason"),
                             "elapsed_s":r.get("elapsed_s"),"claims":r["claims"]})
            print("DRNAS_NS_GLOBAL_03 "+json.dumps({
                "projection_audit":"EXACT_QUADRATIC_COEFFICIENTS",
                "outside_initial_wavevectors":outside,
                "finite_results_and_original_pde":rows},ensure_ascii=False),flush=True)
            for row in rows[:5]:
                self.assertEqual(row["verdict"],"VERIFIED_CLAIMS",row)
                self.assertIn("GLOBAL_ASYMPTOTIC",[c["claim"] for c in row["claims"]])
                claim=next(c for c in row["claims"] if c["claim"]=="GLOBAL_ASYMPTOTIC")
                cert=deepcopy(claim["certificate"])
                task=tasks[row["index"]]["problem"]["task"]
                self.assertTrue(self.assess("discovery",task,cert))
                cert["task_sha256"]="0"*64
                self.assertFalse(self.assess("discovery",task,cert))
            self.assertIn(rows[5]["verdict"],("UNKNOWN","VERIFIED_CLAIMS"))
            for claim in rows[5]["claims"]:
                self.assertEqual(claim["claim"],"NS_PERIODIC_REGULARITY_CERTIFIED")


    def test_information_singularity_01(self):
        from fractions import Fraction as Q
        from math import prod
        source = ROOT / "research/challenges/DRNAS_INFORMATION_SINGULARITY_01.json"
        tasks = json.loads(source.read_text())["task"]["tasks"]
        with TemporaryDirectory() as directory:
            proc = subprocess.run(
                [sys.executable,str(ROOT/"drnas.py"),"--file",str(source),
                 "--seconds","540","--out",directory],
                cwd=directory,capture_output=True,text=True,timeout=570)
            self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
            result=json.loads(proc.stdout)
            self.assertEqual(result["verdict"],"BATCH_RESULTS")
            rows=[]
            for entry in sorted(result["portfolio"]["results"],key=lambda r:r["input_index"]):
                i,r=entry["input_index"],entry["result"]
                self.assertFalse(r["physical_validation"])
                rows.append({"index":i,"verdict":r["verdict"],"reason":r.get("reason"),
                             "elapsed_s":r.get("elapsed_s"),"claims":r["claims"]})
            print("DRNAS_INFORMATION_SINGULARITY_01 "+json.dumps({
                "rows":rows,"pending":result["portfolio"]["pending"],
                "scope":"Local curvature/tensor checks, finite algebra, polynomial identities and a separate original PDE attempt. No universal equivalence theorem."},ensure_ascii=False),flush=True)
            self.assertEqual(result["portfolio"]["pending"],[])
            self.assertEqual(len(rows),len(tasks))
            def checked(i,expected):
                row=rows[i]
                self.assertEqual(row["verdict"],"VERIFIED_CLAIMS",row)
                return next(c for c in row["claims"] if c["claim"]==expected)
            # A regular EF chart at the horizon and exact curvature sample
            # values at positive radii. The samples alone do not prove a limit.
            for i,k in enumerate([Q(3,4),Q(48),Q(3072)]):
                c=checked(i,"LOCAL_TENSOR_DIAGNOSTIC")["certificate"]
                self.assertEqual(Q(c["lorentz_norm"]),k)
            c=checked(3,"LOCAL_TENSOR_DIAGNOSTIC")["certificate"]
            self.assertEqual(Q(c["lorentz_norm"]),0)
            self.assertTrue(c["collision"])
            self.assertGreater(Q(c["observer_norm"]),0)
            # Point and softened charges: at x=3 epsilon/4, field norm
            # grows as epsilon^-4. A change of source is not a coordinate change.
            for i,norm in [(4,Q(2)),(5,Q(32)),(6,Q(4608,15625)),(7,Q(73728,15625))]:
                c=checked(i,"LOCAL_TENSOR_DIAGNOSTIC")["certificate"]
                self.assertEqual(Q(c["observer_norm"]),norm)
            # Discovery is blind. Confirm that its span includes the nonconstant
            # conservation laws needed for a label lift and reciprocal chart.
            for i,expected in [
                (8,{(0,0,1):Q(1),(1,1,0):Q(1)}),
                (9,{(1,1):Q(1)})]:
                row=rows[i]
                self.assertEqual(row["verdict"],"VERIFIED_CLAIMS",row)
                certs=[c["certificate"] for c in row["claims"]
                       if c["claim"]=="POLYNOMIAL_FIRST_INTEGRAL"]
                def proportional(terms):
                    p={tuple(e):Q(a) for a,e in terms if Q(a)}
                    if set(p)!=set(expected): return False
                    scale=p[next(iter(expected))]/expected[next(iter(expected))]
                    return scale!=0 and all(p[e]==scale*a for e,a in expected.items())
                self.assertTrue(any(proportional(c["polynomial"]) for c in certs),row)
                for cert in certs:
                    self.assertTrue(self.assess("discovery",tasks[i]["problem"]["task"],cert))
            for i,zero in [(10,0),(11,1),(12,0)]:
                c=checked(i,"RATIONAL_MATRIX_INERTIA")
                self.assertEqual(c["details"]["zero"],zero)
            self.assertIn(rows[13]["verdict"],("UNKNOWN","VERIFIED_CLAIMS"))
            for c in rows[13]["claims"]:
                self.assertEqual(c["claim"],"NS_PERIODIC_REGULARITY_CERTIFIED")




    def test_irs_06_planar_reference(self):
        from fractions import Fraction as Q
        from math import comb
        source=ROOT/"research/challenges/DRNAS_IRS_06_PLANAR_REFERENCE.json"
        tasks=json.loads(source.read_text())["task"]["tasks"]
        sys.path.insert(0,str(RUNTIME/"core"))
        try:
            from integration import ns_fourier as ns, ns60, ns62
            full=tasks[0]["problem"]
            nu,_,w=ns.parse(full)
            self.assertEqual(nu,1)
            _,_,base=ns.parse(tasks[1])
            S={key:v for key,v in base.items() if key[0][0]==0 and key[0][2]==0}
            W=ns.combine((1,base),(-1,S))
            V0=ns.combine((1,w),(-1,base))
            self.assertTrue(S and W and V0)
            self.assertFalse(ns.heat(S))
            self.assertFalse(ns60.nonlinear(S,S))
            self.assertFalse(ns60.nonlinear(W,W))
            self.assertFalse(ns60.nonlinear(W,S))
            self.assertFalse(ns60.nonlinear(V0,V0))
            def B(a,b): return ns60.nonlinear(a,b)
            def D(a): return ns60.direct_defect(a)
            def mass(field,weighted):
                env=ns60.envelope(field,weighted)
                return sum((c*ns.moment(m,h) for (m,h),c in env.items()),Q(0))
            def split(field):
                return [{key:v for key,v in field.items() if bool(key[0][2])==s}
                        for s in (False,True)]
            # Compare full and exact planar-background derivatives at t=0.
            # The perturbation relative to this independent background is not
            # constrained to zero mean in z at later times.
            def lift(u):
                return {(p,ns.dot(p,p),0,phase):v for (p,phase),v in u.items()}
            def heat(u):
                return {key:tuple(-ns.dot(key[0],key[0])*a for a in v)
                        for key,v in u.items()}
            def jet(field,order):
                seq=[ns.initial(field)]
                for n in range(order):
                    seq.append(ns.combine((1,heat(seq[n])),*[
                        (comb(n,j),ns.initial(B(lift(seq[j]),lift(seq[n-j]))))
                        for j in range(n+1)]))
                return seq
            def ip(a,b,weight=0):
                return sum((ns.dot(k,k)**weight*ns.dot(v,b.get((k,p),ns.ZERO))
                            for (k,p),v in a.items()),Q(0))
            U=jet(base,3); F=jet(w,3)
            V=[ns.combine((1,f),(-1,u)) for f,u in zip(F,U)]
            # The skew terms cancel exactly, including all tested derivatives.
            rel=[]
            energy=[sum((Q(comb(n,j),2)*ip(V[j],V[n-j]) for j in range(n+1)),Q(0)) for n in range(4)]
            enst=[sum((comb(n,j)*ip(V[j],V[n-j],1) for j in range(n+1)),Q(0)) for n in range(3)]
            for n in range(3):
                def triple(A,C):
                    return sum((comb(n,j)*comb(n-j,k)*
                        ip(V[j],ns.initial(B(lift(A[k]),lift(C[n-j-k]))))
                        for j in range(n+1) for k in range(n-j+1)),Q(0))
                adv=triple(U,V);self_term=triple(V,V);strain=triple(V,U)
                self.assertEqual(adv,0)
                self.assertEqual(self_term,0)
                self.assertEqual(energy[n+1],strain-enst[n])
                rel.append({"derivative_order":n,"relative_energy":str(energy[n]),
                    "relative_enstrophy":str(enst[n]),"strain_term":str(strain),
                    "next_energy_derivative":str(energy[n+1]),
                    "base_advection_cancellation":str(adv),"self_advection_cancellation":str(self_term)})
            self.assertEqual(energy[0],Q(1,4))
            self.assertEqual(energy[1],Q(-1,2))
            # Exact passive-scalar Duhamel reference U_j=S+sum_{i<=j} W_i.
            # H W_{i+1}=B(S,W_i) and B(W_i,S)=B(W_i,W_l)=0.
            # The planar PDE residual is precisely B(S,W_j), not a sum
            # of uncontrolled quadratic self-interactions.
            refs=[];scalar=W;last=W;P=S;planar=[]
            for n in range(5):
                if n:
                    last=ns.duhamel(B(S,last))
                    scalar=ns.combine((1,scalar),(1,last))
                P=ns.combine((1,S),(1,scalar))
                residual=B(S,last)
                self.assertEqual(D(P),residual)
                self.assertEqual(ns.initial(P),ns.initial(base))
                self.assertTrue(all(key[0][2]==0 and v[0]==v[1]==0 for key,v in residual.items()))
                planar.append({"order":n,"reference_terms":len(P),
                    "residual_terms":len(residual),"scalar_l2_error_upper":str(mass(residual,False))})
                refs.append(("planar_%d_plus_heat_v"%n,ns.combine((1,P),(1,V0))))
                if n<=2:
                    cross=ns.combine((1,B(P,V0)),(1,B(V0,P)))
                    V1=ns.duhamel(cross)
                    self.assertFalse(ns.initial(V1))
                    self.assertTrue(all(key[0][2]!=0 for key in V1))
                    refs.append(("planar_%d_plus_cross_v"%n,ns.combine((1,P),(1,V0),(1,V1))))
            refs.insert(0,("generic_order_2",ns60.recipe(w,Q(1),Q(1),Q(0),"none")))
            comparisons=[]
            for name,ref in refs:
                try:
                    self.assertEqual(ns.initial(ref),ns.initial(w))
                    self.assertTrue(all(ns.dot(k,v)==0 for (k,m,h,p),v in ref.items()))
                    defect=D(ref)
                    p,z=split(defect)
                    B0,J=ns60.majorants(ref,defect)
                    rows=ns62.rows(ref,defect,w,4)
                    peak,trace=ns62.propagate(rows,Q(1,64))
                    comparisons.append({"recipe":name,"reference_terms":len(ref),"defect_terms":len(defect),
                       "B":str(B0),"J":str(J),"B_planar":str(mass(p,True)),
                       "B_3d":str(mass(z,True)),"completed_intervals":len(trace),
                       "total_intervals":len(rows),"first_failed_start":str(rows[len(trace)][0]) if len(trace)<len(rows) else None,
                       "candidate_peak_ppm":peak,"status":"CANDIDATE_ONLY" if peak is not None else "NO_SUFFICIENT_BOUND"})
                except ns.WorkLimit:
                    comparisons.append({"recipe":name,"status":"WORK_LIMIT"})
            print("DRNAS_IRS_06_REFERENCE "+json.dumps({"relative_energy_jets":rel,
                   "planar_reference":planar,"comparisons":comparisons,
                   "scope":"Exact initial jets and reference residual identities; scalar L2 error envelope and unregistered candidate full-flow bound search only. No general H1 or PDE certificate."}),flush=True)
        finally:
            sys.path.pop(0)
        with TemporaryDirectory() as directory:
            proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(source),
                                 "--seconds","180","--out",directory],
                                cwd=directory,capture_output=True,text=True,timeout=210)
            self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
            result=json.loads(proc.stdout)
            self.assertEqual(result["verdict"],"BATCH_RESULTS")
            self.assertEqual(result["portfolio"]["pending"],[])
            rows=[]
            for item in sorted(result["portfolio"]["results"],key=lambda x:x["input_index"]):
                i,r=item["input_index"],item["result"]
                self.assertFalse(r["physical_validation"])
                rows.append({"index":i,"verdict":r["verdict"],"reason":r.get("reason"),
                             "elapsed_s":r.get("elapsed_s"),"claims":[c["claim"] for c in r["claims"]]})
            print("DRNAS_IRS_06 "+json.dumps(rows,ensure_ascii=False),flush=True)
            self.assertEqual(len(rows),4)
            self.assertIn("NS_PLANAR_REDUCTION_VERIFIED",rows[1]["claims"])
            for i in (0,2,3):
                self.assertIn(rows[i]["verdict"],("UNKNOWN","VERIFIED_CLAIMS"))
                self.assertTrue(all(c=="NS_PERIODIC_REGULARITY_CERTIFIED" for c in rows[i]["claims"]))

    def test_irs_04_observation_hierarchy(self):
        from fractions import Fraction as Q
        from math import comb
        source=ROOT/"research/challenges/DRNAS_IRS_04.json"
        tasks=json.loads(source.read_text())["task"]["tasks"]
        sys.path.insert(0,str(RUNTIME/"core"))
        try:
            from integration import ns_fourier as ns
            def heat(u):
                return {key:tuple(-ns.dot(key[0],key[0])*a for a in v)
                        for key,v in u.items()}
            def lift(u):
                return {(p,ns.dot(p,p),0,phase):v for (p,phase),v in u.items()}
            def low(u):
                return {key:v for key,v in u.items() if ns.dot(key[0],key[0])<=1}
            def jet(task,order):
                _,_,w=ns.parse(task)
                jets=[ns.initial(w)]
                for n in range(order):
                    terms=[(1,heat(jets[n]))]
                    for i in range(n+1):
                        terms.append((comb(n,i),ns.initial(ns.nonlinear(
                            lift(jets[i]),lift(jets[n-i])))))
                    jets.append(ns.combine(*terms))
                return jets
            def observed(jet):
                return jet.get(((0,1,0),1),ns.ZERO)[2]
            def new_task(modes):
                return {"kind":"navier_stokes","viscosity":1,"max_order":0,"modes":modes}
            def scalar_mode(m,a):
                return {"k":[-m,1,0],"wave":"sin","amplitude":[0,0,str(a)]}
            base=tasks[0]["modes"][0]
            records=[]
            responses={}
            for i,m in enumerate((1,2,3,4,8)):
                plus,minus=(jet(tasks[2*i+j],max(m,4)) for j in (0,1))
                mag=lambda w:{k:ns.dot(v,v) for k,v in w.items()}
                self.assertEqual(mag(plus[0]),mag(minus[0]))
                self.assertEqual([low(w) for w in plus[:m]],[low(w) for w in minus[:m]])
                self.assertNotEqual(low(plus[m]),low(minus[m]))
                expected=Q((-1)**(m+1),2**(m+1))
                self.assertEqual(observed(plus[m]),expected)
                self.assertEqual(observed(minus[m]),-expected)
                responses[m]=[observed(w) for w in plus]
                records.append({"hidden_distance":m,"first_different_order":m,
                    "plus_coefficient":str(expected),"minus_coefficient":str(-expected),
                    "same_modal_magnitudes":True})
            # With known support and fixed shear, discover observation matrix
            # from exact basis response; do not feed the inverse to DRNAS.
            T=[[responses[m][j] for m in range(1,5)] for j in range(1,5)]
            self.assertTrue(all(T[i][j]==0 for i in range(4) for j in range(i+1,4)))
            self.assertTrue(all(T[i][i]!=0 for i in range(4)))
            expected=[Q(2,3),Q(-3,5),Q(7,4),Q(-2)]
            w=jet(new_task([base]+[scalar_mode(m,a)
                                   for m,a in enumerate(expected,1)]),4)
            y=[observed(v) for v in w[1:]]
            self.assertEqual(y,[sum((a*b for a,b in zip(row,expected)),Q(0)) for row in T])
            recovered=[]
            for i in range(4):
                recovered.append((y[i]-sum((T[i][j]*recovered[j]
                                           for j in range(i)),Q(0)))/T[i][i])
            self.assertEqual(recovered,expected)
            gram=[[str(sum((T[k][i]*T[k][j] for k in range(4)),Q(0)))
                   for j in range(4)] for i in range(4)]
            invisible=[jet(tasks[i],8) for i in (10,11)]
            self.assertNotEqual(invisible[0][0],invisible[1][0])
            self.assertEqual([low(w) for w in invisible[0]],[low(w) for w in invisible[1]])
            for idx in (10,11):
                _,_,w=ns.parse(tasks[idx])
                self.assertEqual(ns.nonlinear(w,w),{})
        finally:
            sys.path.pop(0)
        # Rank certification through the existing public controller and NHC.
        rank=self.execute(self.task({"kind":"math","task":{"op":"inertia","matrix":gram}}),seconds=45)
        self.assertEqual(rank["verdict"],"VERIFIED_CLAIMS")
        claim=next(c for c in rank["claims"] if c["claim"]=="RATIONAL_MATRIX_INERTIA")
        self.assertEqual(claim["details"],{"positive":4,"negative":0,"zero":0})
        with TemporaryDirectory() as directory:
            proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(source),
                                 "--seconds","390","--out",directory],
                                cwd=directory,capture_output=True,text=True,timeout=420)
            self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
            result=json.loads(proc.stdout)
            self.assertEqual(result["verdict"],"BATCH_RESULTS")
            rows=[]
            for entry in sorted(result["portfolio"]["results"],key=lambda r:r["input_index"]):
                i,r=entry["input_index"],entry["result"]
                self.assertFalse(r["physical_validation"])
                rows.append({"index":i,"verdict":r["verdict"],"reason":r.get("reason"),
                             "elapsed_s":r.get("elapsed_s"),
                             "claims":[c["claim"] for c in r["claims"]]})
            print("DRNAS_IRS_04 "+json.dumps({"rows":rows,"derivative_collisions":records,
                  "observation_matrix":[list(map(str,row)) for row in T],
                  "rank_certificate":claim,"heldout_observations":list(map(str,y)),
                  "reconstructed_amplitudes":list(map(str,recovered)),
                  "invisible_control":"IDENTICAL_LOW_JETS_0_THROUGH_8_AND_ZERO_ADVECTION",
                  "pending":result["portfolio"]["pending"],
                  "scope":"Exact finite jets of specified smooth initial fields and finite-basis reconstruction. No unrestricted inverse or PDE regularity theorem."},ensure_ascii=False),flush=True)
            self.assertEqual(result["portfolio"]["pending"],[])
            self.assertEqual(len(rows),len(tasks))
            for row in rows[:12]:
                self.assertEqual(row["verdict"],"VERIFIED_CLAIMS",row)
                self.assertIn("NS_PLANAR_REDUCTION_VERIFIED",row["claims"])
            self.assertIn(rows[12]["verdict"],("UNKNOWN","VERIFIED_CLAIMS"))
            self.assertTrue(all(c=="NS_PERIODIC_REGULARITY_CERTIFIED" for c in rows[12]["claims"]))

    def test_irs_02_reconstruction(self):
        from fractions import Fraction as Q
        source = ROOT / "research/challenges/DRNAS_IRS_02.json"
        tasks = json.loads(source.read_text())["task"]["tasks"]
        # Reuse the integrated exact Fourier algebra. High-frequency states
        # all project to zero under a fixed low-frequency cutoff.
        sys.path.insert(0, str(RUNTIME / "core"))
        try:
            from integration import ns_fourier as ns
            tails = []
            for i in range(6,11):
                nu,_,w=ns.parse(tasks[i])
                initial=ns.initial(w)
                self.assertFalse(any(ns.dot(k,k)<=1 for k,_ in initial))
                nl=ns.nonlinear(w,w)
                self.assertEqual(nl,{})
                d=ns.diagnostics(w,nl,nu)
                tails.append({"index":i,"energy":d["energy"],"enstrophy":d["enstrophy"],
                              "enstrophy_rate":d["enstrophy_rate"],"low_projection":"ZERO"})
            for row,n in zip(tails[:3],(2,4,8)):
                self.assertEqual(Q(row["energy"]),Q(1,4*n*n))
                self.assertEqual(Q(row["enstrophy"]),Q(n*n,2))
            self.assertEqual(Q(tails[3]["energy"]),Q(tails[4]["energy"]))
            self.assertGreater(Q(tails[4]["enstrophy"]),Q(tails[3]["enstrophy"]))
            collision=[]
            for i in (12,13):
                nu,_,w=ns.parse(tasks[i])
                self.assertFalse(any(ns.dot(k,k)<=1 for k,_ in ns.initial(w)))
                nl=ns.nonlinear(w,w)
                low={key:v for key,v in ns.initial(nl).items() if ns.dot(key[0],key[0])<=1}
                self.assertTrue(low)
                d=ns.diagnostics(w,nl,nu)
                collision.append((d["energy"],d["enstrophy"],low))
            self.assertEqual(collision[0][:2],collision[1][:2])
            self.assertEqual(collision[0][2],ns.combine((-1,collision[1][2])))
            collision_output={"same_low_state":"ZERO","energy":collision[0][0],
                "enstrophy":collision[0][1],"low_nonlinear_rhs":[
                    [{"k":list(k),"phase":p,"coeff":[str(x) for x in v]}
                     for (k,p),v in sorted(row[2].items())] for row in collision]}

        finally:
            sys.path.pop(0)
        with TemporaryDirectory() as directory:
            proc=subprocess.run(
                [sys.executable,str(ROOT/"drnas.py"),"--file",str(source),
                 "--seconds","480","--out",directory],
                cwd=directory,capture_output=True,text=True,timeout=510)
            self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
            result=json.loads(proc.stdout)
            self.assertEqual(result["verdict"],"BATCH_RESULTS")
            rows=[]
            for entry in sorted(result["portfolio"]["results"],key=lambda r:r["input_index"]):
                i,r=entry["input_index"],entry["result"]
                self.assertFalse(r["physical_validation"])
                rows.append({"index":i,"verdict":r["verdict"],"reason":r.get("reason"),
                             "elapsed_s":r.get("elapsed_s"),"claims":r["claims"]})
            print("DRNAS_IRS_02 "+json.dumps({"rows":rows,"tail_diagnostics":tails,"hidden_interaction_collision":collision_output,
                "pending":result["portfolio"]["pending"],
                "scope":"Finite exact reconstruction on invariant levels, exact shear controls and separate original PDE attempt. No general PDE reconstruction."},ensure_ascii=False),flush=True)
            self.assertEqual(result["portfolio"]["pending"],[])
            self.assertEqual(len(rows),len(tasks))
            # Discover the invariant relation in the lifted (x,y,z) field,
            # without providing a candidate to the discovery engine.
            for i,expected in [(0,{(1,0,0):Q(1),(0,1,0):Q(-1),
                                   (0,0,1):Q(1),(2,0,0):Q(-3)}),
                               (5,{(1,1):Q(1)})]:
                row=rows[i]
                self.assertEqual(row["verdict"],"VERIFIED_CLAIMS",row)
                certs=[c["certificate"] for c in row["claims"]
                       if c["claim"]=="POLYNOMIAL_FIRST_INTEGRAL"]
                def proportional(terms):
                    p={tuple(e):Q(a) for a,e in terms if Q(a)}
                    if set(p)!=set(expected): return False
                    scale=p[next(iter(expected))]/expected[next(iter(expected))]
                    return scale!=0 and all(p[e]==scale*a for e,a in expected.items())
                self.assertTrue(any(proportional(c["polynomial"]) for c in certs),row)
                for cert in certs:
                    self.assertTrue(self.assess("discovery",tasks[i]["problem"]["task"],cert))
                    tampered=deepcopy(cert);tampered["task_sha256"]="0"*64
                    self.assertFalse(self.assess("discovery",tasks[i]["problem"]["task"],tampered))
            for i in (1,2,3,4):
                row=rows[i]
                # AR08 remains a bounded heuristic search. A miss is open,
                # not proof that no reconstruction exists.
                self.assertIn(row["verdict"],("VERIFIED_CLAIMS","UNKNOWN","VERIFIED_COUNTEREXAMPLE"))
                if row["verdict"]=="UNKNOWN": continue
                claim=next(c for c in row["claims"] if c["claim"]=="EXACT_INVARIANT_GRAPH_REDUCTION")
                self.assertEqual(claim["details"]["original_dimension"],2)
                self.assertEqual(claim["details"]["reduced_dimension"],1)
                if i==4:
                    self.assertIsNone(claim["details"]["stability"])
            for row in rows[6:11]+rows[12:14]:
                self.assertEqual(row["verdict"],"VERIFIED_CLAIMS",row)
                self.assertTrue(any(c["claim"] in ("NS_PLANAR_REDUCTION_VERIFIED","NS_PERIODIC_REGULARITY_CERTIFIED") for c in row["claims"]))
            self.assertIn(rows[11]["verdict"],("UNKNOWN","VERIFIED_CLAIMS"))
            for c in rows[11]["claims"]:
                self.assertEqual(c["claim"],"NS_PERIODIC_REGULARITY_CERTIFIED")


    def test_irs_03_phase_transfer(self):
        from fractions import Fraction as Q
        from math import prod
        source=ROOT/"research/challenges/DRNAS_IRS_03.json"
        tasks=json.loads(source.read_text())["task"]["tasks"]
        sys.path.insert(0,str(RUNTIME/"core"))
        try:
            from integration import ns_fourier as ns
            def mode(k,phase,amp):
                return {"k":list(k),"wave":phase,"amplitude":list(map(str,amp))}
            def read(modes):
                return ns.parse({"kind":"navier_stokes","viscosity":1,"modes":modes})[2]
            k=(0,1,0)
            def phase_sample(m,spatial,amps):
                a,b,c,d=amps
                p=(m,0,int(spatial));q=(-m,1,-int(spatial))
                u=(0,1,0);v=(1,0,-m) if spatial else (0,0,1)
                w=read([mode(p,"cos",[a*j for j in u]),mode(p,"sin",[b*j for j in u]),
                        mode(q,"cos",[c*j for j in v]),mode(q,"sin",[d*j for j in v])]+
                       ([mode((0,0,1),"sin",[1,0,0])] if spatial else []))
                conv=ns.initial(ns.nonlinear(w,w))
                return tuple(Q(ns.dot(v,conv.get((k,p),ns.ZERO)),ns.dot(v,v)) for p in (0,1))
            # Discover the two signed quadrature response maps from a bilinear
            # dictionary, not from a preloaded transfer formula. The basis
            # evaluations determine all coefficients of the two-mode cross term.
            features=[(0,2),(0,3),(1,2),(1,3)]
            columns=[]
            for i,j in features:
                x=[0]*4;x[i]=x[j]=1
                columns.append(phase_sample(2,False,x))
            phase_checks=[]
            for m,spatial in [(2,False),(5,False),(8,False),(3,True),(7,True)]:
                for x in [(2,-3,5,1),(Q(1,3),Q(-2,5),Q(3,7),Q(1,2)),
                          (0,1,0,-1),(1,0,0,1),(1,1,1,1)]:
                    predicted=tuple(sum((x[i]*x[j]*col[p]
                                          for (i,j),col in zip(features,columns)),Q(0))
                                    for p in (0,1))
                    actual=phase_sample(m,spatial,x)
                    self.assertEqual(actual,predicted,(m,spatial,x))
                    phase_checks.append({"m":m,"spatial":spatial,"input":list(map(str,x)),
                                         "response":list(map(str,actual))})
            # Check exact translation of the retained Galerkin vector field.
            # Each projection is polynomial of degree <=2, so +/- unit vectors
            # and pair sums suffice to recover all its coefficients.
            points=[[0,0,0]]+[[s*int(i==j) for i in range(3)]
                               for j in range(3) for s in (-1,1)]+[
                               [int(l in (i,j)) for l in range(3)]
                               for i,j in combinations(range(3),2)]
            outside=[]
            for idx,m in enumerate((2,5,8,2)):
                basis=[((m,0,0),(0,1,0)),((-m,1,0),(0,0,1)),(k,(0,0,1))]
                f=tasks[idx]["problem"]["task"]["field"]
                for x in points+[[2,-3,5]]:
                    w=read([mode(p,"sin",[a*j for j in v])
                            for a,(p,v) in zip(x,basis)])
                    conv=ns.initial(ns.nonlinear(w,w))
                    actual=[-2*ns.dot(v,conv.get((p,1),ns.ZERO))/Q(ns.dot(v,v))
                            -(ns.dot(p,p)*a if idx<3 else 0)
                            for a,(p,v) in zip(x,basis)]
                    expected=[sum((Q(c)*prod(v**e for v,e in zip(x,p))
                                   for c,p in row),Q(0)) for row in f]
                    self.assertEqual(actual,expected,(idx,x))
                support={p for p,_ in basis}
                support|={tuple(-j for j in p) for p in support}
                outside.append(sorted({p for p,phase in conv if p not in support}))
                self.assertTrue(outside[-1])
            # Compare exact first and second time derivatives in the full
            # untruncated Fourier algebra, not in the finite Galerkin ODE.
            def viscous(u):
                return {key:tuple(-ns.dot(key[0],key[0])*a for a in v)
                        for key,v in u.items()}
            def lift(u):
                return {(p,ns.dot(p,p),0,phase):v for (p,phase),v in u.items()}
            def low(u):
                return {key:v for key,v in u.items() if ns.dot(key[0],key[0])<=1}
            def serial(u):
                return [{"k":list(p),"phase":phase,"coeff":list(map(str,v))}
                        for (p,phase),v in sorted(u.items())]
            collision=[]
            for idx in (4,5):
                nu,_,w=ns.parse(tasks[idx]);u=ns.initial(w);nl=ns.nonlinear(w,w)
                first=ns.combine((1,viscous(u)),(1,ns.initial(nl)))
                fw=lift(first)
                second=ns.combine((1,viscous(first)),(1,ns.initial(ns.nonlinear(w,fw))),
                                  (1,ns.initial(ns.nonlinear(fw,w))))
                d=ns.diagnostics(w,nl,nu)
                collision.append((d["energy"],d["enstrophy"],
                    {key:ns.dot(v,v) for key,v in u.items()},low(u),low(first),low(second)))
            self.assertEqual(collision[0][:5],collision[1][:5])
            self.assertEqual(collision[0][3],{})
            self.assertEqual(collision[0][4],{})
            self.assertEqual(collision[0][5],ns.combine((-1,collision[1][5])))
            self.assertEqual(collision[0][5][(k,1)],(0,0,Q(21,2)))
            phase_record={"features":["AC","AD","BC","BD"],
                          "columns_real_imag":[list(map(str,p)) for p in columns],
                          "heldout":phase_checks,"galerkin_outside_wavevectors":outside,
                          "same_energy":collision[0][0],"same_enstrophy":collision[0][1],
                          "same_modal_magnitudes":True,"low_state":[],"low_first_derivative":[],
                          "low_second_derivative":[serial(c[-1]) for c in collision]}
        finally:
            sys.path.pop(0)
        with TemporaryDirectory() as directory:
            proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(source),
                                 "--seconds","450","--out",directory],
                                cwd=directory,capture_output=True,text=True,timeout=480)
            self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
            result=json.loads(proc.stdout)
            self.assertEqual(result["verdict"],"BATCH_RESULTS")
            rows=[]
            for entry in sorted(result["portfolio"]["results"],key=lambda r:r["input_index"]):
                i,r=entry["input_index"],entry["result"]
                self.assertFalse(r["physical_validation"])
                rows.append({"index":i,"verdict":r["verdict"],"reason":r.get("reason"),
                             "elapsed_s":r.get("elapsed_s"),"claims":r["claims"]})
            print("DRNAS_IRS_03 "+json.dumps({"phase_operator":phase_record,"rows":rows,
                 "pending":result["portfolio"]["pending"],
                 "scope":"Initial exact phase response, derivative collision, finite projected ODE and separate full PDE proof attempts. No uniform tail control."},ensure_ascii=False),flush=True)
            self.assertEqual(result["portfolio"]["pending"],[])
            self.assertEqual(len(rows),len(tasks))
            for i in range(4):
                row=rows[i]
                self.assertEqual(row["verdict"],"VERIFIED_CLAIMS",row)
                claim="GLOBAL_ASYMPTOTIC" if i<3 else "POLYNOMIAL_FIRST_INTEGRAL"
                certs=[c["certificate"] for c in row["claims"] if c["claim"]==claim]
                self.assertTrue(certs,row)
                for cert in certs:
                    self.assertTrue(self.assess("discovery",tasks[i]["problem"]["task"],cert))
            for i in (4,5):
                self.assertEqual(rows[i]["verdict"],"VERIFIED_CLAIMS",rows[i])
                self.assertIn("NS_PLANAR_REDUCTION_VERIFIED",[c["claim"] for c in rows[i]["claims"]])
            for i in (6,7,9):
                self.assertIn(rows[i]["verdict"],("UNKNOWN","VERIFIED_CLAIMS"))
                for claim in rows[i]["claims"]:
                    self.assertEqual(claim["claim"],"NS_PERIODIC_REGULARITY_CERTIFIED")
            self.assertEqual(rows[8]["verdict"],"VERIFIED_CLAIMS",rows[8])
            certs=[c["certificate"] for c in rows[8]["claims"] if c["claim"]=="POLYNOMIAL_FIRST_INTEGRAL"]
            self.assertTrue(certs)
            for cert in certs:
                self.assertTrue(self.assess("discovery",tasks[8]["problem"]["task"],cert))


    def test_irs_05_unknown_spectrum(self):
        from fractions import Fraction as Q
        from math import comb
        from collections import defaultdict
        source=ROOT/"research/challenges/DRNAS_IRS_05_SPECTRAL.json"
        tasks=json.loads(source.read_text())["task"]["tasks"]
        sys.path.insert(0,str(RUNTIME/"core"))
        try:
            from integration import ns_fourier as ns, ns60
            def lift(u):
                return {(p,ns.dot(p,p),0,phase):v for (p,phase),v in u.items()}
            def heat(u):
                return {key:tuple(-ns.dot(key[0],key[0])*a for a in v)
                        for key,v in u.items()}
            def summarize(task,order):
                nu,_,w=ns.parse(task)
                self.assertEqual(nu,1)
                u=ns.initial(w);nl=ns.initial(ns.nonlinear(w,w))
                diag=ns.diagnostics(w,ns.nonlinear(w,w),nu)
                shells=defaultdict(lambda:[Q(0)]*4)
                for (k,p),v in u.items():
                    m=ns.dot(k,k);e=ns.dot(v,v)/2
                    shells[m][0]+=e
                    shells[m][1]+=2*m*e
                    shells[m][2]+=ns.dot(v,nl.get((k,p),ns.ZERO))
                    shells[m][3]-=2*m*e
                self.assertEqual(sum(v[2] for v in shells.values()),0)
                self.assertEqual(sum(v[0] for v in shells.values()),Q(diag["energy"]))
                self.assertEqual(sum(v[1] for v in shells.values()),Q(diag["enstrophy"]))
                self.assertEqual(sum(2*m*(v[2]+v[3]) for m,v in shells.items()),Q(diag["enstrophy_rate"]))
                flux=Q(0);shell_rows=[]
                for m,(e,z,tr,diss) in sorted(shells.items()):
                    flux-=tr
                    shell_rows.append({"k_squared":m,"energy":str(e),"enstrophy":str(z),
                        "nonlinear_energy_rate":str(tr),"viscous_energy_rate":str(diss),
                        "enstrophy_rate":str(2*m*(tr+diss)),"outward_energy_flux":str(flux)})
                # Full signed complex Fourier support; no cutoff in convolution.
                support={k for k,p in u}
                births=[]
                for (k,p),v in sorted(nl.items()):
                    if k in support or k<=ns.ZERO:continue
                    real=tuple(2*a*(-1 if p else 1) for a in v)
                    births.append({"k":list(k),"wave":"sin" if p else "cos",
                                   "amplitude_derivative":list(map(str,real)),
                                   "energy_second_derivative_component":str(ns.dot(real,real)/2),
                                   "sector":"3D" if k[2] else "planar"})
                jets=[u]
                for n in range(order):
                    terms=[(1,heat(jets[n]))]
                    for j in range(n+1):
                        terms.append((comb(n,j),ns.initial(ns60.nonlinear(lift(jets[j]),lift(jets[n-j])))))
                    jets.append(ns.combine(*terms))
                    self.assertTrue(all(ns.dot(k,v)==0 for (k,p),v in jets[-1].items()))
                derivatives=[]
                for n in range(order+1):
                    # Exact Leibniz derivatives of physical shell energies.
                    # ||d^n u||² is not E^(n); keep both distinct.
                    sums=defaultdict(Q)
                    for j in range(n+1):
                        for key,v in jets[j].items():
                            k,p=key
                            sums[ns.dot(k,k),bool(k[2])]+=Q(comb(n,j),2)*ns.dot(v,jets[n-j].get(key,ns.ZERO))
                    e=sum(sums.values(),Q(0))
                    z=sum((2*m*v for (m,s),v in sums.items()),Q(0))
                    e3=sum((v for (m,s),v in sums.items() if s),Q(0))
                    z3=sum((2*m*v for (m,s),v in sums.items() if s),Q(0))
                    p3=sum((ns.dot(k,k)**2*ns.dot(v,v) for (k,p),v in jets[n].items() if k[2]),Q(0))
                    derivatives.append({"order":n,"wavevectors":len({k for k,p in jets[n]}),
                        "max_k_squared":max((ns.dot(k,k) for k,p in jets[n]),default=0),
                        "energy_derivative":str(e),"enstrophy_derivative":str(z),
                        "3d_energy_derivative":str(e3),"3d_enstrophy_derivative":str(z3),
                        "3d_jet_palinstrophy":str(p3),
                        "shell_energy_derivatives":[{"k_squared":m,"sector":"3D" if s else "planar",
                            "value":str(v)} for (m,s),v in sorted(sums.items()) if v]})
                for j in range(1,len(derivatives)):
                    self.assertEqual(Q(derivatives[j]["energy_derivative"]),-Q(derivatives[j-1]["enstrophy_derivative"]))
                return w,{"initial_shells":shell_rows,"birth_modes":births,"jets":derivatives,
                          "diagnostics":diag}
            w,stress=summarize(tasks[0]["problem"],3)
            _,planar=summarize(tasks[1],3)
            cw,control=summarize(tasks[2]["problem"],2)
            self.assertEqual(len(stress["birth_modes"]),4)
            births={tuple(r["k"]):r for r in stress["birth_modes"]}
            self.assertEqual(set(births),{(1,-1,0),(1,2,0),(1,1,1),(1,1,-1)})
            self.assertEqual(births[(1,-1,0)]["amplitude_derivative"],["0","0","128"])
            self.assertEqual(births[(1,2,0)]["amplitude_derivative"],["0","0","128"])
            for k in ((1,1,1),(1,1,-1)):
                self.assertEqual(births[k]["amplitude_derivative"],["8/3","-16/3",str(Q(8*k[2],3))])
            self.assertEqual([r["nonlinear_energy_rate"] for r in stress["initial_shells"]],["-1024","1024"])
            # Conservative certificate majorants for the existing heat and
            # Duhamel reference recipes, using the actual NS60 implementation.
            majorants=[]
            for name,field in (("original",w),("scale_separated_control",cw)):
                for n,(a,b) in enumerate(((0,0),(1,0),(1,1))):
                    ref=ns60.recipe(field,Q(a),Q(b),Q(0),"none")
                    defect=ns60.direct_defect(ref)
                    B,J=ns60.majorants(ref,defect)
                    scores=[(bound,cap) for cap in ns.CAPS if (bound:=ns.ratio_bound(B,J,cap)) is not None]
                    best=min(scores) if scores else None
                    majorants.append({"case":name,"order":n,"B":str(B),"J":str(J),
                       "finite_ratio_caps":len(scores),"passing_caps":sum(bound<1 for bound,cap in scores),
                       "best_ratio":str(best[0]) if best else None,"best_cap":str(best[1]) if best else None,
                       "reference_terms":len(ref),"defect_terms":len(defect)})
            self.assertEqual(Q(majorants[0]["J"]),Q(1921,2))
            self.assertEqual(majorants[0]["finite_ratio_caps"],0)
            print("DRNAS_IRS_05_SPECTRAL_LOCAL "+json.dumps({"original":stress,"planar_control":planar,
                "scale_separated_control":control,"majorants":majorants,
                "scope":"Exact initial Fourier diagnostics and time derivatives, not a trajectory or regularity certificate."}),flush=True)
        finally:
            sys.path.pop(0)
        with TemporaryDirectory() as directory:
            proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(source),
                                 "--seconds","180","--out",directory],
                                cwd=directory,capture_output=True,text=True,timeout=210)
            self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
            result=json.loads(proc.stdout)
            self.assertEqual(result["verdict"],"BATCH_RESULTS")
            self.assertEqual(result["portfolio"]["pending"],[])
            rows=[]
            work=Path(result["local_work_directory"])
            for item in sorted(result["portfolio"]["results"],key=lambda x:x["input_index"]):
                i,r=item["input_index"],item["result"]
                self.assertFalse(r["physical_validation"])
                path=work/f"item_{i:03}"
                receipt=json.loads((path/"result.json").read_text())
                attempts=[]
                for a in receipt.get("autonomy",{}).get("attempts",[]):
                    child=path/a["directory"]/"result.json"
                    if child.is_file():
                        child_result=json.loads(child.read_text())
                        report=child_result.get("navier_stokes",{})
                        attempts.append({"strategy":a["strategy"],"status":child_result["status"],
                            "reason":child_result.get("reason"),"orders":report.get("orders"),
                            "search_limited":report.get("search_limited"),
                            "prefix_intervals":report.get("prefix_intervals"),
                            "attempt_count":len(report.get("attempts",[])),
                            "first_attempts":report.get("attempts",[])[:3]})
                rows.append({"index":i,"verdict":r["verdict"],"reason":r.get("reason"),
                             "elapsed_s":r.get("elapsed_s"),"claims":[c["claim"] for c in r["claims"]],
                             "attempts":attempts})
            print("DRNAS_IRS_05_SPECTRAL "+json.dumps(rows,ensure_ascii=False),flush=True)
            self.assertIn(rows[0]["verdict"],("UNKNOWN","VERIFIED_CLAIMS"))
            self.assertIn("NS_PLANAR_REDUCTION_VERIFIED",rows[1]["claims"])
            self.assertIn("NS_PERIODIC_REGULARITY_CERTIFIED",rows[2]["claims"])


    def test_irs28_finite_prefix(self):
        from fractions import Fraction
        sys.path.insert(0, str(RUNTIME / "core"))
        try:
            from integration import ns_signed_prefix as prefix
            path = ROOT / "research/challenges/DRNAS_IRS28_FINITE_PREFIX.json"
            task = json.loads(path.read_text())["task"]
            with TemporaryDirectory() as tmp:
                out = subprocess.run([sys.executable, str(ROOT / "drnas.py"), "--file", str(path),
                                      "--seconds", "90", "--out", tmp], capture_output=True,
                                     text=True, check=True, timeout=100)
            receipt = json.loads(out.stdout)
            self.assertEqual(receipt["verdict"], "UNKNOWN")
            self.assertEqual(receipt["claims"], [])
            report = receipt["navier_stokes"]
            self.assertEqual(report["finite_prefix_replay"], "VERIFIED")
            evidence = report["finite_prefix"]
            self.assertGreaterEqual(Fraction(evidence["physical_end"]), Fraction(1, 256))
            self.assertTrue(prefix.replay(task, evidence))
            reduced = deepcopy(evidence)
            reduced["schedule"][0][1] = "0"
            self.assertFalse(prefix.replay(task, reduced))
            altered = dict(evidence, near_viscous_integral_upper="0")
            self.assertFalse(prefix.replay(task, altered))
            self.assertFalse(prefix.replay(dict(task, viscosity=2), evidence))
            self.assertFalse(prefix.replay(task, dict(evidence, scope="GLOBAL")))
        finally:
            sys.path.pop(0)

    def test_irs_07_signed_feedback(self):
        from fractions import Fraction as Q
        source=ROOT/"research/challenges/DRNAS_IRS_07_SIGNED_FEEDBACK.json"
        tasks=json.loads(source.read_text())["task"]["tasks"]
        self.assertEqual({k:v for k,v in tasks[0].items() if k!="method"},
                         {k:v for k,v in tasks[2].items() if k!="method"})
        sys.path.insert(0,str(RUNTIME/"core"))
        try:
            from integration import ns_fourier as ns, ns62
            # Deliberate cross-power cancellation: e^-t-e^-2t-t e^-t.
            # Its value and first derivative vanish at zero.
            k=(1,0,0)
            f={(k,1,0,0):(0,Q(1),0),(k,2,0,0):(0,Q(-1),0),
               (k,1,1,0):(0,Q(-1),0)}
            self.assertEqual(ns.initial(f),{})
            self.assertEqual(ns.initial(ns62.time_derivative(f)),{})
            upper=ns62.signed_interval_norm(f,Q(0),Q(1,64),False)
            self.assertLess(upper,Q(1,500))
            # Regression samples only; the Taylor theorem in the operator
            # gives the rigorous enclosure throughout the interval.
            for i in range(17):
                t=Q(i,1024)
                self.assertLessEqual(ns62.signed_interval_norm(f,t,t,False),upper)
            print("DRNAS_IRS_07_CANCELLATION "+json.dumps({
                "value_at_zero":"0","derivative_at_zero":"0",
                "interval":["0","1/64"],"norm_upper":str(upper)}),flush=True)
        finally:
            sys.path.pop(0)
        with TemporaryDirectory() as directory:
            proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(source),
                                 "--seconds","360","--out",directory],
                                cwd=directory,capture_output=True,text=True,timeout=390)
            self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
            result=json.loads(proc.stdout)
            self.assertEqual(result["verdict"],"BATCH_RESULTS")
            self.assertEqual(result["portfolio"]["pending"],[])
            work=Path(result["local_work_directory"])
            rows=[]
            for item in sorted(result["portfolio"]["results"],key=lambda x:x["input_index"]):
                i,r=item["input_index"],item["result"]
                self.assertFalse(r["physical_validation"])
                receipt=json.loads((work/f"item_{i:03}"/"result.json").read_text())
                report=receipt.get("navier_stokes",{})
                attempts=report.get("attempts",[])
                if i<2:
                    for a in attempts:
                        if "first_interval" in a:
                            x=a["first_interval"]
                            self.assertLessEqual(Q(x["selected_mass"]),Q(x["old_mass"]))
                            self.assertLessEqual(Q(x["selected_J"]),Q(x["old_J"]))
                rows.append({"index":i,"verdict":r["verdict"],"reason":r.get("reason"),
                             "elapsed_s":r.get("elapsed_s"),"attempts":attempts,
                             "claims":r["claims"]})
            print("DRNAS_IRS_07_SIGNED_FEEDBACK "+json.dumps({"rows":rows,
                "scope":"Signed interval bounds and replayed scoped bootstrap; no claim for open inputs."},
                ensure_ascii=False),flush=True)
            self.assertEqual(len(rows),3)
            for row in (rows[0],rows[2]):
                self.assertIn(row["verdict"],("UNKNOWN","VERIFIED_CLAIMS"))
            control=rows[1]
            self.assertEqual(control["verdict"],"VERIFIED_CLAIMS",control)
            c=next(c["certificate"] for c in control["claims"] if
                   c["claim"]=="NS_PERIODIC_REGULARITY_CERTIFIED")
            self.assertEqual(c["method"],"signed_bootstrap")
            self.assertTrue(self.assess("navier_stokes",tasks[1],c))
            modified=deepcopy(c)
            modified["proof"]["schedule"][0]["peak_ppm"]+=1
            self.assertFalse(self.assess("navier_stokes",tasks[1],modified))


    def test_irs_08_strain_operator(self):
        from fractions import Fraction as Q
        source=ROOT/"research/challenges/DRNAS_IRS_08_STRAIN.json"
        tasks=json.loads(source.read_text())["task"]["tasks"]
        sys.path.insert(0,str(RUNTIME/"core"))
        try:
            from integration import ns_fourier as ns, ns60, ns62
            _,_,u=ns.parse(tasks[0])
            _,_,v=ns.parse({"kind":"navier_stokes","viscosity":1,
                "modes":[{"k":[1,1,1],"wave":"sin","amplitude":[1,2,-3]},
                         {"k":[1,0,1],"wave":"cos","amplitude":[2,1,-2]},
                         {"k":[0,1,1],"wave":"sin","amplitude":[3,1,-1]}]})
            def derivative(field,j):
                out=ns.vector_map()
                for (k,r,h,p),value in field.items():
                    ns.accumulate(out,(k,r,h,1-p),value,k[j]*(-1 if p else 1))
                return ns.clean(out)
            def inner(a,b,weight=0):
                a,b=ns.initial(a),ns.initial(b)
                return sum((ns.dot(k,k)**weight*ns.dot(value,b.get((k,p),ns.ZERO))
                            for (k,p),value in a.items()),Q(0))
            def B(a,b):return ns60.nonlinear(a,b)
            linear=ns.combine((1,B(u,v)),(1,B(v,u)))
            self.assertEqual(inner(v,B(u,v)),0)
            self.assertEqual(inner(v,B(v,v)),0)
            # Exact H1 product rule and skew cancellation.
            terms=[Q(0)]*4
            for j in range(3):
                du,dv=derivative(u,j),derivative(v,j)
                for i,b in enumerate((B(u,dv),B(du,v),B(dv,u),B(v,du))):
                    terms[i]+=inner(dv,b)
            self.assertEqual(terms[0],0)
            self.assertEqual(sum(terms),inner(v,linear,1))
            norm=inner(v,v,1)
            bound=sum((ns60.sqrt_upper(ns.dot(k,k))+ns.dot(k,k))*ns60.sqrt_upper(ns.dot(a,a))
                      for (k,r,h,p),a in u.items() if h==0)
            self.assertLessEqual(abs(sum(terms)),bound*norm)
            # Check the residual norm uses L2 rather than a sum of norms.
            self.assertLessEqual(ns62.signed_interval_norm(u,Q(0),Q(1,64),False,l2=True),
                                 ns62.signed_interval_norm(u,Q(0),Q(1,64),False))
            print("DRNAS_IRS_08_OPERATOR "+json.dumps({"l2_transport":"0","l2_self":"0",
                "h1_transport_commuted":str(terms[0]),"h1_terms":list(map(str,terms)),
                "h1_linear_inner":str(sum(terms)),"h1_test_norm_squared":str(norm),
                "initial_G_upper":str(bound),"scope":"Exact sample product-rule audit; analytic inequalities in specification."}),flush=True)
        finally:
            sys.path.pop(0)
        with TemporaryDirectory() as directory:
            proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(source),
                                 "--seconds","300","--out",directory],
                                cwd=directory,capture_output=True,text=True,timeout=330)
            self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
            result=json.loads(proc.stdout)
            self.assertEqual(result["verdict"],"BATCH_RESULTS")
            self.assertEqual(result["portfolio"]["pending"],[])
            work=Path(result["local_work_directory"]);rows=[]
            for item in sorted(result["portfolio"]["results"],key=lambda r:r["input_index"]):
                i,r=item["input_index"],item["result"]
                self.assertFalse(r["physical_validation"])
                receipt=json.loads((work/f"item_{i:03}"/"result.json").read_text())
                report=receipt.get("navier_stokes",{})
                rows.append({"index":i,"verdict":r["verdict"],"reason":r.get("reason"),
                             "elapsed_s":r.get("elapsed_s"),"attempts":report.get("attempts",[]),
                             "claims":r["claims"]})
            print("DRNAS_IRS_08_STRAIN "+json.dumps({"rows":rows,
                "scope":"H1 sufficient continuation bounds. Original datum is not declared solved unless full NHC audit passes."}),
                flush=True)
            self.assertEqual(len(rows),3)
            for row in rows:
                self.assertIn(row["verdict"],("UNKNOWN","VERIFIED_CLAIMS"))
            self.assertEqual(rows[2]["verdict"],"VERIFIED_CLAIMS",rows[2])
            for row in rows:
                if row["verdict"]!="VERIFIED_CLAIMS":continue
                c=next(c["certificate"] for c in row["claims"] if c["claim"]=="NS_PERIODIC_REGULARITY_CERTIFIED")
                self.assertEqual(c["method"],"strain_bootstrap")
                self.assertTrue(self.assess("navier_stokes",tasks[row["index"]],c))
                bad=deepcopy(c);bad["proof"]["schedule"][0]["peak"]="0"
                if bad["proof"]["schedule"][0]==c["proof"]["schedule"][0]:
                    bad["proof"]["schedule"][0]["peak"]="1"
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))


    def test_irs_09_adaptive_cap(self):
        from fractions import Fraction as Q
        source=ROOT/"research/challenges/DRNAS_IRS_09_ADAPTIVE.json"
        tasks=json.loads(source.read_text())["task"]["tasks"]
        sys.path.insert(0,str(RUNTIME/"core"))
        try:
            from integration import ns62
            A2,B=ns62.adaptive_constants(0)
            self.assertEqual(A2,0)
            self.assertTrue(4<B<5)
            self.assertIsNone(ns62.adaptive_parameters(Q(4),0))
            # A cap beyond IRS-08 is permitted only with strict positive reserve.
            self.assertIsNotNone(ns62.adaptive_step(Q(1,10),Q(0),Q(1,1024),Q(0),Q(0),Q(1,8),0))
            self.assertIsNone(ns62.adaptive_step(Q(1,10),Q(0),Q(1,1024),Q(0),Q(0),Q(1,16),0))
            self.assertIsNone(ns62.adaptive_step(Q(0),Q(0),None,Q(0),Q(0),Q(1,8),1))
            print("DRNAS_IRS_09_CONSTANTS "+json.dumps({
                "constants":[{"split":M,"low_A_squared":str(ns62.adaptive_constants(M)[0]),
                               "high_B":str(ns62.adaptive_constants(M)[1])} for M in ns62.ADAPTIVE_SPLITS],
                "scope":"Rational upper bounds for normalized Fourier Sobolev constants, with infinite tail."}),flush=True)
        finally:
            sys.path.pop(0)
        with TemporaryDirectory() as directory:
            proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(source),
                                  "--seconds","360","--out",directory],
                                 cwd=directory,capture_output=True,text=True,timeout=390)
            self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
            result=json.loads(proc.stdout)
            self.assertEqual(result["verdict"],"BATCH_RESULTS")
            self.assertEqual(result["portfolio"]["pending"],[])
            work=Path(result["local_work_directory"]);rows=[]
            for item in sorted(result["portfolio"]["results"],key=lambda x:x["input_index"]):
                i,r=item["input_index"],item["result"]
                self.assertFalse(r["physical_validation"])
                receipt=json.loads((work/f"item_{i:03}"/"result.json").read_text())
                report=receipt.get("navier_stokes",{})
                rows.append({"index":i,"verdict":r["verdict"],"reason":r.get("reason"),
                             "elapsed_s":r.get("elapsed_s"),"attempts":report.get("attempts",[]),
                             "claims":r["claims"]})
            print("DRNAS_IRS_09_ADAPTIVE "+json.dumps({"rows":rows,"irs08_best_reached":"7/512",
                 "scope":"Adaptive H1 sufficient continuation test with full tail required."}),
                 flush=True)
            self.assertEqual(len(rows),3)
            for row in rows:self.assertIn(row["verdict"],("UNKNOWN","VERIFIED_CLAIMS"))
            self.assertEqual(rows[2]["verdict"],"VERIFIED_CLAIMS",rows[2])
            for row in rows:
                if row["verdict"]!="VERIFIED_CLAIMS":continue
                c=next(c["certificate"] for c in row["claims"] if c["claim"]=="NS_PERIODIC_REGULARITY_CERTIFIED")
                self.assertEqual(c["method"],"adaptive_bootstrap")
                self.assertTrue(self.assess("navier_stokes",tasks[row["index"]],c))
                bad=deepcopy(c);bad["proof"]["schedule"][0]["reserve"]="0"
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))
                bad=deepcopy(c);bad["proof"]["schedule"][0]["split"]=17
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))

    def test_irs_10_renewal(self):
        from fractions import Fraction as Q
        source=ROOT/"research/challenges/DRNAS_IRS_10_RENEWAL.json"
        tasks=json.loads(source.read_text())["task"]["tasks"]
        sys.path.insert(0,str(RUNTIME/"core"))
        try:
            from integration import ns62,ns60,ns_fourier as ns
            _,_,w=ns.parse(tasks[0]);state=ns.initial(w)
            ref,defect=ns62.renewal_recipe(state,3,24)
            self.assertEqual(ns.initial(ref),state)
            self.assertEqual(ns60.direct_defect(ref),defect)
            self.assertTrue(all(ns.dot(k,v)==0 for (k,r,h,p),v in ref.items()))
            dt=Q(1,128)
            nxt,jump=ns62.renewal_endpoint(ref,dt,24)
            exact=ns.vector_map()
            for (k,r,h,p),v in ref.items():
                ns.accumulate(exact,(k,p),v,dt**h)
            difference=ns.combine((1,ns.clean(exact)),(-1,nxt))
            self.assertGreaterEqual(jump**2,sum(ns.dot(k,k)*ns.dot(v,v) for (k,p),v in difference.items()))
            self.assertTrue(all(ns.dot(k,v)==0 for (k,p),v in nxt.items()))
            m,g=ns62.renewal_integrals(ref,defect,dt)
            self.assertGreater(m,0);self.assertGreater(g,0)
            print("DRNAS_IRS_10_INTERFACE "+json.dumps({"reference_terms":len(ref),
                "full_residual_terms":len(defect),"next_modes":len(nxt),
                "dt":str(dt),"jump":str(jump),"mass":str(m),"growth":str(g),
                "scope":"Exact residual and interface bound for the first candidate."}),flush=True)
        finally:
            sys.path.pop(0)
        with TemporaryDirectory() as directory:
            proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(source),
                                  "--seconds","360","--out",directory],
                                 cwd=directory,capture_output=True,text=True,timeout=390)
            self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
            result=json.loads(proc.stdout)
            self.assertEqual(result["verdict"],"BATCH_RESULTS")
            self.assertEqual(result["portfolio"]["pending"],[])
            work=Path(result["local_work_directory"]);rows=[]
            for item in sorted(result["portfolio"]["results"],key=lambda x:x["input_index"]):
                i,r=item["input_index"],item["result"]
                self.assertFalse(r["physical_validation"])
                receipt=json.loads((work/f"item_{i:03}"/"result.json").read_text())
                report=receipt.get("navier_stokes",{})
                rows.append({"index":i,"verdict":r["verdict"],"reason":r.get("reason"),
                             "elapsed_s":r.get("elapsed_s"),"attempts":report.get("attempts",[]),
                             "claims":r["claims"]})
            print("DRNAS_IRS_10_RENEWAL "+json.dumps({"rows":rows,"irs09_best_reached":"23/1024",
                 "scope":"Reference renewal with full residual and carried error; complete tail required."}),flush=True)
            self.assertEqual(len(rows),3)
            for row in rows:self.assertIn(row["verdict"],("UNKNOWN","VERIFIED_CLAIMS"))
            self.assertEqual(rows[2]["verdict"],"VERIFIED_CLAIMS",rows[2])
            for row in rows:
                if row["verdict"]!="VERIFIED_CLAIMS":continue
                c=next(c["certificate"] for c in row["claims"] if c["claim"]=="NS_PERIODIC_REGULARITY_CERTIFIED")
                self.assertEqual(c["method"],"renewal_bootstrap")
                self.assertGreaterEqual(len(c["proof"]["schedule"]),3)
                self.assertEqual(c["proof"]["schedule"][-1]["kind"],"heat_tail")
                self.assertTrue(self.assess("navier_stokes",tasks[row["index"]],c))
                bad=deepcopy(c);bad["proof"]["schedule"][0]["next_bound"]="0"
                if bad["proof"]["schedule"][0]["next_bound"]==c["proof"]["schedule"][0]["next_bound"]:
                    bad["proof"]["schedule"][0]["next_bound"]="1"
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))
                bad=deepcopy(c);bad["proof"]["schedule"][1]["initial_bound"]="1"
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))

    def test_irs_11_spectral_matrix(self):
        from fractions import Fraction as Q
        source=ROOT/"research/challenges/DRNAS_IRS_11_MATRIX.json"
        tasks=json.loads(source.read_text())["task"]["tasks"]
        sys.path.insert(0,str(RUNTIME/"core"))
        try:
            from integration import ns62,ns_fourier as ns,ns60
            # Positive matrix exponential with exact nilpotent control.
            E=ns62.matrix_exp_positive([[Q(0),Q(2)],[Q(0),Q(0)]],Q(1,8))
            self.assertGreaterEqual(E[0][1],Q(1,4))
            self.assertLess(E[0][1],Q(1,4)+Q(1,100000))
            # A negative diagonal must produce a smaller endpoint than peak.
            row=ns62.matrix_step([Q(1,128),Q(1,128)],Q(0),Q(1,8),
                                  [Q(0)]*4,[Q(0)]*2,(Q(1,32),Q(1,32)),1)
            self.assertIsNotNone(row)
            self.assertTrue(all(Q(a)<=Q(b) for a,b in zip(row["endpoint"],row["peak"])))
            self.assertIsNone(ns62.matrix_step([Q(0)]*2,Q(0),Q(1,8),[Q(0)]*4,
                                              [Q(0)]*2,(Q(1,16),Q(4)),1))
            # Verify the shift bounds cover exact off-diagonal linear operator
            # applications to mixed-phase, divergence-free sample perturbations.
            _,_,u=ns.parse(tasks[0])
            _,_,v=ns.parse({"kind":"navier_stokes","viscosity":1,"modes":[
                {"k":[1,1,0],"wave":"sin","amplitude":[1,-1,2]},
                {"k":[0,1,1],"wave":"cos","amplitude":[2,1,-1]},
                {"k":[3,1,0],"wave":"sin","amplitude":[1,-3,2]},
                {"k":[0,2,3],"wave":"cos","amplitude":[1,3,-2]}]})
            for M in (1,2):
                ref=ns62.renewal_lift(ns.initial(u))
                rates,_=ns62.matrix_interval(ns62.matrix_coefficients(ref,{},M),Q(1,64))
                for j in (0,1):
                    part={key:a for key,a in v.items() if ns62.band(key[0],M)==j}
                    lin=ns.combine((1,ns60.nonlinear(u,part)),(1,ns60.nonlinear(part,u)))
                    cross={key:a for key,a in ns.initial(lin).items() if ns62.band(key[0],M)!=j}
                    lhs=ns62.renewal_h1(cross)
                    rhs=rates[2 if j==0 else 1]*ns62.renewal_h1(ns.initial(part))
                    self.assertLessEqual(lhs,rhs)
            _,_,w=ns.parse(tasks[0])
            ref,defect=ns62.renewal_recipe(ns.initial(w),3,24)
            rates,mass=ns62.matrix_interval(ns62.matrix_coefficients(ref,defect,1),Q(1,128))
            nxt,jumps=ns62.matrix_interface(ref,Q(1,128),24,1)
            _,total_jump=ns62.renewal_endpoint(ref,Q(1,128),24)
            self.assertGreaterEqual(sum(x*x for x in jumps)+Q(1,10**9),total_jump**2)
            self.assertTrue(all(ns.dot(k,v)==0 for (k,p),v in nxt.items()))
            print("DRNAS_IRS_11_MATRIX_LOCAL "+json.dumps({
                "split":1,"rates":list(map(str,rates)),"mass":list(map(str,mass)),
                "jumps":list(map(str,jumps)),"constants":list(map(str,ns62.matrix_constants(1))),
                "scope":"Initial reference diagnostics and finite algebra controls, not a global claim."}),flush=True)
        finally:
            sys.path.pop(0)
        with TemporaryDirectory() as directory:
            proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(source),
                                  "--seconds","360","--out",directory],
                                 cwd=directory,capture_output=True,text=True,timeout=390)
            self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
            result=json.loads(proc.stdout)
            self.assertEqual(result["verdict"],"BATCH_RESULTS")
            self.assertEqual(result["portfolio"]["pending"],[])
            work=Path(result["local_work_directory"]);rows=[]
            for item in sorted(result["portfolio"]["results"],key=lambda x:x["input_index"]):
                i,r=item["input_index"],item["result"]
                self.assertFalse(r["physical_validation"])
                receipt=json.loads((work/f"item_{i:03}"/"result.json").read_text())
                report=receipt.get("navier_stokes",{})
                rows.append({"index":i,"verdict":r["verdict"],"reason":r.get("reason"),
                             "elapsed_s":r.get("elapsed_s"),"attempts":report.get("attempts",[]),
                             "claims":r["claims"]})
            print("DRNAS_IRS_11_MATRIX "+json.dumps({"rows":rows,"irs10_best_reached":"17/512",
                "scope":"Two-band sufficient comparison with carried error and infinite tail required."}),flush=True)
            self.assertEqual(len(rows),3)
            for row in rows:self.assertIn(row["verdict"],("UNKNOWN","VERIFIED_CLAIMS"))
            self.assertEqual(rows[2]["verdict"],"VERIFIED_CLAIMS",rows[2])
            for row in rows:
                if row["verdict"]!="VERIFIED_CLAIMS":continue
                c=next(c["certificate"] for c in row["claims"] if c["claim"]=="NS_PERIODIC_REGULARITY_CERTIFIED")
                self.assertEqual(c["method"],"matrix_bootstrap")
                self.assertEqual(c["proof"]["schedule"][-1]["kind"],"heat_tail")
                self.assertTrue(self.assess("navier_stokes",tasks[row["index"]],c))
                bad=deepcopy(c);bad["proof"]["schedule"][0]["matrix"][0][1]="-1"
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))
                bad=deepcopy(c);bad["proof"]["schedule"][1]["initial_bounds"]=["1","1"]
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))

    def test_irs_12_signed_energy_matrix(self):
        from fractions import Fraction as Q
        source=ROOT/"research/challenges/DRNAS_IRS_12_SIGNED_MATRIX.json"
        tasks=json.loads(source.read_text())["task"]["tasks"]
        sys.path.insert(0,str(RUNTIME/"core"))
        try:
            from integration import ns62,ns_fourier as ns,ns60
            # Independent explicit multiplication of the signed numerator.
            for p,k,a in [((1,1,0),(1,2,0),(2,0,-1)),((2,1,1),(1,0,1),(1,-1,2)),
                          ((1,0,0),(0,1,0),(1,1,2)),((0,0,1),(1,1,1),(1,-1,2))]:
                r=tuple(k[i]-p[i] for i in range(3))
                k2,p2=ns.dot(k,k),ns.dot(p,p)
                self.assertEqual(ns.dot(r,a),0)
                P,Qp=ns62.energy_projection(k),ns62.energy_projection(p)
                c=(k2-p2)*ns.dot(a,p)
                N=[[c*(i==j)+k2*a[i]*r[j]+p2*r[i]*a[j] for j in range(3)] for i in range(3)]
                exact=sum(sum(P[i][l]*N[l][m]*Qp[m][j] for l in range(3) for m in range(3))**2
                          for i in range(3) for j in range(3))/Q(4*k2*p2)
                self.assertEqual(ns62.energy_pair_squared(k,p,r,a),exact)
            _,_,u=ns.parse(tasks[0])
            _,_,v=ns.parse({"kind":"navier_stokes","viscosity":1,"modes":[
                {"k":[1,1,0],"wave":"sin","amplitude":[1,-1,2]},
                {"k":[0,1,1],"wave":"cos","amplitude":[2,1,-1]},
                {"k":[3,1,0],"wave":"sin","amplitude":[1,-3,2]},
                {"k":[0,2,3],"wave":"cos","amplitude":[1,3,-2]}]})
            linear=ns.initial(ns.combine((1,ns60.nonlinear(u,v)),(1,ns60.nonlinear(v,u))))
            V=ns.initial(v)
            H1=sum(ns.dot(k,k)*ns.dot(a,a) for (k,p),a in V.items())
            H2=sum(ns.dot(k,k)**2*ns.dot(a,a) for (k,p),a in V.items())
            production=sum(ns.dot(k,k)*ns.dot(a,linear.get((k,p),ns.ZERO)) for (k,p),a in V.items())
            out=[]
            for M in (1,2):
                ref=ns62.renewal_lift(ns.initial(u))
                interval=ns62.energy_matrix_interval(ns62.energy_matrix_coefficients(ref,{},M),Q(1,128),M)
                L,H,C,mu=ns62.energy_matrix_rate(interval,M,Q(1,2))
                self.assertLessEqual(production-H2/2,mu*H1)
                out.append({"split":M,"matrix":[[str(L),str(C)],[str(C),str(H)]],
                            "mu":str(mu),"old_rate":str(interval[-2]*128)})
            print("DRNAS_IRS_12_LOCAL "+json.dumps({"initial_operator":out,"sample_production":str(production),
                "sample_h1_squared":str(H1),"scope":"Exact algebraic block check and finite energy sample."}),flush=True)
        finally:
            sys.path.pop(0)
        with TemporaryDirectory() as directory:
            proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(source),
                                  "--seconds","300","--out",directory],
                                 cwd=directory,capture_output=True,text=True,timeout=330)
            self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
            result=json.loads(proc.stdout)
            self.assertEqual(result["verdict"],"BATCH_RESULTS")
            self.assertEqual(result["portfolio"]["pending"],[])
            work=Path(result["local_work_directory"]);rows=[]
            for item in sorted(result["portfolio"]["results"],key=lambda x:x["input_index"]):
                i,r=item["input_index"],item["result"]
                self.assertFalse(r["physical_validation"])
                receipt=json.loads((work/f"item_{i:03}"/"result.json").read_text())
                report=receipt.get("navier_stokes",{})
                rows.append({"index":i,"verdict":r["verdict"],"reason":r.get("reason"),
                             "elapsed_s":r.get("elapsed_s"),"attempts":report.get("attempts",[]),
                             "claims":r["claims"]})
            print("DRNAS_IRS_12_SIGNED_MATRIX "+json.dumps({"rows":rows,"irs10_best_reached":"17/512",
                "irs11_best_reached":"21/1024","scope":"Signed quadratic form upper bound, full residual and tail required."}),flush=True)
            self.assertEqual(len(rows),3)
            for row in rows:self.assertIn(row["verdict"],("UNKNOWN","VERIFIED_CLAIMS"))
            self.assertEqual(rows[2]["verdict"],"VERIFIED_CLAIMS",rows[2])
            for row in rows:
                if row["verdict"]!="VERIFIED_CLAIMS":continue
                c=next(c["certificate"] for c in row["claims"] if c["claim"]=="NS_PERIODIC_REGULARITY_CERTIFIED")
                self.assertEqual(c["method"],"energy_matrix_bootstrap")
                self.assertTrue(self.assess("navier_stokes",tasks[row["index"]],c))
                bad=deepcopy(c);bad["proof"]["schedule"][0]["mu_upper"]="-1000"
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))
                bad=deepcopy(c);bad["proof"]["schedule"][0]["next_bound"]="1"
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))

    def test_irs_13_nonlinear_triads(self):
        from fractions import Fraction as Q
        source=ROOT/"research/challenges/DRNAS_IRS_13_TRIADS.json"
        tasks=json.loads(source.read_text())["task"]["tasks"]
        sys.path.insert(0,str(RUNTIME/"core"))
        try:
            from integration import ns62,ns_fourier as ns,ns60
            _,_,w=ns.parse(tasks[0]);initial=ns.initial(w)
            ref,defect=ns62.renewal_recipe(initial,3,24)
            next_state,jump=ns62.renewal_endpoint(ref,Q(1,128),24)
            def prod(state):
                w=ns62.renewal_lift(state)
                b=ns.initial(ns60.nonlinear(w,w))
                return sum(ns.dot(k,k)*ns.dot(v,b.get((k,p),ns.ZERO)) for (k,p),v in state.items())
            rows=[]
            for label,state in (("initial",initial),("reference_t_1_128",next_state)):
                ledger=ns62.triad_ledger(state,1)
                total=prod(state)
                self.assertEqual(sum((Q(r["h1_production"]) for r in ledger),Q(0)),total)
                self.assertTrue(all(r["energy_sum"]=="0" for r in ledger))
                if label=="initial":
                    self.assertEqual(total,1024)
                    bymode={}
                    for r in ledger:
                        for v in r["transfers"]:
                            k=tuple(v["k"]);bymode[k]=bymode.get(k,Q(0))+Q(v["energy_rate"])
                    self.assertEqual(bymode[(1,0,0)],-1024)
                    self.assertEqual(bymode[(1,1,0)],1024)
                else:
                    self.assertTrue(any(r["nonplanar"] for r in ledger))
                X=ns62.renewal_h1(state)
                bounds=[]
                for M in (0,1,2,4,8,16):
                    high={key:v for key,v in state.items() if ns62.band(key[0],M)}
                    hh=prod(high)
                    B,C=ns62.triad_constants(M)
                    Y2=sum(ns.dot(k,k)**2*ns.dot(v,v) for (k,p),v in high.items())
                    Xh=ns62.renewal_h1(high)
                    self.assertLessEqual(abs(total-hh),C*X**3)
                    self.assertLessEqual(abs(hh),B*Xh*Y2)
                    bounds.append({"split":M,"high_production":str(hh),
                                   "mixed_production":str(total-hh),"B":str(B),"C":str(C)})
                strongest=sorted(ledger,key=lambda r:abs(Q(r["h1_production"])),reverse=True)
                rows.append({"state":label,"active_triads":len(ledger),
                             "nonplanar_triads":sum(r["nonplanar"] for r in ledger),
                             "h1_production":str(total),"energy_sum":"0",
                             "enstrophy_rate":str(2*total),"strongest":strongest[:8],
                             "split_bounds":bounds})
            constants=[]
            q=Q(3,4)
            for M in ns62.TRIAD_SPLITS:
                B,C=ns62.triad_constants(M)
                old=ns62.adaptive_parameters(q,M) if M in ns62.ADAPTIVE_SPLITS else None
                new=ns62.triad_parameters(q,M)
                constants.append({"split":M,"B":str(B),"C":str(C),
                                  "q":str(q),"reserve":str(new[0]) if new else None,
                                  "extra_rate":str(new[1]) if new else None,
                                  "old_extra_rate":str(old[1]) if old else None})
            self.assertTrue(any(r["extra_rate"] is not None and Q(r["extra_rate"])<Q(200)
                                for r in constants))
            print("DRNAS_IRS_13_TRIAD_LEDGER "+json.dumps({"states":rows,"constants":constants,
                "scope":"Exact transfers for supplied finite states only; analytical bound covers infinite complement."}),flush=True)
        finally:
            sys.path.pop(0)
        with TemporaryDirectory() as directory:
            proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(source),
                                  "--seconds","360","--out",directory],
                                 cwd=directory,capture_output=True,text=True,timeout=390)
            self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
            result=json.loads(proc.stdout)
            self.assertEqual(result["verdict"],"BATCH_RESULTS")
            self.assertEqual(result["portfolio"]["pending"],[])
            work=Path(result["local_work_directory"]);rows=[]
            for item in sorted(result["portfolio"]["results"],key=lambda x:x["input_index"]):
                i,r=item["input_index"],item["result"]
                self.assertFalse(r["physical_validation"])
                receipt=json.loads((work/f"item_{i:03}"/"result.json").read_text())
                report=receipt.get("navier_stokes",{})
                rows.append({"index":i,"verdict":r["verdict"],"reason":r.get("reason"),
                             "elapsed_s":r.get("elapsed_s"),"attempts":report.get("attempts",[]),
                             "claims":r["claims"]})
            print("DRNAS_IRS_13_TRIADS "+json.dumps({"rows":rows,"irs12_best_reached":"77/2048",
                "scope":"Nonlinear triad sufficient bound; full residual, carried error and infinite tail required."}),flush=True)
            self.assertEqual(len(rows),3)
            for row in rows:self.assertIn(row["verdict"],("UNKNOWN","VERIFIED_CLAIMS"))
            self.assertEqual(rows[2]["verdict"],"VERIFIED_CLAIMS",rows[2])
            for row in rows:
                if row["verdict"]!="VERIFIED_CLAIMS":continue
                c=next(c["certificate"] for c in row["claims"] if c["claim"]=="NS_PERIODIC_REGULARITY_CERTIFIED")
                self.assertEqual(c["method"],"triad_bootstrap")
                self.assertTrue(self.assess("navier_stokes",tasks[row["index"]],c))
                bad=deepcopy(c);bad["proof"]["schedule"][0]["extra_rate"]="-1"
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))
                bad=deepcopy(c);bad["proof"]["schedule"][1]["initial_bound"]="1"
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))

    def test_irs_14_continuous_barrier(self):
        from fractions import Fraction as Q
        source=ROOT/"research/challenges/DRNAS_IRS_14_CONTINUOUS.json"
        tasks=json.loads(source.read_text())["task"]["tasks"]
        sys.path.insert(0,str(RUNTIME/"core"))
        try:
            from integration import ns62,ns_fourier as ns,ns60
            # Exact coefficient conversion, positivity and endpoint checks.
            self.assertEqual(ns62.bernstein_power(ns62.bernstein([Q(2),Q(-3),Q(4)],5)),
                             [Q(2),Q(-3),Q(4),Q(0),Q(0),Q(0)])
            self.assertTrue(all(c>=0 for c in ns62.bernstein([Q(1,4),Q(-1),Q(1)],32)) is False)
            # z=1 is the exact initial state; z=0 is infinite time.
            _,_,w=ns.parse(tasks[0])
            refs=[]
            for degree,limit in ((-1,24),(2,24)):
                ref,defect=ns62.compact_recipe(w,degree,limit)
                self.assertEqual(ns62.compact_at_one(ref),ns.initial(w))
                self.assertTrue(all(h>=2 and ns.dot(k,v)==0 for (k,r,h,p),v in ref.items()))
                expected=ns.combine((1,ns60.nonlinear(ref,ref)),(1,{
                    key:tuple((Q(key[2],2)-ns.dot(key[0],key[0]))*x for x in v)
                    for key,v in ref.items()}))
                self.assertEqual(defect,expected)
                g,f=ns62.compact_envelopes(ref,defect,"strain")
                self.assertTrue(all(x>=0 for x in g+f))
                refs.append({"degree":degree,"reference_terms":len(ref),"full_residual_terms":len(defect),
                             "initial_G_upper":str(g[-1]),"initial_F_upper":str(f[-1]),
                             "G_max_coefficient":str(max(g)),"F_max_coefficient":str(max(f))})
            # A zero reference has a simple global barrier.
            pos=ns62.compact_certificate_row([Q(0)],[Q(0)],Q(1,64),0,1,0,0)
            self.assertIsNotNone(pos)
            self.assertIsNone(ns62.compact_certificate_row([Q(100)],[Q(100)],Q(1,64),0,1,0,0))
            print("DRNAS_IRS_14_LOCAL "+json.dumps({"refs":refs,"zero_control":pos,
                "scope":"Exact polynomial checks; no interval stepping."}),flush=True)
        finally:
            sys.path.pop(0)
        with TemporaryDirectory() as directory:
            proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(source),
                                  "--seconds","360","--out",directory],
                                 cwd=directory,capture_output=True,text=True,timeout=390)
            self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
            result=json.loads(proc.stdout)
            self.assertEqual(result["verdict"],"BATCH_RESULTS")
            self.assertEqual(result["portfolio"]["pending"],[])
            work=Path(result["local_work_directory"]);rows=[]
            for item in sorted(result["portfolio"]["results"],key=lambda x:x["input_index"]):
                i,r=item["input_index"],item["result"]
                self.assertFalse(r["physical_validation"])
                receipt=json.loads((work/f"item_{i:03}"/"result.json").read_text())
                report=receipt.get("navier_stokes",{})
                rows.append({"index":i,"verdict":r["verdict"],"reason":r.get("reason"),
                             "elapsed_s":r.get("elapsed_s"),"attempts":report.get("attempts",[]),
                             "claims":r["claims"]})
            print("DRNAS_IRS_14_CONTINUOUS "+json.dumps({"rows":rows,"irs13_best_reached":"165/4096",
                "scope":"All-time Bernstein barrier or UNKNOWN; no finite prefix presented as proof."}),flush=True)
            self.assertEqual(len(rows),3)
            for row in rows:self.assertIn(row["verdict"],("UNKNOWN","VERIFIED_CLAIMS"))
            self.assertEqual(rows[2]["verdict"],"VERIFIED_CLAIMS",rows[2])
            for row in rows:
                if row["verdict"]!="VERIFIED_CLAIMS":continue
                c=next(c["certificate"] for c in row["claims"] if c["claim"]=="NS_PERIODIC_REGULARITY_CERTIFIED")
                self.assertEqual(c["method"],"continuous_bootstrap")
                self.assertNotIn("schedule",c["proof"])
                self.assertTrue(self.assess("navier_stokes",tasks[row["index"]],c))
                bad=deepcopy(c);bad["proof"]["proof"]["margin_lower"]="100"
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))
                bad=deepcopy(c);bad["proof"]["proof"]["reserve"]="0"
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))

    def test_irs_15_rational_reference(self):
        from fractions import Fraction as Q
        source=ROOT/"research/challenges/DRNAS_IRS_15_RATIONAL.json"
        tasks=json.loads(source.read_text())["task"]["tasks"]
        sys.path.insert(0,str(RUNTIME/"core"))
        try:
            from integration import ns62,ns_fourier as ns,ns60
            _,_,w=ns.parse(tasks[0])
            refs=[]
            for degree,limit,c in ((1,24,4),(2,24,16)):
                P,D,R=ns62.rational_recipe(w,degree,limit,c)
                self.assertEqual(ns62.compact_at_one(P),ns.initial(w))
                self.assertEqual(ns62.poly_eval(D,Q(1)),1)
                self.assertGreaterEqual(min(ns62.bernstein(D,len(D)-1)),1)
                # Independent evaluation of D² R at rational z.
                for z in (Q(1),Q(1,2),Q(1,8)):
                    def at(field):
                        out=ns.vector_map()
                        for (k,r,h,p),v in field.items():
                            ns.accumulate(out,(k,p),v,z**h)
                        return ns.clean(out)
                    den=ns62.poly_eval(D,z);dp=ns62.poly_eval(ns62.poly_derivative(D),z)
                    p=at(P);pprime=at(ns62.field_z_derivative(P))
                    lap={key:tuple(-ns.dot(key[0],key[0])*a for a in v) for key,v in p.items()}
                    nl=ns.initial(ns60.nonlinear(ns62.renewal_lift(p),ns62.renewal_lift(p)))
                    self.assertEqual(at(R),ns.combine((1,nl),(z*den/2,pprime),(-z*dp/2,p),(den,lap)))
                g,f=ns62.compact_envelopes(P,R,"strain")
                bound=ns62.positive_ratio_upper(ns62.bernstein_power(f),ns62.poly_mul(D,D),32)
                refs.append({"degree":degree,"denominator_scale":c,"reference_terms":len(P),
                    "full_residual_terms":len(R),"D_min":str(min(ns62.bernstein(D,len(D)-1))),
                    "F_ratio_upper":str(bound),"initial_F_upper":str(f[-1])})
            D=[Q(5),Q(-4)]
            row=ns62.rational_certificate_row([Q(0)],[Q(0)],D,Q(1,64),0,0,1,0,0)
            self.assertIsNotNone(row)
            self.assertIsNone(ns62.rational_certificate_row([Q(100)],[Q(100)],D,Q(1,64),0,0,1,0,0))
            # D=E=1 must give the same polynomial margin as IRS-14.
            old=ns62.compact_certificate_row([Q(0)],[Q(0)],Q(1,64),1,1,0,0)
            new=ns62.rational_certificate_row([Q(0)],[Q(0)],[Q(1)],Q(1,64),1,0,1,0,0)
            self.assertIsNotNone(old);self.assertIsNotNone(new)
            self.assertEqual(old["margin_lower"],new["margin_lower"])
            print("DRNAS_IRS_15_LOCAL "+json.dumps({"refs":refs,"zero_control":row,
                "scope":"Exact rational numerator identity and whole-domain denominator/margin controls."}),flush=True)
        finally:
            sys.path.pop(0)
        with TemporaryDirectory() as directory:
            proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(source),
                                  "--seconds","270","--out",directory],
                                 cwd=directory,capture_output=True,text=True,timeout=300)
            self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
            result=json.loads(proc.stdout)
            self.assertEqual(result["verdict"],"BATCH_RESULTS")
            self.assertEqual(result["portfolio"]["pending"],[])
            work=Path(result["local_work_directory"]);rows=[]
            for item in sorted(result["portfolio"]["results"],key=lambda x:x["input_index"]):
                i,r=item["input_index"],item["result"]
                self.assertFalse(r["physical_validation"])
                receipt=json.loads((work/f"item_{i:03}"/"result.json").read_text())
                report=receipt.get("navier_stokes",{})
                rows.append({"index":i,"verdict":r["verdict"],"reason":r.get("reason"),
                             "elapsed_s":r.get("elapsed_s"),"attempts":report.get("attempts",[]),
                             "claims":r["claims"]})
            print("DRNAS_IRS_15_RATIONAL "+json.dumps({"rows":rows,
                "scope":"All-time rational barrier or UNKNOWN; no temporal schedule."}),flush=True)
            self.assertEqual(len(rows),3)
            for row in rows:self.assertIn(row["verdict"],("UNKNOWN","VERIFIED_CLAIMS"))
            self.assertEqual(rows[2]["verdict"],"VERIFIED_CLAIMS",rows[2])
            for row in rows:
                if row["verdict"]!="VERIFIED_CLAIMS":continue
                c=next(c["certificate"] for c in row["claims"] if c["claim"]=="NS_PERIODIC_REGULARITY_CERTIFIED")
                self.assertEqual(c["method"],"rational_bootstrap")
                self.assertNotIn("schedule",c["proof"])
                self.assertTrue(self.assess("navier_stokes",tasks[row["index"]],c))
                bad=deepcopy(c);bad["proof"]["proof"]["D_lower"]="0"
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))
                bad=deepcopy(c);bad["proof"]["proof"]["margin_lower"]="100"
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))

    def test_irs_16_global_residual(self):
        from fractions import Fraction as Q
        source=ROOT/"research/challenges/DRNAS_IRS_16_OPTIMIZED.json"
        tasks=json.loads(source.read_text())["task"]["tasks"]
        sys.path.insert(0,str(RUNTIME/"core"))
        try:
            from integration import ns62,ns_fourier as ns,ns60
            _,_,w=ns.parse(tasks[0])
            # Nonzero independent transverse coefficient in a fixed policy.
            coeff=[{"k":[0,1,0],"values":[[1000000000,0],[0,0],[0,0],[0,0]]}]
            P,D,R=ns62.optimized_recipe(w,4,12,8,coeff)
            self.assertEqual(ns62.compact_at_one(P),ns.initial(w))
            self.assertTrue(all(ns.dot(k,v)==0 for (k,r,h,p),v in P.items()))
            self.assertEqual(min(ns62.bernstein(D,len(D)-1)),1)
            self.assertEqual(R,ns62.rational_reference_defect(P,D))
            z=Q(2,3);den=ns62.poly_eval(D,z)
            def at(field):
                out=ns.vector_map()
                for (k,r,h,p),v in field.items():ns.accumulate(out,(k,p),v,z**h)
                return ns.clean(out)
            pv=at(P);dv=at(ns62.field_z_derivative(P));dp=ns62.poly_eval(ns62.poly_derivative(D),z)
            nl=ns.initial(ns60.nonlinear(ns62.renewal_lift(pv),ns62.renewal_lift(pv)))
            lap={key:tuple(-ns.dot(key[0],key[0])*v for v in a) for key,a in pv.items()}
            self.assertEqual(at(R),ns.combine((1,nl),(z*den/2,dv),(-z*dp/2,pv),(den,lap)))
            with self.assertRaises(ValueError):
                ns62.optimized_recipe(w,4,12,8,coeff+coeff)
            H,D0,R0=ns62.optimized_recipe(w,1,0,0,[])
            g0,f0=ns62.compact_envelopes(H,R0,"strain")
            oldF=ns62.positive_ratio_upper([Q(0),Q(0)]+ns62.bernstein_power(f0),D0,64)
            print("DRNAS_IRS_16_LOCAL "+json.dumps({"heat_certified_F_upper":str(oldF),
                "reference_terms":len(P),"full_residual_terms":len(R),
                "scope":"Independent quotient identity; exact verification is separate from optimization."}),flush=True)
        finally:
            sys.path.pop(0)
        with TemporaryDirectory() as directory:
            proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(source),
                                 "--seconds","270","--out",directory],
                                cwd=directory,capture_output=True,text=True,timeout=300)
            self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
            result=json.loads(proc.stdout)
            self.assertEqual(result["verdict"],"BATCH_RESULTS")
            self.assertEqual(result["portfolio"]["pending"],[])
            work=Path(result["local_work_directory"]);rows=[]
            for item in sorted(result["portfolio"]["results"],key=lambda x:x["input_index"]):
                i,r=item["input_index"],item["result"]
                self.assertFalse(r["physical_validation"])
                receipt=json.loads((work/f"item_{i:03}"/"result.json").read_text())
                report=receipt.get("navier_stokes",{})
                rows.append({"index":i,"verdict":r["verdict"],"reason":r.get("reason"),
                             "elapsed_s":r.get("elapsed_s"),"attempts":report.get("attempts",[]),
                             "claims":r["claims"]})
            print("DRNAS_IRS_16_OPTIMIZED "+json.dumps({"rows":rows,
                "scope":"Sampled optimization diagnostics, exact global envelope, and all-time certificate or UNKNOWN."}),flush=True)
            self.assertEqual(len(rows),3)
            for row in rows:self.assertIn(row["verdict"],("UNKNOWN","VERIFIED_CLAIMS"))
            self.assertTrue(any(a.get("generator")=="global_collocation_lbfgsb" for row in rows for a in row["attempts"]))
            self.assertEqual(rows[2]["verdict"],"VERIFIED_CLAIMS",rows[2])
            for row in rows:
                if row["verdict"]!="VERIFIED_CLAIMS":continue
                c=next(c["certificate"] for c in row["claims"] if c["claim"]=="NS_PERIODIC_REGULARITY_CERTIFIED")
                self.assertEqual(c["method"],"optimized_bootstrap")
                self.assertNotIn("schedule",c["proof"])
                self.assertTrue(self.assess("navier_stokes",tasks[row["index"]],c))
                bad=deepcopy(c);bad["proof"]["proof"]["margin_lower"]="100"
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))
                bad=deepcopy(c)
                if bad["proof"]["coefficients"]:
                    bad["proof"]["coefficients"][0]["values"][0][0]+=1000000000
                else:
                    bad["proof"]["coefficients"]=[{"k":[1,0,0],"values":[[1,0]]}]
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))

    def test_irs_17_bernstein_minimax(self):
        from fractions import Fraction as Q
        import numpy as np
        source=ROOT/"research/challenges/DRNAS_IRS_17_MINIMAX.json"
        tasks=json.loads(source.read_text())["task"]["tasks"]
        sys.path.insert(0,str(RUNTIME/"core"))
        try:
            from integration import ns64,ns62,ns_fourier as ns
            _,_,w=ns.parse(tasks[0])
            support=ns62.optimized_support(w,12)
            coeff=[{"k":list(k),"values":[[100000000*(i+1),-50000000*j] for j in range(4)]}
                   for i,k in enumerate(support)]
            P,D,R=ns64.recipe(w,4,12,8,coeff)
            f=ns64.exact_residual_envelope(R)
            exact,actual=ns64.residual_bounds(f,D)
            evaluate,scale,metadata=ns64.model(w,4,support,8)
            flat=np.asarray([row["values"] for row in coeff],dtype=float).transpose(1,0,2).ravel()/(scale*ns62.OPTIMIZED_GRID)
            numerical=float(np.sqrt(np.max(evaluate(flat))))
            self.assertAlmostEqual(numerical/float(exact),1,places=7)
            val,grad=evaluate(flat,16,float(exact)**2)
            direction=np.cos(np.arange(len(flat))+1.0);direction/=np.linalg.norm(direction)
            eps=1e-6
            fd=(evaluate(flat+eps*direction,16,float(exact)**2)[0]-evaluate(flat-eps*direction,16,float(exact)**2)[0])/(2*eps)
            self.assertLess(abs(fd-float(grad@direction))/max(1,abs(fd)),1e-5)
            # Exact check at independent rational points; not the proof.
            for z in (Q(0),Q(1,9),Q(2,3),Q(63,64),Q(1)):
                row=ns.vector_map()
                for (k,r,j,p),v in R.items():ns.accumulate(row,(k,p),v,z**(j-2))
                value=ns62.renewal_h1(ns.clean(row))/ns62.poly_eval(D,z)**2
                self.assertLessEqual(value,exact+Q(1,10**10))
            print("DRNAS_IRS_17_LOCAL "+json.dumps(dict(metadata,exact_bound=str(exact),actual_bound=str(actual),
                numerical_bound=numerical,gradient_relative_error=abs(fd-float(grad@direction))/max(1,abs(fd)))),flush=True)
        finally:
            sys.path.pop(0)
        with TemporaryDirectory() as directory:
            proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(source),
                                 "--seconds","360","--out",directory],
                                cwd=directory,capture_output=True,text=True,timeout=390)
            self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
            result=json.loads(proc.stdout)
            self.assertEqual(result["verdict"],"BATCH_RESULTS")
            self.assertEqual(result["portfolio"]["pending"],[])
            work=Path(result["local_work_directory"]);rows=[]
            for item in sorted(result["portfolio"]["results"],key=lambda x:x["input_index"]):
                i,r=item["input_index"],item["result"]
                self.assertFalse(r["physical_validation"])
                receipt=json.loads((work/f"item_{i:03}"/"result.json").read_text())
                report=receipt.get("navier_stokes",{})
                rows.append({"index":i,"verdict":r["verdict"],"reason":r.get("reason"),
                             "elapsed_s":r.get("elapsed_s"),"attempts":report.get("attempts",[]),
                             "claims":r["claims"]})
            print("DRNAS_IRS_17_MINIMAX "+json.dumps({"rows":rows,"irs16_F_over_z2_upper":89.1813266698293,
                "scope":"Exact vector Bernstein bound and all-time barrier or UNKNOWN; no time schedule."}),flush=True)
            self.assertEqual(len(rows),3)
            self.assertTrue(any(a.get("generator")=="bernstein_softmax_minimax" for row in rows for a in row["attempts"]))
            self.assertEqual(rows[2]["verdict"],"VERIFIED_CLAIMS",rows[2])
            for row in rows:
                self.assertIn(row["verdict"],("UNKNOWN","VERIFIED_CLAIMS"))
                if row["verdict"]!="VERIFIED_CLAIMS":continue
                c=next(c["certificate"] for c in row["claims"] if c["claim"]=="NS_PERIODIC_REGULARITY_CERTIFIED")
                self.assertEqual(c["method"],"minimax_bootstrap")
                self.assertNotIn("schedule",c["proof"])
                self.assertTrue(self.assess("navier_stokes",tasks[row["index"]],c))
                bad=deepcopy(c);bad["proof"]["proof"]["margin_lower"]="100"
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))
                bad=deepcopy(c);bad["proof"]["residual_degree"]=31
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))

    def test_irs_18_adaptive_spectrum(self):
        from fractions import Fraction as Q
        source=ROOT/"research/challenges/DRNAS_IRS_18_ADAPTIVE_SPECTRUM.json"
        tasks=json.loads(source.read_text())["task"]["tasks"]
        sys.path.insert(0,str(RUNTIME/"core"))
        try:
            from integration import ns65,ns64,ns62,ns_fourier as ns
            _,_,w=ns.parse(tasks[0])
            support=ns62.optimized_support(w,18)
            coeff=[{"k":list(k),"values":[[10000000*(i+1),-2000000*j] for j in range(6)]}
                   for i,k in enumerate(support)]
            P,D,R=ns65.recipe(w,6,18,8,coeff)
            f=ns64.exact_residual_envelope(R);bound,_=ns64.residual_bounds(f,D)
            ranked,report=ns65.rank_missing(R,D,coeff)
            self.assertGreaterEqual(len(ranked),6)
            self.assertTrue(set(ranked).isdisjoint(support))
            scores=[Q(row["score_squared"]) for row in report["dominant_missing"]]
            self.assertEqual(scores,sorted(scores,reverse=True))
            states=ns64.vector_bernstein(R)
            den=ns62.bernstein(ns62.poly_mul(D,D),len(states)-1)
            k=ranked[0]
            manual=max(sum((ns.dot(v,v)*ns.dot(wave,wave)/(b*b)
                            for (wave,p),v in state.items()
                            if wave in (k,tuple(-a for a in k))),Q(0))
                       for b,state in zip(den,states))
            self.assertEqual(manual,scores[0])
            padded=ns65.pad(coeff,ranked[:6],6)
            PP,DD,RR=ns65.recipe(w,6,24,8,padded)
            self.assertEqual((PP,DD,RR),(P,D,R))
            self.assertEqual(ns64.residual_bounds(ns64.exact_residual_envelope(RR),DD)[0],bound)
            self.assertEqual(len(padded),24)
            with self.assertRaises(ValueError):ns65.pad(coeff,[support[0]],6)
            print("DRNAS_IRS_18_LOCAL "+json.dumps(dict(report,zero_extension_exact=True,
                original_modes=len(coeff),extended_modes=len(padded),exact_bound=str(bound))),flush=True)
        finally:
            sys.path.pop(0)
        with TemporaryDirectory() as directory:
            proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(source),
                                 "--seconds","360","--out",directory],cwd=directory,
                                 capture_output=True,text=True,timeout=390)
            self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
            result=json.loads(proc.stdout)
            self.assertEqual(result["verdict"],"BATCH_RESULTS")
            self.assertEqual(result["portfolio"]["pending"],[])
            work=Path(result["local_work_directory"]);rows=[]
            for item in sorted(result["portfolio"]["results"],key=lambda x:x["input_index"]):
                i,r=item["input_index"],item["result"]
                self.assertFalse(r["physical_validation"])
                receipt=json.loads((work/f"item_{i:03}"/"result.json").read_text())
                report=receipt.get("navier_stokes",{})
                rows.append({"index":i,"verdict":r["verdict"],"reason":r.get("reason"),
                             "elapsed_s":r.get("elapsed_s"),"attempts":report.get("attempts",[]),
                             "claims":r["claims"]})
            print("DRNAS_IRS_18_ADAPTIVE_SPECTRUM "+json.dumps({"rows":rows,
                "irs17_F_over_z2_upper":27.911364844903915,
                "scope":"Exact adaptive spectral residual bounds; full all-time certificate or UNKNOWN."}),flush=True)
            self.assertEqual(len(rows),3)
            self.assertTrue(any(a.get("event")=="enrichment_selection" for a in rows[0]["attempts"]) or
                            rows[0]["verdict"]=="VERIFIED_CLAIMS")
            self.assertEqual(rows[2]["verdict"],"VERIFIED_CLAIMS",rows[2])
            for row in rows:
                self.assertIn(row["verdict"],("UNKNOWN","VERIFIED_CLAIMS"))
                for a in row["attempts"]:
                    if a.get("event")=="enrichment_result" and a["accepted"]:
                        self.assertLessEqual(Q(a["exact_F_over_z2_upper"]),Q(a["previous_bound"]))
                        self.assertTrue(a["zero_extension_exact"])
                if row["verdict"]!="VERIFIED_CLAIMS":continue
                c=next(c["certificate"] for c in row["claims"] if c["claim"]=="NS_PERIODIC_REGULARITY_CERTIFIED")
                self.assertEqual(c["method"],"adaptive_minimax_bootstrap")
                self.assertNotIn("schedule",c["proof"])
                self.assertTrue(self.assess("navier_stokes",tasks[row["index"]],c))
                bad=deepcopy(c);bad["proof"]["proof"]["margin_lower"]="100"
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))
                bad=deepcopy(c);bad["proof"]["mode_limit"]=31
                self.assertFalse(self.assess("navier_stokes",tasks[row["index"]],bad))


    def test_irs_19_free_continuous_barrier(self):
        script=ROOT/"research/challenges/irs19_continuous_free_barrier.py"
        proc=subprocess.run([sys.executable,str(script)],cwd=ROOT,
                            capture_output=True,text=True,timeout=300)
        self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
        rows=[json.loads(line.split(" ",1)[1]) for line in proc.stdout.splitlines()
              if line.startswith("DRNAS_IRS_19 ")]
        self.assertEqual(len(rows),3)
        self.assertEqual([r["index"] for r in rows],[0,1,2])
        for row in rows:
            self.assertIn(row["verdict"],("UNKNOWN","REPLAYED_SCOPED_CERTIFICATE"))
            self.assertEqual(row["certificate"] is not None,row["verdict"]=="REPLAYED_SCOPED_CERTIFICATE")
        print(proc.stdout,flush=True)

    def test_irs_22_continuous_bridge(self):
        script=ROOT/"research/challenges/irs22_continuous_bridge.py"
        proc=subprocess.run([sys.executable,str(script)],cwd=ROOT,
                            capture_output=True,text=True,timeout=2100)
        self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
        rows=[json.loads(line.split(" ",1)[1]) for line in proc.stdout.splitlines()
              if line.startswith("DRNAS_IRS_22 ")]
        self.assertEqual([r["index"] for r in rows],[0,1,2])
        for row in rows:
            self.assertIn(row["verdict"],("UNKNOWN","REPLAYED_RESEARCH_BRIDGE"))
            self.assertEqual(row["certificate"] is not None,row["verdict"]=="REPLAYED_RESEARCH_BRIDGE")
        self.assertEqual(rows[2]["verdict"],"REPLAYED_RESEARCH_BRIDGE")
        print(proc.stdout,flush=True)

    def test_ns_r3_01_localization(self):
        """Research-only R3 audit, separate from the periodic NHC certificates."""
        proc=subprocess.run([sys.executable,str(ROOT/"research/challenges/ns_r3_01.py")],
                            capture_output=True,text=True,timeout=30)
        self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
        prefix="DRNAS_NS_R3_01 "
        self.assertTrue(proc.stdout.startswith(prefix),proc.stdout)
        result=json.loads(proc.stdout[len(prefix):])
        self.assertEqual(result["domain"],"R^3")
        self.assertEqual(result["periodic_control"]["core_full_enstrophy_rate"],"511")
        self.assertEqual(result["rows"][0]["initial_enstrophy_rate_sign"],"POSITIVE")
        self.assertEqual(result["global_regularity"],"UNKNOWN")
        self.assertFalse(result["physical_validation"])
        print(proc.stdout.strip(),flush=True)



    def test_irs_21_continuous_wiener_tail_gate(self):
        script=ROOT/"research/challenges/irs21_wiener_tail_gate.py"
        proc=subprocess.run([sys.executable,str(script),"--N","24","--T","5"],cwd=ROOT,
                            capture_output=True,text=True,timeout=240)
        self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
        row=json.loads(proc.stdout)
        self.assertEqual(row["full_PDE_verdict"],"UNKNOWN")
        self.assertEqual(row["endpoint_gate"]["status"],"CONDITIONAL_ONLY")
        self.assertTrue(row["endpoint_gate"]["regularity_tail_if_error_proved"])
        self.assertTrue(row["endpoint_gate"]["enstrophy_decay_tail_if_error_proved"])
        self.assertLess(row["samples"][-1]["A"],0.14)
        print("DRNAS_IRS_21 "+json.dumps({k:v for k,v in row.items() if k!="coefficients"}),flush=True)

if __name__ == "__main__":
    unittest.main()
