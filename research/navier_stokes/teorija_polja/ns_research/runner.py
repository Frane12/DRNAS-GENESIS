"""Public DRNAS NS route. Research receipts never enter the proof store."""
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import time
from uuid import uuid4

HERE = Path(__file__).resolve().parent
ENGINE = HERE / "engine"
JOINT = HERE.parents[3] / "runtime/core/integration/fluid3d"
CAPABILITY = dict(command="--ns-research", version="2.4", regeneration="SIGNED_REGENERATION_1", concentration="CONCENTRATION_1", jojo_miller="JOJO_MILLER_1", handover="DRNAS_HANDOVER_1", simultaneous="DRNAS_SIMULTANEOUS_1", discovery="DRNAS_NS_DISCOVERY_2",
                  simultaneous_3d="DRNAS_FLUID3D_1", profiles=["autonomous", "quick", "full", "discovery", "simultaneous", "handover", "jojo-miller", "concentration", "concentration-audit", "regeneration", "regeneration-audit"],
                  scope="unforced incompressible periodic T3", proof_memory=False,
                  verdict="RESEARCH_ONLY", seconds_default=900, seconds_max=3600,
                  capture=[6, 8, 10], nemesis_policy="DRNAS_NEMESIS_PHYSICS_FIRST_V1", prior="--ns-prior (ORCH25 metadata only)")
BOOT = ("import runpy,sys; from pathlib import Path; "
        "sys.path.insert(0,str(Path(sys.argv[1]).parent)); "
        "sys.argv=sys.argv[1:]; runpy.run_path(sys.argv[0],run_name='__main__')")


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def write(path, obj):
    tmp = path.with_name(uuid4().hex + ".tmp")
    tmp.write_text(json.dumps(obj, ensure_ascii=False, allow_nan=False, indent=2) + "\n",
                   encoding="utf-8")
    tmp.replace(path)


def source_key():
    files = sorted(p for p in ENGINE.rglob("*")
                   if p.is_file() and not {"__pycache__", "bin"}.intersection(p.parts))
    sources = {str(p.relative_to(ENGINE)): sha(p) for p in files}
    sources.update({'fluid3d/'+p.name:sha(p) for p in JOINT.glob('*.py')})
    return hashlib.sha256(json.dumps(sources, sort_keys=True).encode()).hexdigest()


def prior_metadata(path):
    if path is None:
        return None
    if not path.is_file() or path.stat().st_size > 16_000_000:
        raise ValueError("Invalid ORCH25 input size")
    raw = path.read_bytes()
    obj = json.loads(raw)
    if (not isinstance(obj, dict) or obj.get("schema") != "DRNAS_NS_AUTONOMOUS_MEMORY25_V1"
            or not isinstance(obj.get("history"), list)
            or not re.fullmatch("[0-9a-f]{64}", str(obj.get("operator_sha256")))):
        raise ValueError("Expected an ORCH25 scheduling checkpoint")
    return dict(schema=obj["schema"], sha256=hashlib.sha256(raw).hexdigest(),
                entries=len(obj["history"]), operator_sha256=obj["operator_sha256"],
                scope="lineage_only", verified_claims=[])


def launch(args, work, deadline, program=ENGINE / "stroj.py"):
    env = os.environ.copy()
    for name in ("PYTHONPATH", "PYTHONHOME", "PYTHONOPTIMIZE"):
        env.pop(name, None)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    command = [sys.executable, "-I", "-B", "-c", BOOT, str(program), *args]
    if time.monotonic() >= deadline:
        raise TimeoutError
    with (work / "worker.log").open("ab") as log:
        proc = subprocess.Popen(command, cwd=ENGINE, env=env, stdout=log,
                                stderr=subprocess.STDOUT, start_new_session=True)
        try:
            code = proc.wait(timeout=max(0, deadline - time.monotonic()))
        except BaseException as e:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            proc.wait()
            if isinstance(e, subprocess.TimeoutExpired):
                raise TimeoutError from e
            raise
        if code:
            raise RuntimeError(f"{args[0]} exited {code}, see worker.log")


def summary(campaign):
    data = json.loads((campaign / "results.json").read_bytes())
    if data["regularity_all_data"] != "OPEN" or data["scope"] != CAPABILITY["scope"]:
        raise ValueError("Unexpected scope")
    queries = data["queries"] + [data["observed"]]
    theory = json.loads((campaign / "theory.json").read_bytes())
    polynomial_checks = []
    for family in theory["families"]:
        for item in [family["positive"], *family["barriers"]]:
            if item["receipt"]["status"] != "PASS":
                raise ValueError("Unverified polynomial")
            polynomial_checks.append(dict(d=family["d"], barrier=item.get("lam"),
                                          status=item["candidate"]["status"]))
    iterations=[]
    for step in data["adaptive_history"]:
        screen=step["screening"]
        if screen:
            queries.append(screen["query"])
        iterations.append(dict(reason=step["reason"], decision=step["decision"],
                               targets=step["targets"], scheduled=step["scheduled"],
                               next_task=step["next_task"], attempts=step["attempts"]))
    if any(q["scope"] != "FINITE_CATALOG_ONLY" or q["core"]["status"] not in
           ("SAT", "UNSAT") for q in queries):
        raise ValueError("Unverified finite search")
    return dict(results_sha256=sha(campaign / "results.json"),
                manifest_sha256=sha(campaign / "manifest.json"),
                finite=[dict(name=q["name"], status=q["core"]["status"],
                             certificate=q["core"]["certificate"]) for q in queries],
                fluid3d=data["fluid3d"], discovery=data["discovery"],
                response_identity=theory["response"]["result"],
                interference_control=theory["interference_control"]["candidate"]["status"],
                simultaneous={k:r["fluid3d"] for k,r in data["reports"].items()},
                iterations=iterations, genesis=theory["genesis"]["result"],
                nhc_polynomials=polynomial_checks, initial_jet=data["jet"],
                shell_errors={k:r["shell_balance"]["worst"] for k,r in data["reports"].items()
                              if r.get("shell_balance")},
                genesis_scale_error={k:r["genesis_scale_error"] for k,r in data["reports"].items()},
                trajectories=len(data["reports"]),
                refine=[k for k, v in data["reports"].items() if v["warning"]],
                capture_samples=data["observed"]["rows"],
                capture_hits=len(data["observed_times"]),
                nemesis_physics_first=data.get("nemesis_physics_first", {"status":"LEGACY_UNCLASSIFIED","proof":False}),
                arcs=[dict(spec=a["spec"], status=a["status"]) for a in data["arcs"]])


def run(profile, out, seconds, prior=None, next_round=False):
    info = dict(job_state="REJECTED", verdict="NOT_RUN", claims=[], proof_memory=False,
                regularity_R3="UNKNOWN", regularity_all_data="OPEN", scope=CAPABILITY["scope"],
                profile=profile, native_core="NOT_RUN", nhc="NOT_RUN")
    work = None
    start = time.monotonic()
    try:
        if profile not in CAPABILITY["profiles"] or not math.isfinite(seconds) or not 0 < seconds <= 3600:
            raise ValueError("Invalid profile or budget, expected 0 < seconds <= 3600")
        deadline = start + seconds
        info["orch25"] = prior_metadata(prior)
        config = ENGINE / "configs" / ("quick.json" if profile == "quick" else "research.json")
        if profile == "discovery":
            config = ENGINE / "configs/discovery.json"
        if profile == "simultaneous":
            config = HERE / "simultaneous_run.py"
        if profile == "handover":
            config = HERE / "handover_run.py"
        if profile == "jojo-miller":
            config = JOINT / "jojo_miller/discovery.py"
        if profile in ("concentration", "concentration-audit"):
            config = JOINT / "concentration/campaign.py"
        signed = profile in ("regeneration","regeneration-audit")
        if signed:
            config = JOINT / "regeneration/campaign.py"
        key = source_key()
        root = Path(out).resolve() / "ns-research"
        work = root / uuid4().hex
        work.mkdir(parents=True)
        info.update(job_state="FAILED", directory=str(work), engine_sha256=key,
                    config_sha256=sha(config), operation="NEW")
        if signed or profile in ("concentration", "concentration-audit"):
            name = "regeneration" if signed else "concentration"
            report = "regeneration" if signed else "geometry"
            version = "0.46.0" if signed else "0.45.0"
            memory = root / name
            published = profile.endswith("-audit")
            ledger = HERE / "replays" / version if published else memory / "ledger"
            cached = (ledger / "registry.json").exists()
            resumed = memory.exists() and any(memory.glob("flow/*/trace"))
            info.update(numerical="REFINE", campaign=str(ledger))
            if not published:
                args = [str(memory), str(root/"concentration")] if signed else [str(memory)]
                launch(args, work, deadline, config)
            checked = work / "audit.json"
            launch([str(ledger),str(checked)], work, deadline, HERE / (name+"_audit.py"))
            result = json.loads(checked.read_bytes())
            current = json.loads((ledger / "registry.json").read_bytes())
            if (current["schema"] != CAPABILITY[name] or current["proof"] is not False
                    or current["regularity"] != "OPEN" or result["regularity"] != "OPEN"
                    or result["status"] != "PASS" or result["proof_global"] is not False):
                raise ValueError("Invalid signed ledger")
            launch([str(ledger),str(work)], work, deadline, HERE / (name+"_report.py"))
            info.update(job_state="COMPLETED",verdict="RESEARCH_ONLY",
                        operation="REPLAY" if cached else "RESUME" if resumed else "NEW",
                        report=str(work/(report+".html")),measurements=str(work/(report+".csv")),
                        native_core="MATERIAL_REGENERATION" if signed else "CONCENTRATION_AND_STRAIN",nhc="SIGNED_TENSOR_AUDIT",
                        numerical=current["numerical"],audit=str(checked),summary=result,
                        registry=str(ledger/"registry.json"),engine_sha256=sha(ledger/"registry.json"))
            if signed:
                info["cross_terms"] = str(work/"work.json")
        elif profile == "jojo-miller":
            memory = root / "jojo-miller"
            ledger = memory / "ledger"
            cached = (ledger / "registry.json").exists()
            resumed = memory.exists() and any(memory.glob("*/nodes/*.json.gz"))
            info.update(numerical="REFINE", campaign=str(memory))
            launch([str(memory), str(root / "handover")], work, deadline, config)
            checked = work / "audit.json"
            launch([str(ledger), str(checked)], work, deadline, HERE / "miller_audit.py")
            result = json.loads(checked.read_bytes())
            current = json.loads((ledger / "registry.json").read_bytes())
            if (current["schema"] != CAPABILITY["jojo_miller"] or current["proof"] is not False
                    or current["regularity"] != "OPEN" or result["regularity"] != "OPEN"
                    or result["status"] != "PASS" or result["proof"] is not False):
                raise ValueError("Invalid joint ledger")
            launch([str(ledger),str(work)],work,deadline,HERE / "miller_report.py")
            info.update(job_state="COMPLETED", verdict="RESEARCH_ONLY",
                        report=str(work/"miller.html"), measurements=str(work/"miller.csv"),
                        operation="REPLAY" if cached else "RESUME" if resumed else "NEW",
                        native_core="MATERIAL_TENSOR_AND_MOVING_BAND",nhc="TENSOR_AND_EVENT_AUDIT",
                        numerical=current["groups"]["K5"]["status"],audit=str(checked),
                        registry=str(ledger / "registry.json"),summary=result,
                        engine_sha256=sha(ledger / "registry.json"))
        elif profile == "handover":
            memory = root / "handover"
            launch([str(memory), str(work / "summary.json")], work, deadline, config)
            current = json.loads((work / "summary.json").read_bytes())
            evidence = memory / "results"
            checked = work / "audit.json"
            launch([str(evidence), str(checked)], work, deadline, HERE / "handover_audit.py")
            result = json.loads(checked.read_bytes())
            if (current["schema"] != CAPABILITY["handover"] or current["proof"] is not False
                    or current["manifest"] != sha(evidence / "manifest.json")
                    or current["regularity"] != "OPEN" or result["regularity"] != "OPEN"
                    or result["reference"] != "PASS" or result["proof"] is not False):
                raise ValueError("Invalid handover audit")
            launch([str(evidence), str(work)], work, deadline, HERE / "handover_report.py")
            info.update(job_state="COMPLETED", verdict="RESEARCH_ONLY", summary=current,
                        operation="REPLAY" if current["cached"] else "RESUME" if
                        (memory / "resumed").exists() else "NEW", campaign=str(memory),
                        native_core="FOURIER_RK4", nhc="FINITE_LEDGER_AND_ALGEBRA_ONLY",
                        numerical=current["numerical"], report=str(work / "report.html"),
                        measurements=str(work / "transfers.csv"), audit=str(checked),
                        audit_sha256=sha(checked), engine_sha256=current["manifest"])
        elif profile == "simultaneous":
            memory = root / "simultaneous"
            launch(["next" if next_round else "run", str(memory), str(work / "summary.json")],
                   work, deadline, config)
            current = json.loads((work / "summary.json").read_bytes())
            objective = work / "objective.json"
            launch([current["root"], str(current["index"]), str(objective)],
                   work, deadline, HERE / "simultaneous_audit.py")
            review = json.loads(objective.read_bytes())
            if (review["status"] != "PASS" or review["result"] != current["result"]
                    or review["regularity_all_data"] != "OPEN"):
                raise ValueError("Invalid joint objective audit")
            info["objective_sha256"] = sha(objective)
            spatial = work / "spatial.json"
            launch(["run", current["root"], str(current["index"]), str(spatial)],
                   work, deadline, HERE / "simultaneous_refine.py")
            refinement = json.loads(spatial.read_bytes())
            if refinement["result"] != current["result"] or refinement["proof"] is not False:
                raise ValueError("Invalid spatial supplement")
            info.update(spatial_sha256=sha(spatial), spatial_controls=refinement["additional"])
            report = work / "izvjestaj.html"
            launch([current["root"], str(current["index"]), str(report)],
                   work, deadline, HERE / "simultaneous_report.py")
            info.update(report=str(report), report_sha256=sha(report))
            record = current["registry"]
            if (current["schema"] != CAPABILITY["simultaneous"] or record["proof_memory"] is not False
                    or record["verified_new_global_claims"] or record["regularity_all_data"] != "OPEN"
                    or current["analytic_audit"]["status"] != "PASS"):
                raise ValueError("Invalid simultaneous research scope")
            states = set(current["operations"].values())
            info.update(job_state="COMPLETED",verdict="RESEARCH_ONLY",summary=current,
                        operation="REPLAY" if states=={"cached"} else "RESUME" if "resumed" in states else "NEW",
                        campaign=current["root"],engine_sha256=current["source"],
                        nhc="TENSOR_BALANCES_AND_RATIONAL_IDENTITIES_ONLY")
        elif profile == "discovery":
            campaign = work / "campaign"
            info.update(campaign=str(campaign), nhc="UNCONFIRMED")
            launch(["discovery", str(campaign)], work, deadline)
            launch(["audit-discovery", str(campaign)], work, deadline)
            current = json.loads((campaign / "results.json").read_bytes())
            audit = work / "campaign-audit.json"
            if (source_key() != key or json.loads(audit.read_bytes())["status"] != "PASS"
                    or current["proof"] or current["verified_claims"] or current["R3"]["status"] != "UNKNOWN"
                    or current["regularity_all_data"] != "OPEN"):
                raise ValueError("Invalid discovery scope or replay")
            info.update(job_state="COMPLETED",verdict="RESEARCH_ONLY",summary=current,
                        nhc="INITIAL_RATIONAL_AND_NUMERICAL_ONLY",audit_sha256=sha(audit),
                        manifest_sha256=sha(campaign / "manifest.json"))
        else:
            # A common lock also serializes building the in-tree CNF tools.
            bindir = ENGINE / "vendor/core/bin"
            bindir.mkdir(exist_ok=True)
            with (bindir / ".lock").open("a") as lock:
                try:
                    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                except BlockingIOError:
                    raise RuntimeError("DRNAS NS is already active in this checkout") from None
                stamp = bindir / ".source"
                if not stamp.exists() or stamp.read_text() != key:
                    launch(["build"], work, deadline)
                    stamp.write_text(key)
                memory = root / ("quick-physics-first.json" if profile == "quick" else "memory-physics-first.json")
                prior_run = None
                if profile == "autonomous" and memory.is_file():
                    record = json.loads(memory.read_bytes())
                    if (record.get("engine_sha256") == key and
                            record.get("config_sha256") == info["config_sha256"]):
                        prior_run = record["run"]
                        if not re.fullmatch("[a-f0-9]{32}", prior_run):
                            raise ValueError("Invalid research run ID")
                campaign = (root / prior_run if prior_run else work) / "campaign"
                info["campaign"] = str(campaign)
                if prior_run:
                    info.update(operation="REPLAY", native_core="NOT_RUN")
                    if (campaign.resolve() != campaign or sha(campaign / "manifest.json")
                            != record["summary"]["manifest_sha256"] or
                            json.loads((campaign / "config.json").read_bytes()) != json.loads(config.read_bytes())):
                        raise ValueError("Research checkpoint mismatch")
                else:
                    info.update(native_core="UNCONFIRMED", nhc="UNCONFIRMED")
                    launch(["run", "--config", str(config), "--out", str(campaign)], work, deadline)
                info["nhc"] = "UNCONFIRMED"
                launch(["verify", str(campaign)], work, deadline)
                if source_key() != key:
                    raise ValueError("Research sources changed during execution")
                current = summary(campaign)
                if prior_run and current != record["summary"]:
                    raise ValueError("Research receipt mismatch")
                if time.monotonic() >= deadline:
                    raise TimeoutError
                receipt = dict(schema="DRNAS_NS_RESEARCH_1", run=prior_run or work.name,
                               engine_sha256=key, config_sha256=info["config_sha256"],
                               summary=current, orch25=info["orch25"], proof_memory=False,
                               regularity_all_data="OPEN", regularity_R3="UNKNOWN")
                if not prior_run:
                    write(memory, receipt)
                info.update(job_state="COMPLETED", verdict="RESEARCH_ONLY", summary=current,
                            memory=str(memory), native_core="CERTIFICATES_REPLAYED" if prior_run
                            else "FINITE_CNF_VERIFIED", nhc="POLYNOMIAL_ONLY",
                            nhc_fluid3d="REPLAYED_NUMERICAL_IDENTITIES_ONLY")
    except TimeoutError:
        info.update(job_state="TIMED_OUT", error="Shared deadline exhausted")
    except (OSError, ValueError, RuntimeError, TypeError, KeyError, AttributeError, RecursionError) as e:
        info["error"] = str(e)
    if profile in ("jojo-miller","concentration","concentration-audit","regeneration","regeneration-audit") and info["job_state"] != "COMPLETED":
        info["numerical"] = "FAIL" if info["job_state"]=="FAILED" else "REFINE"
    if profile in ("simultaneous", "handover") and info["job_state"] != "COMPLETED":
        info["numerical"] = "REFINE"
    info["elapsed_seconds"] = time.monotonic() - start
    if work is not None and work.is_dir():
        write(work / "result.json", info)
    return info
