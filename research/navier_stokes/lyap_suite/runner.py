"""LYAP01–06 reproducible research replay."""
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time
from tempfile import TemporaryDirectory
from uuid import uuid4

ROOT = Path(__file__).resolve().parent
REGISTRY = json.loads((ROOT / "registry.json").read_text())
EXPECTED_FILES = {"LYAP01":"lyap01_ns_test.py", "LYAP02":"lyap02_ns_test.py",
                  "LYAP03":"lyap03_geometry.py", "LYAP04":"lyap04_pressure.py",
                  "LYAP05":"lyap05_nonlocal.py", "LYAP06":"lyap06.py"}

def validate_registry():
    if type(REGISTRY) is not dict or set(REGISTRY) != set(EXPECTED_FILES):
        raise ValueError("Incomplete or unexpected LYAP registry")
    for name, filename in EXPECTED_FILES.items():
        item = REGISTRY[name]
        if (type(item) is not dict or set(item) != {"file","sha256","scope"}
                or item["file"] != filename or type(item["scope"]) is not str
                or not item["scope"].strip() or type(item["sha256"]) is not str
                or len(item["sha256"]) != 64
                or any(c not in "0123456789abcdef" for c in item["sha256"])):
            raise ValueError("Invalid LYAP registry entry: " + name)
def run(selection, out, seconds=60):
    validate_registry()
    if selection not in ("all", *EXPECTED_FILES):
        raise ValueError("Unknown LYAP module")
    if not math.isfinite(seconds) or not 0 < seconds <= 600:
        raise ValueError("seconds must be in (0,600]")
    work = Path(out).resolve() / ("lyap-" + uuid4().hex)
    work.mkdir(parents=True, exist_ok=False)
    deadline = time.monotonic() + seconds
    rows = []
    for name in EXPECTED_FILES if selection == "all" else (selection,):
        item = REGISTRY[name]
        row = {"module":name,"scope":item["scope"]}
        rows.append(row)
        try:
            folder = "lyap06" if name == "LYAP06" else "sources"
            source = (ROOT / folder / item["file"]).read_bytes()
        except OSError as error:
            row.update(status="SOURCE_UNAVAILABLE", error=type(error).__name__)
            continue
        digest = hashlib.sha256(source).hexdigest()
        row["source_sha256"] = digest
        if digest != item["sha256"]:
            row["status"] = "SOURCE_MISMATCH"
            continue
        left = deadline - time.monotonic()
        if left <= 0:
            row["status"] = "NOT_RUN_DEADLINE"
            continue
        start = time.monotonic()
        with TemporaryDirectory() as tmp:
            script = Path(tmp) / item["file"]
            script.write_bytes(source)
            env = dict(os.environ)
            env.pop("PYTHONOPTIMIZE", None)
            env.pop("PYTHONPATH", None)
            try:
                p = subprocess.run([sys.executable,"-I",str(script)],cwd=tmp,
                    env=env,capture_output=True,timeout=left)
                log = p.stdout + b"\n--- stderr ---\n" + p.stderr
                row.update(status="CHECKS_PASSED" if p.returncode == 0 else "FAILED",
                           returncode=p.returncode)
            except subprocess.TimeoutExpired as e:
                log = (e.stdout or b"") + b"\n--- stderr ---\n" + (e.stderr or b"")
                row["status"] = "TIMEOUT"
        logpath = work / (name+".log")
        logpath.write_bytes(log)
        row.update(elapsed_s=time.monotonic()-start, log=str(logpath),
                   log_sha256=hashlib.sha256(log).hexdigest())
    ok = bool(rows) and all(r["status"]=="CHECKS_PASSED" for r in rows)
    result = {"job_state":"COMPLETED" if ok else "FAILED",
              "verdict":"RESEARCH_ONLY" if ok else "UNKNOWN","claims":[],
              "physical_validation":False,"memory":{"write":"NOT_STORED"},
              "nhc":{"state":"NO_REGISTERED_LYAP_CERTIFICATE_VERIFIER"},
              "nemesis":{"state":"PROTOTYPE_CHECKS_ONLY"},
              "global_regularity":"UNKNOWN","results":rows}
    (work/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    return result
