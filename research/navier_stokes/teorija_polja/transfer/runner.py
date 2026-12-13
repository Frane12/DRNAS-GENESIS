"""DRNAS research-only replay of fixed transfer studies and bounded forecasts."""
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import time
from uuid import uuid4
import zipfile


HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "evidence" / "FIELD-TRANSFER01"
MANIFEST_SHA256 = "09eb7e6ae2153a39f475997559f62c3c8691e5fd2e89b2b459e796e8a175147b"
MODULES = ("phase", "density", "turn", "symmetry", "shear")
REPLAY = ("all", *MODULES)
CAPABILITY = {
    "command": "--fluid-transfer", "modules": list(REPLAY),
    "forecast": "--fluid-forecast", "families": ["density", "shear"],
    "verdict": "RESEARCH_ONLY", "proof_memory": False,
}


def verified(data, expected):
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError("FIELD-TRANSFER01 SHA-256 mismatch")
    return data


def prepare(module, directory):
    # Hash the bytes used for extraction, not a second read of the path.
    meta = module["archive"]
    raw = verified((DATA / meta["file"]).read_bytes(), meta["sha256"])
    pdf = module["pdf"]
    verified((DATA / pdf["file"]).read_bytes(), pdf["sha256"])
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        if len(z.infolist()) != meta["members"]:
            raise ValueError("Unexpected archive member count")
        for entry in z.infolist():
            dst = (directory / entry.filename).resolve()
            if not dst.is_relative_to(directory) or entry.is_dir():
                raise ValueError("Invalid archive path")
            dst.parent.mkdir(parents=True, exist_ok=True)
            with dst.open("xb") as target:
                target.write(z.read(entry))


def distinct(pairs):
    values = dict(pairs)
    if len(values) != len(pairs):
        raise ValueError("Duplicate JSON key")
    return values


def read_request(path):
    with path.open("rb") as stream:
        raw = stream.read(4097)
    if len(raw) > 4096:
        raise ValueError("Forecast input exceeds 4096 bytes")
    task = json.loads(raw.decode("utf-8"), object_pairs_hook=distinct)
    if not isinstance(task, dict) or task.get("family") not in ("density", "shear"):
        raise ValueError("Expected density or shear family")
    family = task["family"]
    keys = {"C", "time"} if family == "density" else {"mode", "angle_deg", "sigma"}
    if set(task) != keys | {"family", "epsilon"}:
        raise ValueError("Unexpected or missing forecast parameter")
    for k in keys | {"epsilon"}:
        value = task[k]
        if type(value) not in (int, float) or not -360 <= value <= 360:
            raise ValueError("Invalid number for " + k)
    if family == "density":
        if (not -3 <= task["C"] <= 3 or not 0 <= task["time"] <= .08
                or task["epsilon"] not in (.15, 1, 2)):
            raise ValueError("Expected |C| <= 3, 0 <= time <= 0.08, epsilon in {0.15,1,2}")
    elif (type(task["mode"]) is not int or task["mode"] not in (1, 3)
          or type(task["sigma"]) is not int or task["sigma"] not in (-1, 1)
          or not 0 <= task["epsilon"] <= .30):
        raise ValueError("Expected mode 1 or 3, sigma +/-1, 0 <= epsilon <= 0.30")
    return task


def run(selection, forecast, out, seconds):
    info = dict(job_state="REJECTED", verdict="NOT_RUN", claims=[], proof_memory=False,
                regularity_R3="UNKNOWN", native_core="NOT_RUN", nhc="NOT_RUN", results=[])
    try:
        if not math.isfinite(seconds) or not 0 < seconds <= 600:
            raise ValueError("seconds must be in (0,600]")
        if (selection is None) == (forecast is None):
            raise ValueError("Specify exactly one fluid operation")
        start = time.monotonic()
        task = read_request(forecast) if forecast is not None else None
        if task:
            selection = task["family"]
        if selection not in REPLAY:
            raise ValueError("Unknown study")
        registry = json.loads(verified((DATA / "manifest.json").read_bytes(), MANIFEST_SHA256))
        names = MODULES if selection == "all" else (selection,)
        work = Path(out).resolve() / ("transfer-" + uuid4().hex)
        work.mkdir(parents=True, exist_ok=False)
        info.update(job_state="FAILED", directory=str(work), scope=registry["scope"],
                    manifest_sha256=MANIFEST_SHA256, operation="forecast" if task else "replay")
        if task:
            info["parameters"] = task
        for name in names:
            module = registry["modules"][name]
            row = dict(module=name, status="FAILED", archive_sha256=module["archive"]["sha256"])
            info["results"].append(row)
            with tempfile.TemporaryDirectory() as tmp:
                folder = Path(tmp).resolve()
                prepare(module, folder)
                # Isolated Python enables assertions even if the caller set PYTHONOPTIMIZE.
                # Only the integrity-checked study is added to the isolated import path.
                cmd = [sys.executable, "-I", "-B"]
                if task:
                    cmd += [str(HERE / "forecast.py")]
                else:
                    cmd += ["-c", "import runpy,sys,os; sys.path.insert(0, os.getcwd()); "
                            "runpy.run_path(sys.argv[1], run_name='__main__')", module["entrypoint"]]
                left = seconds - (time.monotonic() - start)
                if left <= 0:
                    raise subprocess.TimeoutExpired(cmd, seconds)
                p = subprocess.run(cmd, input=json.dumps(task).encode(), cwd=folder,
                                   timeout=left, capture_output=True)
                log = work / (name + ".log")
                log.write_bytes(p.stdout + b"\n--- stderr ---\n" + p.stderr)
                row["log"] = log.name
                if p.returncode:
                    raise RuntimeError(f"{name} exited with code {p.returncode}. See {log}")
                if task:
                    output = json.loads(p.stdout)
                    row["forecast"] = output["summary"]
                    (work / "forecast.json").write_bytes(p.stdout)
                    row["status"] = "FORECAST_COMPUTED"
                else:
                    row.update(status="CHECKS_PASSED", scope=module["scope"], limits=module["limits"])
        info.update(job_state="COMPLETED", verdict="RESEARCH_ONLY")
    except subprocess.TimeoutExpired:
        info.update(job_state="TIMED_OUT", error="Shared deadline exhausted")
        info["results"][-1]["status"] = "TIMED_OUT"
    except (ValueError, KeyError, OSError, RuntimeError, RecursionError, zipfile.BadZipFile) as exc:
        info["error"] = str(exc)
    if "directory" in info:
        info["elapsed_seconds"] = time.monotonic() - start
        try:
            (work / "result.json").write_text(json.dumps(info, ensure_ascii=False, indent=2,
                                                        allow_nan=False) + "\n", encoding="utf-8")
        except OSError as exc:
            info.update(job_state="FAILED", verdict="NOT_RUN", error=str(exc))
    return info
