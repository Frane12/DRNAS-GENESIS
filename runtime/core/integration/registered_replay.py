"""Source-pinned research reproductions with a separate proof status."""

import json
from pathlib import Path

from .runtime import CORE, execute, safe_path, sha


REPO = CORE.parents[1]
REGISTRY = Path(__file__).with_name("module_replays.json")


def modules():
    return json.loads(REGISTRY.read_text())


def _snapshot(source, target, expected):
    if not source.is_file() or source.is_symlink() or sha(source) != expected:
        raise ValueError("Research source missing or hash mismatch")
    if target.exists() or target.is_symlink():
        raise ValueError("Research snapshot collision")
    target.write_bytes(source.read_bytes())
    if sha(target) != expected:
        raise ValueError("Research source changed during snapshot")


def _filename(name):
    if not isinstance(name, str) or not name or Path(name).name != name or name in (".", "..") or "\\" in name:
        raise ValueError("Invalid research filename")
    return name


def _bundle(module, item, source, work, budget):
    # Only repository-registered filenames, hashes and entrypoints are allowed.
    # Fresh scratch; no retained output or caller-supplied source is evidence.
    scratch = work / "source"
    scratch.mkdir(exist_ok=False)
    hashes = {source.name: item["sha256"]}
    _snapshot(source, scratch / source.name, item["sha256"])
    for name, expected in item["dependencies"].items():
        budget.left()
        name = _filename(name)
        if name in hashes:
            raise ValueError("Duplicate research dependency")
        path = safe_path(REPO, str(source.parent.relative_to(REPO) / name))
        _snapshot(path, scratch / name, expected)
        hashes[name] = expected
    products = [_filename(name) for name in item["products"]]
    steps = [_filename(name) for name in item["entrypoints"]]
    if not steps or len(set(products)) != len(products) or not products:
        raise ValueError("Invalid research execution plan")
    if any(name not in hashes or not name.endswith(".py") for name in steps):
        raise ValueError("Unregistered research entrypoint")
    if any(name in hashes or (scratch / name).exists() for name in products):
        raise ValueError("Product collides with registered input")
    # -I excludes ambient PYTHONPATH. Add only the pinned scratch directory.
    bootstrap = "import pathlib,runpy,sys;p=pathlib.Path(sys.argv[1]);sys.path.insert(0,str(p.parent));sys.argv=[str(p)];runpy.run_path(str(p),run_name='__main__')"
    stages = []
    for i, name in enumerate(steps):
        budget.left()
        stdout = work / f"research_stdout_{i:02}.txt"
        stage = execute(["@python", "-I", "-c", bootstrap, str(scratch / name)], scratch, budget, work / f"research_stderr_{i:02}.log", stdout=stdout)
        stages.append({**stage, "entrypoint": name, "output_sha256": sha(stdout), "output_file": stdout.name})
        if stage["returncode"] != 0:
            break
    state = "COMPLETED" if len(stages) == len(steps) and all(s["returncode"] == 0 for s in stages) else "STAGE_FAILED"
    outputs = []
    if state == "COMPLETED":
        for name in products:
            p = scratch / name
            if not p.is_file() or p.is_symlink():
                state = "MISSING_PRODUCT"
                break
            outputs.append({"path": str(p.relative_to(work)), "sha256": sha(p), "bytes": p.stat().st_size})
        for name, expected in hashes.items():
            if sha(scratch / name) != expected:
                raise ValueError("Research input mutated during execution")
    return {
        "status": "UNKNOWN", "reason": "RESEARCH_OUTPUT_NOT_CERTIFIED",
        "research_state": state, "verified_claims": [], "physical_validation": False,
        "memory": {"write": "NOT_STORED"},
        "research_replay": {"module": module, "scope": item["scope"],
                            "source_sha256": item["sha256"], "input_hashes": hashes,
                            "returncode": stages[-1]["returncode"], "stages": stages,
                            "products": outputs},
    }


def run(module, work, budget):
    item = modules()[module]
    source = safe_path(REPO, item["file"])
    if "dependencies" in item:
        return _bundle(module, item, source, work, budget)
    # Legacy single-file modules retain their original execution route.
    copied = work / source.name
    _snapshot(source, copied, item["sha256"])
    stdout = work / "research_stdout.txt"
    stage = execute(["@python", "-I", str(copied)], work, budget, work / "research_stderr.log", stdout=stdout)
    return {
        "status": "UNKNOWN",
        "reason": "RESEARCH_OUTPUT_NOT_CERTIFIED",
        "research_state": "COMPLETED" if stage["returncode"] == 0 else "STAGE_FAILED",
        "verified_claims": [],
        "physical_validation": False,
        "memory": {"write": "NOT_STORED"},
        "research_replay": {
            "module": module, "scope": item["scope"], "source_sha256": item["sha256"],
            "output_sha256": sha(stdout), "output_file": stdout.name,
            "returncode": stage["returncode"],
        },
    }
