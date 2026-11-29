"""Source-pinned research reproductions with a separate proof status."""

import json
from pathlib import Path

from .runtime import CORE, execute, safe_path, sha


REPO = CORE.parents[1]
REGISTRY = Path(__file__).with_name("module_replays.json")


def modules():
    return json.loads(REGISTRY.read_text())


def run(module, work, budget):
    item = modules()[module]
    source = safe_path(REPO, item["file"])
    if not source.is_file() or sha(source) != item["sha256"]:
        raise ValueError("Research source missing or hash mismatch")
    # Frozen source, scratch outputs and an externally enforced shared deadline.
    copied = work / source.name
    copied.write_bytes(source.read_bytes())
    if sha(copied) != item["sha256"]:
        raise ValueError("Research source changed during snapshot")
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
