"""Bounded CORE worker for the NS reconstruction and NHC proof gate."""

import argparse
import json
from pathlib import Path
import sys

from .ns_fourier import parse
from .ns_reconstruction import search
from .runtime import Budget, GENESIS

sys.path.insert(0, str(GENESIS))
from nhc import assess, digest, strict_json, unknown
from memory_firewall import MemoryFirewall


ENGINE = "navier_stokes"


def run(task, seconds, memory=None):
    budget = Budget(seconds)
    parse(task)
    firewall = MemoryFirewall(memory) if memory else None
    memory_only = task.get("memory_only", False)
    # Cache proof keys bind physical input and search order, not execution policy.
    claim_task = {k: v for k, v in task.items() if k != "memory_only"}
    if firewall:
        hit = firewall.replay(ENGINE, claim_task, budget.left() * (0.9 if memory_only else 0.15))
        if hit["status"] == "PASS" or memory_only:
            return dict(hit, memory={"source": "REPLAY", "write": "NOT_NEEDED"})
    elif memory_only:
        return unknown(ENGINE, claim_task, "PROOF_MEMORY_NOT_CONFIGURED")

    search_budget = Budget(budget.left() * 0.65)
    certificate, report = search(claim_task, digest(claim_task), search_budget.left)
    prefix = report.get("finite_prefix")
    if prefix is not None:
        from . import ns_signed_prefix
        try:
            verified = ns_signed_prefix.replay(claim_task, prefix, budget.child(budget.left() * 0.8).left)
            report["finite_prefix_replay"] = "VERIFIED" if verified else "REJECTED"
        except TimeoutError:
            report["finite_prefix_replay"] = "DEADLINE"
        if report["finite_prefix_replay"] != "VERIFIED":
            del report["finite_prefix"]
    seconds_left = budget.left()
    if certificate is None:
        receipt = unknown(ENGINE, claim_task, "SEARCH_BUDGET_EXHAUSTED" if "search_limited" in report else "NO_SUFFICIENT_BOUND")
    else:
        receipt = assess(ENGINE, claim_task, [certificate], seconds_left * (0.75 if firewall else 0.97))
    receipt["navier_stokes"] = report
    if firewall and receipt["status"] == "PASS":
        try:
            write = firewall.remember(ENGINE, claim_task, receipt, budget.left() * 0.9)["status"] == "PASS"
        except TimeoutError:
            write = False
        receipt["memory"] = {"source": "FRESH", "write": "VERIFIED" if write else "NOT_STORED"}
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", type=Path)
    parser.add_argument("--seconds", type=float, required=True)
    parser.add_argument("--memory", type=Path)
    args = parser.parse_args()
    task = strict_json(args.task.read_bytes())
    try:
        result = run(task, args.seconds, args.memory)
    except TimeoutError:
        result = unknown(ENGINE, task, "GLOBAL_TIMEOUT")
    print(json.dumps(result, allow_nan=False))


if __name__ == "__main__":
    main()
