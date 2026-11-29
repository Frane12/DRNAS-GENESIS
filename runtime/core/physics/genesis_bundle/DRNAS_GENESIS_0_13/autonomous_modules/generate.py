"""Bounded-input candidate generation. GENESIS applies process deadlines."""

import argparse
import json
from pathlib import Path

from nhc import strict_json


def candidate(engine, task):
    if engine == "matrix_inertia":
        from .auto04 import discover
        return discover(task).get("certificate")
    if engine == "matrix_congruence":
        from .math04 import generate
        result = generate(task)
        return result if result.get("status") == "CANDIDATE" else None
    if engine == "ode_lyapunov":
        from .auto05 import search
        return search(task).get("certificate")
    if engine == "ode_polynomial":
        from .auto06 import search
        return search(task).get("certificate")
    if engine == "ode_sos":
        from .auto07 import discover
        return discover(task).get("certificate")
    if task.get("kind") == "lyapunov":
        from .ar06_search import analyze
    elif task.get("kind") == "invariants":
        from .ar07_search import analyze
    elif task.get("kind") == "reduction":
        from .ar08_search import analyze
    else:
        raise ValueError("Unknown AR dynamics goal")
    return analyze(task).get("certificate")


def main(engine):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", type=Path)
    parser.add_argument("--seconds", type=float, required=True)
    parser.add_argument("--budget", type=int, required=True)
    args = parser.parse_args()
    try:
        with args.task.open("rb") as stream:
            data = stream.read(2_000_001)
        if len(data) > 2_000_000:
            raise ValueError("Task exceeds 2 MB")
        task = strict_json(data)
        if type(task) is not dict:
            raise ValueError("Expected task object")
        proof = candidate(engine, task)
    except (ArithmeticError, TypeError, ValueError, KeyError, IndexError, RecursionError):
        proof = None
    print(json.dumps(proof, allow_nan=False))
