"""Select bounded, evidence-audited strategies for the submitted problem."""

import hashlib
import re


CNF_HEADER = re.compile(r"^p[ \t]+cnf[ \t]+(\d{1,10})[ \t]+(\d{1,10})(?=[ \t\r\n]|$)", re.MULTILINE)


def cnf_size(task):
    if task["kind"] != "core":
        return None
    match = CNF_HEADER.search(task.get("source_text", ""))
    return tuple(map(int, match.groups())) if match else None


def strategies(problem):
    kind = problem["kind"]
    dimensions = cnf_size(problem)
    if dimensions and "mode" not in problem:
        variables, clauses = dimensions
        if 0 < variables <= 10000 and 0 < clauses <= 20000:
            modes = ("default", "rup-hall", "regional5", "freedom")
            weights = (4, 3, 2, 1)
        else:
            modes = ("regional5", "default", "freedom")
            weights = (4, 4, 2)
        return [(mode, problem if mode == "default" else dict(problem, mode=mode), weight)
                for mode, weight in zip(modes, weights)]
    if kind == "navier_stokes" and "method" not in problem and problem.get("max_order", 3) == 3:
        baseline = dict(problem, max_order=2) if "max_order" in problem else problem
        return [("ns_periodic", baseline, 1)] + [
            (method, dict(problem, max_order=3, method=method), weight)
            for method, weight in (("vector_abel", 2), ("time_ordered", 2), ("local_bootstrap", 3), ("shear_switch", 5))
        ]
    if kind == "math" and problem.get("task", {}).get("op") == "ode_stability":
        task = problem["task"]
        n = task.get("n")
        if type(n) is int and 2 <= n <= 3 and set(task) == {"op", "n", "field"}:
            fallback = {"kind": "genesis", "engine": "ar_dynamics", "task": {
                "kind": "lyapunov", "variables": ["x", "y", "z"][:n], "field": task["field"],
            }}
            plan = [("ode_lyapunov", problem, 2), ("ar_dynamics", fallback, 2)]
            if n == 2:
                plan.append(("ode_polynomial", {"kind": "math", "task": {"op": "ode_polynomial", "field": task["field"]}}, 2))
            plan.append(("ode_sos", {"kind": "math", "task": {"op": "ode_sos", "vars": ["x", "y", "z"][:n],
                                                               "field": task["field"]}}, 4))
            if problem.get("memory_only"):
                plan = [(label, dict(candidate, memory_only=True), weight) for label, candidate, weight in plan]
            return plan
    label = problem.get("engine", problem.get("module", problem.get("method", problem.get("mode", kind))))
    return [(label, problem, 1)]


def run(controller, task, work, budget):
    if task.get("continue_search"):
        from .ns_continuation import run as continue_ns
        return continue_ns(controller, task, work, budget)
    problem = task["problem"]
    plan = strategies(problem)
    limit = task.get("per_attempt_seconds", 600)
    attempts = []
    receipt = None
    proof_index = None
    best_receipt = None
    auxiliary = []
    target = task.get("target_claim")
    for index, (strategy, candidate, weight) in enumerate(plan):
        try:
            left = budget.left()
        except TimeoutError:
            break
        share = left * weight / sum(entry[2] for entry in plan[index:])
        cap = min(limit, share)
        child = work / f"attempt_{index + 1:02d}"
        receipt = controller.run(candidate, budget.child(cap), child)
        attempts.append({
            "strategy": strategy, "request_sha256": receipt["request_sha256"],
            "status": receipt["status"], "reason": receipt.get("reason"),
            "research_state": receipt.get("research_state"), "budget_s": cap,
            "elapsed_s": receipt["elapsed_s"], "directory": child.name,
        })
        if receipt["status"] == "PASS" and receipt.get("verified_claims"):
            matched = target is None or any(claim["claim"] == target for claim in receipt["verified_claims"])
            if matched:
                proof_index, best_receipt = index, receipt
                break
            auxiliary.append({"attempt": index, "claims": receipt["verified_claims"]})

    if len(plan) == 1 and receipt is not None and target is None:
        result = dict(receipt)
    elif best_receipt is not None:
        result = dict(best_receipt)
    else:
        result = {"status": "UNKNOWN", "verified_claims": [],
                  "reason": "GLOBAL_TIMEOUT" if len(attempts) < len(plan) else "NO_SCOPED_PROOF"}
    if target is not None and best_receipt is None and len(attempts) == len(plan):
        result["reason"] = "TARGET_NOT_VERIFIED" if auxiliary or receipt["status"] != "UNKNOWN" else receipt.get("reason", "NO_SCOPED_PROOF")
    result["autonomy"] = {
        "auxiliary_results": auxiliary,
        "attempts": attempts,
        "selected_attempt": proof_index,
        "unrun_strategies": [item[0] for item in plan[len(attempts):]],
    }
    dimensions = cnf_size(problem)
    if dimensions and proof_index is None and not auxiliary and not problem.get("memory_only"):
        variables, clauses = dimensions
        result["autonomy"]["open_structural_case"] = {
            "source_sha256": hashlib.sha256(problem["source_text"].encode()).hexdigest(),
            "family": "DIMACS_CNF", "variables": variables, "clauses": clauses,
            "reason": result.get("reason"),
        }
    return result
