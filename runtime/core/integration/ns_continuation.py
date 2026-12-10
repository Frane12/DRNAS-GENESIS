"""Resume the registered periodic NS proof methods on the same initial datum."""

from .autonomy import strategies
from .ns_checkpoint import save, worker
from .ns_fourier import parse
from .runtime import digest
from .tasks import NS_METHODS
from nhc import strict_json


def run(controller, task, work, budget):
    problem = task["problem"]
    parse(problem)
    plan = {name: candidate for name, candidate, _ in strategies(problem)}
    if "method" not in problem and problem.get("max_order", 3) == 3:
        for method in NS_METHODS:
            plan.setdefault(method, dict(problem, method=method, max_order=3))
    # Memory-only misses are specific to the current contents of the proof database.
    if problem.get("memory_only"):
        raise ValueError("Persistent search requires an executable periodic NS task.")
    target = task.get("target_claim")
    # Keep compatible periodic checkpoints created by the original 0.41.19 search.
    identity = {"version": "0.41.19", "problem": problem, "target": target}
    attempts = []

    def result(reason, pending, receipt=None):
        output = dict(receipt) if receipt else {"status": "UNKNOWN", "reason": reason, "verified_claims": []}
        output["autonomy"] = {"attempts": attempts, "remaining_methods": pending,
                              "checkpoint": str(checkpoint) if checkpoint else None,
                              "continuation": reason}
        return output

    with worker(controller.out, identity, "ns_periodic_search") as checkpoint:
        if checkpoint is None:
            return result("ANOTHER_WORKER", list(plan))
        state = strict_json(checkpoint.read_bytes()) if checkpoint.exists() else {
            "tried": {}, "finished": [], "winner": None}
        pending = [m for m in plan if m not in state["finished"]]
        # Interrupted methods get another turn after methods with fewer attempts.
        pending.sort(key=lambda m: (m != state["winner"], state["tried"].get(m, 0)))
        save(checkpoint, state)
        for method in pending.copy():
            try:
                previous = state["tried"].get(method, 0)
                default_cap = min(600, 30 * 2 ** min(previous, 5))
                trial = budget.child(min(task.get("per_attempt_seconds", default_cap), budget.left()))
            except TimeoutError:
                return result("GLOBAL_TIMEOUT", pending)
            # Commit selection first so even an external kill advances the rotation.
            state["tried"][method] = state["tried"].get(method, 0) + 1
            save(checkpoint, state)
            receipt = controller.run(plan[method], trial, work / ("trial_" + method))
            claims = [c["claim"] for c in receipt.get("verified_claims", [])]
            attempts.append({"strategy": method, "request_sha256": digest(plan[method]),
                             "reason": receipt.get("reason"), "claims": claims})
            if receipt["status"] == "PASS" and claims and (target is None or target in claims):
                state["winner"] = method
                save(checkpoint, state)
                return result("TARGET_VERIFIED", [], receipt)
            diagnostics = receipt.get("navier_stokes", {})
            limit = diagnostics.get("search_limited")
            for attempt in diagnostics.get("attempts", []):
                if attempt.get("status") in {"DEADLINE", "FOURIER_WORK_LIMIT"}:
                    limit = attempt["status"]
            complete_search = receipt.get("reason") == "NO_SUFFICIENT_BOUND" and limit is None
            if complete_search or limit == "FOURIER_WORK_LIMIT" or (receipt["status"] == "PASS" and claims):
                state["finished"].append(method)
                pending.remove(method)
            save(checkpoint, state)
        return result("RETRY_PENDING" if pending else "REGISTERED_METHODS_EXHAUSTED", pending)
