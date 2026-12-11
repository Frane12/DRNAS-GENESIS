"""Adaptive critical residual propagation with independently audited checkpoints."""
from fractions import Fraction as Q
from .ns_residual_contract import validate, integral, MAX_STEPS, VERSION
from .ns_residual_audit import audit
from .ns_checkpoint import save, worker
from .runtime import digest
from nhc import strict_json

GRID = 10**18
DELTAS = (Q(1,4), Q(1,10), Q(1,100))
FRACTIONS = (Q(1,16), Q(1,8), Q(1,4), Q(1,2), Q(3,4), Q(7,8))


def upward(x):
    return Q(-(-x.numerator*GRID//x.denominator), GRID)


def exponential_upper(a):
    term = total = Q(1)
    for k in range(1,25):
        term *= a/k; total += term
    return upward(total + term*a/25/(1-a/26))


def attempt(nu, x, seg, lo, hi, budget):
    m2 = integral(seg, "m2", lo, hi); forcing = integral(seg, "f", lo, hi)
    # Prefer a larger retained viscous reserve; optimize the barrier within it.
    for delta in DELTAS:
        budget.left()
        ceiling = (1-delta)*nu
        if x >= ceiling:
            continue
        choices = []
        for fraction in FRACTIONS:
            barrier = x + fraction*(ceiling-x)
            a = m2/(ceiling-barrier)
            if a > 1:
                continue
            exponential = exponential_upper(a)
            upper = upward(exponential*(x+forcing))
            if upper < barrier:
                choices.append((upper, barrier, exponential))
        if choices:
            upper, barrier, exponential = min(choices)
            return {"lo": str(lo), "hi": str(hi), "delta": str(delta), "barrier": str(barrier),
                    "exp_upper": str(exponential), "error_upper": str(upper)}
    return None


def run(controller, task, work, budget):
    nu, initial = validate(task)
    certificate = {"version": VERSION, "task_sha256": digest(task), "rows": []}
    reason = "PENDING"; attempts = 0; reused = 0; rejected_cache = False
    checked = None
    with worker(controller.out, task, "ns_residual") as checkpoint:
        if checkpoint is None:
            return {"status": "UNKNOWN", "reason": "ANOTHER_WORKER", "verified_claims": [],
                    "physical_validation": False, "ns_residual": {"outcome": "IN_PROGRESS", "continuum_R3": "UNKNOWN"}}
        try:
            if checkpoint.exists():
                try:
                    if checkpoint.stat().st_size > 4_000_000:
                        raise ValueError("Checkpoint too large")
                    cached = strict_json(checkpoint.read_bytes())
                    checked = audit(task, cached["certificate"], budget)
                    certificate = cached["certificate"]; reused = len(certificate["rows"])
                except (ValueError, KeyError, TypeError, ZeroDivisionError):
                    rejected_cache = True
                    checked = None
            if checked is None:
                checked = audit(task, certificate, budget)
            index, lo, x = checked["segment"], Q(checked["theta"]), Q(checked["error_upper"])
            while index < len(task["segments"]) and len(certificate["rows"]) < MAX_STEPS:
                budget.left()
                seg = task["segments"][index]
                start = x + (Q(seg["jump"]) if lo == 0 else 0)
                width = Q(1)
                while width > 1-lo:
                    width /= 2
                found = None
                for _ in range(task["max_halvings"]+1):
                    budget.left(); attempts += 1
                    found = attempt(nu, start, seg, lo, lo+width, budget)
                    if found is not None:
                        break
                    width /= 2
                    if width < Q(1, 2**task["max_halvings"]):
                        break
                if found is None:
                    reason = "BOUND_INSUFFICIENT"
                    break
                found["segment"] = index
                certificate["rows"].append(found)
                # Store untrusted progress; replay is mandatory before every reported bound.
                save(checkpoint, {"certificate": certificate})
                x = Q(found["error_upper"]); lo = Q(found["hi"])
                if lo == 1:
                    index += 1; lo = Q(0)
            else:
                reason = "CONDITIONAL_ENVELOPE" if index == len(task["segments"]) else "STEP_LIMIT"
            checked = audit(task, certificate, budget)
        except TimeoutError:
            # A partially generated chain is retained, but no unaudited endpoint is published.
            reason = "GLOBAL_TIMEOUT"
            checked = {"outcome": "PENDING", "continuum_R3": "UNKNOWN"}
        if reason == "GLOBAL_TIMEOUT":
            checked["outcome"] = "PENDING"
        elif reason != "CONDITIONAL_ENVELOPE":
            checked["outcome"] = reason
        checked.update(attempts_this_call=attempts, reused_steps=reused,
                       rejected_checkpoint=rejected_cache, accepted_steps=len(certificate["rows"]),
                       checkpoint=str(checkpoint), source=task["source"],
                       next_action=("EXTEND_OR_SHARPEN_FULL_RESIDUAL" if reason == "BOUND_INSUFFICIENT" else
                                    "INDEPENDENT_PDE_PREMISE_AUDIT" if reason == "CONDITIONAL_ENVELOPE" else "RESUME"),
                       scope="Conditional scalar implication from full norm enclosures. No PDE admission or arbitrary-data theorem.")
        save(work / "residual_certificate.json", certificate)
        save(work / "residual_audit.json", checked)
    return {"status": "UNKNOWN" if reason == "GLOBAL_TIMEOUT" else "COMPLETED", "reason": reason,
            "verified_claims": [], "physical_validation": False, "memory": {"write": "NOT_STORED"}, "ns_residual": checked}
