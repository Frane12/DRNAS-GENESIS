"""Refine a homogeneous NS balance implication using checked countermodels."""
from fractions import Fraction

from .ns_checkpoint import save, worker
from .runtime import digest
from nhc import assess, digest as nhc_digest, strict_json
from physics_structure import digest as rows_digest
from structure_domain import task as parse_rows


KIND = "ns_lemma"
SCOPE = "Rational homogeneous balances supplied with this task. PDE premises require a separate proof."


def problem(task):
    if set(task) != {"kind", "premises", "conclusion"} or task["kind"] != KIND:
        raise ValueError("ns_lemma requires premises and conclusion.")
    premises = task["premises"]
    if not isinstance(premises, list) or not 1 <= len(premises) <= 127:
        raise ValueError("Supply 1..127 homogeneous premises.")
    try:
        rows, _, names = parse_rows({"rows": [*premises, task["conclusion"]]})
    except ZeroDivisionError as error:
        raise ValueError("A denominator must be nonzero.") from error
    if any(Fraction(row["b"]) != 0 for row in rows) or rows[-1]["sense"] != "<=":
        raise ValueError("Use homogeneous premises and a homogeneous <= conclusion.")
    conclusion = rows.pop()["a"]
    if not conclusion:
        raise ValueError("The conclusion must have a nonzero coefficient.")
    # Homogeneity makes c.x > 0 equivalent, up to positive scaling, to c.x >= 1.
    denial = {"a": {k: str(-Fraction(v)) for k, v in conclusion.items()}, "sense": "<=", "b": "-1"}
    parse_rows({"rows": [*rows, denial]})
    return rows, denial, names


def query(rows, denial, active):
    return {"mode": "contradiction", "rows": [*(rows[i] for i in active), denial]}


def violated(row, point):
    lhs = sum(Fraction(a) * Fraction(point[k]) for k, a in row["a"].items())
    return lhs != 0 if row["sense"] == "=" else lhs > 0


def full_certificate(cert, full, active, names):
    status = cert["status"]
    result = {"status": status, "task_sha256": nhc_digest(full)}
    if status == "AFFINE_FEASIBLE_MODEL":
        result["point"] = {name: cert["point"].get(name, "0") for name in names}
    elif status == "AFFINE_INCONSISTENT":
        weights = ["0"] * len(full["rows"])
        for i, weight in zip(active, cert["weights"][:-1], strict=True):
            weights[i] = weight
        weights[-1] = cert["weights"][-1]
        result.update(weights=weights, source_sha256=rows_digest(full["rows"]))
    else:
        raise ValueError("Unsupported structure certificate.")
    return result


def run(controller, task, work, budget):
    rows, denial, names = problem(task)
    all_rows = list(range(len(rows)))
    full = query(rows, denial, all_rows)
    initial = {"version": 1, "task_sha256": digest(task), "active": [], "steps": [], "candidate": None}

    def report(outcome, state, audit=None, reason=None):
        data = {"outcome": outcome, "scope": SCOPE, "task_sha256": digest(task),
                "iterations": len(state["steps"]), "checkpoint": str(checkpoint) if checkpoint else None,
                "active_premises": state["active"], "continuum_R3": "UNKNOWN"}
        if audit:
            data["checked_claim"] = audit
        return {"status": "COMPLETED" if audit else "UNKNOWN", "reason": reason or outcome,
                "verified_claims": [], "ns_lemma": data, "physical_validation": False}

    with worker(controller.out, task, "ns_lemmas") as checkpoint:
        if checkpoint is None:
            return report("IN_PROGRESS", initial, reason="ANOTHER_WORKER")
        state = strict_json(checkpoint.read_bytes()) if checkpoint.exists() else initial
        active = state["active"]
        if (state["version"] != 1 or state["task_sha256"] != digest(task)
                or not isinstance(active, list) or any(type(i) is not int or i not in all_rows for i in active)
                or len(active) != len(set(active)) or not isinstance(state["steps"], list)):
            raise ValueError("Invalid NS continuation checkpoint.")
        if not checkpoint.exists():
            save(checkpoint, state)
        from_checkpoint = state["candidate"] is not None
        try:
            while True:
                if state["candidate"] is not None:
                    # Always audit the lifted proof or model against ALL original premises.
                    checked = assess("structure", full, [state["candidate"]], budget.left())
                    if checked["status"] == "PASS":
                        claim = checked["verified_claims"][0]
                        outcome = {"AFFINE_INCONSISTENT": "IMPLICATION_PROVED",
                                   "AFFINE_FEASIBLE_MODEL": "IMPLICATION_REFUTED"}[claim["claim"]]
                        return report(outcome, state, claim)
                    if checked.get("incomplete_checks"):
                        return report("PENDING", state, reason="AUDIT_INCOMPLETE")
                    # An invalid cached candidate is never proof. Rebuild from source.
                    state["candidate"] = None
                    save(checkpoint, state)
                    if not from_checkpoint:
                        return report("PENDING", state, reason="ORIGINAL_INPUT_AUDIT_REJECTED")
                    from_checkpoint = False

                current = query(rows, denial, active)
                child = controller.run({"kind": "genesis", "engine": "structure", "task": current},
                                       budget, work / ("trial_" + str(len(state["steps"]) + 1)))
                claims = child.get("verified_claims", [])
                if child["status"] != "PASS" or not claims:
                    if child.get("reason") in {"ERROR", "GLOBAL_TIMEOUT"} or len(active) == len(all_rows):
                        return report("PENDING", state, reason=child.get("reason") or "NO_CERTIFICATE")
                    # A generator can miss both a witness and a proof. Try the full system.
                    state["steps"].append({"active": active.copy(), "reason": child.get("reason"),
                                           "request_sha256": child["request_sha256"]})
                    active[:] = all_rows
                    save(checkpoint, state)
                    continue

                cert = claims[0]["certificate"]
                lifted = full_certificate(cert, full, active, names)
                step = {"active": active.copy(), "certificate": cert, "request_sha256": child["request_sha256"]}
                if cert["status"] == "AFFINE_FEASIBLE_MODEL":
                    missing = next((i for i in all_rows if i not in active and violated(rows[i], lifted["point"])), None)
                    if missing is not None:
                        step["added_premise"] = missing
                        active.append(missing)
                    else:
                        state["candidate"] = lifted
                else:
                    state["candidate"] = lifted
                state["steps"].append(step)
                save(checkpoint, state)
        except TimeoutError:
            return report("PENDING", state, reason="GLOBAL_TIMEOUT")
