"""Schedule scoped balance implications and explicit analytical handoffs."""
from .campaign import IDENTIFIER
from .ns_checkpoint import save, worker
from .ns_lemma import problem
from .runtime import digest

PROVED = "IMPLICATION_PROVED"
REFUTED = "IMPLICATION_REFUTED"


def lemma(task, node):
    return {"kind": "ns_lemma", "premises": task["premises"], "conclusion": node["conclusion"]}


def validate_graph(task):
    required = {"kind", "objective", "premises", "obligations"}
    if not required <= task.keys() <= required | {"per_trial_seconds"}:
        raise ValueError("Supply the shared premises and ordered obligations for this campaign")
    cap = task.get("per_trial_seconds", 60)
    if type(cap) not in (int, float) or not 0 < cap <= 600:
        raise ValueError("Invalid trial time")
    nodes = task["obligations"]
    if not isinstance(nodes, list) or not 1 <= len(nodes) <= 32:
        raise ValueError("Supply 1..32 obligations")
    ids, formal = set(), set()
    for node in nodes:
        if not isinstance(node, dict) or set(node) not in (
            {"id", "after", "conclusion"}, {"id", "after", "question"}
        ):
            raise ValueError("An obligation needs id, after and either a conclusion or a question")
        name, after = node["id"], node["after"]
        if not isinstance(name, str) or not IDENTIFIER.fullmatch(name) or name in ids:
            raise ValueError("Invalid or duplicate obligation id")
        if not isinstance(after, dict) or not after.keys() <= formal or any(
            outcome not in (PROVED, REFUTED) for outcome in after.values()
        ):
            raise ValueError("Dependencies must name checked outcomes of earlier formal obligations")
        if "conclusion" in node:
            problem(lemma(task, node))
            formal.add(name)
        elif not isinstance(node["question"], str) or not 0 < len(node["question"].strip()) <= 1000:
            raise ValueError("Describe the outstanding analytical obligation")
        ids.add(name)
    if not formal:
        raise ValueError("Supply at least one executable balance implication")


def run_graph(controller, task, work, budget):
    # The graph is fixed by the proposal. Restore only per-lemma solver checkpoints.
    # Rebuild the parent view from independently re-audited certificates every time.
    rows = []
    dossier = {"objective": task["objective"], "task_sha256": digest(task),
               "obligations": rows, "continuum_R3": "UNKNOWN", "status": "PENDING"}
    result = {"status": "COMPLETED", "reason": "NS_OBLIGATIONS", "verified_claims": [],
              "physical_validation": False, "campaign": dossier}
    with worker(controller.out, task, "ns_obligations") as checkpoint:
        if checkpoint is None:
            dossier["status"] = "ANOTHER_WORKER"
            return result
        observed = {}
        nodes = task["obligations"]
        remaining = sum("conclusion" in node for node in nodes)
        for node in nodes:
            name = node["id"]
            row = {"id": name, "after": node["after"]}
            unmet = [k for k, expected in node["after"].items() if observed[k] != expected]
            if unmet:
                # A refutation can select a research branch, never supply an extra premise.
                excluded = any(observed[k] in (PROVED, REFUTED, "INAPPLICABLE") for k in unmet)
                row.update(outcome="INAPPLICABLE" if excluded else "WAITING", dependencies=unmet)
            elif "question" in node:
                row.update(outcome="OPEN_ANALYTIC", question=node["question"])
            else:
                child_task = lemma(task, node)
                row["task_sha256"] = digest(child_task)
                try:
                    seconds = min(task.get("per_trial_seconds", 60), budget.left() / remaining)
                    receipt = controller.run(child_task, budget.child(seconds), work / ("node_" + name))
                    if receipt.get("reason") == "ERROR":
                        raise RuntimeError(receipt.get("diagnostic", "NS lemma failed"))
                    data = receipt.get("ns_lemma", {})
                    outcome = data.get("outcome", "PENDING")
                    row.update(outcome=outcome, reason=receipt.get("reason"), iterations=data.get("iterations"))
                    if outcome in (PROVED, REFUTED):
                        row["checked_claim"] = data["checked_claim"]
                except TimeoutError:
                    row.update(outcome="PENDING", reason="GLOBAL_TIMEOUT")
            remaining -= int("conclusion" in node)
            observed[name] = row["outcome"]
            rows.append(row)
            save(checkpoint, dossier)
        if any(outcome in ("PENDING", "IN_PROGRESS", "WAITING") for outcome in observed.values()):
            dossier["status"] = "PENDING"
        elif "OPEN_ANALYTIC" in observed.values():
            dossier["status"] = "AWAITING_ANALYTIC_INPUT"
        else:
            dossier["status"] = "FORMAL_OBLIGATIONS_RESOLVED"
        save(checkpoint, dossier)
        save(work / "campaign.json", dossier)
    return result
