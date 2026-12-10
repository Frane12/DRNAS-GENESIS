"""Adaptive rational experiments driven by checked CORE results."""

from fractions import Fraction
from pathlib import Path
import re

from .runtime import canonical, digest, sha
from .tasks import check_fields


MAX_SEEDS = 6
MAX_SAMPLES = 16
MAX_CONTROLS = 4
PROOF_TASKS = ("core", "genesis", "math", "navier_stokes", "ym130_bridge")
PARAMETER = "$parameter"
RATIONAL = re.compile(r"-?[0-9]{1,7}(?:/[1-9][0-9]{0,6})?")
CLAIM = re.compile(r"[A-Z][A-Z0-9_]{0,79}")
IDENTIFIER = re.compile(r"[A-Za-z0-9_-]{1,48}")


def valid_claim(value):
    return type(value) is str and bool(CLAIM.fullmatch(value))


def rational(value):
    value = str(value) if type(value) is int else value
    if type(value) is not str or not RATIONAL.fullmatch(value):
        raise ValueError("Expected an exact rational endpoint")
    return Fraction(value)


def bind(node, value):
    if type(node) is dict:
        return {key: bind(child, value) for key, child in node.items()}
    if type(node) is list:
        return [bind(child, value) for child in node]
    return str(value) if node == PARAMETER else node


def problem(task, validator):
    if check_fields(task) not in PROOF_TASKS or task.get("memory_only"):
        raise ValueError("Use a registered proof task for a fresh experiment")
    if validator is not None:
        validator(task)


def validate(task, validator=None):
    if type(task.get("objective")) is not str or not 0 < len(task["objective"].strip()) <= 1000:
        raise ValueError("A concise research objective is required")
    if "obligations" in task or "premises" in task:
        from .ns_obligations import validate_graph
        validate_graph(task)
        return
    if not valid_claim(task.get("target_claim")):
        raise ValueError("A certificate claim ID is required")
    seeds, controls = task.get("seeds", []), task.get("controls", [])
    if type(seeds) is not list or len(seeds) > MAX_SEEDS or type(controls) is not list or len(controls) > MAX_CONTROLS:
        raise ValueError("Invalid seed or control count")
    cap = task.get("per_trial_seconds", 30)
    if type(cap) not in (int, float) or not 0 < cap <= 600:
        raise ValueError("Invalid trial budget")
    identifiers = set()
    fingerprints = set()
    for elements, is_control in ((seeds, False), (controls, True)):
        for item in elements:
            keys = {"id", "problem", "claim"} if is_control else {"id", "problem"}
            if type(item) is not dict or set(item) != keys:
                raise ValueError("Invalid research trial fields")
            name = item["id"]
            if type(name) is not str or not IDENTIFIER.fullmatch(name) or name in identifiers:
                raise ValueError("Trial IDs must be unique")
            identifiers.add(name)
            if is_control and not valid_claim(item["claim"]):
                raise ValueError("Control requires its expected certificate claim")
            problem(item["problem"], validator)
            fingerprint = digest(item["problem"])
            if fingerprint in fingerprints:
                raise ValueError("Duplicate research input")
            fingerprints.add(fingerprint)

    if "sweep" in task:
        sweep = task["sweep"]
        if type(sweep) is not dict or set(sweep) != {"template", "lower", "upper", "prefer", "samples"}:
            raise ValueError("Invalid rational sweep")
        lower, upper = rational(sweep["lower"]), rational(sweep["upper"])
        if lower >= upper or sweep["prefer"] not in ("higher", "lower"):
            raise ValueError("Invalid sweep bounds or direction")
        if type(sweep["samples"]) is not int or not 2 <= sweep["samples"] <= MAX_SAMPLES:
            raise ValueError("A sweep needs 2 to 16 trials")
        a, b = bind(sweep["template"], lower), bind(sweep["template"], upper)
        if a == b:
            raise ValueError("Sweep template requires a scalar $parameter placeholder")
        problem(a, validator)
        problem(b, validator)
    elif not seeds:
        raise ValueError("Supply at least one seed or a rational sweep")


def midpoint(points):
    """Favor changes in observed certificate status, without inferring monotonicity."""
    ordered = sorted(points)
    gaps = [(points[a] != points[b], b - a, -a, (a + b) / 2) for a, b in zip(ordered, ordered[1:])]
    return max(gaps)[-1] if gaps else None


def trial(controller, task, claim, name, work, budget, share, cap):
    directory = work / name
    try:
        receipt = controller.run(
            {"kind": "autonomous", "problem": task, "target_claim": claim},
            budget.child(min(share, cap)), directory,
        )
    except TimeoutError:
        return {"status": "PENDING", "input_sha256": digest(task)}
    matching = [item for item in receipt.get("verified_claims", [])
                if receipt["status"] == "PASS" and item["claim"] == claim]
    observed = [item["claim"] for item in receipt.get("verified_claims", [])]
    for attempt in receipt.get("autonomy", {}).get("auxiliary_results", []):
        observed.extend(item["claim"] for item in attempt["claims"])
    return {
        "status": "TARGET_VERIFIED" if matching else "OPEN",
        "input_sha256": digest(task),
        "observed_claims": list(dict.fromkeys(observed)),
        "matches": [{key: item[key] for key in ("claim", "scope", "verifier", "certificate_sha256")} for item in matching],
        "reason": receipt.get("reason"),
        "result": str(Path(name) / "result.json"),
        "result_sha256": sha(directory / "result.json"),
    }


def run(controller, task, work, budget):
    validate(task)
    if "obligations" in task:
        from .ns_obligations import run_graph
        return run_graph(controller, task, work, budget)
    target = task["target_claim"]
    seeds, controls, sweep = task.get("seeds", []), task.get("controls", []), task.get("sweep")
    cap = task.get("per_trial_seconds", 30)
    # Reserve time for fresh replay and for prespecified controls. Controls never rank hypotheses.
    explore = budget.child(budget.left() * (0.62 if controls else 0.72))
    observations, hits, points = [], [], {}
    reserved = {digest(item["problem"]) for item in controls}
    seen = set()
    total = len(seeds) + (sweep["samples"] if sweep else 0)
    for index in range(total):
        try:
            remaining = explore.left()
        except TimeoutError:
            break
        coordinate = None
        if index < len(seeds):
            label, candidate = seeds[index]["id"], seeds[index]["problem"]
        else:
            lower, upper = rational(sweep["lower"]), rational(sweep["upper"])
            coordinate = lower if not points else upper if len(points) == 1 else midpoint(points)
            label, candidate = "parameter", bind(sweep["template"], coordinate)
        fingerprint = digest(candidate)
        if fingerprint in seen or fingerprint in reserved:
            row = {"status": "DUPLICATE_INPUT", "input_sha256": fingerprint}
        else:
            row = trial(controller, candidate, target, f"discovery_{index + 1:02d}", work,
                        explore, remaining / (total - index), cap)
            seen.add(fingerprint)
        row.update(id=label, parameter=str(coordinate) if coordinate is not None else None)
        observations.append(row)
        hit = row["status"] == "TARGET_VERIFIED"
        if coordinate is not None:
            points[coordinate] = hit
        if hit:
            hits.append((coordinate, candidate, row))

    if hits:
        sampled = [item for item in hits if item[0] is not None]
        choose = max if sweep and sweep["prefer"] == "higher" else min
        _, proposal, original = choose(sampled, key=lambda item: item[0]) if sampled else hits[0]
        # Replay the exact formal input from scratch before proposing the result for review.
        try:
            confirmation = trial(controller, proposal, target, "reproduction", work, budget,
                                 budget.left() / (2 if controls else 1), cap)
        except TimeoutError:
            confirmation = {"status": "PENDING", "input_sha256": digest(proposal)}
    else:
        proposal = original = confirmation = None

    checks = []
    for index, item in enumerate(controls):
        try:
            share = budget.left() / (len(controls) - index)
            row = trial(controller, item["problem"], item["claim"], f"control_{index + 1:02d}", work, budget, share, cap)
        except TimeoutError:
            row = {"status": "PENDING", "input_sha256": digest(item["problem"])}
        checks.append(dict(row, id=item["id"], expected_claim=item["claim"]))

    next_trial = midpoint(points)
    if sweep and next_trial is None:
        next_trial = rational(sweep["upper"] if points else sweep["lower"])
    followup = bind(sweep["template"], next_trial) if next_trial is not None else None
    dossier = {
        "objective": task["objective"],
        "target_claim": target,
        "trials": observations,
        "untried_count": total - len(observations),
        "controls": checks,
        "selection": None if proposal is None else {"problem": proposal, "discovery": original, "reproduction": confirmation},
        "status": "OPEN",
        "next_experiment": None if followup is None else {"parameter": str(next_trial), "problem": followup},
        "literature_review": "PENDING",
        "scope": "Finite tested inputs and their individually audited claims. Use the source and proof scope in every follow-up.",
    }
    if confirmation and confirmation["status"] == "TARGET_VERIFIED":
        dossier["status"] = "CONTROLLED_REPRODUCTION" if checks and all(
            item["status"] == "TARGET_VERIFIED" for item in checks) else "REPRODUCED_WITH_OPEN_CONTROLS" if checks else "REPRODUCED"
    elif proposal is not None:
        dossier["status"] = "REPRODUCTION_PENDING"
    (work / "campaign.json").write_text(canonical(dossier) + "\n")
    return {"status": "COMPLETED", "reason": "RESEARCH_CAMPAIGN", "verified_claims": [],
            "physical_validation": False, "campaign": dossier}
