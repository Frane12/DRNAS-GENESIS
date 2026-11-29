"""Transport formal tasks to the C++ MathPhy search and certificate checker."""
import math

from .runtime import CORE, canonical, digest, execute
from .tasks import MATHPHY_OPERATIONS

BINARY = CORE / "bin" / "drnas-mathphy"
VERIFIER = "drnas-mathphy/1"
VERSION = "0.1.0"


def validate(task):
    operation = task.get("op")
    if not isinstance(operation, str) or operation not in MATHPHY_OPERATIONS:
        raise ValueError("Choose a registered MathPhy operation")
    if set(task) != {"kind", "op"} | MATHPHY_OPERATIONS[operation]:
        raise ValueError("Unexpected or missing MathPhy fields")


def capabilities():
    return {"kind": "mathphy", "version": VERSION, "language": "C++20",
            "operations": list(MATHPHY_OPERATIONS), "verifier": VERIFIER,
            "installed": BINARY.is_file()}


def run_native(arguments, path, request_hash, budget):
    milliseconds = math.floor(budget.left() * 980)
    if milliseconds < 1:
        raise TimeoutError("MathPhy has less than one millisecond left")
    stage = execute([BINARY, *arguments, min(milliseconds, 600_000)], CORE,
                    budget, path.with_suffix(".stderr.log"), stdout=path)
    if path.stat().st_size > 8_000_000:
        raise ValueError("Oversized MathPhy receipt")
    from nhc import strict_json

    result = strict_json(path.read_bytes())
    if result["schema"] != VERIFIER or result["request_sha256"] != request_hash:
        raise ValueError("MathPhy receipt does not match the submitted request")
    return result, stage


def run(task, work, budget):
    validate(task)
    if not BINARY.is_file():
        return {"status": "UNKNOWN", "verified_claims": [], "reason": "MATHPHY_BINARY_MISSING",
                "mathphy": {"diagnostic": "Build runtime/core/mathphy with make."}}
    request = work / "request.json"
    request_hash = digest(task)
    candidate_budget = budget.child(budget.left() * 0.8)
    candidate, stage = run_native(["propose", request], work / "candidate.json",
                                  request_hash, candidate_budget)
    if candidate["verified_claims"] or candidate["status"] not in {"UNKNOWN", "CANDIDATE"}:
        raise ValueError("Inconsistent MathPhy search output")
    result = {"status": "UNKNOWN", "verified_claims": [], "reason": candidate.get("reason"),
              "proof_stage": {"search": stage}, "physical_validation": False,
              "mathphy": {"version": candidate["version"], "attempts": candidate["attempts"],
                          "diagnostic": candidate.get("diagnostic")}}
    if candidate["status"] == "UNKNOWN":
        return result
    if stage["returncode"] != 0:
        raise ValueError("MathPhy search failed")
    certificate = candidate["certificate"]
    certificate_file = work / "certificate.json"
    certificate_file.write_bytes(canonical(certificate).encode("utf-8"))
    audited, stage = run_native(["verify", request, certificate_file], work / "proof.json",
                                request_hash, budget)
    result["proof_stage"]["audit"] = stage
    claims = audited["verified_claims"]
    if audited["status"] == "PASS" and stage["returncode"] == 0 and len(claims) == 1:
        claims[0].update(verifier=VERIFIER, certificate_sha256=digest(certificate))
        result.update(status="PASS", verified_claims=claims)
    elif audited["status"] == "UNKNOWN" and not claims:
        result.update(reason=audited["reason"])
        result["mathphy"]["diagnostic"] = audited.get("diagnostic")
    else:
        raise ValueError("Inconsistent MathPhy audit output")
    return result
