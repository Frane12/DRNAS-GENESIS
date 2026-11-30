"""NS61–63 search and verifier dispatch with task-bound proof recipes."""

from . import ns61, ns62, ns62_audit, ns63, ns63_audit, ns64, ns65, ns66
from . import ns_fourier as ns


METHODS = {
    "time_ordered": ns61.VERSION,
    "local_bootstrap": ns62.VERSION,
    "signed_bootstrap": ns62.SIGNED_VERSION,
    "strain_bootstrap": ns62.STRAIN_VERSION,
    "adaptive_bootstrap": ns62.ADAPTIVE_VERSION,
    "renewal_bootstrap": ns62.RENEWAL_VERSION,
    "matrix_bootstrap": ns62.MATRIX_VERSION,
    "energy_matrix_bootstrap": ns62.ENERGY_MATRIX_VERSION,
    "triad_bootstrap": ns62.TRIAD_VERSION,
    "continuous_bootstrap": ns62.CONTINUOUS_VERSION,
    "rational_bootstrap": ns62.RATIONAL_VERSION,
    "optimized_bootstrap": ns62.OPTIMIZED_VERSION,
    "minimax_bootstrap": ns64.VERSION,
    "adaptive_minimax_bootstrap": ns65.VERSION,
    "temporal_minimax_bootstrap": ns66.VERSION,
    "shear_switch": "ns63-shear-switch-v1",
}


def search(task, task_sha, field, check):
    method = task["method"]
    axis = ns.planar_axis(field)
    viscosity = ns.rational(task["viscosity"])
    report = {"method": method, "proof_version": METHODS[method],
              "diagnostics": ns.diagnostics(field, ns.nonlinear(field,field,check), viscosity)}
    if axis is not None:
        return {"task_sha256": task_sha, "status": ns.PLANAR_CLAIM, "axis": axis}, report
    try:
        if method == "time_ordered":
            proof, attempts = ns61.search(task, check)
            report["attempts"] = attempts
        elif method == "local_bootstrap":
            proof, attempts = ns62.search(task, field, check)
            report["attempts"] = attempts
        elif method == "signed_bootstrap":
            proof, attempts = ns62.signed_search(task, field, check)
            report["attempts"] = attempts
            if attempts and attempts[-1].get("status") in ("DEADLINE","FOURIER_WORK_LIMIT"):
                report["search_limited"] = attempts[-1]["status"]
        elif method == "strain_bootstrap":
            proof, attempts = ns62.strain_search(task, field, check)
            report["attempts"] = attempts
            if attempts and attempts[-1].get("status") in ("DEADLINE","FOURIER_WORK_LIMIT"):
                report["search_limited"] = attempts[-1]["status"]
        elif method == "adaptive_bootstrap":
            proof, attempts = ns62.adaptive_search(task, field, check)
            report["attempts"] = attempts
            if attempts and attempts[-1].get("status") in ("DEADLINE","FOURIER_WORK_LIMIT"):
                report["search_limited"] = attempts[-1]["status"]
        elif method == "renewal_bootstrap":
            proof, attempts = ns62.renewal_search(task, field, check)
            report["attempts"] = attempts
            if attempts and attempts[-1].get("status") in ("DEADLINE","FOURIER_WORK_LIMIT"):
                report["search_limited"] = attempts[-1]["status"]
        elif method == "matrix_bootstrap":
            proof, attempts = ns62.matrix_search(task, field, check)
            report["attempts"] = attempts
            if attempts and attempts[-1].get("status") in ("DEADLINE","FOURIER_WORK_LIMIT"):
                report["search_limited"] = attempts[-1]["status"]
        elif method == "energy_matrix_bootstrap":
            proof, attempts = ns62.energy_matrix_search(task, field, check)
            report["attempts"] = attempts
            if attempts and attempts[-1].get("status") in ("DEADLINE","FOURIER_WORK_LIMIT"):
                report["search_limited"] = attempts[-1]["status"]
        elif method == "triad_bootstrap":
            proof, attempts = ns62.energy_matrix_search(task, field, check, triad=True)
            report["attempts"] = attempts
            if attempts and attempts[-1].get("status") in ("DEADLINE","FOURIER_WORK_LIMIT"):
                report["search_limited"] = attempts[-1]["status"]
        elif method == "continuous_bootstrap":
            proof, attempts = ns62.continuous_search(task, field, check)
            report["attempts"] = attempts
            if attempts and attempts[-1].get("status") in ("DEADLINE","FOURIER_WORK_LIMIT"):
                report["search_limited"] = attempts[-1]["status"]
        elif method == "rational_bootstrap":
            proof, attempts = ns62.rational_search(task, field, check)
            report["attempts"] = attempts
            if attempts and attempts[-1].get("status") in ("DEADLINE","FOURIER_WORK_LIMIT"):
                report["search_limited"] = attempts[-1]["status"]
        elif method == "optimized_bootstrap":
            proof, attempts = ns62.optimized_search(task, field, check)
            report["attempts"] = attempts
            if attempts and attempts[-1].get("status") in ("DEADLINE","FOURIER_WORK_LIMIT"):
                report["search_limited"] = attempts[-1]["status"]
        elif method == "minimax_bootstrap":
            proof, attempts = ns64.search(task, field, check)
            report["attempts"] = attempts
            if attempts and attempts[-1].get("status") in ("DEADLINE","FOURIER_WORK_LIMIT"):
                report["search_limited"] = attempts[-1]["status"]
        elif method == "adaptive_minimax_bootstrap":
            proof, attempts = ns65.search(task, field, check)
            report["attempts"] = attempts
            if attempts and attempts[-1].get("status") in ("DEADLINE","FOURIER_WORK_LIMIT"):
                report["search_limited"] = attempts[-1]["status"]
        elif method == "temporal_minimax_bootstrap":
            proof, attempts = ns66.search(task, field, check)
            report["attempts"] = attempts
            if attempts and attempts[-1].get("status") in ("DEADLINE","FOURIER_WORK_LIMIT"):
                report["search_limited"] = attempts[-1]["status"]
        else:
            proof, trace = ns63.search(task, field, check)
            report.update(trace)
    except TimeoutError:
        return None, dict(report, search_limited="DEADLINE")
    except ns.WorkLimit:
        return None, dict(report, search_limited="FOURIER_WORK_LIMIT")
    if proof is None:
        return None, report
    return {"task_sha256": task_sha, "status": ns.CERTIFICATE_CLAIM,
            "method": method, "proof": proof}, report


def project(task, certificate):
    if set(certificate) != {"task_sha256", "status", "method", "proof"}:
        raise ValueError("Unexpected advanced NS certificate fields")
    if certificate["status"] != ns.CERTIFICATE_CLAIM or task.get("max_order") != 3:
        raise ValueError("Invalid advanced NS claim")
    method = certificate["method"]
    proof = certificate["proof"]
    if method != task.get("method") or method not in METHODS or type(proof) is not dict:
        raise ValueError("Advanced NS method does not match the task")
    if proof.get("method") != METHODS[method] or proof.get("task_sha256") != certificate["task_sha256"]:
        raise ValueError("Advanced NS proof is not bound to this task")
    return certificate


def verify(task, certificate):
    certificate = project(task, certificate)
    proof = certificate["proof"]
    if certificate["method"] == "time_ordered":
        return ns61.verify(task, proof)
    if certificate["method"] in ("local_bootstrap", "signed_bootstrap"):
        return ns62_audit.audit(task, proof, proof.get("schedule"))
    if certificate["method"] == "strain_bootstrap":
        return ns62_audit.audit_strain(task, proof)
    if certificate["method"] == "adaptive_bootstrap":
        return ns62_audit.audit_adaptive(task, proof)
    if certificate["method"] == "renewal_bootstrap":
        return ns62_audit.audit_renewal(task, proof)
    if certificate["method"] == "matrix_bootstrap":
        return ns62_audit.audit_matrix(task, proof)
    if certificate["method"] == "energy_matrix_bootstrap":
        return ns62_audit.audit_energy_matrix(task, proof)
    if certificate["method"] == "triad_bootstrap":
        return ns62_audit.audit_energy_matrix(task, proof, triad=True)
    if certificate["method"] == "continuous_bootstrap":
        return ns62_audit.audit_continuous(task, proof)
    if certificate["method"] == "rational_bootstrap":
        return ns62_audit.audit_rational(task, proof)
    if certificate["method"] == "optimized_bootstrap":
        return ns62_audit.audit_optimized(task, proof)
    if certificate["method"] == "minimax_bootstrap":
        return ns64.verify(task, proof)
    if certificate["method"] == "adaptive_minimax_bootstrap":
        return ns65.verify(task, proof)
    if certificate["method"] == "temporal_minimax_bootstrap":
        return ns66.verify(task, proof)
    return ns63_audit.verify(task, proof)
