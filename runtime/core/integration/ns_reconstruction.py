"""Candidate search and direct residual audit for periodic Navier–Stokes."""

from fractions import Fraction
from math import ceil

from . import ns_fourier as ns


VERSION = "1.1"
PPM = 1_000_000
FIRST = tuple(Fraction(x) for x in ("1/2", "3/4", "1", "5/4"))
SECOND = tuple((Fraction(a), Fraction(b)) for a, b in (
    (1, "1/4"), (1, "1/2"), (1, "3/4"), (1, 1), (1, "5/4"), ("3/4", "3/4"),
))


def search(task, task_sha, check):
    viscosity, max_order, w = ns.parse(task)
    if max_order == 3:
        if task.get("method", "vector_abel") == "vector_abel":
            from .ns60 import search as vector_search
            return vector_search(task, task_sha, check)
        from .ns_extensions import search as advanced_search
        return advanced_search(task, task_sha, w, check)
    ww = ns.nonlinear(w, w, check)
    report = {"version": VERSION, "diagnostics": ns.diagnostics(w, ww, viscosity), "orders": {}}
    axis = ns.planar_axis(w)
    if axis is not None:
        return {"task_sha256": task_sha, "status": ns.PLANAR_CLAIM, "axis": axis}, report

    best = None

    def consider(order, alpha, beta, reference, residual):
        nonlocal best
        check()
        b, j = ns.majorants(reference, residual)
        scores = []
        for cap in ns.CAPS:
            check()
            bound = ns.ratio_bound(b, j, cap)
            if bound is not None:
                scores.append((bound, cap))
        row = report["orders"].setdefault(str(order), {"evaluated": 0, "passing": 0})
        row["evaluated"] += 1
        if scores:
            bound, cap = min(scores)
            upper = ceil(PPM * bound)
            if upper.bit_length() <= 512:
                row["best_upper_ppm"] = min(upper, row.get("best_upper_ppm", upper))
            if bound < 1:
                row["passing"] += 1
                if best is None or bound < best[0]:
                    best = bound, alpha, beta, cap, upper

    try:
        consider(0, 0, 0, w, ww)
        if max_order >= 1:
            c = ns.duhamel(ww)
            wc = ns.combine((1, ns.nonlinear(w, c, check)), (1, ns.nonlinear(c, w, check)))
            cc = ns.nonlinear(c, c, check)
            for a in FIRST:
                consider(1, a, 0, ns.combine((1, w), (a, c)), ns.combine((1-a, ww), (a, wc), (a*a, cc)))
        if max_order >= 2:
            d = ns.duhamel(wc)
            wd = ns.combine((1, ns.nonlinear(w, d, check)), (1, ns.nonlinear(d, w, check)))
            cd = ns.combine((1, ns.nonlinear(c, d, check)), (1, ns.nonlinear(d, c, check)))
            dd = ns.nonlinear(d, d, check)
            for a, b in SECOND:
                ref = ns.combine((1, w), (a, c), (b, d))
                defect = ns.combine((1-a, ww), (a-b, wc), (a*a, cc), (b, wd), (a*b, cd), (b*b, dd))
                consider(2, a, b, ref, defect)
    except TimeoutError:
        report["search_limited"] = "DEADLINE"
    except ns.WorkLimit:
        report["search_limited"] = "FOURIER_WORK_LIMIT"

    if best is None:
        return None, report
    _, a, b, cap, upper = best
    return {"task_sha256": task_sha, "status": ns.CERTIFICATE_CLAIM,
            "alpha": str(a), "beta": str(b), "cap": str(cap), "ratio_upper_ppm": upper}, report


def verify(task, certificate):
    """Check the supplied reference recipe without running or trusting the search."""
    _, max_order, w = ns.parse(task)
    if certificate["status"] == ns.PLANAR_CLAIM:
        return certificate["axis"] == ns.planar_axis(w)
    if "method" in certificate:
        from .ns_extensions import verify as verify_advanced
        return verify_advanced(task, certificate)
    if "majorant" in certificate:
        from .ns60 import verify as verify_vector
        return task.get("method", "vector_abel") == "vector_abel" and verify_vector(task, certificate)
    if max_order == 3:
        return False

    a, b, cap = (ns.rational(certificate[k]) for k in ("alpha", "beta", "cap"))
    if cap not in ns.CAPS or not ((not a and not b) or (max_order >= 1 and not b and a in FIRST)
                                  or (max_order >= 2 and (a, b) in SECOND)):
        return False
    c, d = {}, {}
    if a:
        c = ns.duhamel(ns.nonlinear(w, w))
    if b:
        d = ns.duhamel(ns.combine((1, ns.nonlinear(w, c)), (1, ns.nonlinear(c, w))))
    reference = ns.combine((1, w), (a, c), (b, d))
    if ns.initial(reference) != ns.initial(w) or any(ns.dot(k, v) for (k, _, _, _), v in reference.items()):
        return False
    defect = ns.combine((1, ns.nonlinear(reference, reference)), (-1, ns.heat(reference)))
    bound = ns.ratio_bound(*ns.majorants(reference, defect), cap)
    return bound is not None and bound < 1 and ceil(PPM * bound) == certificate["ratio_upper_ppm"]
