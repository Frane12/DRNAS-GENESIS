"""Independent rational replay of a critical scalar comparison certificate.

Does not import the search procedure, its integration or exponential routines.
Checks an implication from supplied norm envelopes, never their PDE validity.
"""
from fractions import Fraction as Q
from math import factorial
import re
from .ns_residual_contract import validate, MAX_STEPS, VERSION
from .runtime import digest


def require(condition, message):
    if not condition:
        raise ValueError(message)


def audit(task, certificate, budget):
    nu, initial = validate(task)
    require(isinstance(certificate, dict), "Invalid residual certificate")
    require(certificate.get("version") == VERSION and certificate.get("task_sha256") == digest(task), "Wrong source task")
    rows = certificate.get("rows")
    require(isinstance(rows, list) and len(rows) <= MAX_STEPS, "Invalid step count")
    def ceil_grid(value):
        return Q(-(-value.numerator*10**18//value.denominator),10**18)

    index, theta, x = 0, Q(0), initial
    jumps = Q(0); cost = Q(0); g = Q(0); time = Q(0); minimum_delta = Q(1)
    maximum = initial
    for row in rows:
        budget.left()
        require(isinstance(row, dict) and set(row) == {"segment", "lo", "hi", "delta", "barrier", "exp_upper", "error_upper"}, "Invalid step fields")
        require(type(row["segment"]) is int and row["segment"] == index < len(task["segments"]), "Skipped or repeated source segment")
        # Certificate strings are bounded even for untrusted restored checkpoints.
        for key in ("lo", "hi", "delta", "barrier", "exp_upper", "error_upper"):
            require(isinstance(row[key], str) and re.fullmatch(r"[+-]?[0-9]{1,100}(?:/[1-9][0-9]{0,99})?", row[key]) is not None, "Oversized step rational")
        lo, hi, delta, barrier, exponential, upper = [Q(row[k]) for k in ("lo", "hi", "delta", "barrier", "exp_upper", "error_upper")]
        require(lo == theta and lo < hi <= 1, "Gap or overlap in time coverage")
        require(0 < delta < 1 and 0 < barrier < (1-delta)*nu, "No positive viscous reserve")
        seg = task["segments"][index]
        if theta == 0:
            jump = Q(seg["jump"]); x += jump; jumps += jump
        require(x < barrier, "Initial error or reference jump exceeds barrier")
        integrals = {}
        for name in ("m2", "f", "g1"):
            # Direct monomial antiderivatives, independently of generator helper.
            primitive_hi = sum(Q(v)*hi**k/k for k,v in enumerate(seg[name],1))
            primitive_lo = sum(Q(v)*lo**k/k for k,v in enumerate(seg[name],1))
            integrals[name] = Q(seg["duration"])*(primitive_hi-primitive_lo)
        a = integrals["m2"] / ((1-delta)*nu-barrier)
        require(0 <= a <= 1, "Exponential argument outside audited range")
        # Tail ratio from term 25 onward is <= a/26.
        exact_upper = sum(a**k/factorial(k) for k in range(25)) + a**25/factorial(25)/(1-a/26)
        require(exponential >= exact_upper, "Exponential enclosure is too small")
        require(upper >= exponential*(x+integrals["f"]) and upper < barrier, "First-touch comparison failed")
        require(upper <= 10**6, "Oversized certified error")
        cost = ceil_grid(cost + a*upper + integrals["f"])
        minimum_delta = min(minimum_delta, delta)
        maximum = max(maximum, upper, x)
        g = ceil_grid(g + integrals["g1"])
        time += Q(seg["duration"])*(hi-lo)
        x = upper; theta = hi
        if hi == 1:
            index += 1; theta = Q(0)
    # Sum first, then divide by the minimum reserve: no resets of X or dissipation.
    j = ceil_grid((initial+jumps+cost)/(nu*minimum_delta)) if rows else None
    return {"outcome": "CONDITIONAL_ENVELOPE" if index == len(task["segments"]) else "PARTIAL_ENVELOPE",
            "segment": index, "theta": str(theta), "error_upper": str(x),
            "time_covered": str(time), "max_error_upper": str(maximum),
            "integrated_error_chi1_upper": str(j) if j is not None else None,
            "integrated_reference_chi1_upper": str(g),
            "integrated_gradient_upper": str(g+j) if j is not None else None,
            "source_domain": task["source"]["domain"], "enclosure_premises": "NOT_VERIFIED_BY_THIS_CHECKER",
            "continuum_R3": "UNKNOWN", "audit": "EXACT_SCALAR_COMPARISON"}
