"""Independent rational replay of a critical scalar comparison certificate.

Does not import the search procedure, its integration or exponential routines.
Checks an implication from supplied norm envelopes, never their PDE validity.
The optional Lyapunov budget reuses only the accepted scalar panels. This
auditor does not certify pairwise compression, material-packet pressure work,
or vorticity-stretching channels; it assumes no fixed sign for pressure or
viscous contributions outside the supplied scalar inequality.
"""
from fractions import Fraction as Q
from math import factorial, isqrt
import re
from .ns_residual_contract import validate, MAX_STEPS, VERSION
from .runtime import digest


def require(condition, message):
    if not condition:
        raise ValueError(message)



def sqrt_upper(value, scale=10**18):
    """Return a rational upper bound for sqrt(value), rounded upward."""
    require(value >= 0, "Negative square-root argument")
    numerator = value.numerator * scale * scale
    denominator = value.denominator
    root = isqrt(numerator // denominator)
    if root * root * denominator < numerator:
        root += 1
    return Q(root, scale)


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
    # Lyapunov/Cauchy budget for the same accepted panels and same PDE
    # premises. The strict comparison below remains the acceptance criterion.
    energy_A = initial/(nu-initial) if initial < nu and initial else Q(0)
    energy_B = Q(0); energy_reference = Q(0)
    energy_jumps = Q(0); energy_forcing = Q(0)
    energy_reason = "INITIAL_ERROR_OUTSIDE_CRITICAL_BARRIER" if initial >= nu else None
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
            if energy_reason is None and jump:
                if x >= nu:
                    energy_reason = "REFERENCE_JUMP_OUTSIDE_CRITICAL_BARRIER"
                else:
                    jump_cost = jump/(nu-x)
                    energy_A += jump_cost; energy_jumps += jump_cost
        require(x < barrier, "Initial error or reference jump exceeds barrier")
        integrals = {}
        for name in ("m2", "f", "g1"):
            # Direct monomial antiderivatives, independently of generator helper.
            primitive_hi = sum(Q(v)*hi**k/k for k,v in enumerate(seg[name],1))
            primitive_lo = sum(Q(v)*lo**k/k for k,v in enumerate(seg[name],1))
            integrals[name] = Q(seg["duration"])*(primitive_hi-primitive_lo)
        if energy_reason is None:
            reserve = nu-barrier
            if reserve <= 0:
                energy_reason = "PANEL_BARRIER_OUTSIDE_CRITICAL_RANGE"
            else:
                forcing_cost = integrals["f"]/reserve
                energy_A += forcing_cost; energy_forcing += forcing_cost
                # The existing scalar contract has coefficient 2 on M*sqrt(XD).
                energy_B += 4*integrals["m2"]*barrier/(reserve*reserve)
                energy_reference += integrals["g1"]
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
    if not rows:
        energy_budget = {"status": "NO_ACCEPTED_PANELS", "panel_count": 0}
    elif energy_reason is not None:
        energy_budget = {"status": "UNAVAILABLE", "reason": energy_reason}
    else:
        energy_root = (sqrt_upper(energy_B)+sqrt_upper(energy_B+4*energy_A))/2
        energy_error = energy_root*energy_root
        energy_budget = {
            "status": "CONDITIONAL_PREFIX_BOUND",
            "panel_count": len(rows),
            "potential_budget_A_upper": str(energy_A),
            "cauchy_budget_B_upper": str(energy_B),
            "initial_potential_upper": str(initial/(nu-initial) if initial else Q(0)),
            "reference_jump_potential_upper": str(energy_jumps),
            "forcing_potential_upper": str(energy_forcing),
            "integrated_error_chi1_upper": str(energy_error),
            "integrated_reference_chi1_upper": str(energy_reference),
            "integrated_total_chi1_upper": str(energy_error+energy_reference),
            "scalar_coefficients": {"self_interaction": "1", "reference_cross_term": "2"},
            "scope": "Conditional on the existing full-norm PDE envelopes and scalar inequality; no PDE provenance validation or R3 theorem.",
        }
    return {"outcome": "CONDITIONAL_ENVELOPE" if index == len(task["segments"]) else "PARTIAL_ENVELOPE",
            "segment": index, "theta": str(theta), "error_upper": str(x),
            "time_covered": str(time), "max_error_upper": str(maximum),
            "integrated_error_chi1_upper": str(j) if j is not None else None,
            "integrated_reference_chi1_upper": str(g),
            "integrated_gradient_upper": str(g+j) if j is not None else None,
            "source_domain": task["source"]["domain"], "enclosure_premises": "NOT_VERIFIED_BY_THIS_CHECKER",
            "continuum_R3": "UNKNOWN", "audit": "EXACT_SCALAR_COMPARISON",
            "lyapunov_energy_budget": energy_budget}

