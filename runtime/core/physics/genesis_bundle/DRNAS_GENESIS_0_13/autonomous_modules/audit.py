"""Publish exact claims from the independent arithmetic checkers."""

from . import ar06_kernel, ar07_kernel, ar08_kernel, audit04, audit05, audit06, audit07, verify04


AR_CHECKERS = {
    "lyapunov": ar06_kernel.verify,
    "invariants": ar07_kernel.verify,
    "reduction": ar08_kernel.verify,
}


def check(engine, task, certificate):
    if engine == "matrix_inertia":
        if not audit04.verify(task, certificate):
            return {"accepted": False}
        claim = "RATIONAL_MATRIX_INERTIA"
        scope = "Positive, negative and zero eigenvalue counts of the supplied real symmetric matrix over exact rational congruences."
        pos, neg, zero = certificate["inertia"]
        details = {"positive": pos, "negative": neg, "zero": zero}
    elif engine == "matrix_congruence":
        if not verify04.verify(task, certificate):
            return {"accepted": False}
        claim = "INERTIA_PRESERVING_CONGRUENCE"
        scope = "The specified rational matrices are nonsingular and each computed TᵀAT preserves the inertia of its predecessor."
        details = {"steps": len(certificate["steps"])}
    elif engine in ("ode_lyapunov", "ode_polynomial"):
        verifier = audit05.verify if engine == "ode_lyapunov" else audit06.verify
        if not verifier(task, certificate):
            return {"accepted": False}
        strict = certificate["claim"] == "STRICT_DECAY"
        claim = "GLOBAL_ASYMPTOTIC_STABILITY" if strict else "LYAPUNOV_STABLE"
        scope = (
            "Global asymptotic stability of the origin for the supplied autonomous rational polynomial ODE in original coordinates."
            if strict else
            "Lyapunov stability of the origin and bounded forward solutions of the supplied autonomous rational polynomial ODE."
        )
        details = {"decay": certificate["claim"], "coordinates": "original"}
    elif engine == "ode_sos":
        if not audit07.verify(task, certificate):
            return {"accepted": False}
        claim = certificate["claim"]
        scope = "Forward boundedness of the supplied rational polynomial ODE certified by exact sums of weighted squares."
        if claim == "GLOBAL_ASYMPTOTIC_STABILITY":
            scope = "Global asymptotic stability of the origin for the supplied rational polynomial ODE via exact positive SOS margins."
        details = {"minimum_energy_margin": certificate["eps_V"], "minimum_decay_margin": certificate["eps_D"]}
    elif engine == "ar_dynamics":
        details = AR_CHECKERS[task["kind"]](task, certificate)
        claim = details["claim"]
        scope = details["scope"]
    else:
        return {"accepted": False}
    return {
        "accepted": True, "claim": claim, "scope": scope, "verifier": engine,
        "proof": certificate, "details": details,
    }
