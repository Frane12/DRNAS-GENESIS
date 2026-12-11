"""Bounded input contract for conditional critical residual envelopes.

Coefficients bound complete norms on each entire source segment, in its local
coordinate theta in [0,1]. They are assumptions, not sampled DNS values.
"""
from fractions import Fraction as Q
import re

VERSION = 1
MAX_STEPS = 4096
RATIONAL = re.compile(r"[+-]?[0-9]{1,80}(?:/[1-9][0-9]{0,79})?\Z")
FIELDS = {"kind", "viscosity", "initial_error", "segments", "source", "max_halvings"}
SEGMENT = {"duration", "m2", "f", "g1", "jump"}


def rational(value):
    if type(value) is int:
        value = str(value)
    if not isinstance(value, str) or not RATIONAL.fullmatch(value):
        raise ValueError("Use bounded exact integer/fraction inputs, not floating estimates")
    return Q(value)


def validate(task):
    if not isinstance(task, dict) or set(task) != FIELDS or task.get("kind") != "ns_residual":
        raise ValueError("ns_residual requires viscosity, initial_error, segments, source and max_halvings")
    nu, initial = rational(task["viscosity"]), rational(task["initial_error"])
    if not 0 < nu <= 10**6 or not 0 <= initial <= 10**6:
        raise ValueError("Positive viscosity and nonnegative initial error required")
    if type(task["max_halvings"]) is not int or not 0 <= task["max_halvings"] <= 12:
        raise ValueError("max_halvings must be 0..12")
    source = task["source"]
    if not isinstance(source, dict) or set(source) != {"id", "sha256", "domain", "norms"}:
        raise ValueError("Bind the enclosure source, domain and norm convention")
    if not isinstance(source["id"], str) or not 1 <= len(source["id"]) <= 200:
        raise ValueError("Invalid source id")
    if not isinstance(source["sha256"], str) or not re.fullmatch("[0-9a-f]{64}", source["sha256"]):
        raise ValueError("Source SHA-256 required")
    if source["domain"] not in ("R3", "T3", "SCALAR_CONTROL") or source["norms"] != "full_chi_euclidean":
        raise ValueError("Explicit domain and full chi norms required; truncated norms unsupported")
    segments = task["segments"]
    if not isinstance(segments, list) or not 1 <= len(segments) <= 128:
        raise ValueError("Supply 1..128 source segments")
    for seg in segments:
        if not isinstance(seg, dict) or set(seg) != SEGMENT:
            raise ValueError("Segment needs duration, m2, f, g1 and jump")
        if not 0 < rational(seg["duration"]) <= 10**6 or not 0 <= rational(seg["jump"]) <= 10**6:
            raise ValueError("Invalid duration or reference jump")
        for name in ("m2", "f", "g1"):
            values = seg[name]
            if not isinstance(values, list) or not 1 <= len(values) <= 9:
                raise ValueError("Each envelope has 1..9 nonnegative polynomial coefficients")
            if any(not 0 <= rational(x) <= 10**12 for x in values):
                raise ValueError("Envelope coefficients must be nonnegative and bounded")
    return nu, initial


def integral(seg, name, lo, hi):
    return Q(seg["duration"]) * sum(
        Q(c) * (hi**(i+1)-lo**(i+1))/(i+1) for i, c in enumerate(seg[name]))
