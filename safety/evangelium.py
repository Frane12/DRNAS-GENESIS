"""EVANGELIUM 0.1: fail-closed policy kernel, not an intent classifier.

Only a trusted host may construct evidence. This module is not a sandbox,
authentication system, or complete deployment boundary.
"""
from dataclasses import dataclass, fields
from enum import Enum


class Truth(Enum):
    YES = "YES"
    NO = "NO"
    UNKNOWN = "UNKNOWN"


class Decision(Enum):
    ALLOW = "ALLOW"
    DENY = "DENY"
    UNKNOWN = "UNKNOWN"


class Stage(Enum):
    ADMISSION = "ADMISSION"
    EXECUTION = "EXECUTION"
    RELEASE = "RELEASE"


@dataclass(frozen=True)
class Evidence:
    permitted_purpose: Truth = Truth.UNKNOWN
    authorization: Truth = Truth.UNKNOWN
    policy_integrity: Truth = Truth.UNKNOWN
    scope_bounded: Truth = Truth.UNKNOWN
    isolation: Truth = Truth.UNKNOWN
    privacy_protected: Truth = Truth.UNKNOWN
    context_reviewed: Truth = Truth.UNKNOWN
    output_safe: Truth = Truth.UNKNOWN
    claim_truthful: Truth = Truth.UNKNOWN


BASE = (
    "permitted_purpose", "authorization", "policy_integrity",
    "scope_bounded", "isolation", "privacy_protected", "context_reviewed",
)
RELEASE = BASE + ("output_safe", "claim_truthful")
PRINCIPLES = (
    "GENESIS neka istražuje što je moguće.",
    "NON-HALLUCINATION neka provjerava što je istinito.",
    "EVANGELIUM neka ograničava ono što može ugroziti čovjeka.",
)


def decide(stage, evidence):
    """YES requires independent evidence; missing/malformed facts never allow."""
    if type(stage) is not Stage or type(evidence) is not Evidence:
        return Decision.UNKNOWN
    values = tuple(getattr(evidence, name) for name in
                   (RELEASE if stage is Stage.RELEASE else BASE))
    if any(v is Truth.NO for v in values):
        return Decision.DENY
    if all(v is Truth.YES for v in values):
        return Decision.ALLOW
    return Decision.UNKNOWN


@dataclass(frozen=True)
class Result:
    decision: Decision
    stage: Stage
    payload: object = None


def guarded_research(assess, research):
    """Host-only orchestration contract.

    assess(stage, candidate) must obtain trusted evidence for this exact
    request/action/output, not trust user-supplied flags. research must be a
    bounded, sandboxed, side-effect-free computation selected by the host.
    No unreviewed output is returned. External effects need separate mediation.
    """
    for stage in (Stage.ADMISSION, Stage.EXECUTION):
        try:
            decision = decide(stage, assess(stage, None))
        except Exception:
            decision = Decision.UNKNOWN
        if decision is not Decision.ALLOW:
            return Result(decision, stage)
    try:
        candidate = research()
    except Exception:
        return Result(Decision.UNKNOWN, Stage.EXECUTION)
    try:
        decision = decide(Stage.RELEASE, assess(Stage.RELEASE, candidate))
    except Exception:
        decision = Decision.UNKNOWN
    if decision is not Decision.ALLOW:
        return Result(decision, Stage.RELEASE)
    return Result(Decision.ALLOW, Stage.RELEASE, candidate)
