#!/usr/bin/env python3
"""Explicit research frontier. Attempt counts are scheduling data, never proof."""
STAGES = (
    ("01_CONSISTENCY_AND_RELATIONS", (
        "SAT-BRIDGE","CROSS-THEORY","SAT-REAL05","REALIZABILITY03","RELATION-GATE05")),
    ("02_DISCOVERY_AND_FALSIFICATION", (
        "SAT-DYNAMICS","SAT-DISCOVERY","SAT-HOLDOUT04-0","SAT-HOLDOUT04-1",
        "SAT-HOLDOUT04-2","SAT-HOLDOUT04-3","SELF-ATTENUATION","MHD-HARM","OSC04","OSC06")),
    ("03_HARMONIC_ENERGY_FEEDBACK", (
        "HARM04-BASE","HARM04-TIME","HARM04-SPACE","HARM04-STRONG","HARM04-REVERSE",
        "HARM04-WEAK","HARM04-SUBTHRESHOLD","HARM04-SHEAR","T3-SIGNED-PREFIX26","T3-VORTEX-EXPOSURE40")),
    ("04_CERTIFIED_CONTINUATION", (
        "DB10","DB11","IRS35","IRS36","IRS37","DB06-CONTROL","DB06-CYCLIC","DB06-REFINE",
        "IRS06-CONTROL","IRS06-HARD")),
    ("05_R3_WHOLE_SPACE_BOUNDS", (
        "R3-COVER","R3-COVER07-FIXED","R3-COVER07-BROADEN",
        "R3-MULTIPACKET08-PAIR","R3-MULTIPACKET08-TRIPLE","R3-MULTIPACKET08-CONTROL",
        "R3-DYADIC09-PAIR","R3-DYADIC09-TRIPLE","R3-DYADIC09-CONTROL",
        "R3-POLARIZED10-PAIR","R3-POLARIZED10-TRIPLE","R3-POLARIZED10-CONTROL","R3-GEOMETRY15","R3-STRAIN-TAIL16","R3-DECOMPOSITION18","R3-UNKNOWN19","R3-HELICAL20","R3-MIXED21","R3-TIME22","R3-NONLINEAR23","R3-COMMON-RATE27","R3-TAYLOR-CLOCK35","R3-RESOLVENT26","R3-GRAND01","R3-GRAND02","R3-GRAND03","R3-AXIAL-RESIDUAL39","R3-MARGINAL-CLOCK41","R3-GLOBAL-CLOCK42-4","R3-GLOBAL-CLOCK42-8","R3-GLOBAL-CLOCK42-16",
        "R3-AXIAL-HEIGHT01","R3-AXIAL-HEIGHT02","R3-AXIAL-HEIGHT03","R3-AXIAL-HEIGHT04","R3-AXIAL-HEIGHT05","R3-AXIAL-HEIGHT06","R3-AXIAL-HEIGHT07",
        "R3-Z-COLLAPSE01","R3-Z-COLLAPSE02","R3-Z-COLLAPSE03","R3-AXIAL-ANNULUS")),
)
OPEN_OBLIGATIONS = (
    "GENERAL_OPERATOR_IR_AND_INDEPENDENT_LEGACY_ADAPTERS",
    "UNIFORM_NONLOCAL_CONTINUATION_BOUND",
    "ALL_ADMISSIBLE_R3_INITIAL_DATA",
    "INDEPENDENT_ANALYTIC_AND_FINAL_THEOREM_REVIEW",
)

def manifest(reg):
    ids=[w["id"] for w in reg]
    pairs=[(worker,phase) for phase,workers in STAGES for worker in workers]
    by=dict(pairs)
    if len(ids)!=len(set(ids)) or len(pairs)!=len(by) or set(ids)!=set(by):
        raise ValueError("unclassified or duplicated worker; extend and review the manifest")
    return by

def sequence_pool(reg,counts):
    by=manifest(reg)
    ids=[w["id"] for w in reg]
    if set(counts)!=set(ids) or any(type(n) is not int or n<0 for n in counts.values()):
        raise ValueError("invalid scheduling ledger")
    floor=min(counts.values())
    for phase,_ in STAGES:
        pool=[i for i,k in enumerate(ids,1) if by[k]==phase and counts[k]==floor]
        if pool:
            return phase,pool
    raise RuntimeError("empty research frontier")

def research_message(reg,worker,state):
    """Transport all routes through one typed fail-closed envelope.
    A raw worker result, even a successful run, is never an analytic premise."""
    phase=manifest(reg)[worker["id"]]
    if state["worker"]!=worker["id"] or state["worker_sha"]!=worker["sha"]:
        raise ValueError("worker identity mismatch")
    return {
        "schema":"DRNAS_NS_RESEARCH_MESSAGE_V1",
        "producer":worker["id"], "source_revision":worker["sha"],
        "scope":worker["scope"], "phase":phase,
        "execution_status":state["worker_status"],
        "evidence":state["artifacts"],
        "kind":"RESEARCH_ONLY",
        "theorem_import":"BLOCKED_PENDING_TYPED_REPLAY",
        "registered_nhc_certificate":False,
        "universal_regularity":"UNKNOWN",
        "open_obligations":list(OPEN_OBLIGATIONS),
    }
