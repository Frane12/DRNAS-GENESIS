"""The shared task contract for CORE and the conversation bridge."""

MATHPHY_OPERATIONS = {
    "relation": {"variables", "left", "right", "relation"},
    "conservation": {"variables", "field", "law"},
    "discover_invariants": {"variables", "field", "max_degree"},
    "periodic_shear": {"viscosity", "modes"},
    "weyl_product": {"left", "right"},
    "weyl_powers": {"hamiltonian", "max_order"},
    "weyl_centralizer": {"hamiltonian", "max_degree"},
}

FIELDS = {
    "mathphy": {"kind", "op"} | set().union(*MATHPHY_OPERATIONS.values()),
    "core": {"kind", "source_text", "mode", "memory_only"},
    "genesis": {"kind", "engine", "task", "memory_only", "adaptive"},
    "genesis_research": {"kind", "engine", "task"},
    "ym": {"kind", "module"},
    "ym130_bridge": {"kind", "max_shapes"},
    "portfolio": {"kind", "tasks", "per_task_seconds"},
    "navier_stokes": {"kind", "viscosity", "modes", "max_order", "method", "memory_only"},
    "math": {"kind", "task", "memory_only"},
    "research_replay": {"kind", "module"},
    "autonomous": {"kind", "problem", "per_attempt_seconds", "target_claim"},
    "research_campaign": {"kind", "objective", "target_claim", "seeds", "sweep", "controls", "per_trial_seconds"},
}

CORE_MODES = ("default", "memory", "no-share", "freedom", "regional", "regional2", "regional3", "regional4", "regional5", "rup-hall")
NS_METHODS = ("vector_abel", "time_ordered", "local_bootstrap", "shear_switch")
MATH_ENGINES = {
    "inertia": "matrix_inertia",
    "congruence": "matrix_congruence",
    "ode_stability": "ode_lyapunov",
    "ode_polynomial": "ode_polynomial",
    "ode_sos": "ode_sos",
}


def check_fields(task):
    if type(task) is not dict:
        raise ValueError("Task must be a JSON object")
    kind = task.get("kind")
    if type(kind) is not str or kind not in FIELDS or set(task) - FIELDS[kind]:
        raise ValueError("Unsupported task or extra task field")
    return kind


def math_request(task):
    """Translate a bounded DRNAS-MATH request without symbolic string evaluation."""
    if type(task) is not dict or type(task.get("op")) is not str or task["op"] not in MATH_ENGINES:
        raise ValueError("Choose a registered mathematical operation")
    engine = MATH_ENGINES[task["op"]]
    inner = {key: value for key, value in task.items() if key != "op"}
    return engine, inner
