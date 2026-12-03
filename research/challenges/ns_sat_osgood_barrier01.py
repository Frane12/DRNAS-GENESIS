#!/usr/bin/env python3
"""Energy-clock Osgood target and fixed-energy initial-field falsification.

Finite native decisions are about this catalog only. No PDE proof promotion.
"""
import argparse
import hashlib
import json
import math
import subprocess
from fractions import Fraction as Q
from pathlib import Path

import ns_sat_r3_cover07 as core
import ns_sat_r3_geometry15 as geo

ROOT = Path(__file__).resolve().parents[2]
PARENT = "5d086b0bb21e100a8cce0c2ffc2d00aff4434395"
SCOPE = "R3_COMPACT_C3_INITIAL_FIELDS_ENERGY_ONLY_COEFFICIENT"
TRAIN = (1, 2, 4, 8)
HOLDOUT = (16, 64, 256)
AMP = 10000


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dump(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")


def log_bracket(z):
    """Outward rational bounds for 1+log(1+z), using 2/3 < log(2) < 1."""
    if z < 0:
        raise ValueError("negative dimensionless enstrophy")
    y = 1 + z
    n = max(0, y.numerator.bit_length() - y.denominator.bit_length())
    if Q(2)**n > y:
        n -= 1
    return n, 1 + Q(2*n, 3), Q(n+2)


def initial(base, q, nu, sign):
    e, z, p, d = base
    e *= AMP**2
    z *= AMP**2*q**4
    p *= sign*AMP**3*q**9
    d *= AMP**2*q**8
    zstar = nu**4/e
    rate = e*(p-nu*d)/(2*nu*z*(z+zstar))
    n, lo, hi = log_bracket(z/zstar)
    return dict(q=q, nu=str(nu), sign=sign, E=str(e), Z=str(z), P=str(p),
                D=str(d), Zstar=str(zstar), clock_rate=str(rate), log_bin=n,
                L_lower=str(lo), L_upper=str(hi))


def classify(point, power, coefficient):
    rate = Q(point["clock_rate"])
    if rate > coefficient*Q(point["L_upper"])**power:
        return "REFUTED_INITIAL_INEQUALITY"
    if rate <= coefficient*Q(point["L_lower"])**power:
        return "VERIFIED_INITIAL_INEQUALITY"
    return "UNKNOWN_LOG_BRACKET"


def candidates(base):
    rows = []
    for nu in (Q(1), Q(2)):
        training = [initial(base, q, nu, sign) for q in TRAIN for sign in (-1, 1)]
        holdout = [initial(base, q, nu, sign) for q in HOLDOUT for sign in (-1, 1)]
        for power in (0, 1, 2):
            cap = max(1, math.ceil(max(Q(x["clock_rate"])/Q(x["L_lower"])**power
                                       for x in training)))
            for multiplier in (1, 2, 4):
                coefficient = Q(cap*multiplier)
                for exponent in range(9, 129):
                    stress = initial(base, 2**exponent, nu, 1)
                    if classify(stress, power, coefficient) == "REFUTED_INITIAL_INEQUALITY":
                        break
                else:
                    raise RuntimeError("adversarial scale budget exhausted; no refutation")
                rows.append(dict(scope=SCOPE, nu=str(nu), power=power, multiplier=multiplier,
                    coefficient=str(coefficient), coefficient_role="FROZEN_FROM_TRAINING_ENERGY_ONLY",
                    training=training, holdout=holdout, stress=stress,
                    training_verdicts=[classify(x, power, coefficient) for x in training],
                    holdout_verdicts=[classify(x, power, coefficient) for x in holdout],
                    stress_verdict=classify(stress, power, coefficient),
                    divergent_osgood_integral=power <= 1,
                    datum_dependent_temporal_bound="UNKNOWN"))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    base = geo.stats(geo.SPEC)[:4]
    if base[2] <= 0:
        raise ValueError("missing positive-stretching source")
    rows = candidates(base)
    payload = dict(schema="DRNAS_OSGOOD_BARRIER01_V1", scope=SCOPE, parent=PARENT,
        source_revision=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        source_sha256={name:sha(Path(__file__).parent/name) for name in (
            "ns_sat_osgood_barrier01.py", "ns_sat_osgood_replay01.py", "ns_sat_r3_geometry15.py")},
        base=list(map(str, base)), rows=rows,
        universal_regularity="UNKNOWN", registered_nhc_certificate=False)
    catalog = out/"candidates.json"
    dump(catalog, payload)
    # Separate replay imports neither this generator nor its classification code.
    import ns_sat_osgood_replay01 as replay
    audit = replay.audit(json.loads(catalog.read_text()))
    negative = replay.negative_controls(payload)
    eligible = {i+1 for i, x in enumerate(rows) if x["divergent_osgood_integral"]}
    logarithmic = {i+1 for i, x in enumerate(rows) if x["power"] == 1}
    survivors = {i+1 for i, x in enumerate(rows) if x["stress_verdict"] != "REFUTED_INITIAL_INEQUALITY"}
    decisions = {
        "conditional_continuation_targets": core.native(out, "conditional_continuation_targets", rows, eligible, "SAT"),
        "logarithmic_targets": core.native(out, "logarithmic_targets", rows, logarithmic, "SAT"),
        "survive_concentration": core.native(out, "survive_concentration", rows, survivors, "UNSAT"),
        "empty_catalog_control": core.native(out, "empty_catalog_control", rows, set(), "UNSAT"),
    }
    # The last UNSAT is a policy control with an empty eligibility set, not a
    # mathematical impossibility result. Every decision is catalog-scoped.
    summary = dict(schema="DRNAS_OSGOOD_BARRIER01_SUMMARY", scope=SCOPE,
        catalog_sha256=sha(catalog), source_revision=payload["source_revision"],
        candidates=len(rows), initial_inequalities_replayed=audit["initial_inequalities"],
        training_admitted=len(rows), concentration_refuted=len(rows)-len(survivors),
        independent_arithmetic_replay=audit, tamper_controls_rejected=negative,
        clock_boundary_controls=replay.clock_controls(),
        decisions=decisions, analytic_status="CONDITIONAL_DERIVATION_REQUIRES_INDEPENDENT_REVIEW",
        obstruction_scope="FROZEN_ENERGY_ONLY_COEFFICIENT_NOT_DATUM_DEPENDENT_COEFFICIENT",
        next_obligation="BOUND_DATUM_DEPENDENT_SIGNED_OSGOOD_CLOCK_ON_ALL_SMOOTH_PREFIXES",
        actual_R3_trajectory="NOT_COMPUTED", universal_regularity="UNKNOWN",
        registered_nhc_certificate=False)
    dump(out/"summary.json", summary)
    print("NS_OSGOOD_BARRIER01_SUMMARY", json.dumps(summary), flush=True)


if __name__ == "__main__":
    main()
