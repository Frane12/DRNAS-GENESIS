#!/usr/bin/env python3
"""Separate rational replay; does not import the Osgood candidate generator."""
import argparse
import copy
import hashlib
import json
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

import ns_sat_grand01 as grand
import ns_sat_r3_geometry15 as geo

SCOPE = "R3_COMPACT_C3_INITIAL_FIELDS_ENERGY_ONLY_COEFFICIENT"


def require(ok, message):
    if not ok:
        raise ValueError(message)


@lru_cache(maxsize=1)
def source_moments():
    return grand.measures(geo.field(geo.SPEC))[:4]


def continuation_gate(power, coefficient, clock_budget, L0_upper):
    require(type(power) is int and power in (0, 1, 2), "unregistered power")
    require(coefficient >= 0 and clock_budget >= 0 and L0_upper >= 1, "invalid clock input")
    return power <= 1 or coefficient*clock_budget*L0_upper < 1


def point(row, base, expected_q, nu, sign):
    require(row["q"] == expected_q and row["sign"] == sign and Q(row["nu"]) == nu,
            "foreign initial point")
    q = expected_q
    require(type(q) is int and q > 0 and sign in (-1, 1), "invalid concentration")
    e0, z0, p0, d0 = base
    # Inverse scaling check, independent of the producer's moment formula.
    e, z, p, d, star, k, low, high = map(lambda key: Q(row[key]),
        ("E", "Z", "P", "D", "Zstar", "clock_rate", "L_lower", "L_upper"))
    require((e/10**8, z/(10**8*q**4), p/(sign*10**12*q**9), d/(10**8*q**8)) == base,
            "changed source moments or scaling")
    require(e*star == nu**4 and 2*nu*z*(z+star)*k == e*(p-nu*d), "clock identity")
    n = row["log_bin"]
    require(type(n) is int and 0 <= n <= 1024, "logarithm bin")
    argument = (nu**4+e*z)/nu**4
    require(Q(2)**n <= argument < Q(2)**(n+1), "logarithm enclosure")
    require(low == 1+Q(2*n, 3) and high == n+2, "outward log endpoints")
    return k, low, high


def verdict(k, low, high, power, coefficient):
    if k <= coefficient*low**power:
        return "VERIFIED_INITIAL_INEQUALITY"
    if k > coefficient*high**power:
        return "REFUTED_INITIAL_INEQUALITY"
    return "UNKNOWN_LOG_BRACKET"


def audit(payload):
    require(payload["schema"] == "DRNAS_OSGOOD_BARRIER01_V1" and payload["scope"] == SCOPE,
            "foreign catalog")
    require(payload["universal_regularity"] == "UNKNOWN" and payload["registered_nhc_certificate"] is False,
            "unjustified theorem promotion")
    for name in ("ns_sat_osgood_barrier01.py", "ns_sat_osgood_replay01.py", "ns_sat_r3_geometry15.py"):
        require(payload["source_sha256"].get(name) == hashlib.sha256((Path(__file__).parent/name).read_bytes()).hexdigest(),
                "source hash mismatch")
    base = source_moments()
    require(list(map(str, base)) == payload["base"], "independent initial moments")
    rows = payload["rows"]
    expected = [(nu, p, m) for nu in (Q(1), Q(2)) for p in (0, 1, 2) for m in (1, 2, 4)]
    require(len(rows) == len(expected), "catalog cardinality")
    checks = 0
    for row, (nu, power, multiplier) in zip(rows, expected):
        require(row["scope"] == SCOPE and (Q(row["nu"]), row["power"], row["multiplier"]) ==
                (nu, power, multiplier), "candidate identity")
        require(row["coefficient_role"] == "FROZEN_FROM_TRAINING_ENERGY_ONLY" and
                row["datum_dependent_temporal_bound"] == "UNKNOWN", "coefficient scope")
        require(row["divergent_osgood_integral"] is (power <= 1), "Osgood boundary")
        c = Q(row["coefficient"])
        train_values = []
        for group, scales in (("training", (1, 2, 4, 8)), ("holdout", (16, 64, 256))):
            inputs = [(q, sign) for q in scales for sign in (-1, 1)]
            require(len(row[group]) == len(inputs), "missing initial point")
            actual = []
            for saved, (q, sign) in zip(row[group], inputs):
                k, lo, hi = point(saved, base, q, nu, sign)
                actual.append(verdict(k, lo, hi, power, c))
                if group == "training":
                    train_values.append(k/lo**power)
                checks += 1
            require(actual == row[group+"_verdicts"], "initial inequality classification")
            if group == "training":
                require(set(actual) == {"VERIFIED_INITIAL_INEQUALITY"}, "training not admitted")
        cap = c/multiplier
        maximum = max(train_values)
        require(cap.denominator == 1 and cap >= 1 and maximum <= cap and
                (cap == 1 or cap-1 < maximum), "coefficient was not frozen from training")
        q = row["stress"]["q"]
        require(type(q) is int and 2**9 <= q <= 2**128 and q & (q-1) == 0, "stress scale")
        k, lo, hi = point(row["stress"], base, q, nu, 1)
        require(k > c*hi**power and row["stress_verdict"] == "REFUTED_INITIAL_INEQUALITY",
                "missing exact adversarial refutation")
        checks += 1
    return dict(status="PASS", initial_inequalities=checks, source_moments="RECOMPUTED",
                scope="ARITHMETIC_AND_INITIAL_FIELDS_NOT_INDEPENDENT_ANALYTIC_REVIEW")


def clock_controls():
    # L(s)=2/(1-2s) has dL/ds=L^2 and diverges at s=1/2<1.
    # These are scalar energy-clock points, not NS solution samples.
    rows = []
    for j in range(13):
        s = (1-Q(1, 2**j))/2
        L = 2/(1-2*s)
        require(Q(1, 2)-1/L == s and 1-s > Q(1, 2), "scalar clock identity")
        rows.append(dict(s=str(s), L=str(L), remaining_energy_fraction=str(1-s)))
    gates = [continuation_gate(p, c, Q(1), Q(2)) for p, c in
             ((0, Q(10**6)), (1, Q(10**6)), (2, Q(1, 4)), (2, Q(1, 2)), (2, Q(1)))]
    require(gates == [True, True, True, False, False], "strict Osgood gate boundary")
    return dict(scope="SCALAR_CLOCK_RELAXATION_NOT_PDE", points=rows,
                gate_controls=gates, finite_endpoint="1/2",
                continuum_implication="ANALYTIC_DERIVATION_NOT_FINITE_SAMPLE_INFERENCE")


def negative_controls(payload):
    cases = []
    for key, value in (("scope", "T3"), ("universal_regularity", "PROVED"),
                       ("registered_nhc_certificate", True), ("base", ["1"]*4)):
        bad = copy.deepcopy(payload)
        bad[key] = value
        cases.append(bad)
    for key, value in (("clock_rate", "0"), ("P", "0"), ("L_upper", "1"), ("log_bin", 0), ("q", 3)):
        bad = copy.deepcopy(payload)
        bad["rows"][0]["stress"][key] = value
        cases.append(bad)
    for key, value in (("coefficient", "0"), ("divergent_osgood_integral", False),
                       ("stress_verdict", "VERIFIED_INITIAL_INEQUALITY"),
                       ("datum_dependent_temporal_bound", "PROVED")):
        bad = copy.deepcopy(payload)
        bad["rows"][0][key] = value
        cases.append(bad)
    bad = copy.deepcopy(payload)
    bad["rows"].pop()
    cases.append(bad)
    for bad in cases:
        try:
            audit(bad)
        except ValueError:
            pass
        else:
            raise ValueError("tampered evidence accepted")
    return len(cases)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("catalog", type=Path)
    args = p.parse_args()
    print(json.dumps(audit(json.loads(args.catalog.read_text()))))
