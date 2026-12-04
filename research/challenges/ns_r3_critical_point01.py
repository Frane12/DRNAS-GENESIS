"""Finite-scale R3 dissipation diagnostics. Exact interval arithmetic, no proof promotion."""
import argparse
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path


def rational(value):
    if type(value) not in (int, str):
        raise ValueError("use integers or rational strings")
    return F(value)


def mass_bounds(pairs):
    """Tighten a chain of enclosures for masses of nested cylinders."""
    if not isinstance(pairs, list) or len(pairs) < 2:
        raise ValueError("at least two dyadic cylinders are required")
    lower, upper = [], []
    for pair in pairs:
        if not isinstance(pair, list) or len(pair) != 2:
            raise ValueError("mass enclosure must be [lower, upper]")
        lo, hi = map(rational, pair)
        if not 0 <= lo <= hi:
            raise ValueError("invalid mass bounds")
        lower.append(lo)
        upper.append(min(upper[-1], hi) if upper else hi)
    for i in reversed(range(len(lower) - 1)):
        lower[i] = max(lower[i], lower[i + 1])
    if any(lo > hi for lo, hi in zip(lower, upper)):
        raise ValueError("inconsistent nested mass enclosures")
    return lower, upper


def analyze(data):
    if data["schema"] != "DRNAS_R3_DISSIPATION_CYLINDERS_V1" or data["domain"] != "R3":
        raise ValueError("expected unforced whole-space cylinders")
    if data["forcing"] != "zero" or data["mass"] != "integral_dx_dt_grad_u_squared":
        raise ValueError("wrong forcing or dissipation convention")
    if not isinstance(data["source"], str) or not data["source"].strip():
        raise ValueError("source description required")
    nu, r0 = map(rational, (data["nu"], data["r0"]))
    if min(nu, r0) <= 0 or not data["centers"]:
        raise ValueError("positive viscosity, radius and at least one center required")
    rows, seen = [], set()
    depth = None
    for center in data["centers"]:
        xyz = tuple(map(rational, center["x"]))
        t = rational(center["t"])
        if len(xyz) != 3 or (xyz, t) in seen or t < r0*r0/nu:
            raise ValueError("invalid or duplicate fixed spacetime center")
        seen.add((xyz, t))
        lo, hi = mass_bounds(center["bounds"])
        if depth is not None and depth != len(lo):
            raise ValueError("compare centers at the same physical scales")
        depth = len(lo)
        radii = [r0 / 2**j for j in range(depth)]
        scaled = [[str(a/(nu*r)), str(b/(nu*r))] for a, b, r in zip(lo, hi, radii)]
        windows = []
        for width in range(1, depth):
            caps = []
            for j in range(depth - width):
                # If outer mass vanishes, inner mass vanishes as well. If it
                # might be positive, nesting always gives a retention cap of 1.
                inner = hi[j + width]
                retention = min(F(1), inner/lo[j]) if lo[j] else F(inner > 0)
                caps.append(2**width * retention)
            windows.append({"halvings": width, "windows": len(caps),
                            "worst_D_multiplier_upper": str(max(caps)),
                            "all_observed_windows_contract": max(caps) < 1})
        rows.append({"x": list(map(str, xyz)), "t": str(t), "D_bounds": scaled,
                     "observed_blocks": windows})
    best_lower = max(F(row["D_bounds"][-1][0]) for row in rows)
    candidates = [{"x": row["x"], "t": row["t"]} for row in rows
                  if F(row["D_bounds"][-1][1]) >= best_lower]
    return {"source": data["source"], "nu": str(nu), "radii": list(map(str, radii)),
            "centers": rows, "possible_maxima_at_finest_sampled_radius": candidates,
            "scope": "finite supplied mass enclosures; provenance and PDE premises require external review",
            "infinite_scale_contraction": "UNKNOWN", "universal_regularity": "UNKNOWN"}


def sample(source, tracks, nu=1, r0="1", end="1"):
    return {"schema": "DRNAS_R3_DISSIPATION_CYLINDERS_V1", "domain": "R3",
            "forcing": "zero", "mass": "integral_dx_dt_grad_u_squared",
            "source": source, "nu": nu, "r0": r0,
            "centers": [{"x": [i, 0, 0], "t": end, "bounds": bounds}
                        for i, bounds in enumerate(tracks)]}


def benchmarks():
    # The Gaussian field of FEEDING-OBSTRUCTION02 has Y0=(63/8)*pi^(3/2)<44.
    # See the proof note for the all-center bound M(r)<=88*r^2 at nu=1.
    gaussian = [[0, str(88 * F(1, 16 * 2**j)**2)] for j in range(9)]
    yield "gaussian", sample("analytic upper bound on the Gaussian strong-solution prefix; no measured masses",
                             [gaussian], r0="1/16", end="4/121")
    masses = [F(1)]
    for j in range(8):
        masses.append(masses[-1] * (F(3, 4) if j % 2 == 0 else F(1, 4)))
    plateau = [F(1, 2**j) for j in range(9)]
    delayed = [F(1, 4**min(j, 4) * 2**max(j-4, 0)) for j in range(9)]
    as_pairs = lambda values: [[str(v), str(v)] for v in values]
    yield "scalar_controls", sample("manufactured nested scalar masses; no Navier-Stokes trajectory",
                                    [as_pairs(masses), as_pairs(plateau), as_pairs(delayed)])


def gaussian_case(case):
    """Apply the documented whole-space bounds to translated fixed-energy dilations."""
    nu, a, b = map(rational, (case["nu"], case["amplitude"], case["concentration"]))
    if min(nu, b) <= 0:
        raise ValueError("positive viscosity and spatial concentration required")
    U = 10 * a**2
    Y = 44 * a**2 * b**2
    product = U*Y/nu**4
    if product < 81:
        mode, bound, end = "INITIAL_ENSTROPHY_CAP", Y, None
    elif product < 768:
        mode = "ENERGY_ENSTROPHY_QUOTIENT"
        bound, end = Y / (1 - product/768), None
    else:
        mode, bound, end = "INITIAL_TIME_INTERVAL", 2*Y, 144*nu**3/Y**2
    return {"amplitude": str(a), "concentration": str(b), "nu": str(nu),
            "initial_velocity_norm_squared_upper": str(U),
            "initial_gradient_norm_squared_upper": str(Y),
            "initial_product_over_nu4_upper": str(product),
            "method": mode,
            "estimate_scope": "ALL_TIME_FOR_THIS_DATUM" if end is None else "FINITE_PREFIX_FOR_THIS_DATUM",
            "prefix_end": None if end is None else str(end),
            "D_upper_per_unit_radius": str(bound/nu**2),
            "analytic_review": "PENDING", "universal_regularity": "UNKNOWN"}


def evaluate_catalog(raw):
    catalog = json.loads(raw)
    if catalog["schema"] != "DRNAS_CRITICAL_POINT_CATALOG_V1" or not catalog["entries"]:
        raise ValueError("invalid or empty catalog")
    results = {}
    for entry in catalog["entries"]:
        key, kind = entry["id"], entry["kind"]
        if not isinstance(key, str) or not key or key in results:
            raise ValueError("missing or duplicate record ID")
        if kind == "gaussian":
            result = gaussian_case(entry)
        elif kind == "cylinders":
            result = analyze(entry["data"])
        else:
            raise ValueError("unknown catalog entry type")
        results[key] = result
    return {"input_sha256": hashlib.sha256(raw).hexdigest(),
            "entries": results, "universal_regularity": "UNKNOWN"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--input", type=Path, help="one fixed-solution cylinder dataset")
    parser.add_argument("--catalog", type=Path, help="versioned cases and finite cylinder datasets")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    if args.catalog:
        raw = args.catalog.read_bytes()
        study = evaluate_catalog(raw)
        (args.out / "catalog_input.json").write_bytes(raw)
        (args.out / "catalog_report.json").write_text(json.dumps(study, indent=2) + "\n")
        print("NS_CRITICAL_POINT01 catalog", len(study["entries"]), study["input_sha256"])
    if args.input:
        inputs = [("input", args.input.read_bytes())]
    else:
        inputs = [(name, (json.dumps(data, indent=2) + "\n").encode())
                  for name, data in benchmarks()]
    for name, raw in inputs:
        report = analyze(json.loads(raw))
        report["input_sha256"] = hashlib.sha256(raw).hexdigest()
        (args.out / (name + "_input.json")).write_bytes(raw)
        (args.out / (name + "_report.json")).write_text(json.dumps(report, indent=2) + "\n")
        print("NS_CRITICAL_POINT01", name, "centers", len(report["centers"]),
              "radii", len(report["radii"]), "universal", report["universal_regularity"])


if __name__ == "__main__":
    main()
