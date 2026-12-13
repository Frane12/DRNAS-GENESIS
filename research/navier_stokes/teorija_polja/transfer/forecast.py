"""Worker invoked by runner.py inside a verified temporary study copy."""
from fractions import Fraction
import json
from pathlib import Path
import sys


def density(task):
    series = json.loads(Path("fifth_coeff.json").read_text(encoding="utf-8"))
    c, t = task["C"], task["time"]
    polynomials = series[format(task["epsilon"], "g")]
    coefs = [float(Fraction(a)) + c * float(Fraction(b)) + c*c * float(Fraction(d))
             for a, b, d in polynomials]
    values = {str(n): sum(v * t**i for i, v in enumerate(coefs[:n+1])) for n in (1, 3, 5)}
    return {"summary": {"observable": "Pi4", "time": t, "by_time_order": values,
                        "known_limit": "19/24 correct signs near fifth-order zeros"}}


def shear(task):
    from hierarchy import hierarchy

    n, degrees, sigma, eps = (task[k] for k in ("mode", "angle_deg", "sigma", "epsilon"))
    # Use the same high-resolution coefficient grid as the boundary checks.
    record = hierarchy((n, degrees, sigma, 28, 96, 512, 6))
    series = []
    for t, f0, f2, f4, f6 in record["series"]:
        a = f0 + eps**2*f2
        b = a + eps**4*f4
        series.append([t, f0, a, b, b + eps**6*f6])
    point = series[384]
    conflict = (point[3] > 0) != (point[4] > 0)
    return {
        "summary": {
            "observable": "dH4/dt = Pi4 - D4", "time": point[0], "moments": record["moments"],
            "by_epsilon_order": dict(zip(("0", "2", "4", "6"), point[1:])),
            "order4_6_disagree_positive": conflict,
            "note": "Numerical approximation for the two prescribed wave families only",
        },
        "grid_xy": [28, 96], "steps": 512,
        "columns": ["time", "order0", "order2", "order4", "order6"], "series": series,
    }


if __name__ == "__main__":
    sys.path.insert(0, str(Path.cwd()))
    task = json.load(sys.stdin)
    result = {"density": density, "shear": shear}[task["family"]](task)
    result.update(parameters=task, verdict="RESEARCH_ONLY", viscosity=0.01,
                  cutoff=4, certified_sign=False)
    print(json.dumps(result, allow_nan=False))
