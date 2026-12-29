"""Check the implications of the controlled DFT run. See ROUNDING.md."""

from fractions import Fraction as F
import json
from flow import OUT
from roots import gauss
import certificate


def verify():
    d = json.loads((OUT / "validated_inputs.json").read_text())
    assert F("0.00261") < F(d["h"]) < F("0.002611")
    assert len(d["inputs"]) == 3 and max(d["norms"][1:]) < 0.01
    assert d["norms"][0] < 0.95 and d["initial_deviation"] < 1.0e-13
    # Stage normwise error of the explicit DFT, with extra room for normalization.
    assert (1 + F("6e-15")) ** 18 * (1 + F("1e-14")) < 1 + F("3e-13")
    for s in d["residual"] + [d["initial"], d["endpoint"]]:
        assert s["norm"] < 0.95 and s["Ds"] < 0.01
        assert s["D1"] < 4.5 and s["D2"] < 45
        assert s["U"] < 2.9 and s["W"] < 29
    # Absolute margins include spatial l2 summation and all non-DFT operations.
    coeff = d["coefficients"]
    for i, cap in enumerate((80, 21000, 670000, 27000000)):
        terms = [F(r[i]) for r in coeff]
        if i == 0:
            terms[0] = (F(d["sample_max"]) + F("1e-5")) / F(".86") ** 3
        assert sum(terms) * F("1.000001") + F("1e-8") * 139 ** (i + 1) < cap
    assert (1 - F(52 * 22, 324 * 7) ** 2 / 2) > F(".86")
    # Positive Gauss rule. Each exact node is within 5e-15 of its stored value.
    assert len(d["residual"]) == 7
    for row, (t, w) in zip(d["residual"], gauss()):
        assert row["x"] == t and row["w_upper_e10"] == w
        assert F(row["R0"]) + F("2e-8") < F(".00006")
        assert F(row["R3"]) + F(".25") < 55
    a, b = d["initial"], d["endpoint"]
    assert b["L"] < 10000 and F(b["D4"]) + 1 < 32000 and F(b["DP"]) + 1 < 130
    assert max(a["N"], b["N"]) < 9
    for x, lo, hi in [(a, "7.28145", "7.28147"), (b, "7.25993", "7.25994")]:
        assert F(lo) + F(".000003") < F(x["Y"]) < F(hi) - F(".000003")
    err = F(certificate.mix()["error"])
    lo = F("7.259765")
    hi = F("7.260105")
    assert lo < F("7.25993") - err and hi > F("7.25994") + err
    assert max(abs(F("7.25994239") - x) for x in (lo, hi)) < F(".000178")
    print(
        "MIX160 573, K=52, interpolated PDE. Conditional on the floating-point model in ROUNDING.md."
    )
    print("Y(0) in [7.28145, 7.28147], Y(h) in [7.259765, 7.260105].")


if __name__ == "__main__":
    verify()
