"""Reproduce the prefix ledger from the saved spectral measurements."""

import csv
import json
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

HERE = Path(__file__).resolve().parent
NU = 1e-8
P = "N320-primary"
NAMES = [P + "-480", P + "-432"]


def read(name, root=HERE):
    return json.loads((root / (name + ".json")).read_text())


def put(name, records):
    with (HERE / name).open("w", newline="") as fp:
        out = csv.DictWriter(fp, fieldnames=list(records[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(records)


def prefixes(name, method):
    m = read(name)
    data = read(name, HERE.parent)["rows"]
    lag = read("lag", HERE.parent)[P]
    assert len(m) == len(data) == len(lag)
    for x, r, old in zip(m, data, lag):
        assert x["sha"] == r["sha"] and x["t"] == r["t"]
        np.testing.assert_allclose(np.array(x["pairs"])[:, 0], old["Q"], rtol=2e-10)
    arr = lambda k: np.array([x[k] for x in m])
    raw = lambda k: np.array([r[k] for r in data])
    field = lambda k: np.array([r["F"][k] for r in data])
    t, Z, w = arr("t"), raw("Z"), raw("w")
    A, fp, E = arr("A"), field("level_prime"), field("E")
    assert np.all(fp > 0) and np.all(raw("Zp") > 0)
    assert np.all(np.abs(Z - raw("M")) < 1e-9)
    v, dr, da, paid = (field(k) for k in ("v", "Dr", "Da", "m"))
    Q = arr("Qr") + arr("Qa")
    M = arr("M")
    Qrel = Q - 2 * M + 4 * arr("cap")
    assert min(Qrel) >= -1e-12
    np.testing.assert_allclose(arr("Jr") + arr("visc") + arr("pressure"), A, atol=1e-10)
    assert max(arr("pressure_defect")) < 1e-6

    def integral(y):
        return np.array(
            [0.0] + [method(y[: i + 1], x=t[: i + 1]) for i in range(1, len(t))]
        )

    W = integral(w)
    D = dr + da / 4
    JV, twice = arr("JV"), arr("conv2")
    Ap = -JV + twice + Q - M
    edge = W * A
    jerk, conv = integral(W * JV), -integral(W * twice)
    migration, square = integral(W * M), integral(W * Q)
    correction = integral(w * (D - paid))
    threshold = -integral(w * v)
    recharge = edge + jerk + conv + migration + threshold
    direct = integral(w * A)
    gamma = direct + threshold + correction
    jf2 = recharge - square + correction
    left = W * A[0] + W * integral(Ap) - integral(W * Ap)
    mass = w * E - E[0] - integral(raw("wp") * E) + correction
    # Stieltjes trapezoids on the actual increments of F'. At these nodes v/F' = h.
    Wh = W * v / fp
    curvature = np.r_[0.0, np.cumsum((Wh[:-1] + Wh[1:]) * np.diff(fp) / 2)]
    joint = W * (A - v) + jerk + conv + curvature - integral(W * Qrel) + correction
    # This reference contains only the tensor field at the initial time.
    frozen = integral(w * arr("A0"))
    frame = {
        "t": t,
        "w": w,
        "W0": W,
        "A": A,
        "A_prime_jf1": Ap,
        "A_defect": A - A[0] - integral(Ap),
        "A_weak": arr("A_weak"),
        "A_tens": field("q") - dr - da,
        "A_mat": field("q_material") - dr - da,
        "pressure": arr("pressure"),
        "pressure_error": arr("pressure_defect"),
        "Q": Q,
        "M": M,
        "Qrel": Qrel,
        "start": W * A[0],
        "end": edge,
        "int_JV": jerk,
        "int_minus_2conv": conv,
        "int_M": migration,
        "int_minus_Q": -square,
        "int_minus_v": threshold,
        "int_d_minus_m": correction,
        "recharge": recharge,
        "Gamma_JF2": jf2,
        "Gamma_direct": gamma,
        "Gamma_initial": left + threshold + correction,
        "Gamma_storage": mass,
        "Gamma_tens": integral(w * (field("q") - 0.75 * da - v - paid)),
        "I_R": integral(w * (field("K") - paid)),
        "JF2_error": jf2 - gamma,
        "int_JV_weak": integral(W * arr("JV_weak")),
        "joint_edge": W * (A - v),
        "curvature": curvature,
        "int_minus_Qrel": -integral(W * Qrel),
        "Gamma_joint": joint,
        "frozen": frozen,
        "frozen_edge": W * arr("A0") - integral(W * arr("Gtt0")),
        "frozen_storage": w * arr("G0")
        - arr("G0")[0]
        - integral(raw("wp") * arr("G0")),
    }
    # Inner triangles end at t_i. Columns: Q, Gram, signed feedback, initial-field feedback.
    terms = np.zeros((len(t), 4))
    point_error = np.zeros(len(t))
    for i in range(1, len(t)):
        s = t[: i + 1]
        q, gram, fb, old = np.array([m[j]["pairs"][i - j] for j in range(i + 1)]).T
        terms[i, 0] = method(q, x=s)
        terms[i, 1:] = method((s[-1] - s) * np.array([gram, fb, old]), x=s)
        point_error[i] = q[-1] - q[0] - method(gram + fb, x=s)

    def outer(y):
        return integral(NU**4 * y * raw("Zp") / Z**4)

    q, gram, fb, old = [outer(2 * y) for y in terms.T]
    fresh, cross = outer(arr("fresh")), outer(arr("cross"))
    start = outer(2 * t * np.array(m[0]["pairs"])[:, 0])
    heat = outer(raw("A2") - np.array([x["A_in"] for x in lag]))
    np.testing.assert_allclose(heat, fresh + cross, rtol=2e-11, atol=1e-54)
    frame.update(
        W_direct=heat,
        W_Q=q,
        W_JF4=start + gram + fb,
        W_in=start,
        Gram=gram,
        feedback=fb,
        fb_old=old,
        cross=cross,
        fresh=fresh,
        JF3_error=point_error,
        W_error=start + gram + fb - heat,
        cross_error=start + old - cross,
        fresh_error=gram + fb - old - fresh,
    )
    # Algebraic checks only. Physical and time-integration defects stay in the CSV.
    np.testing.assert_allclose(
        jf2 - (left + threshold + correction), W * frame["A_defect"], rtol=0, atol=1e-13
    )
    np.testing.assert_allclose(
        frame["I_R"], integral(w * (frame["A_mat"] + D - v - paid)), rtol=0, atol=1e-12
    )
    np.testing.assert_allclose(
        frame["W_error"],
        frame["cross_error"] + frame["fresh_error"],
        rtol=0,
        atol=2e-50,
    )
    assert all(np.isfinite(v).all() for v in frame.values())
    return [
        dict(series=name, rule=method.__name__, **{k: v[i] for k, v in frame.items()})
        for i in range(len(t))
    ]


def controls():
    output = []
    for name in [NAMES[1], "control-N320-half-480", "control-N352-spatial-480"]:
        table = {r["t"]: r for r in read(NAMES[0])}
        for r in read(name):
            ref = table[r["t"]]
            row = {"series": name, "t": r["t"]}
            for key in ["A", "JV", "JV_weak", "conv2", "Qr", "Qa", "M", "pressure"]:
                row["delta_" + key] = r[key] - ref[key]
            row["delta_Gram"] = r["pairs"][0][1] - ref["pairs"][0][1]
            row["delta_feedback"] = r["pairs"][0][2] - ref["pairs"][0][2]
            output.append(row)
    return output


if __name__ == "__main__":
    table = []
    for name in NAMES:
        for method in (simpson, np.trapezoid):
            rows = prefixes(name, method)
            table.extend(rows)
            print(name, method.__name__)
            print(
                {
                    k: float(rows[-1][k])
                    for k in [
                        "int_JV",
                        "int_minus_2conv",
                        "int_M",
                        "int_minus_Q",
                        "Gamma_direct",
                        "Gamma_JF2",
                        "Gamma_joint",
                        "Gamma_storage",
                        "W_direct",
                        "W_JF4",
                        "Gram",
                        "feedback",
                    ]
                }
            )
    put("prefixes.csv", table)
    put("controls.csv", controls())
