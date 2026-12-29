"""Light offline checks with no large downloads. Run in a complete checkout."""

from flow import *
from fractions import Fraction as F
import certificate
import enclosure
from passage import price


def read(file):
    return json.loads((OUT / (file + ".json")).read_text())


def fft_test(d, phase, n):
    # Independent real trigonometric initial data and advective complex FFT.
    Q = (2 * np.pi / n) * np.indices((n,) * 3)
    x, y, z = Q

    def wave(arg, a):
        return np.array(a)[:, None, None, None] * arg

    u = (
        wave(np.cos(x - y - z), [-1, -2, 1])
        + wave(np.cos(y + z), [0, -1, 1])
        + wave(np.cos(y), [1, 0, 0])
    )
    u += wave(
        np.cos(d * x - d * y - (d - 1) * z + phase),
        [-2, -2, 2] if d == 1 else [1, 1, 0],
    )
    u -= wave(np.sin(x - 2 * y - 2 * z) / (10 if d == 1 else 10000), [0, 1, -1])
    k = np.stack(np.meshgrid(*([np.fft.fftfreq(n, 1 / n)] * 3), indexing="ij"))
    q = dot(k, k)

    def forward(a):
        return np.fft.fftn(a, axes=AX, norm="forward")

    def inverse(a):
        return np.fft.ifftn(a, axes=AX, norm="forward").real

    def B(a, b):
        g = forward(sum(inverse(a[i]) * inverse(1j * k[i] * b) for i in range(3)))
        return k * dot(k, g) / np.where(q == 0, 1, q) - g

    def ip(a, b):
        return np.vdot(q * a, b).real

    nu = 35 / 5631 if d == 1 else 35000 / 11250000081
    a = forward(u)
    v = B(a, a) - nu * q * a
    J = B(v, a) + B(a, v) - nu * q * v
    T = B(J, a) + 2 * B(v, v) + B(a, J) - nu * q * J
    assert abs(ip(a, v)) < 1e-10
    return np.array([2 * (ip(v, v) + ip(a, J)), 2 * (3 * ip(v, J) + ip(a, T))])


def check():
    assert __debug__
    enclosure.verify()
    phase = read("phase")
    err = []
    for d in [1, 2]:
        for tag, angle in zip(
            ("plus", "minus", "i", "minus_i"), (0, np.pi, np.pi / 2, -np.pi / 2)
        ):
            row = phase[str(d)][tag]
            target = np.array([float(F(row[k])) for k in ("Zpp", "Zppp")])
            for n in (24, 30):
                err.append(np.max(abs(fft_test(d, angle, n) - target)))
    assert max(err) < 1e-10
    print("Phase: two independent FFT grids, maximum defect", max(err))
    for sign in [1, -1]:
        assert (
            certificate.phase_pair(sign, F(3, 10000)) == read("certificate")[str(sign)]
        )
    assert certificate.mix() == read("certificate")["mix_conditional"]
    a, b = read("field573_52"), read("field574_52")
    prior = json.loads((BASE / "temporal-w-shell-audit/MIX160.json").read_text())
    for i, tag in enumerate([573, 574, 1980]):
        now = read(f"field{tag}_52")
        for field in ("Z", "P", "D"):
            np.testing.assert_allclose(now[field], prior[i][field], rtol=1e-12)
        np.testing.assert_allclose(now["Zpp"], 2 * prior[i]["Hprime"], rtol=1e-11)
        assert abs(now["Q4"] - 2 * (now["stretch"] + now["pressure"])) < 1e-10
    for v in [a, b]:
        assert abs(v["Zppp"] - 2 * (v["Ppp"] - v["Dpp"])) < 1e-10
        assert (
            abs(v["Ppp"] - v["viscP_dot"] - v["pressure_dot"] - v["stretch_dot"])
            < 1e-10
        )
        for key, p in zip(["T", "dT", "ddT"], ["P", "DP", "Ppp"]):
            assert abs(sum(s[key] for s in v["shells"]) - 2 * v[p]) < 1e-10
    h = read("source")["h"]
    prediction = a["Y"] + h * a["Zpp"]
    rk = read("rk112_2")["Y"]
    m = read("mac")
    assert abs(b["Y"] - prediction - sum(m["mapped"]["terms"].values())) < 1e-11
    native = json.loads(
        (HERE.parent / "activation_audit/phase_feedback/n160_results.json").read_text()
    )
    for item in (m["first"], m["second"]):
        np.testing.assert_allclose(
            [item[k] for k in ("P2", "P2prime", "amplitude", "phase")],
            np.array(native["total_by_step"][str(item["step"])])[[0, 5, 6, 7]],
            rtol=1e-10,
        )
    r = read("rk_tests")
    assert (
        max(r["120_1"]["space"]["H2_relative"], r["112_2"]["time"]["H2_relative"])
        < 1e-6
    )
    assert min(r["MAC"]["H2_relative"], r["96_4"]["space"]["H2_relative"]) > 1e-6
    assert abs(rk - prediction) < 1e-5 and abs(b["Y"] - prediction) > 0.004
    for k in [64, 80]:
        d = read(f"bound{k}")
        assert d["pad"] > 4 * k
        for j in range(13):
            assert (
                abs(sum(v["w"] * v["x"] ** j for v in d["residual"]) - 1 / (j + 1))
                < 1e-12
            )
        if k == 80:
            assert abs(rk - d["endpoint"]["Y"]) < float(
                F(read("certificate")["mix_conditional"]["error"])
            )
    for s in read("reconstruction").values():
        assert s["n_third_used"] == 105**3 - 7 and s["relative_l2"] < 1e-12
    print(
        "Pass: signed modes, archived tangents, phase reconstruction, MAC comparison, residual and controls"
    )
    # Independent action identities. Heat evolution gives exactly zero forward cost.
    k = np.array([[1, 0, 1], [0, 1, 1], [1, 1, 2], [1, 0, 2], [0, 1, 2]])
    a = np.cross(k, [2, -1, 3]).T.astype(complex)
    d = np.exp(-0.05 * np.sum(k * k, axis=1))
    b = a * d
    assert price(k, a, b, 1.0, 0.05)["action"] < 1e-25
    b = b * np.exp(1j * np.array([0, 1, 0, 2, 3]))
    base = price(k, a, b, 1.0, 0.05)
    assert base["relations"][3]["cost"] > 0
    for shift in [[1, 2, 3], [-1, 0, 7]]:
        v = price(k, a, b * np.exp(1j * (k @ shift)), 1.0, 0.05)
        for j in (3, 4):
            assert abs(v["relations"][j]["cost"] - base["relations"][j]["cost"]) < 1e-10
    # Compare zero-endpoint bridge bound and monotone refinement with independent archived B.
    samples = json.loads(
        (HERE.parent / "integracija/results/transition.json").read_text()
    )
    campaigns = read("doubling")
    for tag, lane in campaigns.items():
        rows = samples[tag]["samples"]
        assert (
            abs(
                lane["trapezoid"]
                - sum(
                    (b["B"] + a["B"]) * (b["t"] - a["t"]) / 2
                    for a, b in zip(rows, rows[1:])
                )
            )
            < 1e-9
        )
        donors = read("donors")[tag]
        for r, v in zip(rows, donors["samples"], strict=True):
            m = v["modes"]
            assert abs(sum(a["transfer"] for a in m.values())) < 1e-9
            assert abs(2 * sum(a["energy"] for a in m.values()) - r["U"]) < 1e-9
            assert abs(sum(a["Z"] for a in m.values()) - r["Z"]) < 1e-8
            assert (
                max(
                    abs(a["transfer"] - a["direct"])
                    for a in m.values()
                    if "direct" in a
                )
                < 1e-9
            )
            assert abs(v["B"] - r["B"]) < 1e-7
            assert abs(v["bridge"]["neutral"]) < 1.0e-9
        assert max(abs(v["defect"]) for v in donors["summary"].values()) < 0.000288
        assert max(abs(v["trap_defect"]) for v in donors["summary"].values()) < 0.06672
        for key, sign in [("(3, 0, 0)", 1), ("(3, 4, 0)", -1)]:
            times = {r["t"]: r["modes"][key]["transfer"] for r in donors["samples"]}
            assert sign * times[0.055] < 0 < sign * times[0.06]
        nested = lane["nested"]
        v = donors["bridge"]
        c = nested["1"]["action"]
        assert abs(v["delta_m"] - c) < 1.0e-9
        assert abs(v["tangent"] + v["radial"] - v["reverse"]) < 1.0e-9
        # The bridge and direct Simpson estimates have a nonzero quadrature gap.
        assert 0.006 < lane["simpson"] - c - v["Q"] < 0.007
        assert 0 < v["G_end"] < v["Q"]
        assert nested["14"]["stronger"] < donors["simpson_reduced"]
        for sub in nested.values():
            assert sub["stronger"] >= max(sub["arc"], sub["irreducible_lower"]) - 1e-9
        assert np.all(np.diff([r["action"] for r in nested.values()]) > 0)
        for x in nested["14"]["segments"]:
            assert abs(x["oldZ"] + x["newZ"] + x["crossZ"] - x["Z1"]) < 1e-9
            assert (
                abs(
                    x["action"]
                    - x["floor"]
                    - x["polarization"]
                    - x["radial"]
                    - x["lab_phase"]
                )
                < 1e-9
            )
        assert nested["14"]["irreducible_lower"] < lane["simpson"]
    print(
        "Pass: thermal endpoint control, translations and three nested passage panels"
    )


if __name__ == "__main__":
    check()
