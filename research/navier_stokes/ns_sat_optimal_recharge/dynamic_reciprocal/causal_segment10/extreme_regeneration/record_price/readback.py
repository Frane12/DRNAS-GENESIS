"""Independent arithmetic and time checks on shipped data. No Fourier cache needed."""

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def read(p):
    return json.loads(p.read_text())


def close(x, y):
    np.testing.assert_allclose(x, y, rtol=5e-10, atol=2e-10)


def quadratic_weights(times):
    # Fit and integrate monomials on each pair of successive intervals.
    w = np.zeros(len(times))
    assert len(times) % 2 == 1 and min(np.diff(times)) > 0
    for i in range(0, len(times) - 2, 2):
        width = times[i + 2] - times[i]
        nodes = (times[i : i + 3] - times[i]) / width
        moments = np.array([1.0, 0.5, 1.0 / 3])
        w[i : i + 3] += width * np.linalg.solve(
            np.vander(nodes, 3, increasing=True).T, moments
        )
    return w


def seed():
    rows = read(HERE / "samples.json")
    assert len(rows) == len({(r["n"], r["half"], r["m"], r["t"]) for r in rows}) == 60
    for r in rows:
        a = r["n"]
        h = r["half"]
        history = read(HERE.parent / "page235" / f"n{a}_h{h}_history.json")
        prefix = [x for x in history if x["t"] <= r["t"]]
        old = prefix[-1]
        close([old["U"], old["Z"], old["t"]], [r["U"], r["Z"], r["t"]])
        close(max(x["Z"] for x in prefix) / history[0]["Z"], r["X"])
        close(r["high"] + r["low"], r["prod"])
        close(2 * (r["prod"] - 0.001 * r["pal"]), r["zprime"])
        assert r["ang"] >= 0 and r["rad"] >= 0 and r["H"] >= r["F"]
        assert r["cross_error"] < 1e-12 and r["betchov"] < 1e-12


def check():
    seed()
    book = read(HERE / "archive.json")
    assert set(book) == {"N320-primary", "N320-half", "N352-spatial"}
    for lane, entry in book.items():
        rows = entry["rows"]
        old = read(HERE.parent / (lane + ".json"))
        assert len(rows) == 15
        times = np.array([r["t"] for r in rows])
        sw = quadratic_weights(times)
        tw = np.zeros(len(rows))
        tw[:-1] += np.diff(times) / 2
        tw[1:] += np.diff(times) / 2
        u0, z0 = rows[0]["U"], rows[0]["Z"]
        b = np.sqrt(42633232353520000 / 10**12)
        for r, o in zip(rows, old, strict=True):
            assert r["sha"] == o["sha"]
            close([r["t"], r["U"], r["Z"]], [o["t"], o["U"], o["Z"]])
            assert abs(r["M"] - r["Z"]) < 1e-9 and r["Zp"] > 0
            # Complex-step derivative through contact in the growth branch.
            h = 1e-18
            X = (r["Z"] + 1j * h * r["Zp"]) / z0
            U = r["U"] - 1j * h * 2e-8 * r["Z"]
            L = 1 + np.log(X)
            H = b * X**1.5 * L * (u0 / U) ** 0.5
            values = {
                "H": H,
                "Fs": H * np.exp(1 - np.sqrt(L)),
                "heat": b / 4 * (X**0.4 * (1 + X) + (1 + X) ** 1.25 * (u0 / U) ** 0.25),
            }
            for key, y in values.items():
                a = r[key]
                close([a["F"], a["Fp"]], [y.real, y.imag / h])
                close(a["beta"], 0.25 / np.sqrt(L.real) if key == "Fs" else 0.25)
                assert a["rad"] >= 0 and a["ang"] >= 0 and 0 <= a["active"] <= 1
                close(
                    a["Q"],
                    a["Et"]
                    + a["instant_defect"]
                    + a["rad"]
                    + a["beta"] * a["ang"]
                    - a["low"],
                )
                close(a["weighted"] * L.real, a["Q"])
                close(a["flux"] - a["v"] - a["rad"] - a["ang"], a["full_rate"])
                close(
                    a["price"] * a["beta"] * (b + y.real),
                    o["split"]["1.0"]["young"] * b,
                )
                assert (
                    a["low"] ** 2
                    <= a["price"] * a["beta"] * (a["rad"] + a["ang"]) + 1e-8
                )
        for key in ("heat", "H", "Fs"):
            for name, w in [("simpson", sw), ("trap", tw)]:
                s = entry[name][key]
                for field in s.keys() & rows[0][key].keys():
                    close(w @ [r[key][field] for r in rows], s[field])
                close(s["delta"], rows[-1][key]["E"] - rows[0][key]["E"])
                close(s["time_defect"], s["Et"] - s["delta"])
                close(s["instant_defect"] + s["time_defect"], s["combined_defect"])
            s = entry["simpson"][key]
            print(
                lane,
                key,
                *[
                    f"{s[x]:.8g}"
                    for x in (
                        "Q",
                        "weighted",
                        "v",
                        "instant_defect",
                        "time_defect",
                        "combined_defect",
                    )
                ],
                "trap {:.8g}".format(entry["trap"][key]["Q"]),
            )


if __name__ == "__main__":
    check()
    print("Stored evidence checks passed.")
