"""Reanalyse committed outputs without downloading large archives or evolving."""

import csv, gzip, subprocess, sys
from common import *
from returns import prefix
from verify import review


def validate():
    def read(key):
        return json.loads((OUT / (key + ".json")).read_text())

    def gz(key):
        return gzip.open(OUT / (key + ".gz"), "rt")

    assert __debug__
    ref = subprocess.check_output([sys.executable, "-B", str(HERE / "exact.py")])
    assert json.loads(ref) == read("exact")
    fresh = review(write=False)
    for key, jet in fresh["jets"].items():
        assert abs(jet["Zpp"] - read("verification")["jets"][key]["Zpp"]) < 1e-10
    for tag in ["control", "shift"]:
        with gz(tag + ".json") as f:
            raw = json.load(f)
        assert len(raw) == 651
        for stride in [1, 2, 4]:
            # Keep all split points, including both traces of a return.
            steps = [
                r
                for i, r in enumerate(raw)
                if i == 0
                or i == len(raw) - 1
                or r["panel"] != raw[i - 1]["panel"]
                or r["panel"] != raw[i + 1]["panel"]
                or abs(r["t"] / (0.02 * stride) - round(r["t"] / (0.02 * stride)))
                < 1e-10
            ]
            with gz(tag + str(stride) + ".csv") as fp:
                saved = list(csv.DictReader(fp))
            cuts = list(prefix(steps))
            assert len(saved) == len(cuts)
            for a, b in zip(saved, cuts):
                assert set(a) == set(b)
                for k, v in a.items():
                    assert abs(float(v) - b[k]) < 1e-10
            for a, b in zip(cuts, cuts[1:]):
                if a["t"] == b["t"]:
                    assert abs(a["R5"] - b["R5"]) < 1e-11
            s = read("return_ledger")[tag + str(stride)]["last"]
            assert abs(s["direct"] - s["JF2"]) > 1e-6  # preserve FAIL
            for k, v in s.items():
                assert abs(v - cuts[-1][k]) < 1e-10
    for name, lane in read("dyadic").items():
        t = [r["t"] for r in read("transition")[name]["samples"]]
        for shell in lane["shells"]:
            a = np.asarray(shell["signed_matrix"])
            assert np.max(abs(a - a.T)) < 1e-9
            assert np.min(np.linalg.eigvalsh(a)) > -1e-9
            assert abs(simpson(simpson(a, x=t), x=t) - shell["gram"]) < 1e-9
        s = lane["totals"]
        assert abs(s["inherited"] + s["cross"] + s["fresh"] - s["total"]) < 1e-10
        assert abs(s["total"] - read("transition")[name]["samples"][-1]["half"]) < 1e-10
    for tag in read("runs"):
        r = read(tag)
        assert all(
            y["M"] >= x["M"] and y["t"] > x["t"]
            for x, y in zip(r["rows"], r["rows"][1:])
        )
        L = ledger(r["rows"], r["nu"])
        for key in ["simpson", "trap"]:
            for k, v in L[key].items():
                np.testing.assert_allclose(
                    v, r["ledger"][key][k], rtol=1e-10, atol=1e-12
                )
    assert not read("verification")["runs"]["MIX"]["existence_match"]
    assert read("return_paths")["H2"][-1]["space2"] > 1
    assert len(read("convergence")) == 4
    for r in read("convergence").values():
        assert max(r["temporal"], r["spatial"]) < 1e-6
    print(
        "PASS: exact jets, FFT, 24 runs, matched first hits, Gram matrices, six cut tables. Negative controls retained."
    )


if __name__ == "__main__":
    validate()
