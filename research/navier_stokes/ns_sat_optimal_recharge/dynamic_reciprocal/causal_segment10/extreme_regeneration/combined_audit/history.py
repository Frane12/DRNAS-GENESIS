"""Read the pinned physical lineages separately. Never interpolate a contact."""

import csv
import gzip
import hashlib
import io
import json
import subprocess
import sys
import zipfile
from pathlib import Path

import numpy as np

from spatial import BOOK, HERE, LANES, NU, U0, Z0, B

PINS = json.loads((HERE / "pins.json").read_text())


def unpack(folder, tag):
    aid, sha = PINS[tag]
    p = folder / (tag + ".zip")
    if not p.is_file():
        raw = subprocess.check_output(
            [
                "gh",
                "api",
                f"repos/Frane12/DRNAS-GENESIS/actions/artifacts/{aid}/zip",
            ],
        )
        assert hashlib.sha256(raw).hexdigest() == sha, tag
        p.write_bytes(raw)
    assert hashlib.sha256(p.read_bytes()).hexdigest() == sha, tag
    return zipfile.ZipFile(p)


def jsonfile(folder, tag):
    with unpack(folder, tag) as z:
        return json.loads(z.read(next(k for k in z.namelist() if k.endswith(".json"))))


def row(t, U, Z, M, Zp=None):
    x = M / Z0
    z = 1 + Z / Z0
    f = B / 4 * x**0.4 * z
    h = B / 4 * z**1.25 * (U0 / U) ** 0.25
    F = f + h
    anchor = B / 4 * (x**0.4 * (1 + x) + (1 + x) ** 1.25 * (U0 / U) ** 0.25)
    Fp = None
    if Zp is not None:
        mp = max(Zp, 0.0) if abs(Z - M) <= 1e-12 * max(1.0, M) else 0.0
        Fp = f * (0.4 * mp / M + Zp / (Z0 + Z)) + h * (
            1.25 * Zp / (Z0 + Z) + 0.5 * NU * Z / U
        )
    return {
        "t": t,
        "U": U,
        "Z": Z,
        "M": M,
        "Zp": Zp,
        "F": F,
        "anchor": anchor,
        "Fp": Fp,
    }


def summary(rows):
    assert len(rows) >= 2
    t = np.array([v["t"] for v in rows])
    assert np.min(np.diff(t)) > 0
    F = np.array([v["F"] for v in rows])
    X = np.array([v["Z"] for v in rows])
    M = np.array([v["M"] for v in rows])
    assert np.all(M >= X - 1.0e-9) and np.min(np.diff(M)) >= -1.0e-9
    fp = [v["Fp"] for v in rows if v["Fp"] is not None]
    left = M - X > 1.0e-12 * np.maximum(1.0, M)
    episodes = []
    start = None
    for i, below in enumerate(left):
        if below and start is None:
            start = i
        if not below and start is not None:
            episodes.append([start, i])
            start = None
    if start is not None:
        episodes.append([start, None])
    return {
        "count": len(t),
        "t0": t[0],
        "last": t[-1],
        "max_step": np.diff(t).max(),
        "F0": F[0],
        "Fend": F[-1],
        "min_increment": np.diff(F).min(),
        "negative_increments": int(np.sum(np.diff(F) < 0)),
        "min_Z_increment": np.diff(X).min(),
        "tangents": len(fp),
        "negative_tangents": int(sum(x < 0 for x in fp)),
        "min_Fprime": min(fp, default=None),
        "max_anchor_gap": max(abs(v["anchor"] - v["F"]) for v in rows),
        "departure_return_indices": episodes,
    }


def native(z):
    return list(csv.DictReader(io.StringIO(z.read("history_native.csv").decode())))


def allsteps(hist, tangents):
    lookup = {}
    for v in tangents:
        r = hist[v["i"]]
        assert v["sha"] == r["sha"] and float(r["t"]) == v["t"]
        assert abs(float(r["Z"]) - v["Z"]) < 1e-8
        lookup[v["sha"]] = v["Zprime"]
    vals = []
    for r in hist:
        vals.append(
            row(*[float(r[k]) for k in ("t", "U", "Z", "record")], lookup.get(r["sha"]))
        )
    assert np.allclose(
        np.maximum.accumulate([x["Z"] for x in vals]),
        [x["M"] for x in vals],
        atol=1e-9,
        rtol=0.0,
    )
    return vals


def historic(rows):
    vals = []
    # Increasing sampled records are only a lower proxy for a continuous maximum.
    M = 0.0
    for r in rows:
        Z = float(r["Z"])
        M = max(M, Z)
        u = r["U"] if "U" in r else 2 * float(r["E"])
        if "P" in r and "A" in r:
            zp = 2 * (r["P"] - NU * r["A"])
            assert abs(zp - r.get("Z_prime", r.get("Zp", zp))) < 1e-6
        else:
            zp = 2 * float(r["H"])
        vals.append(row(float(r["t"]), u, Z, M, zp))
    return vals


def join(lists):
    out = []
    for rows in lists:
        for v in rows:
            if out and abs(out[-1]["t"] - v["t"]) < 1e-12:
                assert abs(out[-1]["Z"] - v["Z"]) < 1e-7
                continue
            out.append(v)
    return out


def run(folder):
    series = {}
    for lane in LANES:
        f = folder.parent / (lane + ".zip")
        assert (
            hashlib.sha256(f.read_bytes()).hexdigest()
            == BOOK["source_zip_SHA256"][lane]
        )
        with zipfile.ZipFile(f) as z:
            hist = native(z)
        samples = []
        for i in range(4):
            chunk = jsonfile(folder, f"dense-{lane}-{i}")
            assert chunk["coverage"] and chunk["lane"] == lane
            assert chunk["original_zip_sha256"] == BOOK["source_zip_SHA256"][lane]
            samples += chunk["rows"]
        series["accepted/" + lane] = allsteps(hist, samples)
        with unpack(folder, "pilot-" + lane) as z:
            h = native(z)
            pilot = json.loads(z.read("pilot.json"))
            assert [r["sha"] for r in hist] == [r["sha"] for r in h[: len(hist)]]
            series["rejected/" + lane] = allsteps(h, pilot["pressure_endpoints"])[
                len(hist) - 1 :
            ]
    for lane in ("N384-primary", "N384-half", "N416-spatial"):
        with unpack(folder, lane) as z:
            series["incomplete/" + lane] = allsteps(
                native(z), json.loads(z.read("pressure_full.json"))
            )
    path = (
        HERE.parents[2]
        / "causal_segment9"
        / "EXTREME-RECORD-LINEAGE-COMPLETE-INVENTORY.json"
    )
    old = json.loads(path.read_text())
    assert old["initial"] == {"E0": U0 / 2, "Z0": Z0}
    series["historical/sparse"] = historic(old["actualSavedRows"])
    earlier = jsonfile(folder, "early")["dense"]
    for r in earlier.values():
        # The older scalar H is P-nu*A, half of the full tangent.
        start = historic(r)[0]
        end = series["historical/sparse"][-1]
        for key in ("t", "U", "Z", "Zp"):
            assert abs(start[key] - end[key]) < 1e-6
    matched = [
        jsonfile(folder, name) for name in sorted(PINS) if name.startswith("matched")
    ]
    assert all(f["ready"] for f in matched)
    for lane, r in earlier.items():
        # First segment ends at .08685, discard redundant early matches.
        seg = [
            historic(m["rows"][lane])
            for m in matched
            if m["rows"][lane][-1]["t"] > 0.08685 + 1e-12
        ]
        series["historical/dense/" + lane] = join([historic(r), *seg])
    w = jsonfile(folder, "weighted")
    assert w["nu"] == NU
    end = jsonfile(folder, "local08935")
    assert end["ready"]
    for lane, r in w["outputs"].items():
        assert (
            w["lineage"][lane][-1]["terminal_sha"] == end["summary"][lane]["source_sha"]
        )
        series["historical/local/" + lane] = join(
            [historic(r["rows"]), historic(end["rows"][lane])]
        )
    with io.StringIO() as raw:
        writer = csv.writer(raw, lineterminator="\n")
        keys = ("t", "U", "Z", "M", "Zp")
        writer.writerow(["lane", *keys])
        for name, rows in series.items():
            for r in rows:
                writer.writerow([name, *(r[k] for k in keys)])
        (HERE / "samples.csv.gz").write_bytes(
            gzip.compress(raw.getvalue().encode(), mtime=0)
        )
    results = {name: summary(rows) for name, rows in series.items()}
    for name, q in results.items():
        print(
            name,
            q["count"],
            q["last"],
            q["tangents"],
            q["min_increment"],
            q["min_Fprime"],
            q["negative_increments"],
            q["negative_tangents"],
            len(q["departure_return_indices"]),
        )
    (HERE / "history.json").write_text(
        json.dumps(results, indent=1, allow_nan=False) + "\n"
    )
    with (folder / "scanned.csv").open("w") as f:
        writer = csv.DictWriter(f, fieldnames=["lane", *row(0, 1, 1, 1)])
        writer.writeheader()
        for name, rows in series.items():
            for r in rows:
                writer.writerow(dict(lane=name, **r))


def recheck():
    data = {}
    with gzip.open(HERE / "samples.csv.gz", "rt") as f:
        for record in csv.DictReader(f):
            name = record.pop("lane")
            sample = row(**{k: float(v) if v else None for k, v in record.items()})
            data.setdefault(name, []).append(sample)
    results = {name: summary(rows) for name, rows in data.items()}
    saved = json.loads((HERE / "history.json").read_text())
    assert saved.keys() == results.keys()
    for name, values in results.items():
        for key, value in values.items():
            if isinstance(value, float):
                assert np.isclose(value, saved[name][key], atol=2e-12, rtol=1e-12)
            else:
                assert value == saved[name][key]
    return results


if __name__ == "__main__":
    run(Path(sys.argv[1]))
