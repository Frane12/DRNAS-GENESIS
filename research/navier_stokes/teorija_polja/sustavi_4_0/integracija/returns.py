"""Both traces, every prefix, and independent H^2 and spectral controls."""

import csv, gzip, io, sys, tarfile
from common import *
from scipy.integrate import cumulative_simpson

ORIG = CUT / "jerk/return_3d"
sys.path.insert(0, str(ORIG))
from audit import Lane
from run import rhs, NU


def prefix(rows):
    """No integration across a jump. Re-evaluate the last panel through each T."""
    W = 0.0
    total = np.zeros(6)
    prev = None
    for i in sorted({r["panel"] for r in rows}):
        rr = [r for r in rows if r["panel"] == i]
        x = {k: np.array([r[k] for r in rr]) for k in rr[0]}
        jump = 0 if prev is None else rr[0]["Fp"] - prev["Fp"]
        atom = W * rr[0]["hf"] * jump
        if prev is not None:
            err = atom + W * (
                rr[0]["A"]
                - rr[0]["hf"] * rr[0]["Fp"]
                - prev["A"]
                + prev["hf"] * prev["Fp"]
            )
            assert abs(err) < 1e-11
        total[5] += atom
        w = x["w"]
        correction = w * (x["dF"] - x["pm"])
        v = w * x["Fp"] * x["hf"]
        j = x["JV"] - 2 * x["Cv"]
        rates = np.array(
            [
                w * x["A"] - v + correction,
                x["mem"] + correction,
                correction - v,
                correction,
                w * (x["K"] - x["pm"]),
            ]
        )
        for h, r in enumerate(rr, 1):
            t = x["t"][:h]
            clock = W + cumulative_simpson(w[:h], x=t, initial=0)
            end = clock[-1]
            inc = rates[:, :h].copy()
            inc[2] += clock * (j - x["Qt"] + x["Mt"])[:h]
            inc[3] += clock * (j - x["Qrel"])[:h]
            st = np.trapezoid(clock * x["hf"][:h], x=x["Fp"][:h])
            val = total + np.r_[simpson(inc, x=t, axis=-1), st]
            direct, sto, jf, rel, orig, integral = val
            rb = end * r["A"]
            shifted = rb - end * r["hf"] * r["Fp"]
            yield dict(
                panel=i,
                t=r["t"],
                Z=r["Z"],
                X=r["X"],
                pressure=r["pressure"],
                Fp=r["Fp"],
                jump=jump if h == 1 else 0,
                atom=atom if h == 1 else 0,
                edge=rb,
                edge_R5=shifted,
                direct=direct,
                JF2=jf + rb,
                R5=rel + shifted + integral,
                storage=sto + r["w"] * r["E"] - rows[0]["E"],
                original=orig + r["w"] * (r["E"] - r["Eb"]),
            )
        W = end
        total = val
        prev = r


def compressed(name, raw):
    (OUT / name).write_bytes(gzip.compress(raw.encode(), mtime=0))


def compare(samples):
    labels = ["pilot", "half", "spatial", "spatial2", "finer"]
    lanes = {tag: Lane(tag) for tag in labels}
    controls = []
    for t in (0, 0.88, 2.8, 6.56, 11.68, 12.8):

        def read(lane):
            a = lane.state(t) / lane.N
            k = tuple(
                np.broadcast_to(x, lane.shape)[lane.cut].astype(int) for x in lane.k
            )
            z = np.zeros((3, 48, 216, 24), complex)
            z[(slice(None), *k)] = a[:, lane.cut] * (1 + lane.k2[lane.cut])
            return z

        p, h, s, v, b = [read(lanes[tag]) for tag in labels]
        rel = lambda a, b: np.linalg.norm(a - b) / np.linalg.norm(b)
        row = dict(
            t=t,
            dt2_H2=rel(p, h),
            space_H2=rel(h, s),
            dt2_spatial=rel(s, v),
            space2=rel(v, b),
        )
        for key in ["dt2_H2", "space_H2"]:
            assert abs(row[key] - samples[len(controls)][key]) < 1e-11
        controls.append(row)
    summary = {}
    for tag, lane in lanes.items():
        returns = [x for x in lane.pieces if x[2]]
        summary[tag] = dict(
            cfg=lane.cfg,
            pieces=lane.pieces,
            Xmax=np.max(lane.hist[:, 1]) / lane.z0,
            turn_prediction=bool(
                len(returns) >= 2
                and 11.65 <= returns[1][0] <= 11.75
                and 6.4 <= lane.pieces[-2][0] <= 6.8
            ),
        )
    return controls, summary, lanes["half"]


def spectral_history(lane):
    rows = []
    for lo, hi, active, start in lane.pieces:
        for t in np.r_[
            lo, lane.ts[(lane.ts > lo + 1e-10) & (lane.ts < hi - 1e-10)], hi
        ]:
            if rows and t == rows[-1]["t"]:
                continue
            u = lane.state(t)
            v = rhs(u, lane.k, lane.k2, lane.cut)
            M = float(lane.Z(t)) if active else start
            r = spectral(
                u / lane.N,
                (v + NU * lane.k2 * u) / lane.N,
                lane.k2,
                1.0,
                NU,
                M,
                lane.z0,
            )
            r.update(
                t=t, active=active, Z_interpolation_error=r["Z"] - float(lane.Z(t))
            )
            rows.append(r)
    save("return_spectrum.json", dict(ledger=ledger(rows, NU), rows=rows))


def reduce():
    import report

    # Match the historical sample files and endpoint reductions without edits.
    sources = ["half_dense", "half_shift", "half_xdense2", "spatial_q"]
    archived = json.loads((ORIG / "report.json").read_text())
    out = {}
    with tarfile.open(ORIG / "diagnostic_data.tar.gz") as z:
        for tag in sources:
            raw = json.load(z.extractfile(tag + ".json"))
            cuts = list(prefix(raw))
            for ref in archived[tag + ".json"]:
                last = [c for c in cuts if c["panel"] == ref["panel"]][-1]
                for k, v in [
                    ("direct", "direct"),
                    ("JF2", "JF2"),
                    ("R5", "relative"),
                    ("storage", "storage"),
                ]:
                    assert abs(last[k] - ref[v]) < 1e-11
            out[tag] = cuts[-1]
    if all(Path(f"shift_part{i}.json").exists() for i in range(6)):
        raw = [r for i in range(6) for r in json.load(open(f"shift_part{i}.json"))]
        Path("shift.json").write_text(json.dumps(raw))
    for tag in ["control", "shift"]:
        raw = json.load(open(tag + ".json"))
        assert raw[-1]["t"] == 12.8
        compressed(tag + ".json.gz", json.dumps(raw, allow_nan=False))
        for step in (1, 2, 4):
            keep = [
                r
                for i, r in enumerate(raw)
                if i == 0
                or i == len(raw) - 1
                or r["panel"] != raw[i - 1]["panel"]
                or r["panel"] != raw[i + 1]["panel"]
                or abs(r["t"] / (0.02 * step) - round(r["t"] / (0.02 * step))) < 1e-10
            ]
            cuts = list(prefix(keep))
            name = tag + str(step)
            out[name] = dict(
                last=cuts[-1],
                returns=[c for c in cuts if c["jump"] > 1e-8],
                max_difference={
                    k: max(abs(c[k] - c["direct"]) for c in cuts)
                    for k in ["JF2", "R5", "storage", "original"]
                },
            )
            if step == 1:
                audit = report.summarize(tag + ".json")
                for i, ref in enumerate(audit):
                    last = [c for c in cuts if c["panel"] == i][-1]
                    for k, v in [
                        ("direct", "direct"),
                        ("JF2", "JF2"),
                        ("R5", "relative"),
                        ("storage", "storage"),
                    ]:
                        assert abs(last[k] - ref[v]) < 1e-10
                for a, b in zip(cuts, cuts[1:]):
                    if a["t"] == b["t"]:
                        assert abs(a["R5"] - b["R5"]) < 1e-11
            buf = io.StringIO()
            w = csv.DictWriter(buf, fieldnames=cuts[0].keys())
            w.writeheader()
            w.writerows(cuts)
            compressed(name + ".csv.gz", buf.getvalue())
    for k in ["JF2", "R5", "storage", "direct"]:
        assert abs(out["half_xdense2"][k] - out["control2"]["last"][k]) < 1e-9
    return out


if __name__ == "__main__":
    if "--evolution" in sys.argv:
        prior = json.loads((ORIG / "dynamics_controls.json").read_text())
        controls, lanes, half = compare(prior)
        pressure = json.load(open("pressure_controls.json"))
        assert max(p["relative_poisson_error"] for p in pressure) < 1e-11
        save("return_paths.json", dict(H2=controls, paths=lanes, pressure=pressure))
        spectral_history(half)
    else:
        save("return_ledger.json", reduce())
