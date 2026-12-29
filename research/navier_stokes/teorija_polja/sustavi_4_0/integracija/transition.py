"""Read verified profiles, measure the first partial return map and its memory."""

import csv, io, sys, hashlib, zipfile
from common import *

sys.path.insert(0, str(CUT))
sys.path.insert(0, str(CUT.parents[1]))
import fields as f
from NEMESIS_first_doubling_refinement import Grid


def run(root, tag):
    src = root / (tag + ".zip")
    assert hashlib.sha256(src.read_bytes()).hexdigest() == f.PINS[tag]
    refs = f.REF[f.LANES[tag]]
    native = Grid(int(tag[1:4]))
    mesh = f.Mesh((160, 120, 240), f.LATTICE, 1)
    w = np.full(mesh.l.shape, 2.0)
    w[:, :, 0] = w[:, :, -1] = 1.0
    rows = []
    with zipfile.ZipFile(src) as z:
        h = list(csv.DictReader(io.StringIO(z.read("history_native.csv").decode())))
        t, Z, M = [np.array([float(r[key]) for r in h]) for key in ["t", "Z", "record"]]
        bracket = json.loads(z.read("summary.json"))["first_passage"]
        assert (
            np.all(np.diff(t) > 0) and np.all(np.diff(Z) > 0) and np.array_equal(Z, M)
        )
        assert np.flatnonzero(Z >= 2 * f.Z0).tolist() == [len(t) - 1]
        assert bracket["refined_Zleft"] < 2 * f.Z0 <= bracket["refined_Zright"] == Z[-1]
        assert h[-1]["sha"] == refs[-1]["sha"] and t[-1] == bracket["refined_right"]
        for ref in refs:
            u, k = f.state(z, ref)
            assert np.array_equal(k, native.kflat) and 4 * np.max(abs(k)) < 480
            idx = tuple((k[:, j] // d) % mesh.shape[j] for j, d in enumerate(f.LATTICE))
            a = np.zeros((3, *mesh.l.shape), complex)
            a[(slice(None), *idx)] = u
            v = mesh.inv(a)
            gh = mesh.fr(
                sum(v[i] * mesh.inv(1j * ki * a) for i, ki in enumerate(mesh.k))
            )
            n = mesh.q(gh) - gh
            nn = native.sparse(native.Nforce(native.loadflat(u)))
            proj = n[(slice(None), *idx)]
            row = spectral(u, nn, native.lf, native.wf, f.NU, ref["M"], f.Z0)
            row.update(t=ref["t"], sha=ref["sha"], file=ref["file"])
            row["rhs_error"] = np.linalg.norm(nn - proj) / np.linalg.norm(nn)
            n[(slice(None), *idx)] = 0
            row["omitted_N2"] = np.sum(w * np.sum(abs(n) ** 2, axis=0))
            row["relative_leak"] = np.sqrt(
                row["omitted_N2"] / (row["B"] + row["omitted_N2"])
            )
            assert row["rhs_error"] < 1e-11 and abs(row["Z"] - ref["Z"]) < 1e-8
            assert row["Zp"] > 0 and abs(row["Zp"] - ref["zprime"]) < 1e-7
            assert abs(row["M"] - M[np.argmin(abs(t - ref["t"]))]) < 1e-8
            rows.append(row)
        L = ledger(rows, f.NU)
        B = simpson(Z**2, x=t) / f.NU**3
        j0 = dict(index=0, profile=refs[0]["file"], t=0, k=f.Z0 / f.NU**2, sigma=0)
        j1 = dict(
            index=1,
            profile=refs[-1]["file"],
            t=t[-1],
            k=Z[-1] / f.NU**2,
            sigma=B,
            overshoot=Z[-1] - 2 * f.Z0,
            price_native=f.Z0 * simpson(Z, x=t) / f.NU**3,
            memory=L,
            stage_test_V=L["simpson"]["delta"] / f.NU**2 - L["simpson"]["price"] + 1,
        )
        return dict(
            zip_sha=f.PINS[tag],
            steps=len(t) - 1,
            bracket=bracket,
            hits=[j0, j1],
            B=B,
            fast=bool(B <= 1e29),
            samples=rows,
        )


if __name__ == "__main__":
    data = {}
    for tag in f.LANES:
        data[tag] = run(Path(sys.argv[1]), tag)
        print(tag, data[tag]["hits"][1], flush=True)
    save("transition.json", data)
