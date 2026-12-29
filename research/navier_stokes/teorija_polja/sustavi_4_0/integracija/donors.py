"""Dyadic critical memory on the three matched first passages."""

import sys, zipfile, hashlib
from common import *

sys.path.insert(0, str(CUT))
sys.path.insert(0, str(CUT.parents[1]))
import fields as f
from NEMESIS_first_doubling_refinement import Grid


def dyadic(root, tag):
    grid = Grid(int(tag[1:4]))
    src = root / (tag + ".zip")
    assert hashlib.sha256(src.read_bytes()).hexdigest() == f.PINS[tag]
    refs = f.REF[f.LANES[tag]]
    t = np.array([r["t"] for r in refs])
    l = grid.lf
    rho = np.sqrt(l)
    w = grid.wf * rho
    with zipfile.ZipFile(src) as z:
        end, k = f.state(z, refs[-1])
        first, _ = f.state(z, refs[0])
        old = first * np.exp(-f.NU * l * t[-1])
        born = end - old
        pieces = []
        for r in refs:
            u, keys = f.state(z, r)
            assert np.array_equal(keys, grid.kflat)
            n = grid.sparse(grid.Nforce(grid.loadflat(u)))
            pieces.append(n * np.exp(-f.NU * l * (t[-1] - r["t"])))
        pieces = np.array(pieces)

    def ip(a, b, mask):
        return np.sum(w[mask] * np.sum(a[:, mask].conj() * b[:, mask], axis=0).real)

    # q0=1 here. All populated bands use the original zero-time anchor.
    shells = []
    for m in range(1 + int(np.log2(np.max(rho)))):
        q = 2**m
        mask = (rho >= q) & (rho < 2 * q)
        assert f.NU**2 * q / (m + 1) ** 2 <= f.Z0 and (m + 1) / (f.NU * q * q) >= t[-1]
        local = lambda a, b: ip(a, b, mask)
        X = pieces[:, :, mask] * np.sqrt(w[mask])
        gram = (X.reshape(len(t), -1).conj() @ X.reshape(len(t), -1).T).real
        diag = np.sqrt(np.maximum(0, np.diag(gram)))
        G = simpson(simpson(gram, x=t), x=t)
        direct = local(born, born)
        cost = simpson(diag, x=t) ** 2
        approx = simpson(pieces, x=t, axis=0)
        assert abs(G - local(approx, approx)) < 1e-10
        shells.append(
            dict(
                q=q,
                inherited=local(old, old),
                fresh=direct,
                cross=2 * local(old, born),
                total=local(end, end),
                gram=G,
                ratio=G / cost if cost else None,
                destructive_entries=int(np.count_nonzero(gram < 0)),
                signed_matrix=gram.tolist(),
            )
        )
    totals = {
        k: sum(r[k] for r in shells)
        for k in ["inherited", "fresh", "cross", "total", "gram"]
    }
    assert (
        abs(totals["inherited"] + totals["fresh"] + totals["cross"] - totals["total"])
        < 1e-10
    )
    return dict(shells=shells, totals=totals)


if __name__ == "__main__":
    data = {}
    for tag in f.LANES:
        data[tag] = dyadic(Path(sys.argv[1]), tag)
        print(tag, data[tag]["totals"], flush=True)
    save("dyadic.json", data)
