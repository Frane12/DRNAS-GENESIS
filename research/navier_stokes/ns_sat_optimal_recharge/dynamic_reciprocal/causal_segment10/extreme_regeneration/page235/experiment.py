"""Page 235 experiment. Normalized Fourier series on the 2π torus."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent))
from diagnostic import FACTORS, Mesh
from periodic import NU, Solver, metrics


class Cube(Solver):
    def __init__(self, n):
        super().__init__(n)
        kmax = np.maximum(np.maximum(abs(self.k[0]), abs(self.k[1])), abs(self.k[2]))
        self.mask = kmax <= self.cut
        self.mask[n // 2] = self.mask[:, n // 2] = self.mask[:, :, n // 2] = False
        self.edge = kmax >= 0.8 * self.cut

    def initial(self, seed):
        # Directly place cosine pairs in Fourier space, independently of grid size.
        assert seed > 0
        n = self.shape[0]
        a = np.zeros((3, n, n, n), complex)
        rng = np.random.default_rng(seed)
        for _ in range(22):
            p = rng.integers(-2, 3, 3)
            v = np.cross(p, rng.normal(size=3))
            phase = rng.uniform(0, 2 * np.pi)
            c = 0.5 * v * np.exp(1j * phase)
            a[(slice(None), *p)] += c
            a[(slice(None), *(-p))] += c.conj()
        a *= 0.5 / np.linalg.norm(a.ravel())
        return np.ascontiguousarray(a[..., : n // 2 + 1])


def pad(uh, m):
    n = uh.shape[1]
    k = (n - 1) // 3
    assert m > 4 * k
    out = np.zeros((3, m, m, m // 2 + 1), complex)
    for x in (slice(k + 1), slice(-k, None)):
        for y in (slice(k + 1), slice(-k, None)):
            out[:, x, y, : k + 1] = uh[:, x, y, : k + 1]
    return out


def evaluate(mesh, u, t, refs):
    refs, raw, split = mesh.evaluate(pad(u, mesh.shape[0]), NU, refs)
    return refs, dict(t=t, b=refs[0], **raw, split=split)


def totals(rows, factor):
    t = np.array([r["t"] for r in rows])
    a = [r["split"][str(factor)] for r in rows]
    low = np.array([x["low"] for x in a])
    mid = np.array([x["mid"] for x in a])
    cost = np.array([x["young"] for x in a])
    ang = np.array([x["ang"] for x in rows])
    rad = np.array([x["rad"] for x in rows])
    flux = np.array([x["flux"] for x in rows])
    rate = flux - low - 0.75 * ang
    joint = np.array([x["rate"] for x in a])
    assert np.max(abs(rate - mid - joint)) < 1e-10
    gap = cost + 0.25 * (rad + ang) - low
    assert gap.min() > -1e-12

    def I(y):
        return float(simpson(y, x=t))

    score = metrics(t, rate)
    J = I(flux - ang)
    delta = rows[-1]["Phi"] - rows[0]["Phi"]
    return dict(
        R=I(rate),
        trap=score.pop("R"),
        joint=I(joint),
        mid=I(mid),
        low=I(low),
        cost=I(cost),
        joint_price=I(cost + np.array([x["abs_mid"] for x in a])),
        signed_cost=I(low - 0.25 * (rad + ang)),
        total=I(flux - ang - 0.25 * rad),
        J=J,
        endpoint=delta + I(rad),
        defect=J - delta - I(rad),
        gap_min=gap.min(),
        bound=I(cost + rate) + 0.25 * rows[0]["Phi"],
        peak=max(rate),
        first=rate[0],
        last=rate[-1],
        **score,
    )


def sample(seed):
    s = Cube(18)
    mesh = Mesh((24,) * 3)
    v = s.initial(seed)
    rows = []
    refs = None
    worst = 0.0
    for i in range(9):
        worst = max(worst, s.tail(v))
        if i % 2 == 0:
            refs, row = evaluate(mesh, v, i * 0.0025, refs)
            rows.append(row)
        if i < 8:
            v = s.step(v, 0.0025)
    return [dict(seed=seed, c=c, tail=worst, **totals(rows, c)) for c in FACTORS]


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as pool, open("screen.csv", "w") as f:
        for i, batch in enumerate(pool.map(sample, range(1, 1001), chunksize=2)):
            if not i:
                writer = csv.DictWriter(
                    f, fieldnames=batch[0].keys(), lineterminator="\n"
                )
                writer.writeheader()
            writer.writerows(batch)
            if i % 10 == 0:
                f.flush()
