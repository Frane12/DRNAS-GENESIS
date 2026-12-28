"""Independent exploratory Galerkin ensemble, unforced, [0,2pi]^3. Not a seed reconstruction."""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from diagnostic import FACTORS, Mesh

NU = 0.001


class Solver(Mesh):
    def __init__(self, n, workers=1):
        super().__init__((n,) * 3, workers=workers)
        self.cut = (n - 1) // 3
        self.mask = (self.l <= self.cut**2) & (self.l > 0)
        if n % 2 == 0:
            self.mask[n // 2] = self.mask[:, n // 2] = self.mask[:, :, n // 2] = False
        self.edge = self.l >= (0.8 * self.cut) ** 2
        self.w = np.full(n // 2 + 1, 2.0)
        self.w[0] = 1.0
        if n % 2 == 0:
            self.w[-1] = 1.0

    def initial(self, seed):
        # Same continuous polynomial at every resolution.
        rng = np.random.default_rng(seed)
        u = np.zeros((3, *self.l.shape), complex)
        for k in np.ndindex(3, 3, 3):
            p = np.array(k) - 1
            if tuple(p[::-1]) <= (0, 0, 0):
                continue
            c = rng.normal(size=3) + 1j * rng.normal(size=3)
            c -= p * (p @ c) / (p @ p)
            u[(slice(None), *p)] = c
            if p[2] == 0:
                u[(slice(None), *(-p))] = c.conj()
        return u / np.sqrt((self.w * abs(u) ** 2).sum())

    def tail(self, a):
        m = self.w * np.sum(abs(a) ** 2, axis=0) * self.l**2
        return float(m[self.edge].sum() / m.sum())

    def rhs(self, u):
        k = self.k
        curl = np.stack(
            [1j * (k[j] * u[l] - k[l] * u[j]) for j, l in ((1, 2), (2, 0), (0, 1))]
        )
        x = self.inv(u)
        y = self.inv(curl)
        adv = self.fr(np.cross(x, y, axis=0))
        return (adv - self.q(adv)) * self.mask - NU * self.l * u

    def step(self, u, dt):
        a = self.rhs(u)
        b = self.rhs(u + dt * 0.5 * a)
        c = self.rhs(u + dt * 0.5 * b)
        d = self.rhs(u + dt * c)
        return u + (dt / 6) * (a + 2 * b + 2 * c + d)


def metrics(t, y):
    """Piecewise linear rates. A new episode requires an intervening nonpositive sample."""
    t, y = np.asarray(t), np.asarray(y)
    intervals = []
    for a, b, x, z in zip(t, t[1:], y, y[1:]):
        if max(x, z) <= 0:
            continue
        if min(x, z) <= 0:
            zero = a + (b - a) * x / (x - z)
            if x <= 0:
                a = zero
            else:
                b = zero
        mass = (b - a) * (max(x, 0) + max(z, 0)) / 2
        if intervals and x > 0 and intervals[-1][1] == a:
            intervals[-1][1] = b
            intervals[-1][2] += mass
        else:
            intervals.append([a, b, mass])
    return {
        "R": float(np.trapezoid(y, t)),
        "longest": float(max([b - a for a, b, _ in intervals] or [0])),
        "episodes": len(intervals),
        "regenerated": float(sum(m for _, _, m in intervals[1:])),
        "rise": float(np.maximum(np.diff(y.clip(min=0)), 0).sum()),
    }


def trajectory(seed, n, dt, T, stride, workers=1, adaptive=False):
    solver = Solver(n, workers)
    u = solver.initial(seed)
    refs = None
    rows = []
    for i in range(round(T / dt) + 1):
        tail = solver.tail(u)
        if tail > 1e-4 or not np.isfinite(tail):
            return rows, {"rejected_t": i * dt, "tail": tail}
        if i % stride == 0 or i == round(T / dt):
            refs, v, split = solver.evaluate(
                u, NU, refs, adaptive_u0=1.0 if adaptive else None
            )
            rows.append(dict(t=i * dt, tail=tail, **v, split=split))
        if i < round(T / dt):
            u = solver.step(u, dt)
    return rows, {}


def sample(seed):
    rows, stop = trajectory(seed, 18, 0.005, 0.02, 1)
    for m in FACTORS:
        a = [r["split"][str(m)] for r in rows]
        t = [r["t"] for r in rows]

        def integ(k, a=a, t=t):
            return float(np.trapezoid([v[k] for v in a], t))

        yield dict(
            seed=seed,
            factor=m,
            end=t[-1],
            rejected=bool(stop),
            tail=max(r["tail"] for r in rows),
            **metrics(t, [v["rate"] for v in a]),
            signed=integ("signed_cost"),
            price=integ("abs_mid") + integ("young"),
            error=max(abs(v["split_error"]) for v in a),
        )


def batch(seed):
    return list(sample(seed))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--count", type=int, default=1000)
    args = p.parse_args()
    with ProcessPoolExecutor(args.jobs) as pool, open("ensemble.csv", "w") as f:
        for i, data in enumerate(pool.map(batch, range(args.count), chunksize=4)):
            if not i:
                writer = csv.DictWriter(
                    f, fieldnames=data[0].keys(), lineterminator="\n"
                )
                writer.writeheader()
            writer.writerows(data)
            if i % 20 == 0:
                f.flush()
