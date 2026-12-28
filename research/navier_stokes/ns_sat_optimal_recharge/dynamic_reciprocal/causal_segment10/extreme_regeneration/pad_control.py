"""Reevaluate the shallow sign reversal at fixed Galerkin states on padded grids."""

import json
from pathlib import Path

import numpy as np

from periodic import NU, Mesh, Solver


def padded(u, n):
    N = u.shape[1]
    assert n > N
    f = np.rint(np.fft.fftfreq(N, 1 / N)).astype(int)
    # Solver has no Nyquist component.
    a = np.zeros((3, n, n, n // 2 + 1), complex)
    a[:, f[:, None], f[None, :], : N // 2] = u[..., : N // 2]
    return a


def run(blend=False):
    solver = Solver(48)
    u = solver.initial(895)
    if blend:
        u += 0.01 * solver.initial(1)
        u /= np.sqrt((solver.w * abs(u) ** 2).sum())
    refs, _, _ = solver.evaluate(u, NU)
    rows = []
    for i in range(37 if blend else 25):
        if i in ((0, 18, 36) if blend else (16, 18, 20, 22)):
            for n in (144,) if blend else ((112, 144, 176) if i == 18 else (112,)):
                _, v, a = Mesh((n,) * 3).evaluate(
                    padded(u, n), NU, refs, factors=(1.0,)
                )
                rows.append(dict(t=i * 0.005, n=n, **v, split=a))
                print(i, n, a["1.0"]["rate"], flush=True)
        if i < (36 if blend else 24):
            u = solver.step(u, 0.005)
    Path("padded_blend.json" if blend else "padded_895.json").write_text(
        json.dumps(rows, indent=1, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    run()
    run(True)
