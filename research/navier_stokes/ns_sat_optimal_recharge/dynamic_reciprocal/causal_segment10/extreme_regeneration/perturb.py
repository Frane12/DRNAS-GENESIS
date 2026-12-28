"""Exploratory perturbation around 895, following the inconclusive shallow dip."""

import json
from pathlib import Path

import numpy as np

from periodic import NU, Solver


def trial(n, dt, stride, eps, seed=1):
    g = Solver(n)
    u = g.initial(895) + eps * g.initial(seed)
    u /= np.sqrt((g.w * abs(u) ** 2).sum())
    refs = None
    rows = []
    steps = round(0.30 / dt)
    for i in range(steps + 1):
        tail = g.tail(u)
        assert tail < 1e-4
        if not i % stride or i == steps:
            refs, v, split = g.evaluate(u, NU, refs)
            rows.append(dict(t=i * dt, tail=tail, **v, split=split))
        if i < steps:
            u = g.step(u, dt)
    return {
        "n": n,
        "dt": dt,
        "stride": stride,
        "T": 0.3,
        "seed": 895,
        "other": seed,
        "epsilon": eps,
        "rows": rows,
        "stop": {},
    }


def display(x):
    print(
        x["n"],
        x["epsilon"],
        [round(r["split"]["1.0"]["rate"] * 1e6, 2) for r in x["rows"]],
        flush=True,
    )


if __name__ == "__main__":
    for e in (-0.02, -0.01, 0.0, 0.01, 0.02):
        x = trial(32, 0.015, 6, e)
        display(x)
        Path(f"pilot_{e}.json").write_text(
            json.dumps(x, indent=1, allow_nan=False) + "\n"
        )


def verify_blend(n):
    for dt in (0.005, 0.0025) if n == 64 else (0.005,):
        x = trial(n, dt, round(0.01 / dt), 0.01)
        display(x)
        Path(f"blend_{n}_{dt}.json").write_text(
            json.dumps(x, indent=1, allow_nan=False) + "\n"
        )


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor

    with ProcessPoolExecutor(3) as pool:
        list(pool.map(verify_blend, (48, 64, 96)))
