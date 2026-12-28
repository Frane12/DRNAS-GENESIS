"""Refine the unit multiplier winner, plus the strongest apparent repeat episode."""

import csv
import json
from pathlib import Path

from periodic import trajectory

if __name__ == "__main__":
    with open("ensemble.csv") as f:
        data = list(csv.DictReader(f))
    a = [r for r in data if r["factor"] == "1.0" and r["rejected"] == "False"]
    assert len(a) == 1000
    winner, repeat = [
        int(max(a, key=lambda r: float(r[k]))["seed"]) for k in ("R", "regenerated")
    ]
    jobs = [(repeat, 48, 0.0025, 0.02, 1)]
    for n in (48, 64, 96, 128):
        jobs.extend(
            [
                (winner, n, 0.01, 5 if n <= 64 else 0.02, 2 if n <= 64 else 1),
                (winner, n, 0.005, 5 if n <= 64 else 0.02, 2 if n <= 64 else 1),
            ]
        )
    for seed, n, dt, T, stride in jobs:
        path = Path(f"run_{seed}_{n}_{dt}.json")
        if path.exists():
            continue
        rows, stop = trajectory(seed, n, dt, T, stride)
        path.write_text(
            json.dumps(
                {
                    "seed": seed,
                    "n": n,
                    "dt": dt,
                    "T": T,
                    "stride": stride,
                    "rows": rows,
                    "stop": stop,
                },
                allow_nan=False,
                indent=1,
            )
            + "\n"
        )
        print(path, rows[-1]["t"], stop, flush=True)
