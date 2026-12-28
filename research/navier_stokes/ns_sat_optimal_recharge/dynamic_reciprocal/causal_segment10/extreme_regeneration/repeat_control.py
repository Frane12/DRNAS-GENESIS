"""Refine the two candidate recurrences with matching quadrature nodes and half step."""

import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from periodic import metrics, trajectory


def run(seed):
    jobs = [(64, 0.005, 2), (64, 0.0025, 4)]
    if seed == 895:
        jobs.append((96, 0.005, 2))
    for n, dt, stride in jobs:
        rows, stop = trajectory(seed, n, dt, 0.3, stride)
        label = "1.0" if seed == 895 else "2.0"
        print(
            seed,
            n,
            dt,
            metrics([r["t"] for r in rows], [r["split"][label]["rate"] for r in rows]),
            flush=True,
        )
        Path(f"replay_{seed}_{n}_{dt}.json").write_text(
            json.dumps(
                {
                    "seed": seed,
                    "n": n,
                    "dt": dt,
                    "T": 0.3,
                    "stride": stride,
                    "rows": rows,
                    "stop": stop,
                },
                indent=1,
                allow_nan=False,
            )
            + "\n"
        )


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(run, (575, 895)))
