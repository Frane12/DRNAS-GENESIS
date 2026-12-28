"""Longer repeat-episode search. Keep complete and truncated records distinct."""

import csv
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from periodic import FACTORS, metrics, trajectory


def score(seed):
    rows, stop = trajectory(seed, 24, 0.025, 0.30, 2)
    t = [r["t"] for r in rows]
    result = []
    for m in FACTORS:
        x = [r["split"][str(m)] for r in rows]
        result.append(
            dict(
                seed=seed,
                factor=m,
                end=t[-1],
                rejected=bool(stop),
                **metrics(t, [v["rate"] for v in x]),
                signed=np.trapezoid([v["signed_cost"] for v in x], t),
                price=np.trapezoid([v["abs_mid"] + v["young"] for v in x], t),
            )
        )
    return result


if __name__ == "__main__":
    with ProcessPoolExecutor(3) as pool, open("renewal.csv", "w") as f:
        for i, batch in enumerate(pool.map(score, range(1000), chunksize=2)):
            if not i:
                writer = csv.DictWriter(
                    f, fieldnames=batch[0].keys(), lineterminator="\n"
                )
                writer.writeheader()
            writer.writerows(batch)
            if i % 20 == 0:
                f.flush()
    with open("renewal.csv") as f:
        scores = list(csv.DictReader(f))
    candidates = [
        s for s in scores if s["rejected"] == "False" and int(s["episodes"]) >= 2
    ]
    ranked = sorted(candidates, key=lambda a: float(a["regenerated"]), reverse=True)
    print("repeat candidates", len(ranked), flush=True)
    for r in ranked[:3]:
        seed = int(r["seed"])
        rows, stop = trajectory(seed, 48, 0.005, 0.30, 2)
        print(seed, r["factor"], stop, flush=True)
        Path(f"replay_{seed}.json").write_text(
            json.dumps(
                {
                    "seed": seed,
                    "n": 48,
                    "dt": 0.005,
                    "T": 0.30,
                    "stride": 2,
                    "rows": rows,
                    "stop": stop,
                },
                indent=1,
                allow_nan=False,
            )
            + "\n"
        )
