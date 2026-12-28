"""Refine the top search results and test losses of positive production."""

import csv
import json
import sys
from pathlib import Path

from evolve import Engine
from experiment import FACTORS, Cube, totals
from fast import native, series


def follow(base):
    with open("refined.csv") as f:
        data = list(csv.DictReader(f))
    assert len(data) == 5000
    eligible = [r for r in data if float(r["tail"]) <= 1.0e-4]
    winners = set()
    for c in FACTORS:
        a = [r for r in eligible if float(r["c"]) == c]
        for metric in ("R", "regenerated", "rise"):
            best = max(a, key=lambda r: float(r[metric]))
            if float(best[metric]) > 0 or metric == "R":
                winners.add(int(best["seed"]))
    g = Engine(48, base / "sample.so")
    native(g, 72)
    cube = Cube(48)
    for seed in sorted(winners):
        rows, tail = series(g, cube, seed, steps=16, dt=0.00125, stride=2)
        assert tail < 1e-4
        Path(f"winner_{seed}.json").write_text(
            json.dumps(
                {"seed": seed, "n": 48, "m": 72, "tail": tail, "rows": rows},
                indent=1,
                allow_nan=False,
            )
            + "\n"
        )
        print("winner", seed, totals(rows, 1.0)["R"], flush=True)
    g.lib.release_sampler(g.sampler)
    g.close()

    # Longer probe for all declining starts and the successful area candidates.
    selected = (
        winners
        | {35}
        | {
            int(r["seed"])
            for r in eligible
            if float(r["first"]) > 0 and float(r["last"]) < float(r["first"])
        }
    )
    g = Engine(36, base / "sample.so")
    native(g, 48)
    cube = Cube(36)
    details = {}
    for seed in sorted(selected):
        rows, worst = series(g, cube, seed, steps=40, dt=0.005, stride=4)
        scores = {str(c): totals(rows, c) for c in FACTORS}
        details[str(seed)] = {
            "tail": worst,
            "accepted": bool(worst <= 1e-4),
            "scores": scores,
        }
        print(
            "longer",
            seed,
            worst,
            max(a["episodes"] for a in scores.values()),
            flush=True,
        )
    Path("followup.json").write_text(
        json.dumps(details, indent=1, allow_nan=False) + "\n"
    )
    g.lib.release_sampler(g.sampler)
    g.close()


if __name__ == "__main__":
    follow(Path(sys.argv[1]))
