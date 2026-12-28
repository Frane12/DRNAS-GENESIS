"""Recheck the winner across all thresholds and compare alternative gates."""

import json
from pathlib import Path

from periodic import trajectory

for seed in (537, 290, 119):
    runs = {}
    for adaptive in (False, True):
        rows, stop = trajectory(seed, 48, 0.0025, 0.02, 1, adaptive=adaptive)
        assert not stop
        runs["adaptive" if adaptive else "base"] = rows
    for p, q in zip(*runs.values(), strict=True):
        assert p["flux"] == q["flux"]
        for k in p["split"]:
            x, y = p["split"][k], q["split"][k]
            assert (
                abs((x["rate"] - y["rate"]) + (x["signed_cost"] - y["signed_cost"]))
                < 1e-12
            )
    Path(f"compare_{seed}.json").write_text(
        json.dumps(runs, indent=1, allow_nan=False) + "\n"
    )
