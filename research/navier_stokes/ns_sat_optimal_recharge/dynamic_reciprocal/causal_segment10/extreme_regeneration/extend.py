"""Coarser diagnostic sampling for longer high-grid exploratory runs."""

import json
import sys
from pathlib import Path

from periodic import trajectory

n = int(sys.argv[1])
dt = float(sys.argv[2])
stride = round(0.05 / dt)
rows, stop = trajectory(290, n, dt, 5.0, stride)
Path(f"long_290_{n}_{dt}.json").write_text(
    json.dumps(
        {
            "seed": 290,
            "n": n,
            "dt": dt,
            "T": 5,
            "stride": stride,
            "rows": rows,
            "stop": stop,
        },
        allow_nan=False,
        indent=1,
    )
    + "\n"
)
print(n, dt, rows[-1]["t"], stop)
