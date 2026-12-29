"""Sensitivity of the late sign change to the operator, on the same saved states."""

import csv
import sys
from pathlib import Path

import numpy as np

from tangent import evaluate, sample

d = Path(sys.argv[1])
times = np.loadtxt(d / "times.txt")[:, 1]
with (d / "tangent_tail.csv").open("w") as f:
    writer = None
    for k in (3648, 3808, 3872, 3968, 4128):
        u, source = sample(d, k)
        item = dict(k=k, t=times[k], source=source, **evaluate(u, 20, 125))
        if writer is None:
            writer = csv.DictWriter(f, fieldnames=item, lineterminator="\n")
            writer.writeheader()
        writer.writerow(item)
        f.flush()
