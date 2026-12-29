"""Refine the first observed late sign switch with actual stored checkpoints."""

import csv
import subprocess
import sys
from pathlib import Path

d = Path(sys.argv[1]).resolve()
with (d / "main.csv.jet").open() as f:
    rows = list(csv.DictReader(f))
i = next(i for i, row in enumerate(rows) if float(row["LuJ"]) > 0)
left, right = int(rows[i - 1]["k"]), int(rows[i]["k"])
print(left, right)
for sub in [1, 2]:
    with (d / f"focus{sub}.csv").open("w") as f, (d / f"focus{sub}.txt").open("w") as e:
        subprocess.run(
            ["./refine", str(left), str(right), str(sub)],
            stdout=f,
            stderr=e,
            cwd=d,
            check=True,
        )
