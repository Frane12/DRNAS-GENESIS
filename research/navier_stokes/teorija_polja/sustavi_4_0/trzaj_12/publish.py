"""Collect compact results. Original raw velocity and pressure are not redistributed."""

import gzip
import shutil
import sys
from pathlib import Path

d = Path(sys.argv[1])
target = Path(__file__).resolve().parent / "data"
target.mkdir(exist_ok=True)
for path in (
    "history.csv.gz",
    "sources.csv.gz",
    "errors.csv.gz",
    "main_residual.csv.gz",
    "half_residual.csv.gz",
    "main_prefixes.csv.gz",
    "half_prefixes.csv.gz",
    "main_heat.csv",
    "half_heat.csv",
    "tangent.csv",
    "tangent_tail.csv",
    "cuts.csv",
    "summary.json",
    "focus1.csv",
    "focus2.csv",
    "focus1.txt",
    "focus2.txt",
):
    shutil.copyfile(d / path, target / path)
shutil.copyfile(d / "native.csv.jet", target / "native_jet.csv")
for tag in ("main", "half"):
    for path, suffix in [
        (tag + ".csv.jet", "_jet.csv.gz"),
        (tag + ".material.csv", "_material.csv.gz"),
        (tag + ".heat.csv", "_pairs.csv.gz"),
    ]:
        with gzip.GzipFile(
            filename=str(target / (tag + suffix)), mode="wb", mtime=0
        ) as f:
            f.write((d / path).read_bytes())
