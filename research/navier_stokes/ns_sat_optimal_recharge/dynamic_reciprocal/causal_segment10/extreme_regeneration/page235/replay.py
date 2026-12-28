"""Re-run the exact supplied seed 35 scripts only for the known archive."""

import csv
import hashlib
import io
import json
import subprocess
import sys
import zipfile
from pathlib import Path

PIN = "dc310abea51ced1141e44a0522d1669dbeadcba441bceeaa9ae7aa2cd4e75d87"


def sha(blob):
    return hashlib.sha256(blob).hexdigest()


def run(src, work):
    raw = Path(src).read_bytes()
    if sha(raw) != PIN:
        raise ValueError(
            "This runner only supports the audited DRNAS_3DNS_test_235.zip"
        )
    work.mkdir(parents=True, exist_ok=False)
    report = {"archive_sha256": PIN, "source": {}, "runs": {}}
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        for name in ("ns.py", "search.py", "audit.py"):
            data = z.read(name)
            (work / name).write_bytes(data)
            report["source"][name] = sha(data)

        def execute(*args):
            return subprocess.check_output(
                [sys.executable, "-I", *args], cwd=work, text=True
            )

        report["search"] = execute("search.py").strip()
        names = sorted(
            f
            for f in z.namelist()
            if f.endswith(("_35_48_0.001.csv", "_35_72_0.001.csv", "_35_96_0.001.csv"))
        )
        assert len(names) == 3
        for f in names:
            execute("ns.py", *f[:-4].split("_"))
            fresh = (work / f).read_bytes()
            archived = z.read(f)
            report["runs"][f] = {
                "original": sha(archived),
                "replay": sha(fresh),
                "identical": fresh == archived,
            }
        execute("audit.py")
        old = {
            (r["run"], r["c"]): r
            for r in csv.DictReader(io.StringIO(z.read("summary.csv").decode()))
        }
        with (work / "summary.csv").open() as stream:
            for r in csv.DictReader(stream):
                tag = r["run"], r["c"]
                assert old[tag] == r, tag
                report["runs"][tag[0]].setdefault("summary", {})[tag[1]] = {
                    k: float(v) for k, v in r.items() if k not in ("run", "c")
                }
    assert all(
        r["identical"] and len(r["summary"]) == 3 for r in report["runs"].values()
    )
    Path("replay.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    run(sys.argv[1], Path(sys.argv[2]))
