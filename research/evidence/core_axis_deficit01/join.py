"""Join THRESHOLD01 and VORTEX-AXIS01 only on matched runs, times and full-field invariants."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("archives", type=Path)
parser.add_argument("output", type=Path)
args = parser.parse_args()
args.output.mkdir(exist_ok=True, parents=True)

def records(archive, path):
    return list(csv.DictReader(io.StringIO(archive.read(path).decode())))

provenance = []
for axpath in sorted(args.archives.glob("axes-*.zip")):
    case = axpath.stem.removeprefix("axes-")
    thpath = args.archives / f"threshold-{case}.zip"
    with ZipFile(axpath) as ax, ZipFile(thpath) as th:
        assert ax.testzip() is None and th.testzip() is None
        a, b = [json.loads(z.read("result/summary.json")) for z in (ax, th)]
        assert all(a[k] == b[k] for k in ("N","nu","family","T","dt","E0"))
        full = records(th, "result/energy_trace.csv")
        shadow = records(ax, "result/energy_trace.csv")
        assert len(full) == len(shadow)
        for r, s in zip(full, shadow, strict=True):
            for key in ("t","E","Z","Q"):
                assert abs(float(r[key])-float(s[key])) <= 2e-10*max(1.,abs(float(r[key])))
        bytime = {r["t"]:r for r in full}
        cuts = records(ax, "result/cut_trace.csv")
        data = {}
        for r in cuts:
            t = r["t"]
            s = bytime[t]
            z2 = float(s["Z"])
            assert abs(sum(float(r[f"O{i}"]) for i in (1,2,3))-z2) < 1e-8*z2
            row = data.setdefault(t,dict(t=t,Z=z2/2,Q=s["Q"],W=s["W"]))
            key = "k"+r["K"]
            assert key not in row
            row[key] = sum(float(r[f"stretch{i}"]) for i in (1,2,3))
        path = args.output / f"{case}.csv"
        with path.open("w") as f:
            writer = csv.DictWriter(f, fieldnames=next(iter(data.values())).keys())
            writer.writeheader()
            writer.writerows(data.values())
        provenance.append(dict(case=case,nu=a["nu"],N=a["N"],family=a["family"],T=a["T"],dt=a["dt"],
            max_Qtail=a["max_Qtail"],max_ratio=b["max_ratio"],global_above_threshold=b["intervals"],times=len(data),
            source_checksums={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (axpath,thpath)},
            csv_sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
assert provenance
(args.output/"sources.json").write_text(json.dumps(provenance,indent=2)+"\n")
