"""Recompute the cutoff comparisons on archived pairs and the refined periodic control."""
import json
from pathlib import Path
from cutoff_check import analyze

here=Path(__file__).resolve().parent
data=here.parent/"data"
manifest=json.loads((data/"sources.json").read_text())
result={r["case"]:analyze(data/(r["case"]+".csv"),r["nu"]) for r in manifest}
for path in sorted(here.glob("control-*.csv")):
    result[path.stem]=analyze(path,.02)
print(json.dumps(result,indent=2))
