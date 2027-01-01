"""Common paths, strict data handling and local imports."""
from pathlib import Path
import hashlib
import json
import sys
import os

ROOT = Path(__file__).resolve().parent
V = ROOT / "vendor"
JOINT = ROOT.parents[4] / "runtime/core/integration/fluid3d"
sys.path.insert(0, str(JOINT.parent))
for p in (V, V / "genesis", V / "sat", V / "capture08", V / "capture10"):
    sys.path.insert(0, str(p))
import nhc

def read(path):
    return nhc.strict_json(Path(path).read_text(encoding="utf-8"))

def save(path, data):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False)
                   + "\n", encoding="utf-8")
    os.replace(tmp, path)

def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()

def require(ok, msg):
    if not ok:
        raise ValueError(msg)
