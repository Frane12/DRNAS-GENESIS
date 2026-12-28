"""Use the published, accepted first doubling Fourier samples."""

import hashlib
import json
import sys
import time
import urllib.request
import zipfile
from pathlib import Path

import numpy as np

from diagnostic import Mesh

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import NEMESIS_dense_Rsharp_second_record_pilot as d
from NEMESIS_material_G_entropy import LANEMAP, B


def run(folder):
    prior = json.loads((ROOT / "nemesis_common_pressure_first_record.json").read_text())
    check = json.loads((ROOT / "material_G_matched_full.json").read_text())
    folder.mkdir(exist_ok=True, parents=True)
    for lane, key in LANEMAP.items():
        path = folder / (lane + ".zip")
        if not path.exists():
            urllib.request.urlretrieve(d.ROOTURL + lane + ".zip", path)
        assert hashlib.sha256(path.read_bytes()).hexdigest() == d.PINS[lane]
        z = zipfile.ZipFile(path)
        N = int(json.loads(z.read("status.json"))["N"])
        grid = d.old.Grid(N)
        diag = d.Diagnostic(grid)
        mesh = Mesh(diag.n, (3, 4, 2), 3)
        rows = []
        for i, p in enumerate(prior["lanes"][key]):
            start = time.monotonic()
            a = d.loadstate(z, grid, p["file"], p)
            uh = np.zeros((3, *mesh.l.shape), complex)
            uh[(slice(None), *diag.idx)] = grid.sparse(a)
            _, vals, split = mesh.evaluate(uh, d.NU, (B, np.sqrt(d.U0), d.Z0))
            old = check["lanes"][lane]["rows"][i]
            assert old["sha"] == p["sha"] and abs(vals["Z"] - p["Z"]) < 1e-8
            error = vals["Jrate"] - old["Jrate"]
            assert abs(error) < 1e-7
            rows.append(
                dict(t=p["t"], sha=p["sha"], J_error=error, **vals, split=split)
            )
            Path(lane + ".json").write_text(
                json.dumps(rows, indent=2, allow_nan=False) + "\n"
            )
            print(lane, i, vals["Jrate"], error, time.monotonic() - start, flush=True)
        assert len(rows) == 15


if __name__ == "__main__":
    run(Path(sys.argv[1]))
