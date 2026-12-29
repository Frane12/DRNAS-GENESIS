"""Repeat the original projection/mask rules with identical physical quadrature."""

import hashlib
import io
import json
import sys
import zipfile
from pathlib import Path

import numpy as np

from spatial import BASE, BOOK, HERE, LANES, D, Mesh


def run(folder):
    from combined_threshold_fall_rise_readback import measure

    refs = json.loads(
        (BASE.parent / "nemesis_common_pressure_first_record.json").read_text()
    )["lanes"]
    shape = (160, 120, 240)
    mesh = Mesh(shape, D, workers=3)
    output = {}
    for lane, tag in zip(LANES, ("Primary", "half", "spatial"), strict=True):
        path = folder / (lane + ".zip")
        assert (
            hashlib.sha256(path.read_bytes()).hexdigest()
            == BOOK["source_zip_SHA256"][lane]
        )
        rows = []
        with zipfile.ZipFile(path) as z:
            for r in refs[tag]:
                x = np.load(io.BytesIO(z.read(r["file"])))
                k, u = x["k"], x["u"]
                assert k.shape[0] == u.shape[1] and np.all(k % np.array(D) == 0)
                assert (
                    np.max(np.abs(k)) * 4 < 480
                    and float(x["t"]) == r["t"]
                    and float(x["nu"]) == 1e-8
                )
                assert (
                    hashlib.sha256(np.ascontiguousarray(u).view(np.uint8)).hexdigest()
                    == r["sha"]
                    == str(x["sha"])
                )
                idx = tuple((k[:, j] // d) % shape[j] for j, d in enumerate(D))
                a = np.zeros((3, *mesh.l.shape), complex)
                a[(slice(None), *idx)] = u
                v = measure(mesh, a, r["M"], r)
                rows.append(v)
                print(lane, v["t"], v["r_F"], flush=True)
        output[lane] = rows
        (HERE / "common.json").write_text(
            json.dumps(output, indent=1, allow_nan=False) + "\n"
        )


if __name__ == "__main__":
    run(Path(sys.argv[1]))
