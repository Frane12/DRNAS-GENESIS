"""Evaluate saved states on a separate zero-padded grid, M>4K."""

import json
import sys
import time
from pathlib import Path

import numpy as np

from experiment import NU, Mesh


def expand(a, m):
    K = a.shape[-1] - 1
    assert m > 4 * K
    ix = np.arange(-K, K + 1)
    out = np.zeros((3, m, m, m // 2 + 1), complex)
    out[:, ix[:, None], ix[None, :], : K + 1] = a
    return out


def run(base, n, m, half):
    tag = f"n{n}_h{half}"
    history = json.loads(Path(tag + "_history.json").read_text())
    out = Path(tag + f"_m{m}.json")
    mesh = Mesh((m,) * 3)
    refs = None
    rows = []
    for h in history:
        if not h["save"]:
            continue
        start = time.monotonic()
        a = np.load(base / f"{tag}_{round(800 * h['t'])}.npy")
        refs, v, split = mesh.evaluate(expand(a, m), NU, refs)
        assert abs(v["Z"] - h["Z"]) < 1.0e-10 and abs(v["U"] - h["U"]) < 1.0e-12
        rows.append(dict(t=h["t"], b=refs[0], **v, split=split))
        out.write_text(json.dumps(rows, indent=1, allow_nan=False) + "\n")
        print(tag, m, h["t"], time.monotonic() - start, flush=True)


if __name__ == "__main__":
    base = Path(sys.argv[1])
    half = int(sys.argv[2])
    for n, m in [(48, 64), (64, 90)]:
        run(base, n, m, half)
