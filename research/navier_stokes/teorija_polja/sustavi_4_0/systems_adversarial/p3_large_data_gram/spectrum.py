"""Small positive eigenvalues, original 49 unscaled columns, one terminal."""
import json
from pathlib import Path
import numpy as np
from block import run

LEVELS = 10.**np.arange(-4, -17, -2)


def measure(rows, nu, params):
    n = len(rows)-1
    wt = np.ones(n+1)
    wt[1:-1:2], wt[2:-1:2] = 4, 2
    wt /= 3*n
    records = []
    for w, (info, probes, force) in zip(wt, rows):
        scale = np.sqrt(info['F']/nu)
        A = scale*probes[:49]
        B = -force/scale
        _, s, v = np.linalg.svd(A, full_matrices=False)
        records.append((s, (v@B)**2*w, w*(B@B)))
    total = sum(r[2] for r in records)
    results = {}
    for tol in (1.e-10, 1.e-12):
        local = 0.
        tail = np.zeros_like(LEVELS)
        loss = tail.copy()
        for s, power, _ in records:
            live = s > tol*s[0]
            lam = s[live]**2
            action = power[live]/total
            local += sum(action)
            tail += (lam <= LEVELS[:, None])@action
            loss += (LEVELS[:, None]/(lam+LEVELS[:, None]))@action
        results[str(tol)] = dict(local=float(local), tail=tail.tolist(), loss=loss.tolist())
    return dict(grid=params, total=float(total), results=results)


if __name__ == '__main__':
    grids = [(8, 512, 128, 97), (12, 1024, 128, 145), (12, 2048, 256, 161)]
    data = []
    for grid in grids:
        d = run(*grid, observer=measure)
        print(d, flush=True)
        data.append(d)
    Path('spectrum.json').write_text(json.dumps(dict(levels=LEVELS.tolist(), runs=data), indent=2)+'\n')
