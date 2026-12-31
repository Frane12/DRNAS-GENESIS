"""Weighted Simpson windows for the 49 original probes. Run with BLAS threads=1."""
import json
from pathlib import Path
import numpy as np
from block import run, projection


def measure(rows, nu, params):
    # Compress the gradient probes and pressure together at each time.
    I = len(rows)-1
    pieces = [np.linalg.qr(np.vstack([a[:49], b]).T, mode='r').T
              for _, a, b in rows]
    weight = np.array([info['F']/nu for info, _, _ in rows])
    out = dict(grid=params, windows={})
    for k in (1, 2, 4, 8, 16, 32):
        if I % (2*k):
            continue
        n = I//k
        wt = np.ones(n+1)
        wt[1:-1:2], wt[2:-1:2] = 4, 2
        wt /= 3*I
        paid = np.zeros((2, 2))
        action = 0.
        for start in range(0, I, n):
            idx = range(start, start+n+1)
            b = np.concatenate([np.sqrt(f/weight[i])*pieces[i][-1]
                                for f, i in zip(wt, idx)])
            action += b@b
            for m, power in enumerate((.5, -.5)):
                a = np.hstack([np.sqrt(f)*weight[i]**power*pieces[i][:-1]
                               for f, i in zip(wt, idx)])
                p = projection(a, b)
                paid[m] += (b@b)*np.array([p['fraction'], p['fraction_tol_1e7']])
        if 'action' in out:
            assert abs(out['action']-action) < 1e-11*action
        out['action'] = float(action)
        out['windows'][k] = (paid/action).tolist()
    print(json.dumps(out), flush=True)
    return out


if __name__ == '__main__':
    grids = [(8, 512, 128, 97), (12, 1024, 128, 145), (12, 2048, 256, 161)]
    data = [run(*grid, observer=measure) for grid in grids]
    Path('windows.json').write_text(json.dumps(data, indent=2)+'\n')
