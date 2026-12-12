"""Instantaneous nonlinear projection loss for one band-limited periodic field."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.fft import next_fast_len
from refine import Grid


def projection_loss(v, g, workers=2):
    # For |k_i| < n/3 the quadratic product has support |k_i| <= 2K.
    # Choose an even FFT length with Nyquist strictly above 2K in every axis.
    k = (g.n - 1) // 3
    m = 2 * next_fast_len(2 * k + 1, real=True)
    if np.any(v[:, ~g.mask]):
        raise ValueError("nonzero coefficients outside the input mask")
    h = Grid(m, "f64", workers)
    u = np.zeros((3, *h.k2.shape), dtype=h.comp)
    ix = g.ax % m
    u[:, ix[:, None, None], ix[None, :, None], g.az[None, None, :]] = v
    nonlin, _ = h.raw(u)
    del u
    h.project(nonlin, cut=False)
    nonlin[:, 0, 0, 0] = 0
    inner = (abs(h.k[0]) <= k) & (abs(h.k[1]) <= k) & (h.k[2] <= k)
    power = h.amp(nonlin)
    del nonlin
    outside = h.sum(power * ~inner)
    total = h.sum(power)
    gradients = h.sum(power * h.k2)
    if total == 0 or gradients == 0:
        raise ValueError("zero nonlinear term")
    return dict(padded_n=m, cutoff=k, nonlinear_l2_squared=total,
                omitted_l2_fraction=float(np.sqrt(outside / total)),
                omitted_curl_l2_fraction=float(np.sqrt(h.sum(power * h.k2 * ~inner) / gradients)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkpoint", type=Path)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    with np.load(args.checkpoint, allow_pickle=False) as f:
        n, t, v = int(f["n"]), float(f["t"]), f["v"]
    grid = Grid(n, "f64", args.workers)
    v = v.astype(grid.comp, copy=False)
    result = dict(n=n, t=t, **projection_loss(v, grid, args.workers))
    print(json.dumps(result), flush=True)
    result.update(grid.residual(v))
    print(json.dumps(result), flush=True)
