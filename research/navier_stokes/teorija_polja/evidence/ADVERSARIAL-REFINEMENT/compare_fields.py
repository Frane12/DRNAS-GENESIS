"""Compare vector fields at matched times on common physical Fourier modes."""
import argparse
import json
from pathlib import Path

import numpy as np


def read(folder):
    trace = json.loads((folder / "trace.json").read_text())
    with np.load(folder / "checkpoint.npz", allow_pickle=False) as f:
        n, v = int(f["n"]), f["v"]
        if (n != trace["n"] or float(f["t"]) != trace["t"] or float(f["nu"]) != trace["nu"]
                or v.shape != (3,n,n,n//2+1) or not np.isfinite(v).all()):
            raise ValueError(f"inconsistent field {folder}")
    return trace, v


def compare(first, second):
    a, left = read(first)
    b, right = read(second)
    if a["initial_sha256"] != b["initial_sha256"] or a["nu"] != b["nu"] or abs(a["t"]-b["t"])>1e-12:
        raise ValueError("unmatched input, viscosity or time")
    k = (min(a["n"],b["n"])-1)//3
    y = np.arange(-k,k+1)[:,None]
    z = np.arange(k+1)[None,:]
    weights = np.where(z==0,1.,2.)
    sums = {}
    for x in range(-k,k+1):
        # Signed indices align conjugate-symmetric half spectra of unequal size.
        u = left[:,x,y,z].astype(np.complex128)
        v = right[:,x,y,z].astype(np.complex128)
        diff = weights*np.sum(abs(u-v)**2,axis=0)
        ref = weights*np.sum(abs(v)**2,axis=0)
        k2 = x*x+y*y+z*z
        for label, mask in [("sphere_lt_12",k2<12**2), ("sphere_lt_32",k2<32**2),
                            ("common_cube",1)]:
            s = sums.setdefault(label,np.zeros(4))
            s += [np.sum(diff*mask),np.sum(ref*mask),np.sum(diff*k2*mask),np.sum(ref*k2*mask)]
    result = dict(first=first.name,second=second.name,t=a["t"],max_common_component=k)
    for label, (du,u,dw,w) in sums.items():
        result[label] = dict(relative_u_L2=float(np.sqrt(du/u)),
                             relative_grad_u_L2=float(np.sqrt(dw/w)))
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("first",type=Path)
    p.add_argument("second",type=Path,help="reference for relative norms")
    args = p.parse_args()
    print(json.dumps(compare(args.first,args.second),indent=2,allow_nan=False))
