"""Summarize sampled returns, their quadratures and consistency of both balances."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np

def analyze(path):
    with path.open() as stream:
        r=list(csv.DictReader(stream))
    a={k:np.array([float(v[k]) for v in r]) for k in r[0]}
    t=a["t"]
    assert t[0]==0 and np.all(np.diff(t)>0)
    def trap(f):
        return float(np.trapezoid(f,t))
    out={}
    for key,cost in [("ratio","J_rate"),("ratio_soft","J_soft_rate")]:
        rr=a[key]
        active=np.flatnonzero(rr>1.)
        groups=np.split(active,np.flatnonzero(np.diff(active)>1)+1) if len(active) else []
        windows=[]
        for g in groups:
            l,r=int(g[0]),int(g[-1])
            def cross(i,j):
                return float(t[i]+(1-rr[i])*(t[j]-t[i])/(rr[j]-rr[i]))
            windows.append(dict(first=float(t[l]),last=float(t[r]),left_est=cross(l-1,l) if l else None,
                            right_est=cross(r,r+1) if r+1<len(t) else None,
                            bracket_after=float(t[r+1]) if r+1<len(t) else None,
                            J=float(np.trapezoid(a[cost][max(0,l-1):min(len(t),r+2)],t[max(0,l-1):min(len(t),r+2)]))))
        out[key]={"windows":windows,"J":trap(a[cost]),"rho_max":float(max(rr))}
    # E uses the period-box integral; Z is half enstrophy in physical coordinates.
    energy_err=a['E'][-1]-a['E'][0]+.04*trap(a['Z'])
    change=a['W']-.02*a['Q']
    enst_err=a['Z'][-1]-a['Z'][0]-trap(change)
    near=np.flatnonzero(a['Z_over_gate']<1)
    out.update(energy_balance_relative=energy_err/a['E'][0],enstrophy_balance_relative=enst_err/a['Z'][0],
               T=float(t[-1]),Z_end=float(a['Z'][-1]),Z_over_gate_end=float(a['Z_over_gate'][-1]),
               max_Qtail=float(max(a['qtail'])),first_below=float(t[near[0]]) if len(near) else None)
    return out

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("traces",nargs="+",type=Path);p.add_argument("--out",type=Path)
    args=p.parse_args()
    states={path.parent.name:analyze(path) for path in args.traces}
    data=json.dumps(states,indent=2)+"\n"
    if args.out:
        args.out.write_text(data)
    else:
        print(data)
