"""Sensitivity of the onset to activating a new allowed Fourier cutoff."""
import csv
import json
import math
import sys
from pathlib import Path

def analyze(path, nu):
    with path.open() as f:
        rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
    out={}
    for policy in ("sharp","continuous","no_subtraction"):
        samples=[]
        integrations=[]
        for r in rows:
            z=r['Z']/rows[0]['Z']
            L=1+max(0.,math.log(z))
            cap=2*z**(1/3)*L**(2/3)
            candidates=[0.]
            for key,work in r.items():
                if not key.startswith('k'):
                    continue
                k=int(key[1:])
                if k<=cap and policy!="no_subtraction":
                    factor=1. if policy=="sharp" else min(1.,max(0.,math.log2(cap/k)))
                    candidates.append(factor*work)
            d=nu*r['Q']
            ratio=(r['W']-max(candidates))/d
            net=max(0.,ratio-1)*d
            samples.append((r['t'],ratio))
            integrations.append(net**2/(d*L**2))
        windows=[]
        for i,(t,ratio) in enumerate(samples):
            if ratio>1+1e-10:
                if i==0 or samples[i-1][1]<=1+1e-10:
                    windows.append([t,t])
                else:
                    windows[-1][1]=t
        partial=[(b[0]-a[0])*(x+y)/2 for a,b,x,y in zip(samples,samples[1:],integrations,integrations[1:])]
        total=sum(partial)
        midpoint = samples[-1][0]/2
        late = sum(cost for (t,ratio),cost in zip(samples,partial) if t>=midpoint)
        midshare = late/total if total else None
        out[policy]=dict(J=total,second_half_fraction=midshare,peak=max(r for _,r in samples),windows=windows)
    return out

if __name__=="__main__":
    path=Path(sys.argv[1])
    print(json.dumps(analyze(path,float(sys.argv[2])),indent=2))
