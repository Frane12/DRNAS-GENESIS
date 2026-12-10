"""Measure record gain and sample-based occupation, including separate return episodes."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import numpy as np

def measure(path):
    opener=gzip.open if path.suffix=='.gz' else open
    with opener(path,'rt') as f:
        rows=list(csv.DictReader(f))
    x={k:np.array([float(r[k]) for r in rows]) for k in rows[0]}
    t=x['t']; z=x['Z']; h=np.maximum.accumulate(z)
    up=(x['W']-.02*x['Q'])>0
    active=(z==h)&up
    zpeak=float(max(z))
    stats={"peak_Z":zpeak,"peak_t":float(t[np.argmax(z)]),"T":float(t[-1])}
    for key,cost in [('ratio','J_rate'),('ratio_soft','J_soft_rate')]:
        hot=np.flatnonzero(x[key]>1)
        groups=np.split(hot,np.flatnonzero(np.diff(hot)>1)+1) if len(hot) else []
        windows=[]
        for g in groups:
            l,r=int(g[0]),int(g[-1]); right=min(r+1,len(t)-1); left=max(l-1,0)
            iz=np.arange(left,right+1)
            windows.append({"first_sample":float(t[l]),"last_sample":float(t[r]),
                        "right_bracket":float(t[right]),
                        "record_samples":int(active[g].sum()),"hot_samples":len(g),
                        "max_relative_to_record_in_bracket":float(max(z[iz]/h[iz])),
                        "cost":float(np.trapezoid(x[cost][iz],t[iz]))})
        stats[key]={"J":float(np.trapezoid(x[cost],t)),"sampled_J_record":float(np.trapezoid(x[cost]*active,t)),
                    "windows":windows}
    return stats

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('paths',nargs='+',type=Path)
    p.add_argument('--out',type=Path);a=p.parse_args()
    res={p.name if p.suffix=='.gz' else p.parent.name:measure(p) for p in a.paths}
    s=json.dumps(res,indent=2)+"\n"
    if a.out:a.out.write_text(s)
    else:print(s)
