"""Evaluate the predeclared admissible dyadic cutoffs on paired time traces."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

def integrate(t, values):
    return sum((b-a)*(x+y)/2 for a,b,x,y in zip(t,t[1:],values,values[1:]))

def evaluate(data, nu, stride):
    rows = data[::stride]
    assert rows[-1] == data[-1]
    zstar = rows[0]["Z"]
    time = [r["t"] for r in rows]
    low0 = []
    top = []
    baseline = []
    deficit = []
    linear = []
    linear0 = []
    tail_ratios = []
    hit = []
    outside = []
    for r in rows:
        z,q,w = r["Z"],r["Q"],r["W"]
        assert z>0 and q>0 and nu>0
        L = 1+max(0.,math.log(z/zstar))
        limit = 2*(z/zstar)**(1/3)*L**(2/3)
        cuts = [key for key in r if key.startswith("k") and int(key[1:])<=limit]
        highest = max(cuts,key=lambda key:int(key[1:])) if cuts else None
        best = max([0.]+[r[key] for key in cuts])
        d = nu*q
        res0 = max(w-d,0.)
        res = max(w-best-d,0.)
        restop = max(w-(r[highest] if highest else 0.)-d,0.)
        assert res<=res0 and res<=restop
        low0.append(res**2/(d*L**2))
        top.append(restop**2/(d*L**2))
        baseline.append(res0**2/(d*L**2))
        linear.append(res/(z*L))
        linear0.append(res0/(z*L))
        deficit.append(d/z**2)
        tail_ratios.append((w-best)/d)
        hit.append(res>1.e-10*max(1.,abs(w),d,best))
        outside.append(w<=d and res>0)
    J = integrate(time,low0)
    D = integrate(time,deficit)
    I = integrate(time,linear)
    assert not any(outside) and I**2<=J*D+1e-12*max(1.,J*D)
    windows = []
    for i,yes in enumerate(hit):
        if yes:
            if i==0 or not hit[i-1]:
                windows.append([time[i],time[i]])
            else:
                windows[-1][1]=time[i]
    return dict(n=len(rows),positive_sample_windows=windows,max_tail_ratio=max(tail_ratios),baseline_J=integrate(time,baseline),largest_cut_J=integrate(time,top),
                J=J,D=D,I=I,baseline_I=integrate(time,linear0),positive_samples=sum(hit),
                peak_integrand=max(low0),J_half1=integrate(time[:len(time)//2+1],low0[:len(time)//2+1]))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("data",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    result={}
    for info in json.loads((a.data/"sources.json").read_text()):
        case=info["case"]
        path=a.data/(case+".csv")
        assert hashlib.sha256(path.read_bytes()).hexdigest()==info["csv_sha256"]
        with path.open() as f:
            data=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
        assert len(data)==info["times"] and data[0]["t"]==0 and data[-1]["t"]==info["T"]
        result[case]={str(s):evaluate(data,info["nu"],s) for s in (1,2)}
    a.output.write_text(json.dumps(result,indent=2)+"\n")
    for case,v in result.items():
        print(case, v['1'], "coarse J", v['2']['J'])
