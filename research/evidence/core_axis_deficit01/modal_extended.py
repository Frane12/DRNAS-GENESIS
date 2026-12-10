"""Run a high-frequency control on the original, pinned VORTEX-AXIS01 integrator."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path
from occupation import evaluate

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("source",type=Path)
p.add_argument("output",type=Path)
p.add_argument("--extended",action="store_true",help="Use exact periodic frequency scaling through physical time 0.5.")
p.add_argument("--horizon",type=float,default=3.0)
p.add_argument("--fine",action="store_true",help="Refine the scaled trajectory on a 96 cubed auxiliary grid.")
a=p.parse_args()
if a.fine and not a.extended:
    p.error("--fine requires --extended")
a.output.mkdir(exist_ok=True,parents=True)
source=a.source.read_text().rstrip("\n")
assert hashlib.sha256(source.encode()).hexdigest()=="ffcd8a75d0e775da824939ef8ea12d605f583174df4d080ff1a074b7bf7c1c43"
# Change only the initial spatial frequencies. Save the independently evaluated
# full Fourier stretching at diagnostic times in the same run as the axis data.
edits={
    "x=2*np.pi*np.arange(N)/N":"x=3*2*np.pi*np.arange(N)/N",
    "rr=diagnostics(e,f,j*dt,U);rows.extend(rr)":"trace[-1]['W']=float(np.sum(q*f))\n        rr=diagnostics(e,f,j*dt,U);rows.extend(rr)",
    "trace.append(dict(t=j*dt,E=E,Z=Z,Q=Q,cfl=cfl":"trace.append(dict(t=j*dt,E=E,Z=Z,Q=Q,W='',cfl=cfl"}
if a.extended:
    # u(x,t)=v(3x,3t); v has viscosity 3*nu. The exact Fourier lattice
    # maps physical cut |k|<=c to auxiliary cut |k|<=c/3.
    del edits["x=2*np.pi*np.arange(N)/N"]
    edits["m=cutmask[c]; L=U*(~m); h=ir(U*m)"]="m=9*q>c*c; L=U*(~m); h=ir(U*m)"
if a.fine:
    edits["cuts=[2**j for j in range(int(math.floor(math.log2(N/4)))+1)]"]="cuts=[1,2,4,8,16,32]"
for before,after in edits.items():
    assert source.count(before)==1, before
    source=source.replace(before,after)
summary={}
with tempfile.TemporaryDirectory() as tmp:
    driver=Path(tmp)/"run.py"
    driver.write_text(source)
    for n in ((96,) if a.fine else (32,48)):
        folder=Path(tmp)/str(n)
        frequency=3 if a.extended else 1
        params=["--nu","0.06","--dt",("0.0015" if a.fine else "0.003"),"--T",str(3*a.horizon),"--sample","0.03"] if a.extended else [
                        "--nu","0.02","--dt","0.001","--T","0.05","--sample","0.005"]
        subprocess.run([sys.executable,str(driver),"--n",str(n),"--family","reference",*params,"--out",str(folder)],
                       stdout=subprocess.DEVNULL,check=True,timeout=18000)
        with (folder/"energy_trace.csv").open() as f:
            paired={r['t']:dict(t=float(r['t'])/frequency,Z=float(r['Z'])*frequency**2/2,Q=float(r['Q'])*frequency**4,W=float(r['W'])*frequency**3)
                    for r in csv.DictReader(f) if r['W']}
        with (folder/"cut_trace.csv").open() as f:
            for r in csv.DictReader(f):
                paired[r['t']]['k'+r['K']]=frequency**3*sum(float(r[f'stretch{i}']) for i in (1,2,3))
        data=list(paired.values())
        volume=(2*math.pi)**3
        first=data[0]
        assert math.isclose(first['W']/volume,432.,rel_tol=1e-12)
        assert math.isclose(first['Q']/volume,81*48.72,rel_tol=1e-12)
        assert max(abs(first[k])/volume for k in ('k1','k2'))<1e-10
        if a.fine:
            assert max(2*(r['Z']/first['Z'])**(1/3)*(1+max(0.,math.log(r['Z']/first['Z'])))**(2/3) for r in data)<=32
        result=evaluate(data,.02,1)
        assert result['positive_samples']>=1 and result['J']>0
        result.update(initial_ratio=first['W']/(.02*first['Q']),
                      max_Qtail=json.loads((folder/"summary.json").read_text())['max_Qtail'])
        result["effective_grid"]=n*frequency
        result["T"]=data[-1]["t"]
        result["samples_step"]=data[1]["t"]-data[0]["t"]
        with (a.output/f"control-{n}.csv").open("w") as f:
            writer=csv.DictWriter(f,fieldnames=data[0].keys());writer.writeheader();writer.writerows(data)
        summary[str(n)]=result
        print(n,result,flush=True)
(a.output/"modal.json").write_text(json.dumps(summary,indent=2)+"\n")
