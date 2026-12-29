"""FP64 MAC replay from the mobile initial field on the archived time grid.

No later velocity or transfer is assimilated. Later observations serve only as
comparisons. The accepted time grid is supplied, so this is not a CFL test.
"""
import csv
import hashlib
import io
import json
from pathlib import Path
import sys
import zipfile

import numpy as np
from forecast import MAC, ip


def replay(path,out):
    with zipfile.ZipFile(path) as a:
        def table(name):
            return list(csv.DictReader(io.TextIOWrapper(a.open("lab/"+name+".csv"))))
        cfg=dict(line.split("=",1) for line in a.read("lab/transit.txt").decode().splitlines() if "=" in line)
        rows=table("feedback")
        hits=[int(r["k_hi"]) for r in table("crossings")]
        ref=[r for r in table("donors") if int(r["ky"])==2]
        n=json.loads(a.read("state.json"))["N"]
        assert n in (32,64,96) and len(rows)==len(ref)==int(cfg["last_k"])+1
        assert len(hits)==2 and 0<hits[0]<hits[1]<len(rows)
        assert cfg["format"]=="MAC18" and float(rows[-1]["t"])==4.0
        assert all(int(r["k"])==i and int(ref[i]["k"])==i for i,r in enumerate(rows))
        samples={}
        for f in table("record_fields"):
            raw=a.read("lab/"+f["file"])
            assert hashlib.sha256(raw).hexdigest()==f["sha256"]
            samples[int(f["k"])]=np.frombuffer(raw,"<f4").reshape(-1,n,n,n)[:3].astype(float)
        samples[len(rows)-1]=np.frombuffer(a.read("state.f32"),"<f4").reshape(-1,n,n,n)[:3].astype(float)

    grid=MAC(n,float(cfg["nu_fp32"]))
    u=grid.project(samples[0])
    x=2*np.pi*np.arange(n)/n
    waves={j:np.exp(-1j*(j*x[:,None]+x[None,:]))/n**3 for j in (1,-1,2,-2)}
    def rhs(v):
        return grid.advect(v,v)-grid.nu*grid.Lh(v)

    records=[]
    errors={}
    for i,row in enumerate(rows):
        if i:
            dt=float(row["dt"])
            np.testing.assert_allclose(dt,float(row["t"])-float(rows[i-1]["t"]),atol=1e-14)
            # SSPRK3 on the solenoidal subspace.
            w=u+dt*du
            w=0.75*u+0.25*(w+dt*rhs(w))
            u=u/3+(2/3)*(w+dt*rhs(w))
        Lu=grid.Lh(u)
        N=grid.advect(u,u)
        du=N-grid.nu*Lu
        entry=dict(k=i,t=float(row["t"]),E=0.5*ip(u,u),Z=ip(u,Lu),Y=2*ip(Lu,du),
                   R2=ip(du-grid.nu*Lu,du-grid.nu*Lu),energy_advection=ip(u,N))
        if i in samples:
            errors[i]=np.sqrt(ip(u-samples[i],u-samples[i])/ip(samples[i],samples[i]))
            print("k",i,"relative L2",errors[i],flush=True)
        for ky,W in waves.items():
            a,b=[(v.sum(axis=1)*W).sum(axis=(1,2)) for v in (u,N)]
            tag=("p" if ky>0 else "m")+str(abs(ky))
            entry["E"+tag]=np.vdot(a,a).real
            entry["F"+tag]=2*np.vdot(a,b).real
        records.append(entry)
    with (out/"curve.csv").open("w") as stream:
        writer=csv.DictWriter(stream,fieldnames=records[0].keys())
        writer.writeheader()
        writer.writerows(records)
    t=np.array([r["t"] for r in records])
    def vec(k):
        return np.array([r[k] for r in records])
    def delta(k,obs,field):
        return np.max(abs(vec(k)-[float(r[field]) for r in obs]))
    defects={k:delta(k,rows,k) for k in ("Z","Y","R2")}
    defects["F120"]=delta("Fp2",ref,"F")
    assert max(errors.values())<2e-5 and defects["F120"]<1e-5
    assert np.max(abs(vec("energy_advection")))<1e-12
    signals={}
    for j in (1,2):
        E=vec(f"Ep{j}")
        F=vec(f"Fp{j}")
        rate=grid.nu*grid.L[0,j,1]
        balance=E[-1]-E[0]-np.trapezoid(F-2*rate*E,t)
        roots=[]
        for i in np.flatnonzero(F[:-1]*F[1:]<0):
            if i<1:
                continue
            roots.append(dict(k=int(i),estimate=t[i]-F[i]*(t[i+1]-t[i])/(F[i+1]-F[i])))
        signals[j]=dict(crossings=roots,energy_peaks=dict(t=t[E.argmax()],E=E.max()),
                        E_at_hits=E[hits].tolist(),F_at_hits=F[hits].tolist(),
                        F_between_hits_min=F[hits[0]:hits[1]+1].min(),
                        F_between_hits_max=F[hits[0]:hits[1]+1].max(),
                        F_symmetry_max_diff=np.max(abs(F-vec(f"Fm{j}"))),
                        energy_balance_trapezoid_error=balance)
    result=dict(source=Path(path).name,method="FP64 MAC SSPRK3, recorded dt only after initial velocity",
                relative_L2=errors,max_abs_defects=defects,signals=signals,
                max_energy_advection=np.max(abs(vec("energy_advection"))),
                R_integral=np.trapezoid(vec("R2")[:hits[1]+1],t[:hits[1]+1]))
    (out/"replay.json").write_text(json.dumps(result,allow_nan=False,indent=2)+"\n")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    replay(sys.argv[1],Path(sys.argv[2]))

