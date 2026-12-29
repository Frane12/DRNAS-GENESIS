"""Logged signals, per-mode checks at the two records and CPU/GPU comparison."""
import csv
import hashlib
import io
import json
from pathlib import Path
import sys
import zipfile

import numpy as np
from forecast import MAC, ip


def digest(path):
    with open(path,"rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def read(path):
    with zipfile.ZipFile(path) as a:
        assert len(a.namelist())==len(set(a.namelist())) and a.testzip() is None
        def csvrows(name):
            return list(csv.DictReader(io.TextIOWrapper(a.open(name+".csv"))))
        def array(name):
            return np.genfromtxt(io.BytesIO(a.read("lab/"+name+".csv")),delimiter=",",names=True)
        s=json.loads(a.read("state.json"))
        n=s["N"]
        hist=csvrows("history")
        divisor=float(hist[0]["dt_divisor"])
        assert n in (32,64,96) and divisor in (1,2)
        assert all(int(r["scene"])==6 and float(r["dt_divisor"])==divisor
                   and int(r["N"])==n and int(r["dim"])==3 for r in hist)
        cfg=dict(s.split("=",1) for s in a.read("lab/transit.txt").decode().splitlines() if "=" in s)
        f=array("feedback")
        d=array("donors")
        d=d[(d["kx"]==1)&(d["ky"]==2)&(d["kz"]==0)]
        np.testing.assert_array_equal(f["k"],d["k"])
        assert len(hist)==len(f)==s["step"]+1==int(cfg["last_k"])+1
        assert cfg["format"]=="MAC18" and f["t"][-1]==4.0
        np.testing.assert_array_equal(f["k"],np.arange(len(f)))
        np.testing.assert_allclose(f["Z"],[2*float(r["enstrophy_mean"]) for r in hist],rtol=1e-10)
        fields={}
        for rec in csvrows("lab/record_fields"):
            raw=a.read("lab/"+rec["file"])
            assert hashlib.sha256(raw).hexdigest()==rec["sha256"]
            fields[int(rec["k"])]=np.frombuffer(raw,"<f4").reshape(-1,n,n,n).astype(float)
        fields[s["step"]]=np.frombuffer(a.read("state.f32"),"<f4").reshape(4,n,n,n).astype(float)
        return dict(n=n,nu=float(cfg["nu_fp32"]),hist=hist,f=f,d=d,fields=fields,
                    hits=list(map(int,array("crossings")["k_hi"])),count=len(a.infolist()),
                    sha=digest(path),name=Path(path).name,backend=hist[-1]["backend"])


def roots(f,v):
    result=[]
    for j in np.flatnonzero(v[1:]*v[:-1]<0):
        dt=f["t"][j+1]-f["t"][j]
        result.append(dict(k_lo=int(j),t_lo=f["t"][j],t_hi=f["t"][j+1],
                           estimate=f["t"][j]-dt*v[j]/(v[j+1]-v[j])))
    return result


def mode_check(run,k):
    grid=MAC(run["n"],run["nu"])
    u=grid.project(run["fields"][k][:3])
    N=grid.advect(u,u)
    v=N-grid.nu*grid.Lh(u)
    dN=grid.advect(u,v)+grid.advect(v,u)
    assert abs(ip(N,u))<1e-10
    modes={}
    U,N,V,D=[np.fft.rfftn(w,axes=grid.axes,norm="forward") for w in (u,N,v,dN)]
    for j in (1,-1,2,-2):
        a,b,c,d=[w[:,0,j,1] for w in (U,N,V,D)]
        z=2*np.vdot(a,b)
        zp=2*(np.vdot(c,b)+np.vdot(a,d))
        drag=2*grid.nu*grid.L[0,j,1]*np.vdot(a,a).real
        modes[str(j)]=dict(F=z.real,imaginary=z.imag,Fprime=zp.real,
                           energy=np.vdot(a,a).real,Eprime=z.real-drag)
        if j==2:
            np.testing.assert_allclose([z.real,zp.real],[run["d"]["F"][k],run["d"]["Fdot"][k]],atol=2e-6)
    return modes


def measure(path):
    a=read(path)
    f,d,h=a["f"],a["d"],a["hist"]
    energy=[float(r["energy_mean"]) for r in h]
    eta=np.array([float(r["h_over_eta"]) for r in h])
    probes={}
    for i in [*a["hits"],len(h)-1]:
        info={key:f[key][i] for key in ("t","Z","Y","Zpp","Q4","dp_rms","action","residual_action")}
        info.update(h_over_eta=eta[i],quality=int(float(h[i]["quality_mask"])),
                    energy=energy[i],F120=d["F"][i],Zpp_minus_Q4=f["Zpp"][i]-f["Q4"][i],
                    modes_1_ky_0=mode_check(a,i))
        probes[str(i)]=info
    i,j=a["hits"]
    edges=f["t"]
    sl=slice(i,j+1)
    below=np.flatnonzero((d["F"][:-1]>0)&(d["F"][1:]<0)&(edges[:-1]>edges[i])&(edges[1:]<=edges[j]))
    assert len(below)==1
    q=below[0]
    sign=roots(f,d["F"])[-1]
    assert sign["k_lo"]==q
    sign["tangent_from_left"]=edges[q]-d["F"][q]/d["Fdot"][q]
    cum=np.trapezoid(f["Z"],edges)
    metrics=dict(file=a["name"],sha256=a["sha"],entries=a["count"],backend=a["backend"],
        steps=len(f)-1,dt_divisor=int(float(h[0]["dt_divisor"])),nu=a["nu"],start_energy=energy[0],
        energy_lost=energy[0]-energy[-1],viscous_loss=a["nu"]*cum,
        energy_quadrature_defect=energy[0]-energy[-1]-a["nu"]*cum,
        Y_reversals=roots(f,f["Y"]),Zpp_reversals=roots(f,f["Zpp"]),F120_reversal=sign,
        max_abs_imag120_between_hits=np.max(abs(d["imag"][sl])),
        F120_net_between_hits=np.trapezoid(d["F"][sl],edges[sl]),
        steps_h_over_eta_gt2=int((eta>2).sum()),first_h_over_eta_gt2=int(np.argmax(eta>2)) if np.any(eta>2) else None,
        records_and_end=probes)
    return metrics


def compare(path,other):
    a,b=read(path),read(other)
    assert a["nu"]==b["nu"] and a["hits"]==b["hits"]
    assert a["fields"].keys()==b["fields"].keys()
    def rel(u,v):
        return np.sqrt(np.sum((u-v)**2)/np.sum(v*v))
    field={}
    for k,u in a["fields"].items():
        v=b["fields"][k]
        g=np.rint(np.fft.fftfreq(a["n"])*a["n"])
        z,y,x=np.meshgrid(g,g,g,sparse=True,indexing="ij")
        weight=1+x*x+y*y+z*z
        def h2sq(w):
            W=np.fft.fftn(w[:3],axes=(-3,-2,-1),norm="forward")
            return np.sum(abs(W*weight)**2)
        field[str(k)]=dict(L2=rel(u[:3],v[:3]),H2_full=np.sqrt(h2sq(u-v)/h2sq(v)),
                           p_L2=rel(u[3],v[3]) if len(u)==4 else None)
    def max_abs(tab,keys):
        return {key:float(np.max(abs(a[tab][key]-b[tab][key]))) for key in keys}
    return dict(mobile=a["sha"],cpu=b["sha"],fields=field,
                feedback_max_abs=max_abs("f",["t","Z","Y","Zpp","Q4","dp_rms","residual_action"]),
                donors_max_abs=max_abs("d",["F","imag","Fdot","imag_dot"]))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    r=measure(sys.argv[1]) if len(sys.argv)==2 else compare(*sys.argv[1:])
    print(json.dumps(r,allow_nan=False,indent=2))

