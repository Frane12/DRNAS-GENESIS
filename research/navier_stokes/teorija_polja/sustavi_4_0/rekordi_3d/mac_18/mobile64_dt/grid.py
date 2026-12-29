"""Spatial control using compatible phase conventions at each threshold."""
import json
from pathlib import Path
import sys
import numpy as np
from align import read, snapshots, full_spectrum


def spec(v,cut):
    n=v.shape[-1]
    k=np.rint(np.fft.fftfreq(n)*n)
    z,y,x=np.meshgrid(k,k,k,sparse=True,indexing="ij")
    u=full_spectrum(v)
    # Component i is evaluated at the positive i-face of each MAC cell.
    for i,d in enumerate([x,y,z]):
        u[i]*=np.exp(-1j*np.pi/n*(x+y+z+d))
    w=(1+x*x+y*y+z*z)**2
    energy=w*np.sum(abs(u)**2,axis=0)
    tail=energy[np.maximum(np.maximum(abs(z),abs(y)),abs(x))>cut].sum()
    ix=np.arange(-cut,cut+1)%n
    return u[(slice(None),)+np.ix_(ix,ix,ix)], np.sqrt(tail/energy.sum())


def compare(coarse,fine):
    c=min(coarse.shape[-1],fine.shape[-1])//2-1
    a,lowtail=spec(coarse,c)
    b,hightail=spec(fine,c)
    k=np.arange(-c,c+1)
    z,y,x=np.meshgrid(k,k,k,sparse=True,indexing="ij")
    def rel(w):
        return np.sqrt(np.sum(w*abs(a-b)**2)/np.sum(w*abs(b)**2))
    return dict(cut=c,L2=rel(1),H2=rel((1+x*x+y*y+z*z)**2),
                tail=[lowtail,hightail])


def assess(first,second,output):
    a,b=read(first),read(second)
    assert a["n"]==64 and b["n"]==96 and a["nu"]==b["nu"]
    assert a["backend"].startswith("GPU") and b["backend"].startswith("CPU")
    assert all(int(float(v["hist"][0]["dt_divisor"]))==1 for v in (a,b))
    def report(which):
        return json.loads((output/which).read_text())
    _,u=snapshots(a,report("forecast_02.json"))
    metrics,v=snapshots(b,report("cpu96_forecast.json"))
    differences={kind:[compare(x,y) for x,y in zip(u[kind],v[kind])] for kind in u}
    assert differences["accepted"][0]["L2"]<1e-6
    return dict(cpu96=metrics,cpu96_sha256=b["sha"],spatial=differences)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    print(json.dumps(assess(sys.argv[1],sys.argv[2],Path(sys.argv[3])),indent=2,allow_nan=False))
