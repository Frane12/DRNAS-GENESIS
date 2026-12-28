#!/usr/bin/env python3
"""Read-only interband diagnostics on hash-pinned archived first-record Fourier fields.
No evolution. Periodic volume means, FULL Z; normalized signed rate = 2(P-D)/M.
Run with local ZIP, original pinned pressure ledger JSON, and lane Primary/half/spatial.
The default reproduces 15 primary samples; --controls selects .03,.04,terminal.
"""
import argparse, io, zipfile, json, hashlib, numpy as np
from scipy import fft
PINS={"Primary":"0607aac186e4c5ca20ace438048ebd4ce31320508b5e7c18b55f995fe3578c06",
      "half":"880b7dd0be2a23fc135222a8d24ea85ebbe991f794ea0cc956d83fc7085fa31d",
      "spatial":"74260996bd7ef00491fcb5689001322aee621be390e6e3af6a55bb944eadec05"}
ap=argparse.ArgumentParser()
ap.add_argument("zip"); ap.add_argument("ledger"); ap.add_argument("lane",choices=PINS)
ap.add_argument("--controls",action="store_true"); args=ap.parse_args()
raw=open(args.zip,"rb").read(); assert hashlib.sha256(raw).hexdigest()==PINS[args.lane]
z=zipfile.ZipFile(io.BytesIO(raw)); refs=json.load(open(args.ledger))["lanes"][args.lane]
Z0=refs[0]["Z"]
a0=np.load(io.BytesIO(z.read("terminal.npz"))); cut=int(a0["cut"]); nu=float(a0["nu"]); kf=a0["k"]
ds=(3,4,2); shape=tuple(2*fft.next_fast_len((3*cut+1+2*d-1)//(2*d)) for d in ds)
assert all(d*n>3*cut for d,n in zip(ds,shape))
f=[np.rint(d*fn(n,1/n)) for d,fn,n in zip(ds,(fft.fftfreq,fft.fftfreq,fft.rfftfreq),shape)]
k=np.meshgrid(*f,indexing="ij",sparse=True); l=sum(x*x for x in k)
idx=tuple((kf[:,j]//d)%shape[j] for j,d in enumerate(ds)); w=np.full(l.shape[-1],2.); w[0]=w[-1]=1.
assert np.all(kf%np.array(ds)==0)
def inv(a): return fft.irfftn(a,s=shape,axes=(-3,-2,-1),norm="forward",workers=2)
def calc(a):
    s=abs(a)**2*w; U=float(s.sum()); Z=float((s*l).sum()); D=nu*float((s*l*l).sum()); q=inv(a)
    A=np.stack([inv(1j*ki*a) for ki in k],axis=1)
    G=np.einsum("ij...,j...->i...",A,q,optimize=False); S=(A+A.swapaxes(0,1))/2
    P=-float((inv(l*a)*G).sum(axis=0).mean())
    pb=-4/3*float(np.einsum("ij...,jk...,ki...->...",S,S,S,optimize=False).mean()); bN=0.
    for i in range(3):
        ui=s[i].sum(); zi=(s[i]*l).sum()
        if ui>0: bN+=np.sqrt((inv((l-zi/ui)*a[i])**2).mean()*(G[i]*G[i]).mean())
    return dict(U=U,Z=Z,D=D,P=P,Pbt=pb,bN=float(bN/D) if D else None),S,G
rows=[]
for r in refs:
    if args.controls and not (abs(r["t"]-.03)<1e-12 or abs(r["t"]-.04)<1e-12 or r is refs[-1]): continue
    aa=np.load(io.BytesIO(z.read(r["file"]))); u=aa["u"]
    assert hashlib.sha256(np.ascontiguousarray(u).view(np.uint8)).hexdigest()==r["sha"]==str(aa["sha"])
    assert np.array_equal(aa["k"],kf) and abs(float(aa["t"])-r["t"])<1e-12 and float(aa["nu"])==nu
    a=np.zeros((3,*l.shape),complex); a[(slice(None),*idx)]=u
    tot,S,G=calc(a); assert abs(tot["U"]-r["U"])<1e-8 and abs(tot["Z"]-r["Z"])<1e-7
    out={"t":r["t"],"M":r["M"],"sha":r["sha"],"total":tot,"cuts":[]}
    for K0 in (4.,8.,16.,32.):
        K=K0*(r["M"]/Z0)**.4; v=a*(l>=K*K); h,Sh,Gh=calc(v); Sl=S-Sh
        def tr(x,y,q): return float(np.einsum("ij...,jk...,ki...->...",x,y,q,optimize=False).mean())
        mix=-4*(tr(Sl,Sh,Sh)+tr(Sl,Sh,Sl)+tr(Sl,Sl,Sl)/3)
        bound=4/np.sqrt(6)*float(np.sqrt((Sl*Sl).sum(axis=(0,1))).max())*(h["Z"]+(tot["Z"]-h["Z"])/3)/2
        prec=-float((inv(l*v)*G).sum(axis=0).mean())
        out["cuts"].append(dict(K0=K0,K=K,mixed=tot["P"]-h["P"],mix_direct=mix,bound=bound,
            Prec=prec,Yhigh_frozen_cut=2*(prec-h["D"]),weighted_signed=2*(h["P"]-h["D"])/r["M"],
            weighted_open=2*max(h["P"]-h["D"],0)/r["M"],**h))
        del v,Sh,Gh,Sl
    rows.append(out)
summary={}
if not args.controls:
    t=[r["t"] for r in rows]
    for i,K0 in enumerate((4,8,16,32)):
        c=[r["cuts"][i] for r in rows]
        trap=lambda xs:float(np.trapezoid(xs,x=t))
        summary[str(K0)]=dict(
          signed=trap([x["weighted_signed"] for x in c]),open=trap([x["weighted_open"] for x in c]),
          mixed=trap([2*x["mixed"]/r["M"] for x,r in zip(c,rows)]),
          lowD=trap([2*(r["total"]["D"]-x["D"])/r["M"] for x,r in zip(c,rows)]))
print(json.dumps({"scope":"numerical periodic readback, not H2 gate or continuum certification","rows":rows,"summary":summary},indent=2,allow_nan=False))
