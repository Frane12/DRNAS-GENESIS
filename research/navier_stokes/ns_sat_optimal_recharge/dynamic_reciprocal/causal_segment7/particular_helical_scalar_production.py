"""Four ordered helical input-pair scalar production audit on one archived field.
Same frozen particular annulus. Full generated quadratic support. No R_rem claim."""
import argparse,json,math,hashlib,tempfile,os
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from scipy import fft
import nemesis_material_event_order3 as R
import frozen_scalar_receiver_storage as S
import particular_masked_scalar_shell as P
import particular_full_scalar_radial_qj as QJ
import adaptive_scale_full_moment_jets as J
def helicities(U,m):
    uh=np.array([R.pad(U,j,m) for j in range(3)]);kk=R.grid(m);k2=sum(k*k for k in kk);k=np.sqrt(k2)
    curl=np.array([1j*(kk[1]*uh[2]-kk[2]*uh[1]),1j*(kk[2]*uh[0]-kk[0]*uh[2]),1j*(kk[0]*uh[1]-kk[1]*uh[0])])
    curl=np.divide(curl,k,out=np.zeros_like(curl),where=k>0)
    hp=(uh+curl)/2;hm=(uh-curl)/2
    return [P.inverse(hp,m),P.inverse(hm,m)],uh,float(np.max(abs(hp+hm-uh)))
def pair_source(a,b,m,K):
    kk=R.grid(m);k2=sum(k*k for k in kk);N=np.zeros((3,m,m,m//2+1),complex)
    for i in range(3):
      for j in range(3):N[j]-=1j*kk[i]*P.forward(a[i]*b[j])
    N*=(k2<=4*K*K);q=sum(kk[j]*N[j] for j in range(3));dd=np.divide(q,k2,out=np.zeros_like(q),where=k2>0)
    G=np.array([kk[j]*dd for j in range(3)])
    return N,G
def band_receivers(U,m,Kad):
    M,k2=QJ.full_weight(m);uh=np.array([R.pad(U,j,m) for j in range(3)]);u=P.inverse(uh,m)
    speed=np.sqrt(np.sum(u*u,axis=0));h=u*speed
    split=math.sqrt(P.LAMBDA*Kad)
    full=(k2>=P.LAMBDA**2)&(k2<=Kad**2);low=full&(k2<split**2);high=full&~low
    out=[]
    for name,w in [("full",M*full),("lower",M*low),("upper",M*high)]:
        Tu=P.inverse(uh*w,m);dot=np.sum(u*Tu,axis=0);dot=np.divide(dot,speed,out=np.zeros_like(dot),where=speed>0)
        W=speed*Tu+u*dot;Th=P.inverse(P.forward(h)*w,m);phi=P.forward(W+Th)
        F=float(np.mean(np.sum(h*Tu,axis=0)))
        out.append((name,R.Field(phi,m,m//2-1),F))
    return out,split
def product(phi,N,m,K):
    # N support ≤2K, copy matching phi modes; no product alias across unequal grids.
    return J.moment(phi,R.Field(N,m,2*K),0)
def main(a):
    z=np.load(a.input);u=z["u"];t=float(z["t"]);nu=float(z["nu"]);n=int(z["n"]);assert hashlib.sha256(u.tobytes()).hexdigest()==a.field
    f=np.rint(np.fft.fftfreq(n)*n).astype(int);g=SimpleNamespace(n=n,f=f,workers=2);K=41
    with tempfile.TemporaryDirectory(dir=os.environ.get("RUNNER_TEMP")) as td:
        U=R.make_initial(g,u,td,K);Z=J.moment(U,U,1);A2=J.moment(U,U,2);d=math.sqrt(1/A2+1/Z**3);Kad=max(2*P.LAMBDA,min(P.KBASE,P.KSTAR*P.s**(-P.delta)/d));m=180
        hs,uh,err=helicities(U,m)
        k2=sum(x*x for x in R.grid(m));V=-nu*k2*uh
        bands=[];split=None
        for ng in [180,250]:
            bs,split=band_receivers(U,ng,Kad);bands.append((ng,bs))
        rows=[]
        totalN=np.zeros_like(uh);totalG=np.zeros_like(uh)
        for i,s in enumerate(["+","-"]):
          for j,tau in enumerate(["+","-"]):
            N,G=pair_source(hs[i],hs[j],m,K);totalN+=N;totalG+=G
            for ng,bs in bands:
              for name,phi,F in bs:
                C=product(phi,N,m,K);Pr=-product(phi,G,m,K)
                rows.append(dict(grid=ng,band=name,pair=s+tau,P=Pr,C=C,projected=Pr+C,F=F))
            del N,G
        summary=[]
        for ng,bs in bands:
          for name,phi,F in bs:
            qs=[q for q in rows if q["grid"]==ng and q["band"]==name]
            pc=[q["projected"] for q in qs]
            Vv=product(phi,V,m,K)
            summary.append(dict(grid=ng,band=name,F=F,P=sum(q["P"] for q in qs),C=sum(q["C"] for q in qs),positive_projected=sum(max(0,x) for x in pc),negative_projected=sum(min(0,x) for x in pc),V=Vv,Fprime_fixed=sum(pc)+Vv,direct_P=-product(phi,totalG,m,K),direct_C=product(phi,totalN,m,K)))
        out=dict(t=float(z["t"]),K=K,n=n,pad=m,receiver_split=split,Kad=Kad,helical_reconstruction_error=err,rows=rows,summary=summary,scope="four ordered helical input pairs plus full longitudinal Poisson projection, fixed particular scalar band; quadrature refinement not a continuum certificate, not master R_rem")
        Path(a.output).write_text(json.dumps(out,indent=2));print("HELICAL_SCALAR_RESULT",json.dumps(out),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",required=True);p.add_argument("--field",required=True);p.add_argument("--output",default="helical_scalar.json");main(p.parse_args())
