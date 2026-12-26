"""Full-support instantaneous global norm jets for archived Galerkin fields.
Fourier polynomials are taken as smooth periodic initial data; no native cutoff in u_t/u_tt.
No finite differences. Sampled record branch is not a continuous record proof."""
import argparse,hashlib,json,math,tempfile,os
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from scipy import fft
import nemesis_material_event_order3 as R
def moment(a,b,p):
    K=min(a.K,b.K); n=a.n; m=b.n; f=np.fft.fftfreq(n)*n; ix=np.flatnonzero(abs(np.rint(f))<=K); k=np.rint(f[ix]).astype(int); iy=k%m; z=np.arange(K+1); w=np.where(z==0,1.,2.)
    total=0.
    # Common Fourier modes only; self products include entire structural support.
    for i,ka in zip(ix,k):
        k2=ka*ka+k[:,None]**2+z[None,:]**2
        for j in range(3):
            u=a.a[j,i][np.ix_(ix,z)]
            v=b.a[j,ka%m][np.ix_(iy,z)]
            total += np.sum((u.conj()*v).real*k2**p*w,dtype=np.float64)
    return float(total)
def velocity_jets(g,u,nu,td,K):
    fs=[R.make_initial(g,u,td,K)]
    for r in range(2):
        m=R.evenfast(2*(r+2)*K+2); shape=(m,m,m//2+1); KK=R.grid(m); limit=(r+2)*K
        F=R.mm(td,"vjet"+str(r), (3,)+shape);F[:]=0
        print("GLOBAL_JET_STAGE",r,m,flush=True)
        for i in range(3):
            for j in range(i,3):
                for l in range(r+1):
                    if i==j and l>r-l:continue
                    mult=math.comb(r,l)*(2 if i==j and l<r-l else 1)
                    a=R.inv(fs[l],i,m,g.workers)
                    if i==j and l==r-l:a*=a
                    else:
                        b=R.inv(fs[r-l],j,m,g.workers);a*=b;del b
                    Q=fft.rfftn(a,axes=(0,1,2),norm="forward",workers=g.workers,overwrite_x=True);del a
                    for sl,kk,ks in R.slices(m,KK):
                        F[j,sl]-=1j*mult*kk[i]*Q[sl]
                        if i!=j:F[i,sl]-=1j*mult*kk[j]*Q[sl]
                    del Q
        divmax=0.
        for sl,kk,ks in R.slices(m,KK):
            q=sum(kk[j]*F[j,sl] for j in range(3))
            dd=np.divide(q,ks,out=np.zeros_like(q),where=ks>0)
            for j in range(3):F[j,sl]-=kk[j]*dd
            divmax=max(divmax,float(np.max(abs(sum(kk[j]*F[j,sl] for j in range(3))))))
        for j in range(3):
            previous=R.pad(fs[r],j,m)
            for sl,kk,ks in R.slices(m,KK):
                F[j,sl]-=nu*ks*previous[sl];F[j,sl]*=(ks<=limit*limit)
            del previous
        F.flush();fs.append(R.Field(F,m,limit))
        print("GLOBAL_JET_DONE",r,m,divmax,flush=True)
    return fs
def moments(fs):
    a={}
    for p,name in [(0,'E2'),(1,'Z'),(2,'A2')]:
        v=moment(fs[0],fs[0],p)
        vp=2*moment(fs[0],fs[1],p)
        vpp=2*(moment(fs[1],fs[1],p)+moment(fs[0],fs[2],p))
        a[name]=[v,vp,vpp]
    return a
def djet(z,a,M,M1,M2):
    Z,Z1,Z2=z;A,A1,A2=a
    B=1/A;Bp=-A1/A**2;Bpp=2*A1*A1/A**3-A2/A**2
    C=1/(Z*M*M);g=Z1/Z+2*M1/M
    gp=Z2/Z-(Z1/Z)**2+2*M2/M-2*(M1/M)**2
    Cp=-C*g;Cpp=C*(g*g-gp)
    F=B+C;F1=Bp+Cp;F2=Bpp+Cpp
    return dict(d=math.sqrt(F),dprime_over_d=.5*F1/F,dsecond_over_d=.5*F2/F-.25*(F1/F)**2,logdsecond=.5*(F2/F-(F1/F)**2),M=M,Mprime=M1,Msecond=M2)
def preflight():
    n=16;f=np.rint(np.fft.fftfreq(n)*n).astype(int);u=np.zeros((3,n,n,n//2+1),complex)
    # Exact divergence-free two noncollinear interacting modes, full support K=2.
    for k,v in [((1,0,0),[0,1,1j]),((0,1,1),[1,-1,1])]:
        u[:,k[0]%n,k[1]%n,k[2]]=v
        if k[2]==0:u[:,-k[0]%n,-k[1]%n,0]=np.conjugate(v)
    g=SimpleNamespace(n=n,f=f,workers=2);nu=.01;K=2
    with tempfile.TemporaryDirectory() as td:
        fs=velocity_jets(g,u,nu,td,K); a=moments(fs);del fs
    # Independent full dense reference, complex +/- all signs.
    m=16;freq=np.rint(np.fft.fftfreq(m)*m).astype(int);ks=[freq[:,None,None],freq[None,:,None],freq[None,None,:]];k2=sum(k*k for k in ks)
    # Convert exact real grid independent of streamed stages.
    v=np.fft.fftn(np.fft.irfftn(u,s=(n,n,n),axes=(1,2,3),norm='forward'),axes=(1,2,3),norm='forward')
    vv=[v]
    def conv(x,y):
        X=np.fft.ifftn(x,axes=(1,2,3),norm='forward').real;Y=np.fft.ifftn(y,axes=(1,2,3),norm='forward').real
        return np.array([-1j*sum(ks[i]*np.fft.fftn(X[i]*Y[j],norm='forward') for i in range(3)) for j in range(3)])
    for r in range(2):
        q=sum(math.comb(r,l)*conv(vv[l],vv[r-l]) for l in range(r+1))
        dot=sum(ks[j]*q[j] for j in range(3));dd=np.divide(dot,k2,out=np.zeros_like(dot),where=k2>0)
        vv.append(np.array([q[j]-ks[j]*dd-nu*k2*vv[r][j] for j in range(3)]))
    b={}
    for p,name in [(0,'E2'),(1,'Z'),(2,'A2')]:
        I=lambda x,y:float(np.sum((x.conj()*y).real*k2**p))
        b[name]=[I(vv[0],vv[0]),2*I(vv[0],vv[1]),2*(I(vv[1],vv[1])+I(vv[0],vv[2]))]
    err=max(abs(x-y)/max(1,abs(y)) for k in a for x,y in zip(a[k],b[k]))
    assert err<1e-10,(a,b,err)
    print("GLOBAL_JET_PREFLIGHT",json.dumps(dict(streamed=a,dense=b,error=err)),flush=True)
def main(args):
    p=Path(args.input)
    z=np.load(p);u=z["u"];t=float(z["t"]);nu=float(z["nu"]);n=int(z["n"]);cut=int(z["cut"]) if "cut" in z else (n-1)//3
    assert abs(t-args.t)<1e-12
    rawsha=hashlib.sha256(u.tobytes()).hexdigest()
    if args.field:assert rawsha==args.field,(rawsha,args.field)
    if args.filesha:
        hh=hashlib.sha256()
        with p.open('rb') as f:
            while c:=f.read(1024*1024):hh.update(c)
        assert hh.hexdigest()==args.filesha
    u=u[:,:,:,:n//2+1];f=np.rint(np.fft.fftfreq(n)*n).astype(int);g=SimpleNamespace(n=n,f=f,workers=2)
    maxk2=0
    for i,kk in enumerate(f):
        k2=kk*kk+f[:,None]**2+np.arange(n//2+1)[None,:]**2
        active=np.any(u[:,i]!=0,axis=0)
        if active.any():maxk2=max(maxk2,int(k2[active].max()))
    K=math.isqrt(maxk2)+(math.isqrt(maxk2)**2<maxk2)
    assert K<=cut,(K,cut)
    print("GLOBAL_JET_NATIVE",json.dumps(dict(t=t,n=n,nu=nu,cut=cut,K=K,field_sha=rawsha)),flush=True)
    with tempfile.TemporaryDirectory(dir=os.environ.get("RUNNER_TEMP")) as td:
        fs=velocity_jets(g,u,nu,td,K);a=moments(fs);del fs
    Z,Z1,Z2=a["Z"];M=max(Z,args.M)
    # This branch explicitly assumes the actual continuous record equals the sampled record and is active.
    record=djet(a["Z"],a["A2"],Z,Z1,Z2)
    frozen=djet(a["Z"],a["A2"],M,0,0)
    res=dict(t=t,n=n,nu=nu,cut=cut,K=K,field_sha=rawsha,Z0=args.Z0,record_M_sample=M,moments=a,
      energy_identity=a["E2"][1]+2*nu*Z,active_record_conditional=record,frozen_record_conditional=frozen,
      H_from_Zprime=Z1/2,Hprime_from_Zsecond=Z2/2,
      scope="full Fourier instantaneous jets of actual archived periodic polynomial; not continuum field error bound; M branches conditional; no max switching derivative inferred")
    Path(args.output).write_text(json.dumps(res,indent=2))
    print("GLOBAL_JET_RESULT",json.dumps(res),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--preflight",action="store_true");p.add_argument("--input");p.add_argument("--t",type=float);p.add_argument("--field");p.add_argument("--filesha");p.add_argument("--Z0",type=float);p.add_argument("--M",type=float);p.add_argument("--output",default="global_jet.json");a=p.parse_args()
    if a.preflight:preflight()
    else:main(a)
