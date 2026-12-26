"""Actual local W=nu/2|nabla_X delta G|^2, signed W dynamics from native U,V.
Read-only FFT Poisson (all quadratic modes), exact modal endpoint derivatives.
No new simulations, no temporal derivative by finite differences.
"""
import argparse,json,math,hashlib,itertools
from pathlib import Path
import numpy as np
from scipy import fft

def hsh(x):return hashlib.sha256(x.tobytes()).hexdigest()
def invr(a,M):return fft.irfftn(a,s=(M,M,M),norm="forward",workers=2)
def fwdr(a):return fft.rfftn(a,norm="forward",workers=2)
def load_modes(raw):
    N=raw.shape[1];ff=np.rint(fft.fftfreq(N)*N).astype(int);idx=np.where(np.any(raw!=0,axis=0))
    k=np.stack([ff[i] for i in idx],axis=1);v=raw[(slice(None),)+idx].copy()
    K=int(math.ceil(math.sqrt(float(np.max(np.sum(k*k,axis=1))))))
    assert K<=N//3-1,(N,K);return k,v,K
def evaluator(k,v,pos):
    ph=np.exp(1j*(k@pos));k2=np.sum(k*k,axis=1);cache={}
    def ev(ds=(),lap=False):
        key=(tuple(sorted(ds)),lap)
        if key in cache:return cache[key]
        p=ph.copy()
        for d in key[0]:p*=1j*k[:,d]
        if lap:p*=-k2
        if v.ndim==2:val=np.einsum("jl,l->j",v,p,optimize=False).real
        else:val=np.einsum("l,l->",v,p,optimize=False).real
        cache[key]=val;return val
    return ev
def pressure_full(k,v,K):
    M=fft.next_fast_len(4*K+2,real=True)
    while M%2:M=fft.next_fast_len(M+1,real=True)
    assert M>4*K
    f=np.rint(fft.fftfreq(M)*M).astype(np.int32);z=np.arange(M//2+1,dtype=np.int32)
    kk=[f[:,None,None],f[None,:,None],z[None,None,:]]
    half=k[:,2]>=0;idx=tuple(k[half,j]%M for j in range(3));U=np.empty((3,M,M,M))
    for j in range(3):
        F=np.zeros((M,M,M//2+1),complex);F[idx]=v[j,half];U[j]=invr(F,M);del F
    p=np.zeros((M,M,M//2+1),complex);ks=sum(a*a for a in kk)
    for i in range(3):
        for j in range(i,3):
            F=fwdr(U[i]*U[j]);F*=-(1 if i==j else 2)*kk[i]*kk[j];p+=F;del F
    del U
    np.divide(p,ks,out=p,where=ks>0);p[0,0,0]=0
    supp=ks<=(2*K)**2
    # Roundoff outside exact polynomial support is separately recorded.
    leakage=float(np.max(abs(p[~supp]))) if np.any(~supp) else 0.
    idx=np.where(supp);pk=np.stack([f[idx[0]],f[idx[1]],z[idx[2]]],axis=1)
    pv=p[idx]*np.where(idx[2]==0,1.,2.) # no Nyquist nonzero because M>4K.
    del p,ks,supp
    return pk,pv,M,leakage
def endpoint(ev,pe):
    U=ev();G=np.column_stack([ev((j,)) for j in range(3)])
    dG=np.stack([np.column_stack([ev((i,j)) for j in range(3)]) for i in range(3)])
    ddG=np.stack([[np.column_stack([ev((i,j,k)) for k in range(3)]) for j in range(3)] for i in range(3)])
    dLG=np.stack([np.column_stack([ev((i,j),True) for j in range(3)]) for i in range(3)])
    LG=np.column_stack([ev((j,),True) for j in range(3)])
    K=np.array([[pe((i,j)) for j in range(3)] for i in range(3)])
    dK=np.array([[[pe((l,i,j)) for j in range(3)] for i in range(3)] for l in range(3)])
    DF=np.stack([-(dG[i]@G+G@dG[i]) for i in range(3)])
    J=np.stack([np.einsum("l,lxy->xy",G[:,i],dG) for i in range(3)])
    return dict(U=U,G=G,dG=dG,ddG=ddG,dLG=dLG,LG=LG,K=K,dK=dK,DF=DF,J=J)
def main(a):
    file=Path(a.input);z=np.load(file);raw=z["u"];x=z["x"];N=int(z["n"]);t=float(z["t"]);nu=float(z["nu"])
    assert abs(t-a.t)<1e-10
    field,pair=hsh(raw),hsh(x);assert field==a.field and pair==a.pair
    with file.open('rb') as fp:sha=hashlib.file_digest(fp,'sha256').hexdigest()
    sf=file.with_suffix(".sha256")
    if sf.exists():assert sf.read_text().split()[0]==sha
    k,v,K=load_modes(raw);del raw,z
    pk,pv,M,leak=pressure_full(k,v,K)
    e=[endpoint(evaluator(k,v,pos),evaluator(pk,pv,pos)) for pos in x]
    U,V=e;delta=lambda key:U[key]-V[key];T=delta("G");DT=delta("dG");D2T=delta("ddG");LT=delta("LG");DLT=delta("dLG")
    dp=-delta("dK");df=delta("DF");J=delta("J")
    dot=lambda a,b:float(np.sum(a*b))
    Gamma=.5*dot(T,T);W=nu/2*dot(DT,DT);Vd=nu*dot(T,LT)
    lapGamma=dot(T,LT)+dot(DT,DT)
    deformation=nu*dot(DT,df);pressure=nu*dot(DT,dp);transport=-nu*dot(DT,J);dissipation=-nu**2*dot(D2T,D2T)
    L2W=deformation+pressure+transport+dissipation
    diffusion=nu**2*(dot(D2T,D2T)+dot(DT,DLT))
    D2W=nu*dot(DT,df+dp-J+nu*DLT)
    poiss=max(abs(np.trace(E["K"])+np.trace(E["G"]@E["G"])) for E in e)
    dpoiss=max(abs(np.trace(E["dK"][i])+np.trace(E["dG"][i]@E["G"]+E["G"]@E["dG"][i])) for E in e for i in range(3))
    errLT=max(float(np.max(abs(E["LG"]-sum(E["ddG"][i,i] for i in range(3))))) for E in e)
    defsource=-dot(T,U["G"]@U["G"]-V["G"]@V["G"]);psource=-dot(T,delta("K"));GammaPrime=defsource+psource+Vd
    ind=dict(pressure=psource,deformation=defsource,visc_direct=Vd,grad_rate=GammaPrime,grad_loss=2*W)
    identity={"Vd":Vd-(nu*lapGamma-2*W),"D2W":D2W-(L2W+diffusion),"LT_spatial":errLT,"poisson_trace":poiss,"poisson_gradient_trace":dpoiss}
    assert abs(identity["Vd"])<1e-8*max(1.,abs(Vd),abs(2*W))
    assert abs(identity["D2W"])<1e-8*max(1.,abs(D2W),abs(L2W),abs(diffusion))
    scale=max(1.,max(np.max(abs(E["dK"])) for E in e))
    assert dpoiss/scale<1e-7,(dpoiss,scale)
    dx=x[0]-x[1];rho=np.linalg.norm(dx);q=(U["U"]-V["U"])@dx/rho;bb=-q/rho
    result=dict(t=t,n=N,K=K,padding=M,nu=nu,field_sha=field,pair_sha=pair,archive_sha=sha,pressure_outside_support_roundoff=leak,rho=float(rho),q=float(q),b=float(bb),Gamma=Gamma,W=W,Vd=Vd,lapGamma=lapGamma,nu_lapGamma=nu*lapGamma,
      L2W=L2W,L2W_deformation=deformation,L2W_pressure=pressure,L2W_transport_commutator=transport,L2W_dissipation=dissipation,nu_lapW=diffusion,D2W=D2W,
      viscosity_W_raw=nu**2*dot(DT,DLT),GammaPrime=GammaPrime,GammaPrime_components=ind,identity=identity,
      endpoints=[{k:v.tolist() for k,v in E.items()} for E in e])
    check={"grad_rate":"grad_rate","pressure":"pressure","self":"deformation","visc_direct":"visc_direct","grad_loss":"grad_loss"}
    if a.trace:
        rows=[json.loads(l) for l in Path(a.trace).read_text().splitlines() if l.strip()]
        rr=next(r for r in rows if abs(r["t"]-t)<1e-10)
        assert rr["hash"]==field and rr["pairSha"]==pair
        err={key:abs(rr[key]-ind[tag])/max(1.,abs(rr[key])) for key,tag in check.items() if key in rr}
        assert max(err.values(),default=0)<1e-7,err
        result["archived_diagnostic_scaled_errors"]=err
    Path(a.output).write_text(json.dumps(result,indent=2,allow_nan=False))
    print("W_NATIVE_RESULT",json.dumps({k:v for k,v in result.items() if k!="endpoints"},allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",required=True);p.add_argument("--t",type=float,required=True);p.add_argument("--field",required=True);p.add_argument("--pair",required=True);p.add_argument("--trace");p.add_argument("--output",default="w_native.json");main(p.parse_args())
