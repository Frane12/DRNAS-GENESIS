"""Frozen particular scalar receiver test, NOT the master R_rem operator.
Full periodic NS velocity/Poisson on archived field, exact quadratic support 2K.
h=|u|u. Non-polynomial quadrature evaluated independently at two grids.
"""
import argparse,json,math,hashlib,tempfile,os
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from scipy import fft
import nemesis_material_event_order3 as R
import adaptive_scale_full_moment_jets as J
from scipy.special import expit
def chi(x):
    y=np.ones_like(x)
    y[x>=2]=0
    q=(x>1)&(x<2);a=x[q]-1;b=2-x[q]
    y[q]=expit(1/a-1/b)
    return y
def dlogcut(x):
    y=np.zeros_like(x);q=(x>1)&(x<2);a=x[q]-1;b=2-x[q];c=expit(1/a-1/b)
    y[q]=x[q]*c*(1-c)*(1/a**2+1/b**2)
    return y
def make_nonlinear(g,u,nu,td,K):
    f=R.make_initial(g,u,td,K)
    m=R.evenfast(4*K+2);shape=(m,m,m//2+1);KK=R.grid(m)
    N=R.mm(td,"advection",(3,)+shape);N[:]=0
    for i in range(3):
        for j in range(i,3):
            a=R.inv(f,i,m,g.workers)
            if i==j:a*=a
            else:
                b=R.inv(f,j,m,g.workers);a*=b;del b
            Q=fft.rfftn(a,axes=(0,1,2),norm="forward",workers=g.workers,overwrite_x=True);del a
            for sl,kk,k2 in R.slices(m,KK):
                N[j,sl]-=1j*kk[i]*Q[sl]
                if i!=j:N[i,sl]-=1j*kk[j]*Q[sl]
            del Q
    G=R.mm(td,"pressure_gradient",(3,)+shape);G[:]=0
    V=R.mm(td,"viscosity",(3,)+shape);V[:]=0
    U1=R.mm(td,"u_t",(3,)+shape);U1[:]=0
    maximum_residual=0.
    for sl,kk,k2 in R.slices(m,KK):
        q=sum(kk[j]*N[j,sl] for j in range(3))
        dd=np.divide(q,k2,out=np.zeros_like(q),where=k2>0)
        for j in range(3):
            N[j,sl]*=(k2<=4*K*K)
            G[j,sl]=kk[j]*dd*(k2<=4*K*K)
    for j in range(3):
        old=R.pad(f,j,m)
        for sl,kk,k2 in R.slices(m,KK):
            V[j,sl]=-nu*k2*old[sl]
            U1[j,sl]=N[j,sl]-G[j,sl]+V[j,sl]
        del old
    for sl,kk,k2 in R.slices(m,KK):maximum_residual=max(maximum_residual,float(np.max(abs(sum(kk[j]*U1[j,sl] for j in range(3))))))
    for ff in [N,G,V,U1]:ff.flush()
    return f,R.Field(N,m,2*K),R.Field(G,m,2*K),R.Field(V,m,K),R.Field(U1,m,2*K),maximum_residual
def inv_filter(field,j,m,mode,cap,workers):
    arr=R.pad(field,j,m)
    if mode!="none":
        KK=R.grid(m)
        for sl,kk,k2 in R.slices(m,KK):
            rr=np.sqrt(k2)
            w=(chi(rr/cap)-chi(rr)) if mode=="T" else dlogcut(rr/cap)
            arr[sl]*=w
    return fft.irfftn(arr,s=(m,m,m),axes=(0,1,2),norm="forward",workers=workers,overwrite_x=True)
def quadrature(u,N,G,V,U1,m,cap,td,workers):
    shape=(m,m,m);store=lambda name:np.memmap(Path(td)/(name+".real"),dtype=np.float64,mode="w+",shape=(3,)+shape)
    ur=store("u"+str(m));tu=store("Tu"+str(m));W=store("DhTu"+str(m))
    speed=np.zeros(shape);dot=np.zeros(shape)
    for j in range(3):
        ur[j]=inv_filter(u,j,m,"none",cap,workers)
        tu[j]=inv_filter(u,j,m,"T",cap,workers)
        speed+=ur[j]**2;dot+=ur[j]*tu[j]
    np.sqrt(speed,out=speed)
    dot=np.divide(dot,speed,out=np.zeros_like(dot),where=speed>0)
    F=0.;move=0.
    for j in range(3):
        W[j]=speed*tu[j]+ur[j]*dot
        F+=float(np.mean(speed*ur[j]*tu[j]))
        v=inv_filter(u,j,m,"dT",cap,workers)
        move+=float(np.mean(speed*ur[j]*v));del v
    del tu,dot
    out=dict(grid=m,F=F,move_per_logK=move)
    for name,v,sgn in [("transport",N,1.),("pressure",G,-1.),("visc",V,1.),("direct",U1,1.)]:
        x1=x2=0.
        for j in range(3):
            a=inv_filter(v,j,m,"none",cap,workers);x1+=sgn*float(np.mean(W[j]*a));del a
            a=inv_filter(v,j,m,"T",cap,workers);x2+=sgn*float(np.mean(speed*ur[j]*a));del a
        out[name+"_Dh"]=x1;out[name+"_T"]=x2;out[name]=x1+x2
    out["signed_identity_residual"]=out["direct"]-out["transport"]-out["pressure"]-out["visc"]
    del ur,W,speed
    for stem in ["u","Tu","DhTu"]:(Path(td)/(stem+str(m)+".real")).unlink(missing_ok=True)
    return out
def main(a):
    p=Path(a.input);z=np.load(p);raw=z["u"];t=float(z["t"]);nu=float(z["nu"]);n=int(z["n"]);cut=int(z["cut"]) if "cut" in z else (n-1)//3
    if a.field:assert hashlib.sha256(raw.tobytes()).hexdigest()==a.field
    if a.filesha:
        hh=hashlib.sha256()
        with p.open('rb') as f:
            while c:=f.read(1024*1024):hh.update(c)
        assert hh.hexdigest()==a.filesha
    u=raw[:,:,:,:n//2+1];f=np.rint(np.fft.fftfreq(n)*n).astype(int);g=SimpleNamespace(n=n,f=f,workers=2)
    maxk2=0
    for i,kk in enumerate(f):
        k2=kk*kk+f[:,None]**2+np.arange(n//2+1)[None,:]**2;active=np.any(u[:,i]!=0,axis=0)
        if active.any():maxk2=max(maxk2,int(k2[active].max()))
    K=math.isqrt(maxk2)+(math.isqrt(maxk2)**2<maxk2);assert K<=cut
    with tempfile.TemporaryDirectory(dir=os.environ.get("RUNNER_TEMP")) as td:
        U,N,G,V,U1,res=make_nonlinear(g,u,nu,td,K)
        Z=J.moment(U,U,1);A2=J.moment(U,U,2);Zp=2*J.moment(U,U1,1);Ap=2*J.moment(U,U1,2)
        M=max(Z,a.M);d=math.sqrt(1/A2+1/(Z*M*M));cap=max(2,min(256,1/d));B=1/A2;C=1/(Z*M*M)
        sig_active=.5*(B*Ap/A2+C*(Zp/Z+2*Zp/Z))/(B+C)
        sig_frozen=.5*(B*Ap/A2+C*Zp/Z)/(B+C)
        sig_active=sig_active if 2<1/d<256 else 0.;sig_frozen=sig_frozen if 2<1/d<256 else 0.
        out=dict(t=t,n=n,nu=nu,K=K,cut=cut,Z=Z,A2=A2,Zprime=Zp,A2prime=Ap,H=Zp/2,M_sample=M,d=d,cap=cap,divergence_ut=res,sigma_active_conditional=sig_active,sigma_frozen_conditional=sig_frozen,quadrature=[])
        print("SCALAR_NATIVE",json.dumps(out),flush=True)
        for grid in sorted(set([R.evenfast(4*K+2),R.evenfast(6*K+2)])):
            q=quadrature(U,N,G,V,U1,grid,cap,td,g.workers)
            q["move_active_conditional"]=sig_active*q["move_per_logK"];q["move_frozen_conditional"]=sig_frozen*q["move_per_logK"]
            q["Fprime_active_conditional"]=q["direct"]+q["move_active_conditional"];q["Fprime_frozen_conditional"]=q["direct"]+q["move_frozen_conditional"]
            out["quadrature"].append(q);print("SCALAR_QUADRATURE",json.dumps(q),flush=True)
        out["scope"]="particular frozen C-infinity radial scalar receiver; full true Poisson gradient; not original masked R_rem; sampled M branch conditional; no continuum quadrature certification"
        Path(a.output).write_text(json.dumps(out,indent=2));print("SCALAR_STORAGE_RESULT",json.dumps(out),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",required=True);p.add_argument("--field");p.add_argument("--filesha");p.add_argument("--M",type=float,required=True);p.add_argument("--output",default="scalar_result.json");main(p.parse_args())
