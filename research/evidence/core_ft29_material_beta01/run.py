"""Material vorticity-rate audit on periodic Fourier-Galerkin NS.
Pressure is Galerkin-filtered; closure defect is measured, not suppressed.
No R3 or rigorous continuum certificate is claimed.
"""
import argparse, csv, json
from pathlib import Path
import numpy as np
from scipy.fft import fftn, ifftn

def run(n,dt,nu,case,end,out):
    k=np.fft.fftfreq(n,1/n)
    K=np.array(np.meshgrid(k,k,k,indexing="ij"))
    k2=np.sum(K*K,axis=0); safe=np.where(k2==0,1,k2)
    mask=np.max(abs(K),axis=0)<n/3
    def ft(x): return fftn(x,axes=(-3,-2,-1),workers=1)/n**3
    def inv(x): return (ifftn(x,axes=(-3,-2,-1),workers=1)*n**3).real
    def cross(a,b): return np.cross(a,b,axisa=0,axisb=0,axisc=0)
    def proj(u): return (u-K*np.sum(K*u,axis=0)/safe)*mask
    def curl(u): return 1j*cross(K,u)
    def grad(u): return 1j*u[:,None]*K[None]
    def hess(u): return -u[:,None,None]*K[None,:,None]*K[None,None,:]
    def rhs(u): return proj(ft(cross(inv(u),inv(curl(u)))))-nu*k2*u
    def tangent(u,v):
        return proj(ft(cross(inv(v),inv(curl(u)))+cross(inv(u),inv(curl(v)))))-nu*k2*v
    x,y,z=np.meshgrid(*(np.arange(n)*2*np.pi/n,)*3,indexing="ij")
    if case=="tg":
        U=proj(ft(np.array([np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),np.zeros_like(x)])))
    elif case=="shear":
        U=proj(ft(np.array([np.sin(y),np.zeros_like(y),np.zeros_like(y)])))
    else:
        rng=np.random.default_rng(20261212); m=12
        a=fftn(rng.normal(size=(3,m,m,m)),axes=(-3,-2,-1))/m**3
        idx=np.fft.fftfreq(m,1/m).astype(int); U=np.zeros((3,n,n,n),complex)
        for i,j,l in np.ndindex(m,m,m):
            if max(abs(idx[i]),abs(idx[j]),abs(idx[l]))<=3:
                U[:,idx[i]%n,idx[j]%n,idx[l]%n]=a[:,i,j,l]
        U=proj(U); U[:,0,0,0]=0
    U/=np.sqrt(np.sum(abs(U)**2))
    rng=np.random.default_rng(20261211)
    X=rng.uniform(0,2*np.pi,(12,3))
    if case=="shear": X[:,1]=np.linspace(.1,1.1,len(X))
    def sample(a,X):
        ex,ey,ez=[np.exp(1j*X[:,j,None]*k[None,:]) for j in range(3)]
        return np.einsum("...abc,pa,pb,pc->p...",a,ex,ey,ez,optimize=True).real
    def dot(a,b): return np.einsum("pi,pi->p",a,b)
    def mv(a,b): return np.einsum("pij,pj->pi",a,b)
    def diag(u,X,t):
        v=rhs(u); w=tangent(u,v)
        om=curl(u); omt=curl(v)
        A=grad(u); H=hess(u)
        adv=np.einsum("ijabc,jabc->iabc",inv(A),inv(u))
        ph=1j*np.sum(K*ft(adv),axis=0)/safe*mask
        hp=-K[:,None]*K[None,:]*ph
        u0=sample(u,X); v0=sample(v,X); o=sample(om,X)
        a=sample(A,X); h=sample(H,X)
        g=sample(grad(om),X); ho=sample(hess(om),X)
        l=sample(-k2*om,X); la=sample(-k2*A,X)
        lu=sample(-k2*u,X); l2=sample(k2*k2*om,X)
        p=sample(hp,X); ot=sample(omt,X)
        gt=sample(grad(omt),X); ott=sample(curl(w),X)
        b0=mv(a,o); b=b0+nu*l
        # D_t (A omega + nu Lap omega), after cancellation of A^2 omega.
        cv=nu*(2*mv(la,o)+2*mv(a,l)
               +2*np.einsum("pijk,pjk->pi",h,g)-mv(g,lu)
               -2*np.einsum("pjk,pijk->pi",a,ho)+nu*l2)
        c=-mv(p,o)+cv
        # Independent material chain rule using the actual finite ODE.
        bd=ot+mv(g,u0)
        cd=ott+2*mv(gt,u0)+mv(g,v0+mv(a,u0))+np.einsum("pijk,pj,pk->pi",ho,u0,u0)
        q2=dot(o,o); good=q2>=.2**2; denom=np.where(good,q2,1.)
        s=dot(o,b0)/denom; beta=dot(o,b)/denom; betad=dot(o,bd)/denom
        N=dot(b0,b0)/denom-2*s*s
        P=-dot(o,mv(p,o))/denom
        visc=(2*nu*dot(b0,l)+nu**2*dot(l,l)+dot(o,cv))/denom-2*(beta**2-s**2)
        direct=(dot(bd,bd)+dot(o,cd))/denom-2*betad**2
        out=[]
        for j in range(len(X)):
            if good[j]:
                out.append(dict(t=t,id=j,q=float(np.sqrt(q2[j])),beta=float(betad[j]),
                    beta_pde=float(beta[j]),N=float(N[j]),P=float(P[j]),nuM=float(visc[j]),
                    derivative=float(direct[j]),closure=float(N[j]+P[j]+visc[j]-direct[j]),
                    b_defect=float(np.linalg.norm(b[j]-bd[j])),c_defect=float(np.linalg.norm(c[j]-cd[j]))))
        return out
    stride=round(.05/dt); assert abs(stride*dt-.05)<1e-10
    rows=diag(U,X,0.)
    max_tail=0.; max_cfl=0.
    for i in range(1,round(end/dt)+1):
        a=rhs(U); xa=sample(U,X)
        ub=U+dt*a/2; xb=X+dt*xa/2
        b=rhs(ub); xv=sample(ub,xb)
        uc=U+dt*b/2; xc=X+dt*xv/2
        c=rhs(uc); xw=sample(uc,xc)
        ud=U+dt*c; xd=X+dt*xw
        d=rhs(ud); xz=sample(ud,xd)
        U=proj(U+dt*(a+2*b+2*c+d)/6)
        X=(X+dt*(xa+2*xv+2*xw+xz)/6)%(2*np.pi)
        if i%stride==0:
            rows+=diag(U,X,i*dt)
            Z=np.sum(k2*abs(U)**2)
            max_tail=max(max_tail,float(np.sum(k2*abs(U)**2*(np.max(abs(K),axis=0)>=.8*n/3))/max(Z,1e-30)))
            max_cfl=max(max_cfl,float(dt*np.max(np.sum(abs(inv(U)),axis=0))*n/(2*np.pi)))
            assert np.max(abs(np.sum(K*U,axis=0)))<1e-9 and max_cfl<.8
    assert rows and all(np.isfinite(list(r.values())).all() for r in rows)
    out.mkdir(parents=True,exist_ok=True)
    with (out/"trace.csv").open("w") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]); writer.writeheader(); writer.writerows(rows)
    by={(r["id"],round(r["t"]/.05)):r for r in rows}
    forecasts=[]; events=[]
    for (j,i),a in by.items():
        b=by.get((j,i+1))
        if b is not None and a["beta"]*b["beta"]<0:
            events.append(dict(id=j,lo=a["t"],hi=b["t"],direction="growth_to_decay" if a["beta"]>0 else "decay_to_growth"))
        for lag in (2,4):
            path=[by.get((j,i+k)) for k in range(lag+1)]
            if any(r is None for r in path): continue
            h=.05*lag; b=path[-1]
            pred=a["beta"]+h*(a["N"]+a["P"]+a["nuM"])
            base=a["beta"]; direct=a["beta"]+h*a["derivative"]
            observed=any(x["beta"]*y["beta"]<0 for x,y in zip(path,path[1:]))
            forecasts.append(dict(id=j,t=a["t"],h=h,actual=b["beta"],baseline=base,pde=pred,direct=direct,
                crossing_pred=int(base*pred<0),crossing_observed=int(observed),
                no_pressure=pred-h*a["P"],no_visc=pred-h*a["nuM"],no_N=pred-h*a["N"]))
    if forecasts:
        with (out/"forecast.csv").open("w") as f:
            writer=csv.DictWriter(f,fieldnames=forecasts[0]); writer.writeheader(); writer.writerows(forecasts)
    metrics={}
    for lag in (2,4):
        rr=[r for r in forecasts if abs(r["h"]-.05*lag)<1e-10]
        if rr:
            metrics[str(.05*lag)]={"count":len(rr),**{k+"_mae":float(np.mean([abs(r[k]-r["actual"]) for r in rr])) for k in ("baseline","pde","direct","no_pressure","no_visc","no_N")}}
            metrics[str(.05*lag)].update({name:sum(r["crossing_pred"]==p and r["crossing_observed"]==o for r in rr) for name,p,o in (("tp",1,1),("fp",1,0),("fn",0,1),("tn",0,0))})
    summary=dict(n=n,dt=dt,nu=nu,case=case,valid_rows=len(rows),events=events,metrics=metrics,
                 max_tail=max_tail,max_cfl=max_cfl,max_beta_defect=max(abs(r["beta"]-r["beta_pde"]) for r in rows),
                 max_closure=max(abs(r["closure"]) for r in rows),max_b_defect=max(r["b_defect"] for r in rows),max_c_defect=max(r["c_defect"] for r in rows))
    if case=="shear":
        assert max(abs(r["beta"]+nu) for r in rows)<1e-9
        assert max(abs(r["derivative"]) for r in rows)<1e-9
        assert summary["max_closure"]<1e-8
        assert not events
    if case=="tg":
        init=[r for r in rows if r["t"]==0]
        assert init and max(abs(r["closure"]) for r in init)<1e-8
    (out/"summary.json").write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--n",type=int,required=True); p.add_argument("--dt",type=float,required=True)
    p.add_argument("--nu",type=float,required=True); p.add_argument("--case",choices=["tg","random","shear"],required=True)
    p.add_argument("--end",type=float,default=2.5); p.add_argument("--out",type=Path,required=True)
    a=p.parse_args(); run(a.n,a.dt,a.nu,a.case,a.end,a.out)
