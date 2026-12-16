"""Restart authenticated CHECKPOINT37 states for the 4Y0 -> 8Y0 window.
T3 means, finite Galerkin RK4, sampled crossings. Not an R3 certificate.
"""
import os,json,pathlib,hashlib
import numpy as np
N=int(os.environ["N"]); ds=float(os.environ["DT_SCALE"]); end=int(os.environ.get("STOP_INDEX","288"))
nu=.015; kap=np.sqrt(2/27); b=(N-1)//3; P=3*N//2
paths=list(pathlib.Path("fields").rglob("fourier-checkpoints.npz"))
assert len(paths)==1
sha=hashlib.sha256(paths[0].read_bytes()).hexdigest()
assert sha=={64:"1e0c20d5eb209173ff98b1e2b1abdccec577241ac0bb5197ab9d02eec074aac8",96:"a44e16547e3a86e34878cc180cf9fc264c1d11c910420dbfe36642a8f06aa6ab"}[N]
data=np.load(paths[0],allow_pickle=False)
k=np.rint(np.fft.fftfreq(N)*N); K=np.array(np.meshgrid(k,k,k,indexing="ij"))
K2=np.sum(K*K,axis=0); keep=(np.max(abs(K),axis=0)<=b)&(K2>0); safe=np.where(K2>0,K2,1)
axes=(1,2,3)
def fft(u):return np.fft.fftn(u,axes=axes,norm="forward")
def inv(u):return np.fft.ifftn(u,axes=axes,norm="forward").real
def proj(u):return (u-K*np.sum(K*u,axis=0)/safe)*keep
def rhs(u):
    w=1j*np.cross(K,u,axisa=0,axisb=0,axisc=0)
    return proj(fft(np.cross(inv(u),inv(w),axisa=0,axisb=0,axisc=0)))-nu*K2*u
def rk(u,dt):
    a=rhs(u); c=rhs(u+dt*a/2); d=rhs(u+dt*c/2); e=rhs(u+dt*d)
    return proj(u+dt*(a+2*c+2*d+e)/6)
def EY(u):
    s=np.sum(abs(u)**2,axis=0)
    return float(s.sum()/2),float(np.sum(K2*s))
E0,Y0=EY(data["u_0"]); unit=2*E0/(Y0*960*nu)
ts=np.linspace(0,12*unit,289); u=data["u_164"].copy()
assert u.shape==(3,N,N,N) and np.max(abs(u[:,~keep]))<1e-10
assert EY(u)[1]<4*Y0
pairs=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
w=np.array([1.,1.,1.,2.,2.,2.])[:,None,None,None]
mi={(i,j):p for p,(i,j) in enumerate(pairs)}
mi.update({(j,i):p for p,(i,j) in enumerate(pairs)})
factors=(.125,.25)
def audit(v,t,pad,label):
    assert pad%2==0 and pad>4*b
    src=np.flatnonzero(abs(k)<=b); dst=k[src].astype(int)%pad
    vh=np.zeros((3,pad,pad,pad//2+1),complex)
    vh[np.ix_(np.arange(3),dst,dst,np.arange(b+1))]=v[np.ix_(np.arange(3),src,src,np.arange(b+1))]
    a=np.rint(np.fft.fftfreq(pad)*pad); z=np.rint(np.fft.rfftfreq(pad)*pad)
    kk=(a[:,None,None],a[None,:,None],z[None,None,:])
    k2=sum(x*x for x in kk); s=np.where(k2>0,k2,1.)
    mask=(abs(kk[0])<=b)&(abs(kk[1])<=b)&(abs(kk[2])<=b)&(k2>0)
    def ir(x):return np.fft.irfftn(x,s=(pad,pad,pad),axes=(-3,-2,-1),norm="forward")
    def rf(x):return np.fft.rfftn(x,axes=(-3,-2,-1),norm="forward")
    ur=ir(vh); wr=ir(1j*np.stack([kk[1]*vh[2]-kk[2]*vh[1],kk[2]*vh[0]-kk[0]*vh[2],kk[0]*vh[1]-kk[1]*vh[0]]))
    nh=-rf(np.stack([ur[1]*wr[2]-ur[2]*wr[1],ur[2]*wr[0]-ur[0]*wr[2],ur[0]*wr[1]-ur[1]*wr[0]]))
    del ur,wr
    div=sum(kk[j]*nh[j] for j in range(3))/s
    for j in range(3):nh[j]-=kk[j]*div
    nh[:,0,0,0]=0
    E,Y=EY(v); M=4*(1+Y/Y0)**(1/6)
    X=float(np.sum(K2*K2*np.sum(abs(v)**2,axis=0)))
    lo=ir(nh*(k2<M*M)); hi=ir(nh*(k2>=M*M))
    Sh=np.stack([.5j*(kk[j]*vh[i]+kk[i]*vh[j]) for i,j in pairs])
    S=ir(Sh); norm=np.sqrt(np.sum(w*S*S,axis=0)); psi=kap*norm
    r=np.maximum(norm,1e-100); U=S/r
    aa,bb,cc,dd,ee,ff=S
    det=aa*bb*cc+2*dd*ee*ff-aa*ff*ff-bb*ee*ee-cc*dd*dd
    beta=np.divide(-2*det,norm**2,out=np.zeros_like(norm),where=norm>1e-100)
    gap=float(4*np.mean((psi-beta)*norm**2))
    def psit(f):
        ans=np.zeros_like(norm)
        for ii,(i,j) in enumerate(pairs):
            ans+=w[ii,0,0,0]*U[ii]*ir(.5j*(kk[j]*f[i]+kk[i]*f[j]))
        return kap*ans
    pt=psit(-nh-nu*k2*vh); pc=psit(nh*(~mask))
    del nh,vh,S,det,beta
    rg=np.zeros_like(norm); ug=np.zeros_like(norm); divS=np.zeros_like(lo); Ur=np.zeros_like(lo)
    for j in range(3):
        Sj=ir(1j*kk[j]*Sh); dr=np.sum(w*U*Sj,axis=0); rg+=dr*dr
        ug+=np.maximum(np.sum(w*Sj*Sj,axis=0)-dr*dr,0)/r**2
        for i in range(3):
            divS[i]+=Sj[mi[i,j]]; Ur[i]+=U[mi[i,j]]*dr
        del Sj,dr
    del Sh,U
    panels=[]
    for fac in factors:
        L=fac*np.sqrt(Y0/2)*4; q=np.maximum(psi-L,0); active=q>0
        Z=float(np.mean(q*q)); Dq=float(kap**2*np.mean(rg*active)); Dg=float(np.mean(q*psi*ug))
        dv=np.where(active[None],(kap-L/r)*divS+(L/r)*Ur,0)
        Rlo=float(kap*np.mean(np.sum(dv*lo,axis=0))); Rhi=float(kap*np.mean(np.sum(dv*hi,axis=0)))
        Zd=float(2*np.mean(q*pt)); corr=float(np.mean(q*pc))
        resid=Zd/2+nu*(Dq+Dg)-Rlo-Rhi
        proxy=float(np.mean(np.sum(hi*hi,axis=0)*active))/(9*nu)
        panels.append(dict(factor=fac,L=float(L),Z=Z,active=float(active.mean()),Dq=Dq,Dgeo=Dg,Rlo=Rlo,Rhi=Rhi,
            Zdot_full=Zd,projection=corr,Zdot_gal=Zd+2*corr,residual=resid,
            scaled_residual=abs(resid)/max(1.,abs(Zd/2+nu*(Dq+Dg)),abs(Rlo+Rhi)),
            young_slack=nu*(Dq+Dg)/2+proxy-Rhi,proxy=proxy,H=Z**(1/3)*Rhi,G=Z**(1/3)*Dg,
            low=Z**(1/3)*Rlo,weighted_projection=Z**(1/3)*corr,weighted_D=Z**(1/3)*(Dq+Dg)))
    return dict(t=float(t),pad=pad,label=label,E=E,Y=Y,X=X,gap=gap,M=float(M),panels=panels)
rows=[]; checks=[]; hits={}; step_rows=[]
t=float(ts[164]); E,Y=EY(u); step_rows.append([t,E,Y]); rows.append(audit(u,t,P,"sample_164"))
steps=0
for j in range(165,end+1):
    target=float(ts[j])
    while t<target-1e-13:
        ur=inv(u); peak=float(np.sqrt(np.sum(ur*ur,axis=0)).max());del ur
        dt=min(ds*min(.012,.35/(N*max(peak,1e-12)),.6/(nu*K2[keep].max())),target-t)
        old=u; oldt=t; oldE,oldY=E,Y
        u=rk(u,dt);t+=dt;steps+=1; E,Y=EY(u); step_rows.append([t,E,Y])
        assert np.isfinite(Y) and steps<20000
        for m in (4,8):
            if str(m) not in hits and oldY<m*Y0<=Y:
                f=(m*Y0-oldY)/(Y-oldY)
                hits[str(m)]=dict(t0=oldt,t1=t,estimated_time=oldt+f*dt,E_est=oldE+f*(E-oldE))
                rows.append(audit(old,oldt,P,f"hit{m}_before"))
                rows.append(audit(u,t,P,f"hit{m}_after"))
                if m==8:checks.append(audit(u,t,2*(5*N//6),"hit8_padding"))
    t=target
    rows.append(audit(u,t,P,f"sample_{j}"))
    if f"u_{j}" in data.files:
        ref=data[f"u_{j}"]; er,yr=EY(ref)
        checks.append(dict(label=f"endpoint_{j}",t=t,relative_L2=float(np.linalg.norm(u-ref)/max(np.linalg.norm(ref),1e-300)),E=E,Y=Y,E_ref=er,Y_ref=yr))
        checks.append(audit(u,t,2*(5*N//6),f"sample_{j}_padding"))
    if j%8==0 or j==end:
        print("progress",N,ds,j,steps,Y/Y0,flush=True)
        pathlib.Path("partial-ledger.json").write_text(json.dumps(dict(rows=rows,steps=step_rows,hits=hits,checks=checks),allow_nan=False))
dedup={}
for row in rows:
    key=round(row["t"],14)
    if key not in dedup or row["label"].startswith("hit"):dedup[key]=row
rows=sorted(dedup.values(),key=lambda z:z["t"])
def integrate(samples,ta,tb):
    t=np.array([r["t"] for r in samples]); grid=np.r_[ta,t[(t>ta)&(t<tb)],tb]
    result=[]
    for i,fac in enumerate(factors):
        v=lambda key:np.interp(grid,t,[r["panels"][i][key] for r in samples])
        I=lambda key:float(np.trapezoid(v(key),x=grid))
        z=v("Z")
        lhs=.375*(z[-1]**(4/3)-z[0]**(4/3))+nu*I("weighted_D")
        rhs0=I("H")+I("low")+I("weighted_projection")
        result.append(dict(factor=fac,H=I("H"),G=I("G"),low=I("low"),projection=I("weighted_projection"),
            weighted_residual=float(lhs-rhs0),Z_start=float(z[0]),Z_end=float(z[-1]),
            max_scaled_sample_residual=max(r["panels"][i]["scaled_residual"] for r in samples)))
    return result
window=None
if "4" in hits and "8" in hits:
    ta=hits["4"]["estimated_time"];tb=hits["8"]["estimated_time"];assert ta<tb
    coarse=[r for r in rows if not r["label"].startswith("sample_") or int(r["label"].split("_")[-1])%2==0]
    sr=np.array(step_rows); tg=np.r_[ta,sr[(sr[:,0]>ta)&(sr[:,0]<tb),0],tb]
    dy=float(nu*np.trapezoid(np.interp(tg,sr[:,0],sr[:,2]),x=tg)); loss=hits["4"]["E_est"]-hits["8"]["E_est"]
    penalty=np.array([(nu*r["X"]+r["gap"])/r["Y"] for r in rows])
    tr=np.array([r["t"] for r in rows]); gg=np.r_[ta,tr[(tr>ta)&(tr<tb)],tb]
    window=dict(start=ta,end=tb,loss=loss,nu_int_Y=dy,energy_residual=dy-loss,
        full_window_penalty=float(np.trapezoid(np.interp(gg,tr,penalty),x=gg)),
        dense=integrate(rows,ta,tb),coarse=integrate(coarse,ta,tb))
out=dict(scope="Targeted periodic Galerkin restart at archive index 164. Fixed thresholds for sampled first 4->8 Y0 after restart only; no certification of earlier record history, continuous hits, R3 or arbitrary data. Full untruncated force and Galerkin projection correction recorded separately. Padding is same-state quadrature, not evolution refinement.",grid=N,dt_scale=ds,nu=nu,input_sha256=sha,E0=E0,Y0=Y0,steps=steps,hits=hits,window=window,rows=rows,checks=checks,step_rows=step_rows)
pathlib.Path("record-window-ledger.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print("RECORD_WINDOW_FINAL",json.dumps({k:v for k,v in out.items() if k not in ("rows","step_rows","checks")},allow_nan=False),flush=True)
