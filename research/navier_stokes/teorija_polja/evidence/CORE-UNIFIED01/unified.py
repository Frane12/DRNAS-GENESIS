"""CORE-UNIFIED01: common periodic NS trajectory, distinct signed observables.
No continuum certificate. Float diagnostics; exact rational constants checked separately.
"""
import os,json
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy.fft import rfftn,irfftn,fftfreq,rfftfreq
p0=lambda s:F(15,16)*(s-F(19,48)*s**3)
p1=lambda s:-1/(3*s)-F(19,24)*s+F(361,2304)*s**3
cd=p0(F(1,2))+p1(F(5,8))-p1(F(1,2))
assert cd==F(2804057,5898240) and 2-F(24,7)*cd==F(636583,1720320)
n=int(os.getenv("N","24")); dt=float(os.getenv("DT",".0025")); nu=float(os.getenv("NU",".002")); T=float(os.getenv("T",".005")); case=os.getenv("CASE","reverse"); seed=int(os.getenv("SEED","8125"))
steps=round(T/dt); assert steps>0 and abs(steps*dt-T)<1e-10
axes=(-3,-2,-1)
k=np.array(np.broadcast_arrays(np.rint(fftfreq(n,1/n))[:,None,None],np.rint(fftfreq(n,1/n))[None,:,None],np.rint(rfftfreq(n,1/n))[None,None,:]))
r2=np.sum(k*k,axis=0); rad=np.sqrt(r2); safe=np.where(r2>0,r2,1.); mask=np.all(3*np.abs(k)<n,axis=0)&(r2>0)
wt=np.ones(n//2+1); wt[1:-1]=2
edge=np.max(np.abs(k),axis=0)>=n/4
def fft(x):return rfftn(x,axes=axes,norm="forward",workers=1)
def phys(x):return irfftn(x,s=(n,n,n),axes=axes,norm="forward",workers=1)
def cross(a,b):return np.stack((a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]))
def curl(x):return 1j*cross(k,x)
def proj(x):return (x-k*np.sum(k*x,axis=0)/safe)*mask
def inner(a,b,w=1):return float(np.sum(np.real(np.conj(a)*b)*w*wt))
def nl(x):return proj(fft(cross(phys(x),phys(curl(x)))))
def tangent(x,y):return proj(fft(cross(phys(y),phys(curl(x)))+cross(phys(x),phys(curl(y)))))
def rhs(x):return nl(x)-nu*r2*x
def strain(x):
    G=np.stack([phys(1j*k[j]*x) for j in range(3)])
    return (G+G.swapaxes(0,1))/2
def mul(S,x):return np.einsum("ijxyz,jxyz->ixyz",S,x)
def dotphys(a,b):return float(np.mean(np.sum(a*b,axis=0)))
def check(a,b,label):
    assert np.isfinite(a) and np.isfinite(b) and abs(a-b)<=2e-8*max(1.,abs(a),abs(b)),(label,a,b)
if case=="shear":
    x,y,z=np.meshgrid(*([2*np.pi*np.arange(n)/n]*3),indexing="ij")
    p=5*x+5*y+z; q=6*x+5*y+z
    u=proj(fft(np.stack((np.sin(z)/15+5*np.cos(p)+5*np.cos(q),16*np.sin(x)/15-5*np.cos(p)-6*np.cos(q),np.sin(y)/15))))
    del x,y,z,p,q
else:
    rng=np.random.default_rng(seed)
    base=np.fft.fftn(rng.normal(size=(3,24,24,24)),axes=axes,norm="forward")
    idx=np.rint(fftfreq(n,1/n)).astype(int)%24
    iz=np.rint(rfftfreq(n,1/n)).astype(int)%24
    u=proj(base[:,idx[:,None,None],idx[None,:,None],iz[None,None,:]]*np.exp(-r2/25)*np.all(np.abs(k)<8,axis=0))
    u*=np.sqrt(2/inner(u,u))*(-1 if case=="reverse" else 1)
    del base
u0=u.copy()
E0=inner(u,u)/2; C0=inner(u,u,rad)/2
hstar=C0/4 # fixed diagnostic quantile, NOT a proved small-data threshold
bins=np.rint(r2[mask]).astype(int); m=int(bins.max())+1
rr=np.sqrt(np.arange(m)); rr2=rr**2
Ks=(2.,4.,6.,8.) if n<64 else (2.,4.,6.,8.,12.)
cuts=[]
for K in Ks:
    V=np.clip((r2/K**2-1)/3,0,1)-np.clip((4*r2/K**2-1)/3,0,1)/16
    L=(15/16-V)*(rad>=K/4); R=(r2-19*K*K/16)*V
    assert L.min()>=-1e-14 and R.min()>=-1e-14
    cuts.append((K,V,L,R))
def quantile(u,N,E,C,Z,B):
    if C<=hstar:return dict(active=False)
    e=np.sum(abs(u)**2,axis=0)/2; j=np.real(np.sum(np.conj(u)*N,axis=0))
    aa=np.bincount(bins,weights=(rad*e*wt)[mask],minlength=m)
    jj=np.bincount(bins,weights=(rad*j*wt)[mask],minlength=m)
    lo=0.; hi=max(1.,Z/(2*hstar))
    # h<=Z/(2K), equality only at a single shell; roundoff padding.
    hi*=1+1e-10
    for _ in range(60):
        q=(lo+hi)/2; w=rr2/(rr2+q*q)
        if np.dot(w,aa)>hstar:lo=q
        else:hi=q
    q=(lo+hi)/2; w=rr2/(rr2+q*q)
    H=float(w@aa); mobility=float(2*(w*(1-w))@aa); BH=float((rr2*w)@aa); PH=float(w@jj)
    ell=mobility/(2*hstar); F1=(PH-2*nu*BH)/mobility-2*nu*Z/E
    check(H,hstar,"quantile");check(B,BH+q*q*hstar,"quantile B")
    assert ell>0 and BH+2e-8*max(1,B)>=q*q*hstar*(1/ell-1)
    return dict(active=True,K=q,H=H,mobility=mobility,ell=ell,BH=BH,PH=PH,flux=PH-2*nu*BH,F1=F1,KE=q*E,lower_BH=q*q*hstar*(1/ell-1))
def diag(u,t):
    N=nl(u); du=N-nu*r2*u
    E=inner(u,u)/2; C=inner(u,u,rad)/2; Z=inner(u,u,r2)/2; B=inner(u,u,r2*rad)/2; Q=inner(u,u,r2*r2)
    Pc=inner(u,N,rad); Cdot=inner(u,du,rad)
    check(Cdot,Pc-2*nu*B,"critical");check(inner(u,du),-2*nu*Z,"energy")
    # Exact continuum-scale moment reduction, not a finite-K sum.
    reduced=Pc*7/12-2*float(cd)*nu*B
    check(Cdot+float(F(636583,1720320))*nu*B,12/7*reduced,"scale moments")
    row=dict(t=t,E=E,C=C,Z=Z,B=B,Q=Q,Pcrit=Pc,Cdot=Cdot,energy_defect=inner(u,N),tailB=inner(u,u,r2*rad*edge)/(2*B),tailQ=inner(u,u,r2*r2*edge)/Q,divergence=float(np.max(abs(np.sum(k*u,axis=0)))),memory=np.log(C/C0)-19/168*np.log(E/E0),memory_rate=Cdot/C+19*nu*Z/(84*E),quantile=quantile(u,N,E,C,Z,B),cuts=[])
    for K,V,L,R in cuts:
        b=u*(rad>=K/4); c=b*(rad<18*K/5); hz=b*(rad>=8*K/5)
        h=b-c; z=hz-h
        nb=nl(b);nc=nl(c);g=nb-nc; f=du-g
        Ja=inner(u,N,V)-inner(b,nb,V); Jc=inner(c,nc,V)
        J=-inner(u,g,L); Jcheck=inner(b,nb,V)-Jc
        d=nu*inner(hz,hz,R); P=J-d; D=-P
        Ad=inner(u,u,L)/2; I=inner(u,f,L); Adot=inner(u,du,L); G2=inner(g,g,L)
        bdot=du*(rad>=K/4); cdot=bdot*(rad<18*K/5); hz_dot=bdot*(rad>=8*K/5)
        gp=tangent(b,bdot)-tangent(c,cdot)
        state=-inner(u,gp,L); renew=-inner(g,f,L); Jdot=-G2+renew+state
        Jdot_check=inner(bdot,nb,V)+inner(b,tangent(b,bdot),V)-inner(cdot,nc,V)-inner(c,tangent(c,cdot),V)
        d_dot=2*nu*inner(hz,hz_dot,R)
        contrast=inner(u,u,V)/2; lam=19*nu*K*K/8
        lhs=inner(u,du,V)+lam*contrast
        low=nu*inner(u,u,R*(rad<8*K/5)); raw=Ja+Jc-low-D
        S=strain(L*u); hp=phys(h); zp=phys(z)
        Dcheck=d+dotphys(hp,mul(S,hp)+2*mul(S,zp))
        check(J,Jcheck,"high work");check(Adot,I-J,"donor");check(D,Dcheck,"tensor reserve");check(Jdot,Jdot_check,"feedback tangent");check(lhs,raw,"contrast")
        check(contrast+Ad,15/16*inner(b,b)/2,"common donor stock")
        # Independent sharp tail / CLOCK05; distinct observable and reserve.
        v=u*(rad<K); w=u-v; eta=curl(v); zeta=curl(w); H=inner(zeta,zeta)/2; QH=inner(zeta,zeta,r2)
        Sv=strain(v); Se=strain(eta); Sw=strain(w); zp=phys(zeta); wp=phys(w)
        HHH=dotphys(zp,mul(Sw,zp)); Jm=inner(zeta,curl(N))-HHH
        Fhat=proj(fft(mul(Sv,zp)-2*mul(Se,wp)))*(rad>=K)
        fhat=curl(nl(v))*(rad>=K); J4=inner(zeta,fhat)
        check(Jm,inner(zeta,Fhat+fhat),"CLOCK05")
        amp=lambda x:np.sqrt(np.sum(abs(x)**2,axis=0))
        Mm=float(np.sum(amp(zeta)*amp(Fhat)*wt)); Mj=float(np.sum(amp(zeta)*amp(Fhat+fhat)*wt))
        upper=min(Mm+J4,Mj); assert Jm<=upper+2e-8*max(1,abs(Jm))
        S5=HHH+upper-nu*(QH-2*K*K*H)
        # NARROW04 outer diagonal signed work, same sharp enstrophy split.
        Fout=w*(rad>=2*K); zo=curl(Fout); zoph=phys(zo)
        Jout=dotphys(zoph,mul(Sv,zoph))-2*dotphys(zoph,mul(Se,phys(Fout)))
        Zout=inner(zo,zo)/2
        s_bound=float(np.sum(rad*amp(v)*wt)/2); b_bound=float(np.sum(rad*amp(eta)*wt)/2)
        outer_lambda=2*nu*(2*K)**2-2*s_bound-4*b_bound/(2*K)
        assert Jout<=(2*s_bound+4*b_bound/(2*K))*Zout+2e-8*max(1,abs(Jout))
        # FIELD-TRANSFER01 sharp velocity flux, not sharp enstrophy.
        Pi=inner(w,N); Pi_check=inner(w,nl(v))-dotphys(wp,mul(Sv,wp));check(Pi,Pi_check,"sharp velocity flux")
        projected=None
        if case=="shear" and abs(nu-.016)<1e-14 and K==2:
            # Base PSD at nu0=.011 (SCHUR35), initial support only |q|=1.
            # Relative initial perturbation <=2 eps/((nu-nu0)r((H-1)^2)).
            # PROJECTED42 bounds the change on 0<|q|<4; floating sample, no interval proof.
            theta0=float(F(1,8)/(F(1,200)*F(10107,320)))
            delta=np.sqrt(inner(u-u0,u-u0,(rad>0)&(rad<4)))
            theta=theta0+53.146482133261*delta
            projected=dict(theta0=theta0,low_delta=float(delta),theta_upper_sample=float(theta),sample_pass=bool(theta<1))
        row["cuts"].append(dict(K=K,Ad=Ad,I=I,J=J,d=d,D=D,P=P,G2=G2,Jdot=Jdot,Pdot=Jdot-d_dot,renewal=I-d,Adot=Adot,parallel=J*J/(2*Ad*G2) if Ad*G2>0 else None,feedback_renewal=renew,feedback_state=state,Ja=Ja,Jc=Jc,contrast=contrast,raw_defect=lhs-raw,donor_defect=Adot-I+J,feedback_defect=Jdot-Jdot_check,tensor_defect=D-Dcheck,sharp_H=H,sharp_QH=QH,HHH=HHH,mixed_J=Jm,clock_upper=upper,clock_source=S5,outer_J=Jout,outer_lambda=outer_lambda,sharp_Pi=Pi,sharp_net=Pi-nu*inner(w,w,r2),projected=projected,h_energy=inner(h,h)/2))
    return row
def reserve_sign_summary(samples,atol=1e-12,rtol=1e-10):
    """Classify sampled D=-P signs; this tolerance is not a rigorous error bound."""
    tolerances=[atol+rtol*max(abs(v["J"]),abs(v["d"])) for v in samples]
    return dict(
        negative_reserve_samples=sum(v["P"]>tol for v,tol in zip(samples,tolerances)),
        raw_negative_reserve_samples=sum(v["P"]>0 for v in samples),
        positive_reserve_samples=sum(v["P"]<-tol for v,tol in zip(samples,tolerances)),
        near_zero_reserve_samples=sum(abs(v["P"])<=tol for v,tol in zip(samples,tolerances)),
        max_reserve_sign_tolerance=max(tolerances,default=0.0),
    )
rows=[]; sample=max(1,round(float(os.getenv("SAMPLE",".01"))/dt))
for i in range(steps+1):
    if i%sample==0 or i==steps:rows.append(diag(u,i*dt))
    if i==steps:break
    a=rhs(u); acc=dt*a/6; b=rhs(u+dt*a/2); del a
    acc+=dt*b/3;c=rhs(u+dt*b/2);del b
    acc+=dt*c/3;d=rhs(u+dt*c);del c
    acc+=dt*d/6;del d;u=proj(u+acc);del acc
t=np.array([v["t"] for v in rows]); cum=lambda y:np.r_[0,np.cumsum(np.diff(t)*(y[1:]+y[:-1])/2)]
out=dict(schema_version=2,reserve_sign_policy=dict(atol=1e-12,rtol=1e-10,tolerance="atol+rtol*max(abs(J),abs(d))",note="The reserve sign inside tolerance is unresolved; this is a floating-point reporting tolerance, not a rigorous error bound. Raw D, P, integrals and identity defects are unchanged."),scope="sampled periodic Galerkin only; no PSD interval or R3 certificate",n=n,dt=dt,T=T,nu=nu,case=case,seed=seed,samples=len(rows),hstar=hstar,Efinal=rows[-1]["E"],Cfinal=rows[-1]["C"],max_Q=max(v["Q"] for v in rows),max_tailB=max(v["tailB"] for v in rows),max_tailQ=max(v["tailQ"] for v in rows),energy_identity_defect=max(abs(v["energy_defect"]) for v in rows),memory_replay_error=float(max(abs(np.array([v["memory"] for v in rows])-cum(np.array([v["memory_rate"] for v in rows]))))),cuts=[])
if all(v["quantile"]["active"] for v in rows):
    q=np.array([v["quantile"]["KE"] for v in rows]); ff=np.array([v["quantile"]["F1"] for v in rows])
    out.update(quantile_log_replay=float(max(abs(np.log(q/q[0])-cum(ff)))),quantile_max_KE=float(max(q)),quantile_min_ell=min(v["quantile"]["ell"] for v in rows))
for j in range(len(cuts)):
    cs=[v["cuts"][j] for v in rows]; get=lambda key:np.array([v[key] for v in cs])
    p=get("P"); A=get("Ad"); renewal=get("renewal"); dep=-get("Adot")
    budget=cum(np.maximum(renewal,0)+np.maximum(dep,0)); pw=cum(np.maximum(p,0))
    pr=[v["projected"] for v in cs if v["projected"] is not None]
    out["cuts"].append(dict(K=cs[0]["K"],**reserve_sign_summary(cs),active_high_samples=sum(v["h_energy"]>1e-12 for v in cs),signed_work=float(cum(p)[-1]),positive_work=float(pw[-1]),positive_renewal=float(cum(np.maximum(renewal,0))[-1]),positive_budget_slack=float(budget[-1]-pw[-1]),donor_replay_error=float(max(abs(cum(p)-(A[0]-A+cum(renewal))))),min_D=float(min(get("D"))),max_defects={key:max(abs(v[key]) for v in cs) for key in ("raw_defect","donor_defect","feedback_defect","tensor_defect")},clock_signed_source=float(cum(get("clock_source"))[-1]),outer_positive_samples=int(np.sum(get("outer_lambda")>0)),projected_samples=len(pr),projected_pass=sum(v["sample_pass"] for v in pr)))
out["tail_screen_pass"]=bool(out["max_tailB"]<.001 and out["max_tailQ"]<.001)
Path("evidence").mkdir(exist_ok=True)
Path("evidence/trace.json").write_text(json.dumps(rows,indent=2,allow_nan=False))
Path("evidence/summary.json").write_text(json.dumps(out,indent=2,allow_nan=False))
# Retain actual final modes for subsequent residual/replay, plus initial parameters in summary.
np.savez_compressed("evidence/final_field.npz",u=u,n=n,nu=nu,dt=dt,T=T)
print(json.dumps(out,indent=2,allow_nan=False))

