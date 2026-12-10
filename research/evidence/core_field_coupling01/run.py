import os,json
from pathlib import Path
import numpy as np
from scipy import fft
from scipy.ndimage import map_coordinates
from scipy.integrate import quad
# Periodic pilot. Volume averages; not a continuum R3 proof.
n=int(os.environ["N"]); nu=float(os.environ["NU"]); dt=float(os.environ["DT"]); family=os.environ["FAMILY"]
out=Path("evidence");out.mkdir(exist_ok=True)
k=fft.fftfreq(n,1/n); K=np.array(np.meshgrid(k,k,fft.rfftfreq(n,1/n),indexing="ij"))
q=(K*K).sum(0); safe=np.where(q>0,q,1); mask=np.all(abs(K)<n/3,axis=0)
def ft(x):return fft.rfftn(x,axes=(-3,-2,-1),workers=2)
def ir(x):return fft.irfftn(x,s=(n,n,n),axes=(-3,-2,-1),workers=2)
def proj(x):return (x-K*(K*x).sum(0)/safe)*mask
def grad(x):return np.stack([ir(1j*K[j]*x) for j in range(3)],axis=0)
def dot(a,b):return (a*b).sum(0)
def avg(x):return float(np.mean(x))
def sym(A):return (A+A.swapaxes(0,1))/2
def stress(A,p):
    return 2*nu*sym(A)-np.eye(3)[:,:,None,None,None]*p
def contraction(v,A,g):return np.einsum("i...,ij...,j...->...",v,A,g)
def adv(u,A):return np.einsum("j...,ji...->i...",u,A)
# grad vector uses A[j,i]=partial_j u_i.
def dyn(a,b):
    u=ir(a); A=grad(a); v=adv(u,A); g=grad(b)
    ah=ft(v)*mask
    return -proj(ah)-nu*q*a,-ft(np.einsum('j...,ji...->i...',u,g))*mask
def sample(a,b,pos,F):
    u=ir(a); A=grad(a)
    coords=(pos%(2*np.pi)).T*n/(2*np.pi)
    def interp(x):return map_coordinates(x,coords,order=3,mode="grid-wrap",prefilter=True)
    U=np.stack([interp(x) for x in u],axis=1)
    G=np.stack([interp(x) for x in A.reshape(9,n,n,n)],axis=1).reshape(-1,3,3).transpose(0,2,1)
    return U,G@F
def diagnostics(a,b,t,pos,F):
    # Keep the original Galerkin evolution and its time derivatives unchanged.
    ar,br=dyn(a,b)
    n0=a.shape[-2]
    qtail=np.sum(np.abs(a)**2*q*q*(q>=(n0/4)**2)*rw)/max(np.sum(np.abs(a)**2*q*q*rw),1e-30)
    # Weighted local energy balances contain quartic products. The original
    # 2/3 cutoff only de-aliases quadratic evolution, not their zero mode.
    # Evaluate ALL diagnostic products on a 2N grid, with exact spectral
    # interpolation of the original fields and their original derivatives.
    n=2*n0
    k=fft.fftfreq(n,1/n)
    Kd=np.array(np.meshgrid(k,k,fft.rfftfreq(n,1/n),indexing="ij"))
    qd=(Kd*Kd).sum(0); sd=np.where(qd>0,qd,1)
    idx=np.rint(fft.fftfreq(n0,1/n0)).astype(int)%n
    iz=np.arange(n0//2+1)
    def pad(x):
        y=np.zeros(x.shape[:-3]+(n,n,n//2+1),dtype=x.dtype)
        y[...,idx[:,None,None],idx[None,:,None],iz[None,None,:]]=x*(n/n0)**3
        return y
    def ft(x):return fft.rfftn(x,axes=(-3,-2,-1),workers=2)
    def ir(x):return fft.irfftn(x,s=(n,n,n),axes=(-3,-2,-1),workers=2)
    def grad(x):return np.stack([ir(1j*Kd[j]*x) for j in range(3)],axis=0)
    a,b,ar,br=map(pad,(a,b,ar,br))
    u=ir(a); A=grad(a); S=sym(A); w=ir(b); gw=grad(b)
    ud=ir(ar); wd=ir(br)
    # Full pressure of the finite field; exact original Galerkin residual R.
    av=adv(u,A); ph=1j*np.sum(Kd*ft(av),axis=0)/sd; ph[0,0,0]=0
    p=ir(ph); gp=grad(ph); lap=ir(-qd*a); R=ud+av+gp-nu*lap
    sig=stress(A,p); diss=2*nu*np.sum(S*S,axis=(0,1))
    w2=dot(u,u); E=avg(w2)/2
    ell=.25; G=np.exp(-ell*ell*qd/2); vb=ir(a*G); Ab=grad(a*G); Sb=sym(Ab)
    pb=ir(ph*G); sigb=stress(Ab,pb)
    tau=np.array([[ir(ft(u[i]*u[j])*G)-vb[i]*vb[j] for j in range(3)] for i in range(3)])
    Pi=-np.sum(Sb*tau,axis=(0,1)); db=2*nu*np.sum(Sb*Sb,axis=(0,1))
    # Divergence of resolved subgrid stress, with actual discrete derivatives.
    divtau=np.stack([sum(ir(1j*Kd[j]*ft(tau[i,j])) for j in range(3)) for i in range(3)])
    vbd=ir(ar*G)
    Rb=vbd+adv(vb,Ab)+grad(ph*G)-nu*ir(-qd*a*G)+divtau
    # Three independently labelled regions; third is exact complement.
    w=np.concatenate([w,(1-w.sum(axis=0))[None]],axis=0)
    gw=np.concatenate([gw,-gw.sum(axis=1,keepdims=True)],axis=1)
    wd=np.concatenate([wd,-wd.sum(axis=0,keepdims=True)],axis=0)
    regions=[]
    for wi,gi,wdi in zip(w,np.moveaxis(gw,1,0),wd):
        mass=avg(wi); assert mass>0
        c=np.array([avg(wi*v)/mass for v in u]); v=u-c[:,None,None,None]
        ei=.5*avg(wi*dot(v,v)); Dt=wdi+dot(u,gi)
        pressure=avg(p*dot(v,gi)); visc=-2*nu*avg(contraction(v,S,gi))
        loss=avg(wi*diss); material=.5*avg(dot(v,v)*Dt); residual=avg(wi*dot(v,R))
        edirect=avg(wi*dot(v,ud))+.5*avg(wdi*dot(v,v))
        closure=edirect-(pressure+visc-loss+material+residual)
        # Separate center-of-mass motion from internal kinetic energy.
        cc=c[:,None,None,None]; cu=dot(cc,u); c2=float(c@c)
        cdirect=avg(wi*dot(cc,ud))+avg(wdi*(cu-.5*c2))
        cp=avg(p*dot(cc,gi)); cv=-2*nu*avg(contraction(cc,S,gi))
        cm=avg((cu-.5*c2)*Dt); cr=avg(wi*dot(cc,R))
        cclosure=cdirect-(cp+cv+cm+cr)
        eb=.5*dot(vb,vb)
        fd=avg(wi*dot(vb,vbd))+avg(wdi*eb)
        fboundary=-avg(contraction(vb,sigb-tau,gi))
        fmaterial=avg(eb*(wdi+dot(vb,gi)))
        fpi=avg(wi*Pi); floss=avg(wi*db); fres=avg(wi*dot(vb,Rb))
        fclosure=fd-(fboundary+fmaterial-fpi-floss+fres)
        regions.append(dict(center_dot=cdirect,center_pressure=cp,center_viscous_boundary=cv,center_material=cm,center_projection=cr,center_closure=cclosure,mass=mass,c=c.tolist(),internal=ei,center=.5*mass*float(c@c),pressure=pressure,viscous_boundary=visc,dis=loss,material_correction=material,projection=residual,edot=edirect,closure=closure,filtered_energy=avg(wi*eb),filtered_dot=fd,filtered_boundary=fboundary,filtered_material=fmaterial,flux=fpi,filtered_dis=floss,filtered_projection=fres,filtered_closure=fclosure))
    # Antisymmetric pair decomposition of boundary stress work, p has zero mean.
    P=np.zeros((3,3,3)); V=P.copy(); Wp=np.zeros((3,3)); Wv=Wp.copy()
    for i in range(3):
        for j in range(i+1,3):
            J=w[j]*gw[:,i]-w[i]*gw[:,j]
            forcep=np.array([avg(p*x) for x in J])
            forcev=-2*nu*np.array([avg(x) for x in np.einsum("ij...,j...->i...",S,J)])
            wp=avg(p*dot(u,J)); wv=-2*nu*avg(contraction(u,S,J))
            P[i,j]=forcep; P[j,i]=-forcep
            V[i,j]=forcev; V[j,i]=-forcev
            Wp[i,j]=wp; Wp[j,i]=-wp
            Wv[i,j]=wv; Wv[j,i]=-wv
    C=np.array([r["c"] for r in regions])
    Cp=np.einsum("ik,ijk->ij",C,P); Cv=np.einsum("ik,ijk->ij",C,V)
    Ip=Wp-Cp; Iv=Wv-Cv
    pairdef=max(np.max(abs(Cp.sum(1)-[r["center_pressure"] for r in regions])),
                np.max(abs(Cv.sum(1)-[r["center_viscous_boundary"] for r in regions])),
                np.max(abs(Ip.sum(1)-[r["pressure"] for r in regions])),
                np.max(abs(Iv.sum(1)-[r["viscous_boundary"] for r in regions])))
    assert pairdef<1e-10*max(1.,np.max(abs(Wp)),np.max(abs(Wv)))
    # Partition-geometry bound, in the same volume-average normalization.
    # The bound is valid for strictly positive weights only. Do not clip.
    Cbar=np.einsum("ic,i...->c...",C,w)
    Ac=np.einsum("ic,ji...->cj...",C,gw)
    divc=sum(Ac[k,k] for k in range(3))
    pc=avg(p*divc); vc=-2*nu*avg(np.sum(S*Ac,axis=(0,1)))
    assert abs(pc-Cp.sum())<1e-10*max(1.,abs(pc))
    assert abs(vc-Cv.sum())<1e-10*max(1.,abs(vc))
    dr=Wp.sum(axis=1)
    Wcut=(dr[:,None]-dr[None,:])/len(dr)
    Wcycle=Wp-Wcut
    assert np.max(abs(Wcycle.sum(axis=1)))<1e-10*max(1.,np.max(abs(Wp)))
    geo=dict(positive=bool(w.min()>0),pc=pc,vc=vc,p2=avg(p*p),diss=avg(diss),
             div2=avg(divc*divc),A2=avg(np.sum(Ac*Ac,axis=(0,1))),
             pressure_cut_norm=float(np.linalg.norm(Wcut)),pressure_cycle_norm=float(np.linalg.norm(Wcycle)))
    if geo["positive"]:
        var=np.zeros_like(p); fisher=np.zeros_like(p)
        for i in range(len(C)):
            dc=C[i,:,None,None,None]-Cbar
            var+=w[i]*dot(dc,dc)
            fisher+=dot(gw[:,i],gw[:,i])/w[i]
        vg=var*fisher
        bound=avg(vg)
        tol=1e-10*max(1.,bound,np.max(vg))
        assert np.max(np.sum(Ac*Ac,axis=(0,1))-vg)<tol
        assert np.max(divc*divc-vg)<tol
        pb2=geo["p2"]*bound; vb2=geo["diss"]*2*nu*bound
        assert pc*pc<=pb2+1e-10*max(1.,pb2)
        assert vc*vc<=vb2+1e-10*max(1.,vb2)
        geo.update(V=avg(var),G=avg(fisher),VG=bound,Gmax=float(fisher.max()),
                   pressure_bound=float(np.sqrt(pb2)),viscous_bound=float(np.sqrt(vb2)))
    else:
        geo.update(V=None,G=None,VG=None,Gmax=None,pressure_bound=None,viscous_bound=None)
    # Signed pressure alignment and separate geometric factor.
    den=np.sqrt(geo["p2"]*geo["div2"])
    geo["pressure_alignment"]=float(pc/den) if den>1e-30 else None
    geo["pressure_geometry"]=float(np.sqrt(geo["div2"]/geo["VG"])) if geo["positive"] and geo["VG"]>1e-30 else None
    geo["pressure_fraction"]=float(pc/geo["pressure_bound"]) if geo["positive"] and geo["pressure_bound"]>1e-30 else None
    if den>1e-30: assert abs(geo["pressure_alignment"])<=1+1e-10
    print("geometric budget",t,json.dumps(geo),flush=True)
    # Initially positive smooth partition, transport residual and extrema explicitly kept.
    omega=np.stack([A[1,2]-A[2,1],A[2,0]-A[0,2],A[0,1]-A[1,0]])
    Z=.5*avg(dot(omega,omega))
    csum=sum(r["internal"]+r["center"] for r in regions)
    scale=max(1.,max(abs(r["edot"])+abs(r["filtered_dot"]) for r in regions))
    # Quadrature/product aliasing is measurable; fail rather than discard.
    assert abs(csum-E)<1e-10*max(1.,E)
    ec=max(abs(r["closure"]) for r in regions)
    fc=max(abs(r["filtered_closure"]) for r in regions)
    print("padded quadrature",n,"t",t,"internal",ec,"filtered",fc,"scale",scale,flush=True)
    ccerr=max(abs(r["center_closure"]) for r in regions)
    assert max(ec,fc,ccerr)<1e-7*scale,(t,ec,fc,ccerr,scale)
    assert abs(sum(r["edot"]+r["center_dot"] for r in regions)-avg(dot(u,ud)))<1e-7*scale
    # Qtail is computed on the original evolution grid, never the padded grid.
    coords=(pos%(2*np.pi)).T*n/(2*np.pi)
    def ip(x):return map_coordinates(x,coords,order=3,mode="grid-wrap")
    ss=np.stack([ip(x) for x in S.reshape(9,n,n,n)],1).reshape(-1,3,3)
    hh=grad(ft(gp)); hp=np.stack([ip(x) for x in hh.reshape(9,n,n,n)],1).reshape(-1,3,3)
    ww=np.stack([ip(x) for x in omega],1); xi=ww/np.maximum(np.linalg.norm(ww,axis=1,keepdims=True),1e-30)
    d=F[:,:,0]; d=d/np.linalg.norm(d,axis=1,keepdims=True)
    row=dict(t=t,E=E,Z=Z,Qtail=float(qtail),wmin=float(w.min()),wmax=float(w.max()),decomp_error=csum-E,transport_residual=float(np.sqrt(avg((wd+np.einsum('j...,ji...->i...',u,gw))**2))),det_error=float(np.max(abs(np.linalg.det(F)-1))),regions=regions,geometry_budget=geo,pair_defect=float(pairdef),pair_force_pressure=P.tolist(),pair_force_viscous=V.tolist(),pair_total_pressure=Wp.tolist(),pair_total_viscous=Wv.tolist(),pair_center_pressure=Cp.tolist(),pair_center_viscous=Cv.tolist(),pair_internal_pressure=Ip.tolist(),pair_internal_viscous=Iv.tolist(),
        particles=dict(position=pos.tolist(),F=F.tolist(),strain=ss.tolist(),pressure_hessian=hp.tolist(),omega=ww.tolist(),line_axis=d.tolist(),vortex_axis=xi.tolist()))
    print("sample",t,"E",E,"Z",Z,"Qtail",qtail,"deterr",row["det_error"],"wminmax",row["wmin"],row["wmax"],"closure",max(abs(r["closure"]) for r in regions),flush=True)
    return row
# Exact shear test from the PDF, per transverse area, in viscous time.
def shear_check():
    a=.5
    def v(y,t):return np.exp(-t)*np.sin(y)-np.exp(-9*t)*np.sin(3*y)/3
    def vy(y,t):return np.exp(-t)*np.cos(y)-np.exp(-9*t)*np.cos(3*y)
    def vt(y,t):return -np.exp(-t)*np.sin(y)+3*np.exp(-9*t)*np.sin(3*y)
    rows=[]
    for t in (0.,.1,.24868,.5):
        e=quad(lambda y:v(y,t)**2/2,-a,a)[0]; rate=quad(lambda y:v(y,t)*vt(y,t),-a,a)[0]
        work=v(a,t)*vy(a,t)-v(-a,t)*vy(-a,t); loss=quad(lambda y:vy(y,t)**2,-a,a)[0]
        assert abs(rate-work+loss)<1e-11
        rows.append(dict(t=t,energy=e,rate=rate,work=work,loss=loss))
    assert rows[0]["rate"]>0
    (out/"exact_shear.json").write_text(json.dumps(rows,indent=2))
    print("PDF exact shear control PASS",rows[0],flush=True)
shear_check()
x=2*np.pi*np.arange(n)/n
u=np.zeros((3,n,n,n))
if family=="shear":
    u[0]=(np.sin(x)-np.sin(3*x)/3)[None,:,None]
else:
    u[0]=-1.2*np.sin(x)[None,None,:];u[1]=-4*np.sin(x)[:,None,None];u[2]=-4*np.sin(x)[None,:,None]-4*np.sin(x[:,None]+x[None,:])[:,:,None]
a=proj(ft(u)); del u
# Distinct positive non-complementary first two labels, third closes partition.
w1=1/3+.06*np.sin(x)[:,None,None]+.04*np.cos(x)[None,:,None]+np.zeros((n,n,n))
w2=1/3+.05*np.sin(x)[None,:,None]+.03*np.cos(x)[None,None,:]+np.zeros((n,n,n))
if family in ("align_plus","align_minus"):
    sign=1 if family=="align_plus" else -1
    w1=.5+.1*np.sin(x)[None,None,:]+sign*.1*np.sin(x[:,None]+x[None,:])[:,:,None]*np.cos(x)[None,None,:]
    w2=(1-w1)/2
w=np.stack([w1,w2])
b=ft(w)*mask
rng=np.random.default_rng(20261210); pos=rng.uniform(0,2*np.pi,(64,3)); F=np.tile(np.eye(3),(64,1,1))
rw=np.ones(n//2+1);rw[1:-1]=2
T=.1 if family=="shear" else 1.5;steps=round(T/dt);stride=max(1,round(.025/dt));rows=[]
for j in range(steps+1):
    if j%stride==0 or j==steps:
        rows.append(diagnostics(a,b,j*dt,pos,F))
        if j==0:
            assert rows[0]["wmin"]>0 and rows[0]["wmax"]<1
            assert len(rows[0]["regions"])==3
            if family in ("align_plus","align_minus"):
                sign=1 if family=="align_plus" else -1
                gg=rows[0]["geometry_budget"]
                assert abs(gg["pc"]+sign*.0192)<1e-10
                assert abs(gg["pressure_alignment"]+sign)<1e-10
                assert abs(gg["pressure_geometry"]-1/np.sqrt(5))<1e-10
                print("exact initial pressure alignment control PASS",family,flush=True)
        (out/"trace.json").write_text(json.dumps(rows))
    if j==steps:break
    a1,b1=dyn(a,b); p1,f1=sample(a,b,pos,F)
    a2,b2=dyn(a+dt*a1/2,b+dt*b1/2);p2,f2=sample(a+dt*a1/2,b+dt*b1/2,pos+dt*p1/2,F+dt*f1/2)
    a3,b3=dyn(a+dt*a2/2,b+dt*b2/2);p3,f3=sample(a+dt*a2/2,b+dt*b2/2,pos+dt*p2/2,F+dt*f2/2)
    a4,b4=dyn(a+dt*a3,b+dt*b3);p4,f4=sample(a+dt*a3,b+dt*b3,pos+dt*p3,F+dt*f3)
    a=proj(a+dt*(a1+2*a2+2*a3+a4)/6);b=(b+dt*(b1+2*b2+2*b3+b4)/6)*mask
    pos=(pos+dt*(p1+2*p2+2*p3+p4)/6)%(2*np.pi); F+=dt*(f1+2*f2+2*f3+f4)/6
    assert np.isfinite(a).all() and np.isfinite(F).all()
(out/"trace.json").write_text(json.dumps(rows))
# Time integrals on valid adjacent samples only; no interpolation across invalid samples.
intervals=[]
for left,right in zip(rows,rows[1:]):
    g,h=left["geometry_budget"],right["geometry_budget"]
    width=right["t"]-left["t"]
    if g["positive"] and h["positive"] and g["pressure_alignment"] is not None and h["pressure_alignment"] is not None:
        intervals.append((width,g,h))
def trap(key, transform=lambda v:v):
    return sum(width*(transform(g[key])+transform(h[key]))/2 for width,g,h in intervals)
# Duration estimated by linear interpolation of signed alignment, not an exact time bound.
def high_duration(threshold):
    total=0.
    for width,g,h in intervals:
        lo,hi=sorted([g["pressure_alignment"],h["pressure_alignment"]])
        if hi==lo: frac=float(abs(lo)>=threshold)
        else: frac=(max(0.,min(hi,-threshold)-lo)+max(0.,hi-max(lo,threshold)))/(hi-lo)
        total+=width*frac
    return total
summary=dict(family=family,valid_time=sum(v[0] for v in intervals),
    signed_work=trap("pc"),absolute_work=trap("pc",abs),bound_integral=trap("pressure_bound"),
    high_alignment_time_90=high_duration(.9),high_alignment_time_75=high_duration(.75),
    geometric_cost_integral=trap("VG"),invalid_samples=sum(not r["geometry_budget"]["positive"] for r in rows))
(out/"alignment_summary.json").write_text(json.dumps(summary,indent=2))
print("alignment summary",json.dumps(summary),flush=True)
print(json.dumps(dict(n=n,nu=nu,dt=dt,family=family,samples=len(rows),maxQtail=max(r["Qtail"] for r in rows),maxdet=max(r["det_error"] for r in rows),min_weight=min(r["wmin"] for r in rows),max_weight=max(r["wmax"] for r in rows),max_filtered_defect=max(abs(p["filtered_closure"]) for r in rows for p in r["regions"]),scope="periodic pilot; filtered closure defect explicitly measured; R3 UNKNOWN")),flush=True)
