"""Plan regularnosti 2026-12-16 pp. 2-5: accepted-step first-record ledger.
Same fixed-input TG as CHECKPOINT37. Finite T3 Galerkin replay, NOT R3 certificate.
Cubic determinant quadrature on dealiased band; physical vs Galerkin P_M' not yet split.
"""
import os,json,pathlib,hashlib
import numpy as np
fixed=pathlib.Path(__file__).parents[1]/"CORE-CHECKPOINT37"/"fixed_checkpoint_audit.py"
src=fixed.read_text()
marker="targets=[0,"
assert src.count(marker)==1
g={"__file__":str(fixed),"__name__":"record_replay"}
exec(compile(src.split(marker)[0],str(fixed),"exec"),g)
N=g["N"]; K=np.rint(g["K"]).astype(float); K2=(K*K).sum(axis=0)
mask=(np.max(abs(K),axis=0)<N/3)&(K2>0)
assert np.array_equal(mask,g["mask"]),(N,"mask mismatch")
assert N>3*int(np.max(abs(K[:,mask])))
u=g["u"]; nu=g["nu"]; U=g["U"]; ell=g["ell"]; duration=g["duration"]
dt_scale=g["dt_scale"]; samples=g["samples"]; inv=g["inv"]; rhs=g["rhs"]; proj=g["proj"]; peak=g["peak"]
# Validate metadata immediately, rather than discovering missing keys after evolution.
assert all(k in g for k in ("input_sha256","tau_end","duration","U","ell","nu"))
assert abs(U*ell/nu-float(os.environ["RE"]))<1e-8*max(1.,float(os.environ["RE"]))
vol=(2*np.pi)**3; E0=vol*float(np.sum(abs(u)**2)/2); Y0=vol*float(np.sum(K2*np.sum(abs(u)**2,axis=0)))
cuts=[0,2,4,8]; radial=np.sqrt(K2)
scalar_inv=lambda z:np.fft.ifftn(z,norm="forward").real
def determinant_prod(v,lo):
    w=v*(radial>=lo)
    s00=scalar_inv(1j*K[0]*w[0]); s11=scalar_inv(1j*K[1]*w[1]); s22=scalar_inv(1j*K[2]*w[2])
    s01=scalar_inv(.5j*(K[1]*w[0]+K[0]*w[1]))
    s02=scalar_inv(.5j*(K[2]*w[0]+K[0]*w[2]))
    s12=scalar_inv(.5j*(K[2]*w[1]+K[1]*w[2]))
    return -4*vol*float(np.mean(s00*s11*s22+2*s01*s02*s12-s00*s12*s12-s11*s02*s02-s22*s01*s01))
def measure(t,v,f):
    amp=np.sum(abs(v)**2,axis=0); E=vol*float(amp.sum()/2)
    Y=vol*float(np.sum(K2*amp)); X=vol*float(np.sum(K2*K2*amp))
    Eprime=vol*float(np.vdot(v,f).real)
    Yprime=2*vol*float(np.vdot(K2*v,f).real)
    P=(Yprime+2*nu*X)/2
    Pm=[determinant_prod(v,m) for m in cuts]
    assert abs(Eprime+nu*Y)<1e-8*max(1.,abs(nu*Y)),("E",t,Eprime,nu*Y)
    assert abs(P-Pm[0])<1e-8*max(1.,abs(P),abs(Pm[0]),nu*X),("P",t,P,Pm[0])
    return [t,E,Y,X,P,*Pm]
rows=[]; t=0.; steps=0; a=rhs(u)
rows.append(measure(t,u,a))
for target in np.linspace(0,duration,samples+1)[1:]:
    while t<target-1e-13:
        dt=min(dt_scale*min(.012,.35/(N*max(peak(inv(u)),1e-12)),.6/(nu*K2[mask].max())),target-t)
        bb=rhs(u+dt*a/2); c=rhs(u+dt*bb/2); d=rhs(u+dt*c)
        u=proj(u+dt*(a+2*bb+2*c+d)/6); t+=dt; steps+=1
        a=rhs(u); rows.append(measure(t,u,a))
    t=float(target)
    if steps and steps%100==0:print("PROGRESS",steps,t,rows[-1][2]/Y0,flush=True)
r=np.array(rows,float)
assert np.all(np.diff(r[:,0])>0) and np.isfinite(r).all()
def crossings(y):
    # First endpoint-bracketed upward crossing, linearly interpolated.
    # No claim of absence of within-step missed crossings.
    ids=np.flatnonzero((r[:-1,2]<y)&(r[1:,2]>=y))
    if not len(ids):return None
    i=int(ids[0]); f=(y-r[i,2])/(r[i+1,2]-r[i,2])
    return dict(t=float(r[i,0]+f*(r[i+1,0]-r[i,0])),i=i,t_lo=float(r[i,0]),t_hi=float(r[i+1,0]))
def segment(a,b):
    tt=np.r_[a,r[(r[:,0]>a)&(r[:,0]<b),0],b]
    rr=np.column_stack([np.interp(tt,r[:,0],r[:,i]) for i in range(1,r.shape[1])])
    return rr[0],rr[-1],np.trapezoid(rr,tt,axis=0)
blocks=[]; left=dict(t=0.,i=0,t_lo=0.,t_hi=0.)
j=1
while True:
    Yj=2**j*Y0; right=crossings(Yj)
    if right is None:break
    a0,b0=left["t"],right["t"]; start,end,integral=segment(a0,b0)
    # columns after time: E,Y,X,P,Pm0,Pm2,Pm4,Pm8
    Dj=nu*integral[1]; dE=start[0]-end[0]; net=(integral[3]-nu*integral[2])/Yj
    kappa=Yj/nu**2; m=( (nu**2/E0)**2*kappa )**(1/3)
    formal_full=bool(m<1 and 4*kappa>radial[mask].max())
    last=a0
    low=Yj/2
    for i in range(left["i"],right["i"]+1):
        ya,yb=r[i,2],r[i+1,2]
        if ya<low<=yb and yb>ya:
            x=r[i,0]+(low-ya)/(yb-ya)*(r[i+1,0]-r[i,0])
            if a0<=x<=b0:last=float(x)
        elif ya==low and a0<=r[i,0]<=b0:last=float(r[i,0])
    Bj=[float((integral[4+i]-.9*nu*integral[2])/Yj) for i in range(len(cuts))]
    blocks.append(dict(j=j,Yj=Yj,first=right,start=left,final_ascent_start=last,
        tau_start=a0*U/ell,tau_end=b0*U/ell,Dj=Dj,deltaE=dE,
        energy_residual=Dj-dE,net_growth=net,growth_residual=net-.25,
        m_formal=m,upper_formal=4*kappa,formal_full=formal_full,
        B_formal=Bj[0] if formal_full else None,
        fixed_lower_cut_diagnostics=dict(zip(map(str,cuts),Bj)),
        midpoint_crossing_is_not_certified=True))
    left=right;j+=1
meta=dict(N=N,dt_scale=dt_scale,nu=nu,Re=U*ell/nu,steps=steps,tau_end=g["tau_end"],
          E0=E0,Y0=Y0,volume=vol,input_sha256=g["input_sha256"],
          source_sha256=hashlib.sha256(src.encode()).hexdigest(),
          columns=["t","E","Y","X","P_rhs","P_det_0","P_det_2","P_det_4","P_det_8"],
          final_Y_ratio=float(r[-1,2]/Y0),final_E_ratio=float(r[-1,1]/E0),
          scope="T3 physical integrals; Galerkin step endpoint diagnostics, linear crossing brackets/trapezoid; no continuum or interval cert; fixed m cuts diagnostic only; P_M derivative term split and projected force H/G/P not yet computed")
out=dict(meta=meta,blocks=blocks)
np.savez_compressed("record-step-ledger.npz",rows=r,columns=np.array(meta["columns"]))
pathlib.Path("record-block49.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print("RECORD_BLOCK49_FINAL",json.dumps(out,allow_nan=False))
