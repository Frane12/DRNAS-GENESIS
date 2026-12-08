"""FULL-SHELL-CLOCK60: complete critical shell budgets over a new finite periodic trajectory.
No continuum certification; no moving-cutoff derivative; no native SAT execution.
"""
import argparse, csv, json, math
from pathlib import Path
import numpy as np
from scipy import fft

ap=argparse.ArgumentParser()
ap.add_argument("--n",type=int,required=True)
ap.add_argument("--nu",type=float,required=True)
ap.add_argument("--dt",type=float,required=True)
ap.add_argument("--T",type=float,default=1.5)
ap.add_argument("--variant",choices=("base","phase","mixed"),default="base")
a=ap.parse_args()
n,nu,dt,T=a.n,a.nu,a.dt,a.T
assert n%2==0 and nu>0 and dt>0
ns=round(T/dt); stride=round(.01/dt)
assert abs(ns*dt-T)<1e-10 and abs(stride*dt-.01)<1e-10 and ns%stride==0
out=Path("result");out.mkdir(exist_ok=True)
k0=fft.fftfreq(n,1/n)
k=np.array(np.broadcast_arrays(k0[:,None,None],k0[None,:,None],fft.rfftfreq(n,1/n)[None,None,:]))
q=np.sum(k*k,axis=0);r=np.sqrt(q);safe=np.where(q>0,q,1)
mask=np.all(abs(k)<n/3,axis=0);mask[0,0,0]=False
wt=np.ones(n//2+1);wt[1:-1]=2
def ft(u):return fft.rfftn(u,axes=(-3,-2,-1),workers=2)
def ir(u):return fft.irfftn(u,s=(n,)*3,axes=(-3,-2,-1),workers=2)
def cross(u,v):return np.cross(u,v,axisa=0,axisb=0,axisc=0)
def project(U):
    return (U-k*np.sum(k*U,axis=0)/safe)*mask
def curl(U):return 1j*cross(k,U)
def norm(U,p):return float(np.sum(abs(U)**2*r**p*wt))/n**6
def rhs(U):return project(ft(cross(ir(U),ir(curl(U)))))-nu*q*U
def init():
    # fixed three-dimensional perturbation of a mixed-helicity 3-4-5 triad;
    # all modes and phases declared in advance, identical for every mesh.
    x=np.arange(n)*2*np.pi/n
    X=[x[:,None,None],x[None,:,None],x[None,None,:]]
    modes=[((3,0,0),1,1.,0.),((0,4,0),1,1.,0.),((-3,-4,0),-1,1.,0.),
           ((1,1,1),-1,.37,.31),((2,-1,1),1,.41,.83),
           ((0,1,2),-1,.29,1.19),((1,-2,2),1,.23,.47)]
    if a.variant=="phase":
        phases=(0.,0.,1.4,.91,1.71,2.13,.77)
        modes=[(p,h,b,phases[i]) for i,(p,h,b,ph) in enumerate(modes)]
    elif a.variant=="mixed":
        modes=[((2,1,1),1,1.,.2),((1,-3,2),-1,.9,.7),((-3,2,-3),1,.8,1.1),
               ((3,2,1),-1,.71,.3),((-1,2,3),1,.65,1.8),
               ((2,-2,3),-1,.52,2.4),((1,1,-2),1,.44,.9)]
    u=np.zeros((3,n,n,n))
    for p,s,b,phase in modes:
        p=np.array(p,dtype=float);unit=p/np.linalg.norm(p)
        e=np.array([0.,0.,1.]);e-=unit*np.dot(unit,e)
        if np.linalg.norm(e)<.1:e=np.array([1.,0.,0.]);e-=unit*np.dot(unit,e)
        e/=np.linalg.norm(e);f=np.cross(unit,e)
        ang=sum(v*z for v,z in zip(p,X))+phase
        u+=2*b*(e[:,None,None,None]*np.cos(ang)-s*f[:,None,None,None]*np.sin(ang))
    U=project(ft(u));return U*math.sqrt(24.72/norm(U,0))
def rate(U):
    u=ir(U);om=ir(curl(U));B=cross(u,om);lu=ir(U*r)
    F=2*float(np.mean(np.sum(lu*B,axis=0)))
    return F,float(np.mean(np.sum(u*B,axis=0))),float(np.mean(np.sum(om*B,axis=0)))
# Full field, fixed-time maximum-triad-radius decomposition.
# F_j is a nested cubic difference, NOT a derivative of a shell energy.
JMAX=int(np.floor(np.log2(np.max(r[mask]))))+1
def full_shell_clock(U,K,D,F):
    row={}
    prev=0.; prevD=0.; sumF=0.; sumD=0.; sumR=0.
    pos=0.; neg=0.; L=0.; M=0.; Lg=0.; excluded=0.; B=0.
    # C=2200 is the conservative periodic lattice bound from SHELL-GATE58.
    # Exclude tiny Dstar only for ratios, not for the exact signed budget.
    for j in range(JMAX+1):
        radius=2.**j
        W=U*((r>=radius)&(r<2*radius))
        Kj=norm(W,1); Dj=norm(W,3)
        B=.5*B+math.sqrt(Kj)
        Dstar=prevD+Dj
        current=rate(U*(r<2*radius))[0]
        Fj=current-prev
        Rj=Fj-nu*Dstar
        assert abs(Fj)<=2200*Dstar*B+1e-8*max(1.,abs(current),abs(prev))
        sumF+=Fj; sumD+=Dstar; sumR+=Rj
        pos+=max(Rj,0.);neg+=min(Rj,0.)
        g=0.
        if Dstar>1e-12*D and Rj>0:
            g=Rj/(nu*Dstar)
            L=max(L,radius)
            M=max(M,radius*g)
            Lg=max(Lg,radius**2*g)
        else:
            excluded+=max(Rj,0.)
        p=f"full_j{j}_"
        row.update({p+"F":Fj,p+"K":Kj,p+"D":Dj,p+"Dstar":Dstar,
                    p+"R":Rj,p+"normR":Rj/K,p+"g":g,p+"B":B})
        prev=current;prevD=Dj
    assert abs(sumF-F)<1e-8*max(1.,abs(F))
    assert abs(sumD-2*D)<1e-8*max(1.,D)
    assert abs(sumR-(F-2*nu*D))<1e-8*max(1.,abs(F),nu*D)
    assert pos/K <= 8*nu*Lg+excluded/K+1e-8*max(1.,pos/K)
    row.update(full_signed=sumR/K,full_positive=pos/K,full_negative=neg/K,
               full_Lambda=L,full_M=M,full_LambdaM=L*M,full_Lambda2=L**2,
               full_max_r2g=Lg,full_excluded_positive=excluded/K,
               full_F_recon=sumF-F,full_D_recon=sumD-2*D)
    return row

def measure(U,t,Zref):
    E=norm(U,0)/2;Z=norm(U,2)/2;K=norm(U,1);D=norm(U,3)
    Q=norm(U,4)
    B=cross(ir(U),ir(curl(U)))
    P=float(np.mean(np.sum(ir(U*q)*B,axis=0)))
    F,Ezero,Hzero=rate(U)
    tail=U*(r>=n/4)
    div=float(np.sqrt(np.sum(abs(np.sum(k*U,axis=0))**2*wt)/max(1.,np.sum(abs(U)**2*q*wt))))
    row=dict(t=t,E=E,Z=Z,K=K,D=D,Q=Q,P=P,Zdot=P-nu*Q,Kdot=F-2*nu*D,
             F=F,tailD=norm(tail,3)/D,tailQ=norm(tail,4)/Q,divergence=div,
             E_nonlinear=Ezero,H_nonlinear=Hzero)
    for kappa in (1,2,4,8):
        cut=kappa*(1+Z/Zref)**(1/3); V=U*(r>cut)
        KH=norm(V,1);DH=norm(V,3);FH,ez,hz=rate(V)
        assert abs(ez)<1e-8*max(1,abs(FH)) and abs(hz)<1e-8*max(1,abs(FH))
        row.update({f"k{kappa}":cut,f"KH{kappa}":KH,f"DH{kappa}":DH,f"FH{kappa}":FH,
                    f"exH{kappa}":(FH-nu*DH/2)/K,
                    f"exAll{kappa}":(FH-nu*D/2)/K,
                    f"mixed{kappa}":(F-FH)/K})
    row.update(full_shell_clock(U,K,D,F))
    return row
# Negative control: exact single-mode shear, entire cubic vanishes.
x=np.arange(n)*2*np.pi/n
shear=np.zeros((3,n,n,n));shear[1]=np.sin(x[:,None,None])
assert abs(rate(project(ft(shear)))[0])<1e-10
U=init();Zref=norm(U,2)/2;rows=[]
maxcfl=0.
for i in range(ns+1):
    if i%stride==0:
        row=measure(U,i*dt,Zref)
        cfl=dt*n/(2*np.pi)*float(np.max(np.sqrt(np.sum(ir(U)**2,axis=0))))
        maxcfl=max(maxcfl,cfl);row["CFL"]=cfl
        rows.append(row)
        if i%max(stride,10*stride)==0:print("TRIAD_CYCLE",json.dumps(row),flush=True)
    if i==ns:break
    b1=rhs(U);b2=rhs(U+dt*b1/2);b3=rhs(U+dt*b2/2);b4=rhs(U+dt*b3)
    U=project(U+dt*(b1+2*b2+2*b3+b4)/6)
    if i%stride==0:assert np.isfinite(U).all()
def area(v,t):
    return float(np.sum((v[:-1]+v[1:])*.5*np.diff(t)))
t=np.array([x["t"] for x in rows]);col=lambda key:np.array([x[key] for x in rows])
energy_residual=float(col("E")[-1]-col("E")[0]+2*nu*area(col("Z"),t))
critical_residual=float(col("K")[-1]-col("K")[0]-area(col("Kdot"),t))
summary=dict(scope="periodic finite-mode trajectory and sampled quadrature; no continuum proof",
    N=n,nu=nu,dt=dt,T=T,variant=a.variant,samples=len(rows),energy_residual=energy_residual,
    critical_residual=critical_residual,maxCFL=maxcfl,maxTailD=float(max(col("tailD"))),
    maxTailQ=float(max(col("tailQ"))),maxDiv=float(max(col("divergence"))),
    Z_initial=rows[0]["Z"],Z_final=rows[-1]["Z"],Z_peak=float(max(col("Z"))),
    Z_peak_t=float(t[np.argmax(col("Z"))]),cutoffs={})
for kappa in (1,2,4,8):
    v=col(f"exH{kappa}");w=col(f"exAll{kappa}")
    integ=np.r_[0,np.cumsum((v[:-1]+v[1:])*.5*np.diff(t))]
    summary["cutoffs"][str(kappa)]=dict(
        signed=area(v,t),signed_coarse=area(v[::2],t[::2]),
        positive=area(np.maximum(v,0),t),maximum_prefix=float(max(integ)),
        signed_total_budget=area(w,t),positive_samples=int(np.sum(v>0)),
        minimum=float(min(v)),maximum=float(max(v)),
        sign_changes=int(np.sum(v[:-1]*v[1:]<0)),
        mixed_signed=area(col(f"mixed{kappa}"),t))
summary["full_shell_clock"]={"JMAX":JMAX,"shells":{}}
for key in ("full_signed","full_positive","full_negative","full_Lambda","full_M","full_LambdaM","full_Lambda2","full_max_r2g","full_excluded_positive"):
    v=col(key)
    summary["full_shell_clock"][key]={"integral":area(v,t),"max":float(max(v)),"min":float(min(v))}
v=col("full_signed")
integ=np.r_[0,np.cumsum((v[:-1]+v[1:])*.5*np.diff(t))]
summary["full_shell_clock"].update(LM_coarse=area(col("full_LambdaM")[::2],t[::2]),signed_coarse=area(v[::2],t[::2]),logK_change=float(np.log(col("K")[-1]/col("K")[0])),
    logK_max_gain=float(max(np.log(col("K")/col("K")[0]))),signed_max_prefix=float(max(integ)),
    F_recon_max=float(max(abs(col("full_F_recon")))),D_recon_max=float(max(abs(col("full_D_recon")))))
for j in range(JMAX+1):
    p=f"full_j{j}_";v=col(p+"normR")
    summary["full_shell_clock"]["shells"][str(j)]={"signed":area(v,t),"positive":area(np.maximum(v,0),t),
        "negative":area(np.minimum(v,0),t),"positive_samples":int(sum(v>1e-12)),
        "g_max":float(max(col(p+"g")))}
with (out/"trace.csv").open("w") as f:
    writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
(out/"summary.json").write_text(json.dumps(summary,indent=2))
print("MARGIN_SWEEP63_SUMMARY",json.dumps(summary),flush=True)
