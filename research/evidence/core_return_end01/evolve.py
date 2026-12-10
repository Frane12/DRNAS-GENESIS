"""Continue the pinned zero-mean periodic control to a strict small-enstrophy gate."""
import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path
import numpy as np

def load_field(path,n,shear,out):
    source=path.read_text().rstrip("\n")
    assert hashlib.sha256(source.encode()).hexdigest()=="ffcd8a75d0e775da824939ef8ea12d605f583174df4d080ff1a074b7bf7c1c43"
    prefix=source.split("cuts=[",1)[0]
    saved=sys.argv
    sys.argv=[str(path),"--n",str(n),"--nu",".06","--dt",".0015","--out",str(out),"--family","shear" if shear else "reference"]
    field={}
    try:
        exec(compile(prefix,str(path),"exec"),field)
    finally:
        sys.argv=saved
    return field

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("source",type=Path)
p.add_argument("output",type=Path)
p.add_argument("--grid",type=int,required=True)
p.add_argument("--step-factor",type=float,default=1.)
p.add_argument("--shear",action="store_true")
a=p.parse_args()
a.output.mkdir(exist_ok=True,parents=True)
n=a.grid
g=load_field(a.source,n,a.shear,a.output)
q,axes,K,U,V=g["q"],g["axes"],g["K"],g["U"],g["V"]
ir,nonlin,project,densities=g["ir"],g["nonlinear"],g["project"],g["densities"]
mu=.06
m=3
gate=V*mu**2/(2*17)
time=0.
z0=None
history=[]
steps=0
coeffs={}
maxcfl=0.
phys_sample=.005 if a.step_factor<=1 else .01
def observe(NL):
    global z0
    e,f=densities(U,NL)
    z=float((q*e).sum())/2
    en=float(e.sum())/2
    pal=float((q*q*e).sum())
    work=float((q*f).sum())
    if z0 is None:
        z0=z
    L=1+max(0.,math.log(z/z0))
    kmax=2*(z/z0)**(1/3)*L**(2/3)
    sharp=soft=0.
    if kmax>=4:
        omega=ir(np.stack([1j*(K[(i+1)%3]*U[(i+2)%3]-K[(i+2)%3]*U[(i+1)%3]) for i in range(3)]))
        k=4
        while k<=kmax:
            lo=U*(m*m*q<=k*k)
            wk=0.
            for j in range(3):
                du=ir(1j*K[j]*lo)
                wk+=V*float((omega[j]*np.sum(omega*du,axis=0)).mean())
            sharp=max(sharp,wk)
            soft=max(soft,wk*min(1.,math.log2(kmax/k)))
            k*=2
    damping=mu*pal
    tail=float((q*q*e)[q>=(n/4)**2].sum())/pal
    # In the physical variables Z, W, Q scale as m^2, m^3, m^4. All ratios are unchanged.
    row=dict(t=time/m,E=en,Z=z*m*m,Q=pal*m**4,W=work*m**3,
             M_sharp=sharp*m**3,M_soft=soft*m**3,ratio=(work-sharp)/damping,
             ratio_soft=(work-soft)/damping,qtail=tail,Z_over_gate=z/gate,
             J_rate=(max(0.,work-sharp-damping)*m**3)**2/(damping*m**3*L**2),
             J_soft_rate=(max(0.,work-soft-damping)*m**3)**2/(damping*m**3*L**2))
    if a.shear:
        assert abs(z/z0-math.exp(-2*mu*time))<1e-8 and abs(work)<1e-9
    return row

def coeff(dt):
    if dt not in coeffs:
        x=-dt*mu*q
        v=np.expm1(x)
        mag=np.abs(x)>1e-4
        phi1=np.ones_like(x)
        np.divide(v,x,out=phi1,where=x!=0)
        phi2=.5+x/6+x*x/24
        np.divide(v-x,x*x,out=phi2,where=mag)
        coeffs[dt]=(np.exp(x),dt*phi1,dt*phi2)
        if len(coeffs)>12:
            coeffs.clear()
            return np.exp(x),dt*phi1,dt*phi2
    return coeffs[dt]

output=a.output/"trace.csv"
with output.open("w") as stream:
    writer=None
    next_sample=0.
    while True:
        NL,vmax=nonlin(U)
        if time>=next_sample-1.e-10:
            row=observe(NL)
            if writer is None:
                writer=csv.DictWriter(stream,fieldnames=row);writer.writeheader()
            writer.writerow(row);history.append(row)
            if len(history)%100==0:
                stream.flush()
                print(n,round(time/m,3),"Z/gate",round(row["Z_over_gate"],3),flush=True)
            if row["Z_over_gate"]<.90 or (a.shear and time/m>=.5-1e-10):
                break
            next_sample=round(next_sample+(m*phys_sample if time/m<2.5-1e-8 else (.12 if time/m<5. else .60)),9)
        assert time/m<40
        maxdt=(.0015 if time/m<2.5 else (.005 if time/m<5. else (.025 if time/m<10. else .1)))*a.step_factor
        adv=.20*(2*math.pi/n)/max(vmax,1e-10)
        dt=min(maxdt,adv,next_sample-time)
        assert dt>0
        expd,h1,h2=coeff(dt)
        predicted=expd*U+h1*NL
        NL2,_=nonlin(predicted)
        U=project(predicted+h2*(NL2-NL))
        maxcfl=max(maxcfl,dt*vmax/(2*math.pi/n))
        time+=dt;steps+=1
summary={"n":n,"step_factor":a.step_factor,"steps":steps,"samples":len(history),
         "physical_time":time/m,"physical_Z_gate":m*m*gate,"max_CFL":maxcfl,
         "max_Qtail":max(r["qtail"] for r in history),"final":history[-1]}
(a.output/"summary.json").write_text(json.dumps(summary,indent=2))
print(n,time/m,steps,history[-1]["Z_over_gate"],flush=True)
