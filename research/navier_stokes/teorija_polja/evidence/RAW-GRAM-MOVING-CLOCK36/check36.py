"""Prescribed shrinking heat clock for the full quintic Gram source.
Uses unchanged CLOCK35 evaluator and full retained periodic NS solver.
No R3 continuum certificate.
"""
import json,sys,math
from pathlib import Path
from fractions import Fraction
from random import Random
import numpy as np
ROOT=Path(__file__).resolve().parent
for p in [ROOT.parent/'RAW-GRAM-SIGNED-CLOCK35',ROOT/'parent']:
    if p.exists():sys.path.insert(0,str(p))
from check35 import Clock,NS,NU,M,B,U,initial34,helic
T=.01
CASES=[(24,.005,'multiscale'),(32,.005,'multiscale'),(24,.0025,'multiscale'),(40,.005,'broad'),(48,.005,'broad'),(40,.0025,'broad')]
VCUTS=[2.,3.,4.,5.,6.,8.,12.,16.,24.,32.,48.]

def exact_checks():
    rng=Random(41636);count=0
    for _ in range(3000):
        x,y,z=sorted([Fraction(rng.randrange(1,100),10)**2 for _ in range(3)])
        b=Fraction(rng.randrange(1,100),10)**2;V2=Fraction(rng.randrange(1,120),10)**2
        L5=x+y+z+2*b
        if z<=V2 and b<=V2:assert L5<=5*V2
        else: assert z>V2 or b>V2
        if z<=4*y and z>V2:assert y>V2/4
        r=Fraction(rng.randrange(1,100),10);s=Fraction(rng.randrange(1,100),10)
        assert Fraction(3,2)*(r*r+2*s*s)-(r+s)**2==(r-2*s)**2/2
        count+=1
    return {'fixtures':count,'scope':'exact scalar support/rate checks; not PDE certification'}

class MovingClock(Clock):
    def __init__(self,m):
        super().__init__(m)
        self.nodes={i:np.polynomial.legendre.leggauss(i) for i in (3,6)}
    def integral(self,u,N,ell,order=3):
        if ell<=0:return np.zeros(4)
        z,w=self.nodes[order];acc=np.zeros(4)
        for a,b in zip((z+1)*ell/2,w*ell/2):
            heat=np.exp(-NU*a*self.m.s)
            acc+=b*np.array(self.eval(heat*u,heat*N))
        return acc
    def band_caps(self,u,N):
        hu=helic(self.m,u)[:,:,self.mask];hn=helic(self.m,N)[:,:,self.mask]
        eu=np.sum(abs(hu)**2,axis=1);en=np.sum(abs(hn)**2,axis=1)
        au=np.sum(np.sqrt(eu),axis=0);an=np.sum(np.sqrt(en),axis=0)
        A=float(np.sum(self.r[self.lowleg]*au[self.lowleg]));AN=float(np.sum(self.r[self.lowleg]*an[self.lowleg]))
        cache={}
        def tail(c):
            if c not in cache:
                h=self.r>c
                cache[c]=(float(eu[:,h].sum()),float(np.sum(au[h]**2)),float(np.sum(an[h]**2)),float(np.sum(np.sqrt(eu[:,h]*en[:,h]))))
            return cache[c]
        def Q(c,d):
            mass,_,_,cross=tail(c);_,v,n,_=tail(d)
            return 13.5/NU*(2*cross*A*v+mass*AN*v+2*mass*A*math.sqrt(v*n))
        base=Q(B,B/2)
        tails=[Q(V,B/2)+Q(B,V/2) for V in VCUTS]
        return base,tails
    def moving_caps(self,ell,base,tails):
        if ell<=0:return 0.,0.
        vals=[min(1.,5*NU*ell*V*V)*base+t for V,t in zip(VCUTS,tails)]
        i=int(np.argmin(vals));return min(base,vals[i]),VCUTS[i]

def run(n,dt,kind,T=T):
    m=NS(n);u=initial34(m,kind);a=MovingClock(m);steps=round(T/dt);dt=T/steps
    assert steps%2==0
    capell=T/2;led=np.zeros(9);rows=[];maxedge=0.;maxdiv=0.;stage_count=0;maxledger=np.zeros(2);maxquad=0.;maxcapratio=0.;ratios=[];capchecks=0
    def stage(u,t,early):
        nonlocal maxedge,maxdiv,stage_count,maxcapratio,capchecks
        N=m.N(u);F=a.eval(u);tau=max(0.,T-t);l0=tau;l1=min(capell,tau)
        p=a.integral(u,N,l0);q=p.copy() if l1==l0 else a.integral(u,N,l1)
        base,tails=a.band_caps(u,N);cap0,V0=a.moving_caps(l0,base,tails);cap1,V1=a.moving_caps(l1,base,tails)
        for val,cap,ell in ((p[1],cap0,l0),(q[1],cap1,l1)):
            assert abs(val)<=cap+1e-10*max(1.,cap)
            capchecks+=1
            if ell>0:
                ratios.append(cap/max(base,1e-300));maxcapratio=max(maxcapratio,abs(val)/max(cap,1e-300))
        residual=a.eval(np.exp(-NU*l1*m.s)*u) if early else 0.
        e=np.sum(abs(u)**2,axis=0);maxedge=max(maxedge,float(np.sum(e*m.s**2*(np.max(abs(m.k),axis=0)>=int(n/3)-1))/max(np.sum(e*m.s**2),1e-300)));maxdiv=max(maxdiv,float(np.max(abs(np.sum(m.k*u,axis=0)))));stage_count+=1
        rate=np.array([F,p[1],q[1],residual,p[2],p[3],cap0,base,cap1])
        diag=dict(F=F,full=p.tolist(),capped=q.tolist(),base_cap=base,full_cap=cap0,capped_cap=cap1,V_full=V0,V_capped=V1)
        return N-NU*m.s*u,rate,diag,N
    for j in range(steps+1):
        t=j*dt;early=j<steps//2
        A,ra,d,N=stage(u,t,early)
        if j==0:p0=d['full'][0];q0=d['capped'][0]
        errs=[abs(led[0]-(p0-d['full'][0]+led[1])),abs(led[0]-(q0-d['capped'][0]+led[2]+led[3]))]
        maxledger=np.maximum(maxledger,errs)
        rows.append(dict(t=t,**d,integrals=led.tolist(),ledger_defects=errs))
        if j==0 or j==steps//2 or j==steps:
            for ell,v in ((T-t,d['full']),(min(capell,T-t),d['capped'])):
                fine=a.integral(u,N,ell,6);maxquad=max(maxquad,float(np.max(abs(fine-np.array(v)))))
        if j==steps:break
        b,rb,_,_=stage(u+dt*A/2,t+dt/2,early);c,rc,_,_=stage(u+dt*b/2,t+dt/2,early);d0,rd,_,_=stage(u+dt*c,t+dt,early)
        led+=dt*(ra+2*rb+2*rc+rd)/6
        u=m.proj(u+dt*(A+2*b+2*c+d0)/6)
    assert max(maxledger)<1e-6 and maxquad<1e-8
    assert rows[-1]['full']==[0.,0.,0.,0.] and rows[-1]['capped']==[0.,0.,0.,0.]
    return dict(n=n,dt=dt,kind=kind,T=T,stages=stage_count,cap_checks=capchecks,initial_Phi_full=p0,initial_Phi_capped=q0,F_integral=float(led[0]),C_full_integral=float(led[1]),C_capped_integral=float(led[2]),heat_residual_capped=float(led[3]),spectator_integral=float(led[4]),triad_legs_integral=float(led[5]),full_band_cap_integral=float(led[6]),base_cap_integral=float(led[7]),capped_band_cap_integral=float(led[8]),max_full_ledger=float(maxledger[0]),max_capped_ledger=float(maxledger[1]),max_heat_quadrature_difference=maxquad,max_actual_over_new_cap=maxcapratio,median_sampled_cap_ratio=float(np.median(ratios)),Q_edge=maxedge,div=maxdiv,rows=rows)
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='exact':
        d=exact_checks();(ROOT/'exact36.json').write_text(json.dumps(d,indent=2)+'\n');print(d);sys.exit()
    ids=range(len(CASES)) if len(sys.argv)==1 else map(int,sys.argv[1:])
    for i in ids:
        d=run(*CASES[i]);(ROOT/f'part{i}.json').write_text(json.dumps(d,indent=2)+'\n');print(json.dumps({k:v for k,v in d.items() if k!='rows'}),flush=True)
