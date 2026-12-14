"""GRAM-UV34: full periodic Galerkin replay, ultraviolet absorption and finite-minimum-leg cap."""
import json,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
for p in [ROOT.parent/'RAW-GRAM-TRIAD33',ROOT/'parent',ROOT.parent/'terminal33_gram']:
    if p.exists():sys.path.insert(0,str(p))
from check33 import NS, NU, initial, helic, theta, curl
T=.025
PANELS=[(1.,2.,4.),(1.,3.,6.)]
CASES=[(24,.0025,'multiscale'),(32,.0025,'multiscale'),(32,.0025,'broad'),(40,.0025,'broad'),(40,.00125,'broad'),(32,.0025,'weak'),(40,.0025,'weak'),(48,.0025,'broad'),(48,.00125,'broad')]
def ip(a,b):return float(np.sum((a.conj()*b).real))
def initial34(m,kind):
    if kind=='multiscale':return initial(m,kind)
    src=NS(24);rng=np.random.default_rng(41634);p=src.proj(src.fft(rng.normal(size=src.k.shape)))
    lo=p*((src.s>=2)&(src.s<=9));hi=p*((src.s>=20)&(src.s<=49));lo*=np.sqrt(.6/ip(lo,lo));hi*=np.sqrt(1.4/ip(hi,hi));p=lo+hi
    u=np.zeros_like(m.k,dtype=complex)
    for i,j,k in np.argwhere((src.s>=2)&(src.s<=49)):
        k0,k1,k2=src.k[:,i,j,k].astype(int)%m.n;u[:,k0,k1,k2]=p[:,i,j,k]
    return u*(.002 if kind=='weak' else 1.)

class Audit:
    def __init__(self,m):
        self.m=m;self.mask=m.mask&(m.r>0);self.r=m.r[self.mask];self.s=self.r**2;self.rad,self.bin=np.unique(self.r,return_inverse=True);self.x=np.array([-1,1])[:,None]*self.r[None,:];self.xrad=np.array([-1,1])[:,None]*self.rad[None,:]
        self.panels=[]
        for M,B,U in PANELS:
            edges=np.unique(np.r_[B,self.rad[(self.rad>B)&(self.rad<2*B)],2*B]);mid=(edges[:-1]+edges[1:])/2
            self.panels.append((M,B,U,np.diff(edges)/B,self.rad[None,:]>mid[:,None],theta(np.minimum(self.rad[:,None],self.rad[None,:]),B)))
    def snap(self,u,N):
        m=self.m;hp=helic(m,u)[:,:,self.mask];e=np.sum(abs(hp)**2,axis=1);amp=np.sum(np.sqrt(e),axis=0);ee=e.sum(axis=0)
        bins=np.stack([np.bincount(self.bin,weights=e[i],minlength=len(self.rad)) for i in range(2)])
        mom=[np.sum(bins*self.xrad**j,axis=0) for j in range(5)]
        nprod=np.sum((hp.conj()*helic(m,N)[:,:,self.mask]).real,axis=1);rows=[];remN=m.N(u*(m.r>PANELS[0][0]));remprod=np.sum((hp.conj()*helic(m,remN)[:,:,self.mask]).real,axis=1)
        for M,B,U,weights,high,th in self.panels:
            ml,hl,dl,m3,j4=[high@a for a in mom];lam=np.divide(hl,ml,out=np.zeros_like(hl),where=ml>0);ql=np.maximum(0.,dl-lam*hl);xl=dl*ql;rrl=np.maximum(0.,j4-2*lam*m3+lam**2*dl);Ravg=float(weights@(ml*rrl));Xavg=float(weights@xl)
            gr=self.xrad**2*(th@mom[0])[None,:]-2*self.xrad*(th@mom[1])[None,:]+(th@mom[2])[None,:];g=gr[:,self.bin];barY=float(weights@(ml*dl-hl**2));source=float(np.sum(g*nprod));remaining=float(np.sum(g*remprod));low=source-remaining;diss=float(np.sum(g*e*self.s));assert abs(diss-Xavg-Ravg)<2e-9*max(1.,diss)
            w=u*(m.r>U);nw=m.N(w);nh=helic(m,nw)[:,:,self.mask];nwp=np.sum((hp.conj()*nh).real,axis=1);uv=float(np.sum(g*nwp*(self.r>U)));ma=float(weights@ml);P=ip(m.s*w,nw);uv_alt=ma*P;uv_err=abs(uv-uv_alt);assert uv_err<2e-10*max(1.,abs(uv))
            ew=ee*(self.r>U);hw=(e*self.x).sum(axis=0)*(self.r>U);dw=float(np.sum(self.s*ew));j4w=float(np.sum(self.s**2*ew));m3w=float(np.sum(self.s*hw));Ruv=float(weights@(ml*np.maximum(0.,j4w-2*lam*m3w+lam**2*dw)));assert Ruv<=Ravg+2e-10*max(1.,Ravg)
            # Separate periodic sufficient absorption coefficient, using Fourier l1 and support r>U.
            l1=float(np.sum(np.sqrt(ew)));uvcap=l1/U*Ruv;assert abs(uv)<=uvcap+2e-10*max(1.,uvcap)
            alpha=l1/(NU*U);bounded=remaining-uv
            mb=float(ee[self.r>B].sum());db=float(np.sum(self.s[self.r>B]*ee[self.r>B]));sel=self.r>B/2;mt=float(ee[sel].sum());dtail=float(np.sum(self.s[sel]*ee[sel]));lowleg=(self.r>M)&(self.r<=U);A0=float(np.sum(self.r[lowleg]*amp[lowleg]));W=(np.sqrt(mb)*self.r[sel]+np.sqrt(db))**2;J=float(np.sum(W*amp[sel]**2));cap=18*A0*J;cap2=36*A0*(np.sqrt(mb*dtail)+np.sqrt(db*mt))**2;cap3=144*A0*mt*dtail
            assert abs(bounded)<=cap+2e-10*max(1.,cap);assert cap<=cap2+2e-10*max(1.,cap2) and cap2<=cap3+2e-10*max(1.,cap3)
            hk=float(np.sum(self.r**3/(self.s+U**2)*ee)/2);critical=float(np.sum(self.r*ew));assert critical<=4*hk+2e-10
            rows.append(dict(M=M,B=B,U=U,Y=barY,S=source,remaining=remaining,low=low,uv=uv,finite_min=bounded,X=Xavg,R=Ravg,Ruv=Ruv,uvcap=uvcap,alpha=alpha,cap=cap,cap2=cap2,cap3=cap3,H=hk,critical=critical,uv_error=uv_err,diss_error=abs(diss-Xavg-Ravg),Ydot=2*(source-NU*diss)))
        return rows

def run(n,dt,kind):
    m=NS(n);u=initial34(m,kind);a=Audit(m);steps=round(T/dt);dt=T/steps;rows=[];maxedge=0.;maxdiv=0.;Yerr=0.;ledger=None;stage_rows=[]
    keys=['Ydot','S','remaining','low','uv','finite_min','X','R','Ruv','uvcap','cap','cap2','cap3']
    def stage(u):
        nonlocal maxedge,maxdiv
        N=m.N(u);d=a.snap(u,N);e=np.sum(abs(u)**2,axis=0);maxedge=max(maxedge,float(np.sum(e*m.s**2*(np.max(abs(m.k),axis=0)>=int(n/3)-1))/max(np.sum(e*m.s**2),1e-300)));maxdiv=max(maxdiv,float(np.max(abs(np.sum(m.k*u,axis=0)))));stage_rows.extend(d);return N-NU*m.s*u,d,np.array([[x[k] for k in keys] for x in d])
    for j in range(steps+1):
        A,r,ra=stage(u)
        if j==0:y0=np.array([x['Y'] for x in r]);ledger=np.zeros_like(ra)
        Yerr=max(Yerr,float(np.max(abs(np.array([x['Y'] for x in r])-y0-ledger[:,0]))));rows.append(dict(t=j*dt,panels=r))
        if j==steps:break
        B,_,rb=stage(u+dt*A/2);C,_,rc=stage(u+dt*B/2);D,_,rd=stage(u+dt*C);ledger+=dt*(ra+2*rb+2*rc+rd)/6;u=m.proj(u+dt*(A+2*B+2*C+D)/6)
    out=[]
    for i,p in enumerate(PANELS):
        sr=stage_rows[i::len(PANELS)];integ=dict(zip(keys,ledger[i].tolist()));out.append(dict(M=p[0],B=p[1],U=p[2],integrals=integ,max_alpha=max(x['alpha'] for x in sr),max_uv_to_cap=max(abs(x['uv'])/max(x['uvcap'],1e-300) for x in sr),max_remaining_to_cap=max(abs(x['finite_min'])/max(x['cap'],1e-300) for x in sr),max_critical_over_4H=max(x['critical']/max(4*x['H'],1e-300) for x in sr),uv_positive=sum(x['uv']>1e-20 for x in sr),uv_negative=sum(x['uv']< -1e-20 for x in sr),sampled_half_viscosity_pass=all(x['alpha']<=.5 for x in sr)))
    return dict(n=n,dt=dt,kind=kind,stage_evaluations=4*steps+1,panel_checks=len(stage_rows),max_uv_error=max(x['uv_error'] for x in stage_rows),max_diss_error=max(x['diss_error'] for x in stage_rows),max_Y_ledger=Yerr,Q_edge=maxedge,div=maxdiv,summary=out,rows=rows)
if __name__=='__main__':
    ids=range(len(CASES)) if len(sys.argv)==1 else map(int,sys.argv[1:])
    for i in ids:
        d=run(*CASES[i]);(ROOT/f'part{i}.json').write_text(json.dumps(d,indent=2));print({k:v for k,v in d.items() if k!='rows'},flush=True)
