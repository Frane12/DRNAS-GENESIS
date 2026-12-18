"""CAPTURE20: full 3D evolved-state second time jets, no imposed curvature.
Padded grid m=2n represents support through 3K exactly for retained K<n/3.
Continuum jets evaluated at Galerkin states are not continuum trajectories.
"""
import argparse,json,math,importlib.util,csv
from pathlib import Path
import numpy as np
p=Path(__file__).resolve().parents[1]/'capture10'/'audit.py'
s=importlib.util.spec_from_file_location('base',p);base=importlib.util.module_from_spec(s);s.loader.exec_module(base)

def jet(a,k,q,safe,nu,keep=None):
    def nl(a,b):return base.project(base.fft(base.cross(base.inv(a),base.inv(base.curl(b,k)))),k,safe)
    def proj(a):return a if keep is None else a*keep
    f=proj(nl(a,a))-nu*q*a
    g=proj(nl(f,a)+nl(a,f))-nu*q*f
    wh,fh,gh=[base.curl(z,k) for z in (a,f,g)]
    w,w1,w2=[base.inv(z) for z in (wh,fh,gh)]
    def strain(a):
        h=base.inv(1j*a[:,None]*k[None]);return (h+h.swapaxes(0,1))/2
    def tri(a,s,b):return float(np.mean(np.einsum('i...,ij...,j...->...',a,s,b)))
    S=strain(a)
    P=tri(w,S,w);P1=2*tri(w1,S,w);P2=2*tri(w2,S,w)+2*tri(w1,S,w1)
    del S,w2
    S1=strain(f);P1+=tri(w,S1,w);P2+=4*tri(w1,S1,w)
    del S1,w1
    S2=strain(g);P2+=tri(w,S2,w);del S2,w
    D=nu*base.inner(q*wh,wh)
    D1=2*nu*base.inner(q*wh,fh);D2=2*nu*(base.inner(q*fh,fh)+base.inner(q*wh,gh))
    Z=base.inner(wh,wh)/2;E=base.inner(a,a)/2
    out=dict(E=E,Z=Z,P=P,D=D,P1=P1,P2=P2,D1=D1,D2=D2)
    if P>D>0:
        drift=D1/D-P1/P;cd=D2/D-(D1/D)**2;cp=P2/P-(P1/P)**2
        C=cd-cp;b=drift/math.sqrt(Z);growth=(P-D)/Z**1.5
        out.update(rho=D/P,drift=drift,C=C,CZ=C/Z,b=b,growth_theta=growth,
                   b_theta=C/Z-.5*b*growth,logD_curvature=cd,logP_curvature=cp)
    return out

class Padded:
    def __init__(self,n):
        self.n=n;self.m=2*n;self.k,self.q,self.safe=base.grid(self.m)
        assert self.m>6*(math.ceil(n/3)-1)
        self.idx=np.ix_(*[np.fft.fftfreq(n,1/n).astype(int)%self.m]*3)
    def __call__(self,a,nu):
        b=np.zeros((3,self.m,self.m,self.m),complex);b[(slice(None),)+self.idx]=a
        return jet(b,self.k,self.q,self.safe,nu)

def initial(n,k,q,safe,mask,case,seed):
    x,y,z=np.meshgrid(*[2*np.pi*np.arange(n)/n]*3,indexing='ij')
    if case=='tg':v=np.array([np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),0*z])
    elif case=='mixed':v=np.array([np.sin(z)+np.cos(y)+.8*np.sin(3*y)*np.cos(2*z),np.sin(x)+np.cos(z)+.8*np.sin(3*z)*np.cos(2*x),np.sin(y)+np.cos(x)+.8*np.sin(3*x)*np.cos(2*y)])
    elif case=='recovery':v=np.array([np.sin(y),0*y,np.sin(x)-np.cos(x)*np.sin(y)])
    else:
        rng=np.random.default_rng(seed);v=np.zeros((3,n,n,n))
        for _ in range(32):
            m=rng.integers(-3,4,3);phase=rng.uniform(0,2*np.pi);amp=rng.normal(size=3)
            if np.any(m):v+=amp[:,None,None,None]*np.cos(m[0]*x+m[1]*y+m[2]*z+phase)
    a=base.project(base.fft(v),k,safe)*mask;a[:,0,0,0]=0
    return a/math.sqrt(base.inner(a,a))

def run(n,nu,case,seed,dt,T,sample,out):
    k,q,safe=base.grid(n);keep=np.max(abs(k),axis=0)<n/3
    edge=np.max(abs(k),axis=0)>=.8*(math.ceil(n/3)-1)
    def proj(a):return base.project(a,k,safe)*keep
    def rhs(a):return proj(base.fft(base.cross(base.inv(a),base.inv(base.curl(a,k)))))-nu*q*a
    a=initial(n,k,q,safe,keep,case,seed);pad=Padded(n)
    steps=round(T/dt);dt=T/steps;stride=max(1,round(sample/dt))
    rows=[];theta=0.;lastZ=None;counter=0
    for i in range(steps+1):
        wh=base.curl(a,k);Z=base.inner(wh,wh)/2
        if lastZ is not None:theta+=dt*(math.sqrt(lastZ)+math.sqrt(Z))/2
        lastZ=Z
        if i%stride==0 or i==steps:
            full=pad(a,nu);gal=jet(a,k,q,safe,nu,keep)
            D=full['D'];tail=nu*float((q*(abs(wh)**2).sum(0))[edge].sum())/D
            assert abs(full['P']-gal['P'])<1e-8*(1+abs(full['P']))
            assert abs(full['D1']-gal['D1'])<1e-8*(1+abs(full['D1']))
            row=dict(t=i*dt,theta=theta,tail_D=tail,**full,gal=gal)
            if 'CZ' in full:
                delta=abs(full['CZ']-gal['CZ'])
                row['CZ_relative_defect']=delta/max(1.,abs(full['CZ']),abs(gal['CZ']))
                row['drift_relative_defect']=abs(full['drift']-gal['drift'])/max(1.,abs(full['drift']),abs(gal['drift']))
                row['screen']=bool(tail<=.01 and row['CZ_relative_defect']<=.05 and row['drift_relative_defect']<=.05)
                row['target_phase']=bool(full['drift']<0)
                if row['target_phase'] and full['CZ']<0:
                    out.mkdir(parents=True,exist_ok=True)
                    np.savez_compressed(out/('counter_%03d.npz'%counter),a=a,n=n,nu=nu,t=i*dt)
                    counter+=1
            rows.append(row)
        if i<steps:
            f=rhs(a);b=rhs(a+dt*f/2);c=rhs(a+dt*b/2);d=rhs(a+dt*c);a=proj(a+dt*(f+2*b+2*c+d)/6)
    active=[r for r in rows if r.get('target_phase')]
    def stat(rr):
        return dict(count=len(rr),negative=sum(r['CZ']<0 for r in rr),below_two=sum(r['CZ']<2 for r in rr),
                    min_CZ=min([r['CZ'] for r in rr],default=None),min_b_theta=min([r['b_theta'] for r in rr],default=None))
    s=dict(capture_version=20,case=case,n=n,padded_n=pad.m,nu=nu,seed=seed,dt=dt,T=T,samples=len(rows),
           all_depletion=stat(active),screened=stat([r for r in active if r['screen']]),
           counterexamples=[{k:r[k] for k in ('t','Z','P','D','rho','CZ','b','b_theta','tail_D','CZ_relative_defect','screen')} for r in active if r['CZ']<0],
           status='RESEARCH_ONLY')
    out.mkdir(parents=True,exist_ok=True);(out/'history.json').write_text(json.dumps(rows,indent=2,default=lambda x:x.item(),allow_nan=False))
    (out/'summary.json').write_text(json.dumps(s,indent=2,default=lambda x:x.item(),allow_nan=False))
    print(json.dumps(s,default=lambda x:x.item(),allow_nan=False),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--n',type=int,required=True);p.add_argument('--nu',type=float,required=True)
    p.add_argument('--case',choices=['tg','mixed','random','recovery'],required=True);p.add_argument('--seed',type=int,default=17)
    p.add_argument('--dt',type=float,default=.005);p.add_argument('--T',type=float,default=3.);p.add_argument('--sample',type=float,default=.1)
    p.add_argument('--out',type=Path,required=True);a=p.parse_args();run(a.n,a.nu,a.case,a.seed,a.dt,a.T,a.sample,a.out)
